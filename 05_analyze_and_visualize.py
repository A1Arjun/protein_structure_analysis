#!/usr/bin/env python3
"""Step 5 - interaction analysis, optional re-docking validation, PyMOL visualisation.

Per ligand (best pose): converts the Vina pose to SDF, lists receptor residues within 4.0 A and
possible hydrogen-bond pairs (ligand N/O ... protein N/O <= 3.5 A) -> interactions.csv.
Writes one PyMOL script per top ligand (results/pymol/*.pml); if `pymol` is on PATH it also
renders PNG images.

Re-docking validation (recommended): --redock-name "Erlotinib" --native-resname AQ4
compares the docked pose to the crystal pose; RMSD <= 2.0 A is the usual 'success' criterion.
"""
import argparse
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import NeighborSearch, PDBIO, Select
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign
from meeko import PDBQTMolecule, RDKitMolCreate

from dockproject.utils import ligand_residues, load_json, load_structure

p = argparse.ArgumentParser()
p.add_argument("--results", default="results")
p.add_argument("--top", type=int, default=3, help="Visualise the top-N ligands")
p.add_argument("--contact-cutoff", type=float, default=4.0)
p.add_argument("--redock-name", default=None, help="Candidate name (in candidates CSV) that is the crystal ligand")
p.add_argument("--native-resname", default=None, help="Residue name of that ligand in the PDB (e.g. AQ4)")
p.add_argument("--candidates", default="data/candidates.csv")
a = p.parse_args()
res = Path(a.results)
pocket = load_json(res / "pocket.json")
scores = pd.read_csv(res / "docking_scores.csv")
(res / "poses").mkdir(exist_ok=True); (res / "pymol").mkdir(exist_ok=True)

rec = load_structure(res / "protein_clean.pdb")
rec_atoms = [x for x in rec.get_atoms()]
ns = NeighborSearch(rec_atoms)


def best_pose_mol(pdbqt_file: Path, conf=0):
    pm = PDBQTMolecule.from_file(str(pdbqt_file), skip_typing=True)
    mol = RDKitMolCreate.from_pdbqt_mol(pm)[0]
    return mol


rows, top_files = [], []
for r in scores.itertuples():
    mol = best_pose_mol(res / "docking" / r.poses_file)
    safe = Path(r.poses_file).stem.replace("_poses", "")
    sdf = res / "poses" / f"{safe}_best.sdf"
    w = Chem.SDWriter(str(sdf)); mol.SetProp("_Name", r.name); w.write(mol, confId=0); w.close()
    if r.rank <= a.top:
        top_files.append((r.name, safe, sdf))
    conf = mol.GetConformer(0)
    seen = {}
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() == 1:
            continue
        pos = np.array(conf.GetAtomPosition(atom.GetIdx()))
        for ra in ns.search(pos, a.contact_cutoff, level="A"):
            d = float(np.linalg.norm(ra.coord - pos))
            res_ = ra.get_parent()
            key = (res_.get_parent().id, res_.id[1], res_.get_resname())
            hb = atom.GetSymbol() in ("N", "O") and ra.element in ("N", "O") and d <= 3.5
            e = seen.setdefault(key, {"min_dist": d, "hbond": hb})
            e["min_dist"] = min(e["min_dist"], d); e["hbond"] = e["hbond"] or hb
    for (ch, num, name), e in seen.items():
        rows.append({"ligand": r.name, "chain": ch, "residue": name, "resnum": num,
                     "min_distance_A": round(e["min_dist"], 2),
                     "contact_type": "possible H-bond" if e["hbond"] else "hydrophobic/vdW contact"})
inter = pd.DataFrame(rows).sort_values(["ligand", "min_distance_A"])
inter.to_csv(res / "interactions.csv", index=False)
print(f"Interactions table: {len(inter)} contacts -> {res/'interactions.csv'}")
for lig, g in inter.groupby("ligand"):
    hb = g[g.contact_type == "possible H-bond"]
    print(f"  {lig}: {len(g)} residues in contact, {len(hb)} possible H-bond residue(s): "
          + ", ".join(f"{x.residue}{x.resnum}" for x in hb.itertuples()))

# ---------- re-docking validation
if a.redock_name and a.native_resname:
    try:
        s0 = load_structure(pocket["pdb"])
        native = ligand_residues(s0, a.native_resname, pocket.get("chain"))[0]
        class Only(Select):
            def accept_residue(self, r): return r is native
        io = PDBIO(); io.set_structure(s0); tmp = res / "poses" / "native_ligand.pdb"; io.save(str(tmp), Only())
        ref = Chem.MolFromPDBFile(str(tmp), removeHs=True)
        pdbqt = res / "docking" / scores.set_index("name").loc[a.redock_name, "poses_file"]
        pm = RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule.from_file(str(pdbqt), skip_typing=True))[0]
        pm = Chem.RemoveHs(pm)
        if pm.GetNumAtoms() != ref.GetNumAtoms():
            raise ValueError(f"docked molecule has {pm.GetNumAtoms()} heavy atoms but the crystal ligand has "
                             f"{ref.GetNumAtoms()} - check the SMILES of '{a.redock_name}' in {a.candidates}")

        def topology_only(mol):
            """Connectivity only (all bonds single): PDB files carry no bond orders, so this is safe."""
            rw = Chem.RWMol(mol)
            for bnd in rw.GetBonds():
                bnd.SetBondType(Chem.BondType.SINGLE); bnd.SetIsAromatic(False)
            for at in rw.GetAtoms():
                at.SetIsAromatic(False); at.SetFormalCharge(0); at.SetNoImplicit(True); at.SetNumExplicitHs(0)
            return rw.GetMol()
        ref_t, pm_t = topology_only(ref), topology_only(pm)
        rms = [rdMolAlign.CalcRMS(pm_t, ref_t, prbId=i) for i in range(pm_t.GetNumConformers())]
        txt = (f"Re-docking validation ({a.redock_name} vs crystal {a.native_resname}):\n"
               f"  RMSD pose 1 = {rms[0]:.2f} A | best of {len(rms)} poses = {min(rms):.2f} A\n"
               f"  {'PASS' if rms[0] <= 2.0 else 'CHECK'}: top pose {'<=' if rms[0] <= 2.0 else '>'} 2.0 A\n")
        (res / "redocking_validation.txt").write_text(txt); print(txt)
    except Exception as e:
        print(f"Re-docking validation skipped: {e}")

# ---------- PyMOL
pymol_exe = shutil.which("pymol")

if pymol_exe is None:
    pymol_bat = Path(
        r"C:\Users\hp\AppData\Local\Schrodinger\PyMOL2\Menu\PyMOL.bat"
    )

    if pymol_bat.exists():
        pymol_exe = str(pymol_bat)
rec_pdb = (res / "receptor_H.pdb").resolve().as_posix()
for name, safe, sdf in top_files:
    png = (res / "pymol" / f"{safe}.png").resolve().as_posix()
    pml = res / "pymol" / f"{safe}.pml"
    pml.write_text(f"""reinitialize
bg_color white
load {rec_pdb}, protein
load {sdf.resolve().as_posix()}, lig
hide everything
show cartoon, protein
color gray80, protein
show sticks, lig
util.cbay lig
select pocket, byres (protein within 5 of lig)
show sticks, pocket and not hydro
color slate, pocket and elem C
dist hbonds, lig, protein, 3.5, mode=2
color yellow, hbonds
hide labels, hbonds
set cartoon_transparency, 0.5
zoom lig, 8
set ray_shadows, 0
ray 1400, 1000
png {png}, dpi=300
""")
    if pymol_exe:
        subprocess.run(
            ["cmd.exe", "/c", pymol_exe, "-cq", str(pml)],
            capture_output=True,
            text=True,
            timeout=180
        )
        print(f"Rendered {png}")
if not pymol_exe:
    print("PyMOL not found on PATH: open the .pml files in results/pymol/ with PyMOL "
          "(File > Run Script) to view/render the 3D images.")
