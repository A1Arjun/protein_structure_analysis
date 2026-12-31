#!/usr/bin/env python3
"""Step 1 - download/inspect a protein structure and define the docking pocket.

Outputs (results/): protein_report.md, residues_by_chain.csv, pocket.json, protein_clean.pdb
Default target: EGFR kinase domain with erlotinib (PDB 1M17, ligand AQ4, chain A).
"""
import argparse
from collections import Counter
from pathlib import Path

import pandas as pd
from Bio.PDB import NeighborSearch, PDBIO, Select
from Bio.SeqUtils import seq1

from dockproject.utils import (WATER, fetch_pdb, ligand_residues, load_structure,
                               pocket_from_ligand, save_json)

p = argparse.ArgumentParser()
p.add_argument("--pdb", default="1M17", help="4-letter PDB ID or path to a local .pdb file")
p.add_argument("--chain", default="A", help="Protein chain to dock into")
p.add_argument("--ligand-resname", default="AQ4", help="Co-crystal ligand residue name used to define the pocket")
p.add_argument("--center", nargs=3, type=float, help="Manual box centre X Y Z (overrides ligand)")
p.add_argument("--size", nargs=3, type=float, default=[22, 22, 22], help="Manual box size (with --center)")
p.add_argument("--padding", type=float, default=8.0, help="Box padding around ligand (A)")
p.add_argument("--results", default="results")
a = p.parse_args()
res = Path(a.results); res.mkdir(exist_ok=True)

pdb_path = fetch_pdb(a.pdb, Path("data"))
s = load_structure(pdb_path)
model = s[0]
header = s.header or {}

# ---- composition per chain
HYDROPHOBIC = set("AVILMFWC"); CHARGED = set("DEKRH"); 
rows, seqs = [], {}
for ch in model:
    aa = [r for r in ch if r.id[0] == " "]
    if not aa:
        continue
    seq = "".join(seq1(r.get_resname()) for r in aa)
    seqs[ch.id] = seq
    comp = Counter(seq)
    rows.append({"chain": ch.id, "n_residues": len(aa), "first_residue": aa[0].id[1], "last_residue": aa[-1].id[1],
                 "hydrophobic_%": round(100 * sum(comp[x] for x in HYDROPHOBIC) / len(seq), 1),
                 "charged_%": round(100 * sum(comp[x] for x in CHARGED) / len(seq), 1),
                 "mean_CA_bfactor": round(sum(r["CA"].bfactor for r in aa if "CA" in r) / max(1, sum("CA" in r for r in aa)), 1)})
pd.DataFrame(rows).to_csv(res / "residues_by_chain.csv", index=False)

# ---- hetero groups
het = Counter()
for r in ligand_residues(s):
    het[(r.get_parent().id, r.get_resname().strip(), len([x for x in r]))] += 1
het_lines = [f"- chain {c}: {n} ({atoms} atoms)" for (c, n, atoms), _ in sorted(het.items())]

# ---- pocket
if a.center:
    pocket = {"center": a.center, "size": a.size, "source": "manual"}
    pocket_res = []
else:
    cands = ligand_residues(s, a.ligand_resname, a.chain) or ligand_residues(s, a.ligand_resname)
    if not cands:
        raise SystemExit(f"Ligand {a.ligand_resname} not found. Hetero groups present:\n" + "\n".join(het_lines)
                         + "\nUse --ligand-resname <NAME> or --center X Y Z.")
    lig = cands[0]
    pocket = pocket_from_ligand(lig, padding=a.padding)
    atoms = [x for x in model[a.chain].get_atoms() if x.get_parent().id[0] == " "]
    ns = NeighborSearch(atoms)
    near = {r for atom in lig for r in ns.search(atom.coord, 5.0, level="R")}
    pocket_res = sorted(near, key=lambda r: r.id[1])
pocket["chain"] = a.chain
pocket["ligand_resname"] = a.ligand_resname
pocket["pdb"] = str(pdb_path)
save_json(pocket, res / "pocket.json")

# ---- cleaned protein (selected chain, no waters/hetero, first altloc)
class ProteinOnly(Select):
    def accept_chain(self, chain): return chain.id == a.chain
    def accept_residue(self, r): return r.id[0] == " "
    def accept_atom(self, atom): return (not atom.is_disordered()) or atom.get_altloc() in ("A", " ")
io = PDBIO(); io.set_structure(s); io.save(str(res / "protein_clean.pdb"), ProteinOnly())

report = [f"# Protein structure analysis: {pdb_path.stem}", "",
          f"- Title: {header.get('name', 'n/a')}", f"- Method: {header.get('structure_method', 'n/a')}",
          f"- Resolution: {header.get('resolution', 'n/a')} A", f"- Chains with protein: {', '.join(seqs) or 'none'}",
          "", "## Chain summary", pd.DataFrame(rows).to_markdown(index=False) if rows else "none", "",
          "## Hetero groups (waters excluded)", *(het_lines or ["none"]), "",
          "## Docking pocket", f"- Source: {pocket['source']}", f"- Centre (A): {pocket['center']}",
          f"- Box size (A): {pocket['size']}"]
if pocket_res:
    report += ["", f"## Pocket residues within 5 A of {a.ligand_resname} ({len(pocket_res)})",
               ", ".join(f"{r.get_resname()}{r.id[1]}" for r in pocket_res)]
for cid, seq in seqs.items():
    report += ["", f"## Sequence chain {cid}", "```", *[seq[i:i+60] for i in range(0, len(seq), 60)], "```"]
(res / "protein_report.md").write_text("\n".join(report))
print("\n".join(report[:22]))
print(f"\nSaved report, pocket.json and protein_clean.pdb in {res}/")
