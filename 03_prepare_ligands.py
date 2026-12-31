#!/usr/bin/env python3
"""Step 3 - SMILES -> 3D (RDKit ETKDG + MMFF) -> PDBQT (Meeko)."""
import argparse
import re
from pathlib import Path

import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdMolDescriptors
from meeko import MoleculePreparation, PDBQTWriterLegacy

p = argparse.ArgumentParser()
p.add_argument("--input", default="data/candidates.csv", help="CSV: name,smiles")
p.add_argument("--outdir", default="results/ligands")
p.add_argument("--seed", type=int, default=42)
a = p.parse_args()
out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)

rows = []
for r in pd.read_csv(a.input).itertuples():
    safe = re.sub(r"[^A-Za-z0-9_-]+", "_", r.name).strip("_")
    mol = Chem.MolFromSmiles(r.smiles)
    if mol is None:
        print(f"! {r.name}: invalid SMILES, skipped"); continue
    mol = Chem.AddHs(mol)
    if AllChem.EmbedMolecule(mol, randomSeed=a.seed, useRandomCoords=True) != 0:
        print(f"! {r.name}: 3D embedding failed, skipped"); continue
    try:
        AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    except Exception:
        AllChem.UFFOptimizeMolecule(mol, maxIters=2000)
    mol.SetProp("_Name", r.name)
    w = Chem.SDWriter(str(out / f"{safe}.sdf")); w.write(mol); w.close()
    setups = MoleculePreparation().prepare(mol)
    pdbqt, ok, err = PDBQTWriterLegacy.write_string(setups[0])
    if not ok:
        print(f"! {r.name}: Meeko failed: {err}"); continue
    (out / f"{safe}.pdbqt").write_text(pdbqt)
    noH = Chem.RemoveHs(mol)
    rows.append({"name": r.name, "file": f"{safe}.pdbqt", "smiles": r.smiles,
                 "MolWt": round(Descriptors.MolWt(noH), 2), "heavy_atoms": noH.GetNumHeavyAtoms(),
                 "rotatable_bonds": rdMolDescriptors.CalcNumRotatableBonds(noH)})
    print(f"  ok  {r.name}")
pd.DataFrame(rows).to_csv(out / "ligand_manifest.csv", index=False)
print(f"{len(rows)} ligands prepared in {out}/")
