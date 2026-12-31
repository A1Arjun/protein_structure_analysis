#!/usr/bin/env python3
"""Run the whole docking pipeline. Defaults: EGFR kinase (PDB 1M17) + erlotinib re-docking check.

Example for another target:
  python run_all.py --pdb 3ERT --chain A --ligand-resname OHT --candidates data/candidates.csv
"""
import argparse
import subprocess
import sys

p = argparse.ArgumentParser()
p.add_argument("--pdb", default="1M17")
p.add_argument("--chain", default="A")
p.add_argument("--ligand-resname", default="AQ4")
p.add_argument("--candidates", default="data/candidates.csv")
p.add_argument("--exhaustiveness", default="16")
p.add_argument("--redock-name", default="Erlotinib", help="candidate name equal to the crystal ligand ('' to skip)")
a = p.parse_args()

py = sys.executable
steps = [
    [py, "01_analyze_protein.py", "--pdb", a.pdb, "--chain", a.chain, "--ligand-resname", a.ligand_resname],
    [py, "02_prepare_receptor.py"],
    [py, "03_prepare_ligands.py", "--input", a.candidates],
    [py, "04_run_docking.py", "--exhaustiveness", a.exhaustiveness],
    [py, "05_analyze_and_visualize.py", "--candidates", a.candidates]
    + (["--redock-name", a.redock_name, "--native-resname", a.ligand_resname] if a.redock_name else []),
]
for s in steps:
    print("\n=== ", " ".join(s[1:]), " ===")
    if subprocess.run(s).returncode != 0:
        sys.exit("Step failed - see message above.")
print("\nAll done. See results/")
