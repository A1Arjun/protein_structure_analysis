#!/usr/bin/env python3
"""Step 2 - protonate the cleaned protein (PDB2PQR/PROPKA, pH 7.4) and convert to PDBQT (Meeko)."""
import argparse
import shutil
import sys
from pathlib import Path

from dockproject.utils import run

p = argparse.ArgumentParser()
p.add_argument("--input", default="results/protein_clean.pdb")
p.add_argument("--ph", type=float, default=7.4)
p.add_argument("--results", default="results")
a = p.parse_args()
res = Path(a.results)

pdb2pqr = [shutil.which("pdb2pqr")] if shutil.which("pdb2pqr") else [sys.executable, "-m", "pdb2pqr"]
run(pdb2pqr + ["--ff=AMBER", "--ffout=AMBER", f"--with-ph={a.ph}", "--pdb-output",
               str(res / "receptor_H.pdb"), a.input, str(res / "receptor.pqr")])

# Run Meeko through the Python interpreter (works on Windows, macOS and Linux)
run([sys.executable, "-m", "meeko.cli.mk_prepare_receptor", "--read_pdb", str(res / "receptor_H.pdb"),
     "-o", str(res / "receptor"), "-p"])
print(f"Receptor ready: {res/'receptor.pdbqt'}")

