"""Shared helpers: PDB download, pocket definition, subprocess helpers."""
import json
import shutil
import subprocess
import sys
import urllib.request
from pathlib import Path
from typing import List, Optional

import numpy as np
from Bio.PDB import PDBParser

WATER = {"HOH", "WAT", "H2O", "DOD"}


def fetch_pdb(pdb_id_or_path: str, out_dir: Path) -> Path:
    """Return a local PDB path. If an existing file path is given it is used as-is,
    otherwise the 4-character ID is downloaded from RCSB."""
    p = Path(pdb_id_or_path)
    if p.exists():
        return p
    pdb_id = pdb_id_or_path.upper()
    out_dir.mkdir(parents=True, exist_ok=True)
    dest = out_dir / f"{pdb_id}.pdb"
    if not dest.exists():
        url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
        print(f"Downloading {url}")
        try:
            urllib.request.urlretrieve(url, dest)
        except Exception as e:
            sys.exit(f"Could not download {pdb_id}: {e}\nDownload it manually into {out_dir}/")
    return dest


def load_structure(pdb_path):
    return PDBParser(QUIET=True).get_structure(Path(pdb_path).stem, str(pdb_path))


def ligand_residues(structure, resname: Optional[str] = None, chain: Optional[str] = None):
    """Non-water HETATM residues; optionally filtered by residue name / chain."""
    out = []
    for ch in structure[0]:
        if chain and ch.id != chain:
            continue
        for res in ch:
            het = res.id[0]
            if het.startswith("H") and res.get_resname().strip() not in WATER:
                if resname is None or res.get_resname().strip() == resname:
                    out.append(res)
    return out


def pocket_from_ligand(residue, padding: float = 8.0, min_size: float = 20.0) -> dict:
    coords = np.array([a.coord for a in residue])
    center = coords.mean(axis=0)
    extent = coords.max(axis=0) - coords.min(axis=0)
    size = np.maximum(extent + 2 * padding, min_size)
    return {"center": [round(float(x), 3) for x in center],
            "size": [round(float(x), 3) for x in size],
            "source": f"co-crystallised ligand {residue.get_resname().strip()}"}


def save_json(obj, path):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(obj, indent=2))


def load_json(path):
    return json.loads(Path(path).read_text())


def find_script(name: str) -> Optional[List[str]]:
    """Locate a console script (e.g. mk_prepare_receptor.py) as a command list."""
    exe = shutil.which(name)
    if exe:
        return [exe] if not name.endswith(".py") else [sys.executable, exe]
    return None


def run(cmd: List[str], **kw):
    print("$", " ".join(str(c) for c in cmd))
    r = subprocess.run(cmd, capture_output=True, text=True, **kw)
    if r.returncode != 0:
        print(r.stdout[-2000:]); print(r.stderr[-2000:])
        sys.exit(f"Command failed: {cmd[0]}")
    return r
