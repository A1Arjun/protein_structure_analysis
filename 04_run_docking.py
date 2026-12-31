#!/usr/bin/env python3
"""Step 4 - AutoDock Vina docking of every prepared ligand into the pocket from pocket.json.

Uses the `vina` Python package when available; otherwise falls back to the `vina` executable
(e.g. vina_1.2.x_win.exe added to PATH as `vina`).
"""
import argparse
import re
import shutil
import subprocess
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from dockproject.utils import load_json

p = argparse.ArgumentParser()
p.add_argument("--results", default="results")
p.add_argument("--exhaustiveness", type=int, default=16, help="Search effort (8 default in Vina; 16-32 better)")
p.add_argument("--n-poses", type=int, default=9)
p.add_argument("--seed", type=int, default=42)
a = p.parse_args()
res = Path(a.results)
pocket = load_json(res / "pocket.json")
center, size = pocket["center"], pocket["size"]
receptor = res / "receptor.pdbqt"
manifest = pd.read_csv(res / "ligands" / "ligand_manifest.csv")
(res / "docking").mkdir(exist_ok=True)

try:
    from vina import Vina
    HAVE_PY = True
except ImportError:
    HAVE_PY = False
    if not shutil.which("vina"):
        raise SystemExit("Neither the `vina` Python package nor a `vina` executable was found.\n"
                         "Install with: conda install -c conda-forge vina")
print("Using", "Vina Python bindings" if HAVE_PY else "Vina executable")
print(f"Box centre {center}  size {size}")

def dock_py(lig_pdbqt: Path, out_pdbqt: Path):
    v = Vina(sf_name="vina", seed=a.seed, verbosity=0)
    v.set_receptor(str(receptor))
    v.set_ligand_from_file(str(lig_pdbqt))
    v.compute_vina_maps(center=center, box_size=size)
    v.dock(exhaustiveness=a.exhaustiveness, n_poses=a.n_poses)
    v.write_poses(str(out_pdbqt), n_poses=a.n_poses, overwrite=True)
    return [float(e[0]) for e in v.energies(n_poses=a.n_poses)]

def dock_exe(lig_pdbqt: Path, out_pdbqt: Path):
    cmd = ["vina", "--receptor", str(receptor), "--ligand", str(lig_pdbqt), "--out", str(out_pdbqt),
           "--center_x", str(center[0]), "--center_y", str(center[1]), "--center_z", str(center[2]),
           "--size_x", str(size[0]), "--size_y", str(size[1]), "--size_z", str(size[2]),
           "--exhaustiveness", str(a.exhaustiveness), "--num_modes", str(a.n_poses), "--seed", str(a.seed)]
    subprocess.run(cmd, check=True, capture_output=True)
    return [float(m) for m in re.findall(r"REMARK VINA RESULT:\s+(-?\d+\.\d+)", out_pdbqt.read_text())]

rows = []
for r in manifest.itertuples():
    lig = res / "ligands" / r.file
    out_pdbqt = res / "docking" / f"{Path(r.file).stem}_poses.pdbqt"
    print(f"Docking {r.name} ...", end=" ", flush=True)
    try:
        scores = dock_py(lig, out_pdbqt) if HAVE_PY else dock_exe(lig, out_pdbqt)
    except Exception as e:
        print("FAILED:", e); continue
    best = scores[0]
    print(f"best {best:.2f} kcal/mol")
    rows.append({"name": r.name, "best_score_kcal_mol": round(best, 2),
                 "mean_top3_kcal_mol": round(sum(scores[:3]) / len(scores[:3]), 2),
                 "n_poses": len(scores), "heavy_atoms": r.heavy_atoms,
                 "ligand_efficiency": round(-best / r.heavy_atoms, 3), "poses_file": out_pdbqt.name})

df = pd.DataFrame(rows).sort_values("best_score_kcal_mol").reset_index(drop=True)
df.insert(0, "rank", df.index + 1)
df.to_csv(res / "docking_scores.csv", index=False)
print("\n", df[["rank", "name", "best_score_kcal_mol", "ligand_efficiency"]].to_string(index=False))

fig, ax = plt.subplots(figsize=(7, max(3, 0.5 * len(df) + 1)))
ax.barh(df["name"][::-1], df["best_score_kcal_mol"][::-1], color="#2b6cb0")
ax.set_xlabel("Vina score (kcal/mol, more negative = better predicted binding)")
ax.set_title("Docking score comparison")
fig.tight_layout(); fig.savefig(res / "docking_scores.png", dpi=200)
print(f"\nSaved {res/'docking_scores.csv'} and docking_scores.png")
print("Reminder: docking scores are rough estimates - not proof of efficacy (consider selectivity, ADMET, toxicity, experiments).")
