# Project 4 - Protein Structure Analysis & Molecular Docking

Structure-based docking of small molecules into a protein binding pocket.
Default demo: **EGFR kinase domain (PDB 1M17, co-crystallised with erlotinib, ligand `AQ4`)**.

| Step | Script | Tools | Output |
|---|---|---|---|
| 1 | `01_analyze_protein.py` | Biopython, RCSB PDB | `protein_report.md`, chain table, `pocket.json`, `protein_clean.pdb` |
| 2 | `02_prepare_receptor.py` | PDB2PQR (protonation at pH 7.4), Meeko | `receptor_H.pdb`, `receptor.pdbqt` |
| 3 | `03_prepare_ligands.py` | RDKit (ETKDG + MMFF), Meeko | `ligands/*.sdf`, `*.pdbqt`, manifest |
| 4 | `04_run_docking.py` | AutoDock Vina | `docking/*_poses.pdbqt`, `docking_scores.csv/.png` |
| 5 | `05_analyze_and_visualize.py` | RDKit, Biopython, PyMOL | `interactions.csv`, `poses/*.sdf`, `pymol/*.pml/.png`, `redocking_validation.txt` |

The pocket box is centred on the co-crystal ligand (+ 8 A padding). Use `--center X Y Z --size sx sy sz`
in step 1 for proteins without a bound ligand.

## Install
```bash
conda env create -f environment.yml
conda activate docking
# PyMOL (optional, for 3D images):
conda install -c conda-forge pymol-open-source
```
Pure pip alternative (Linux/macOS): `pip install -r requirements.txt`.
On Windows the `vina` pip package may not build - use conda, or download the Vina executable
(github.com/ccsb-scripps/AutoDock-Vina/releases), rename it `vina.exe` and put it on PATH; step 4 falls back to it automatically.

## Run
```bash
python run_all.py                       # EGFR + erlotinib demo, ~5-15 min depending on CPU
# or step by step:
python 01_analyze_protein.py --pdb 1M17 --chain A --ligand-resname AQ4
python 02_prepare_receptor.py
python 03_prepare_ligands.py --input data/candidates.csv
python 04_run_docking.py --exhaustiveness 16
python 05_analyze_and_visualize.py --redock-name Erlotinib --native-resname AQ4
```
Edit `data/candidates.csv` (`name,smiles`) to test your own molecules.

## Interpreting results
- **Re-docking validation first:** if the docked erlotinib pose is within ~2 A RMSD of the crystal pose the protocol is plausible for this target.
- More negative Vina score = better *predicted* binding, but scores have ~2 kcal/mol error and do not prove activity.
  Also consider interactions (`interactions.csv`), selectivity, toxicity, ADMET and experimental validation.
- Ligand efficiency (-score / heavy atoms) helps compare molecules of different size.
- Known inhibitors vs. negative controls (aspirin, caffeine) give a quick plausibility check; if controls score as well as inhibitors, discuss why (scoring-function limits).
- Rigid receptor, no explicit waters, no metal/cofactor handling:.

## Visualise in PyMOL
If PyMOL is on PATH, PNGs are rendered automatically. Otherwise: `File > Run Script` and choose `results/pymol/<ligand>.pml`.

# Results
- re-docking validation was not completed.
- scores favour larger molecules,.
- the docking is rigid-receptor against one crystal conformation.