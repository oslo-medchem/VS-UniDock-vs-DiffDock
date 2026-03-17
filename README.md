# VS-UniDock-vs-DiffDock

Virtual screening benchmark comparing **Uni-Dock** (GPU-accelerated Vina) and **DiffDock** (ML-based) on the FPR2 GPCR target, with naive vs. skill-guided protocols.

## Key Question

Does providing an LLM coding assistant (Claude Code) with structured expert knowledge ("skills") lead to better virtual screening outcomes compared to naive defaults?

## Target System

| Property | Value |
|----------|-------|
| **Receptor** | FPR2 (Formyl Peptide Receptor 2) |
| **PDB** | [7T6S](https://www.rcsb.org/structure/7T6S), chain R |
| **Resolution** | 3.0 A cryo-EM |
| **ChEMBL ID** | [CHEMBL4227](https://www.ebi.ac.uk/chembl/target_report_card/CHEMBL4227/) |
| **Reference ligand** | Compound C43 (FUI) |

## Dataset

- **1,000 actives** from ChEMBL (FPR2, pChEMBL >= 5)
- **9,829 property-matched decoys** (10:1 ratio)
- **Total library:** 10,829 compounds

## Protocol Differences

| Parameter | Naive | Skill-Guided |
|-----------|-------|-------------|
| Receptor prep | OpenBabel | Meeko (`mk_prepare_receptor.py`) |
| Ligand 3D generation | OpenBabel `gen3d` | RDKit ETKDGv3 + Meeko |
| Chemical filters | None | PAINS + Brenk (RDKit FilterCatalog) |
| Docking box | 20 A | 25 A |
| Exhaustiveness | 8 | 32 |

The skill-guided protocol filters out PAINS/Brenk compounds, reducing the library from 10,829 to **5,223 compounds**.

## Results

### Virtual Screening Performance

| Protocol | ROC AUC | 95% CI | BEDROC (alpha=80.5) | EF 1% | n_scored |
|----------|---------|--------|---------------------|-------|----------|
| Uni-Dock naive | 0.701 | [0.682, 0.719] | 0.143 | 2.67 | 9,519 |
| **Uni-Dock skill** | **0.733** | **[0.713, 0.752]** | **0.173** | 1.23 | 4,865 |
| DiffDock naive | 0.538 | [0.520, 0.557] | 0.058 | 0.77 | 9,858 |
| DiffDock skill | 0.564 | [0.542, 0.586] | 0.090 | 0.87 | 5,201 |

**Key findings:**
- Uni-Dock skill-guided outperforms naive (AUC +0.032, BEDROC +0.030)
- DiffDock performs near-random for this GPCR target (AUC ~0.54-0.56)
- All results statistically significant (permutation p < 0.001, 10,000 iterations)

### Redocking Validation

| Engine | Protocol | RMSD (A) | Success (<2.0 A) |
|--------|----------|----------|-------------------|
| Vina | Naive | 0.220 | YES |
| Vina | Skill | 0.390 | YES |
| Uni-Dock | Naive | 5.177 | NO |
| Uni-Dock | Skill | 5.682 | NO |
| DiffDock | Naive | 23.445 | NO |
| DiffDock | Skill | 28.673 | NO |

Only AutoDock Vina passed redocking. Uni-Dock batch mode fails at single-ligand redocking (known limitation). DiffDock failed due to poor GPCR/membrane protein coverage in its training data.

## Repository Structure

```
input/                          # Receptor (7T6S chain R) and reference ligand (FUI)
with_skill/                     # Single-ligand Vina redocking (skill protocol)
without_skill/                  # Single-ligand Vina redocking (naive protocol)
evaluation/                     # Redocking evaluation + VS literature review

02_decoy_generation_v2/         # Property-matched decoy metadata
03_library_preparation_v2/      # Ground truth labels + skill preparation logs
04_redocking_v2/                # Multi-engine redocking benchmark
05_docking_v2/                  # VS docking scores (Uni-Dock + DiffDock)
06_evaluation_v2/               # Metrics, statistical analysis, figures
```

## Figures

All figures are in `06_evaluation_v2/figures/` (PDF, PNG, SVG):

- **Figure 1** — Main results: ROC curves, BEDROC comparison, enrichment factors
- **Figure S1** — QC: property distributions of actives vs decoys
- **Figure S2** — LogAUC curves
- **Figure S3** — Score distributions by engine and protocol
- **Figure S4** — Enrichment factor curves
- **Figure S5** — Precision-recall curves

## Reproducing the Analysis

### Requirements

```bash
conda create -n vina_dock python=3.12
conda activate vina_dock
conda install -c conda-forge vina meeko rdkit openbabel scipy numpy biopython
pip install gemmi
```

For Uni-Dock: install [Uni-Dock 1.1.3](https://github.com/dptech-corp/Uni-Dock) (requires NVIDIA GPU).

For DiffDock: install [DiffDock](https://github.com/gcorso/DiffDock) in a separate Python 3.9 environment with CUDA 12.x.

### Running the evaluation (from existing scores)

```bash
cd 06_evaluation_v2
python compute_metrics_v2.py        # Compute ROC AUC, BEDROC, EF, etc.
python statistical_analysis_v2.py   # Bootstrap CIs and permutation tests
python generate_figures_v2.py       # Generate all figures
```

### Running docking from scratch

See the shell scripts in each `05_docking_v2/` subdirectory:
- `unidock_naive/run_unidock_naive.sh`
- `unidock_skill/run_unidock_skill.sh`
- `diffdock_naive/run_diffdock_naive_vs.sh`
- `diffdock_skill/run_diffdock_skill_vs.sh`

## Missing Files

Some pipeline scripts (active curation, decoy generation, naive library preparation) were lost due to storage corruption on the original OneDrive FUSE mount. The key outputs (SMILES files, score CSVs, ground truth labels) are intact and sufficient to reproduce all evaluation results. The skill-guided preparation script (`03_library_preparation_v2/skill/prepare_skill_v2.py`) is preserved.

## Hardware

- 2x NVIDIA RTX 4500 Ada (24 GB VRAM)
- CUDA 12.9
- Uni-Dock 1.1.3

## Citation

If you use this benchmark, please cite:

> Oslo MedChem group. VS-UniDock-vs-DiffDock: Virtual screening benchmark comparing Uni-Dock and DiffDock with naive vs skill-guided protocols. GitHub, 2026.

## License

MIT License. See [LICENSE](LICENSE).
