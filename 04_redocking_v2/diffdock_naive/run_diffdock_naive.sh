#!/usr/bin/env bash
# DiffDock single-ligand redocking: FUI (C43) into FPR2 — naive protocol
# samples=10, steps=20 (naive defaults)
set -euo pipefail

DIFFDOCK_DIR="/home/farmasi/DiffDock"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RECEPTOR_PDB="/home/farmasi/OneDrive/UiO_OneDrive/PROGRAMS/CLAUDE_productivity/TEST_SKILLS/vina_docking_test/input/receptor_chainR.pdb"
# FUI SMILES (Compound C43, FPR2 agonist)
FUI_SMILES="CC1=CC=C(S1)NC(=O)C2=CC=C(C=C2)OC3=C4C=CC=CC4=NC=N3"
OUT_DIR="${SCRIPT_DIR}/FUI_naive"

eval "$(conda shell.bash hook)"
conda activate diffdock

mkdir -p "$OUT_DIR"

cat > /tmp/diffdock_naive_redock.csv << EOF
complex_name,protein_path,ligand_description,protein_sequence
FUI_naive,${RECEPTOR_PDB},${FUI_SMILES},
EOF

echo "Running DiffDock (naive) single-ligand redocking..."
echo "samples_per_complex=10, inference_steps=20"
echo "Started: $(date)"

CUDA_VISIBLE_DEVICES=0 python "$DIFFDOCK_DIR/inference.py" \
    --protein_ligand_csv /tmp/diffdock_naive_redock.csv \
    --out_dir "$OUT_DIR" \
    --samples_per_complex 10 \
    --inference_steps 20 \
    --batch_size 1 \
    2>&1 | tee "${SCRIPT_DIR}/run_naive.log"

echo "Finished: $(date)"
echo "Results in: $OUT_DIR"
ls "$OUT_DIR"/FUI_naive/ 2>/dev/null || echo "WARNING: No output directory found"
