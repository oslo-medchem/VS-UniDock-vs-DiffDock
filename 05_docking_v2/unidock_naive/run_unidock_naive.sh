#!/usr/bin/env bash
# Uni-Dock naive VS: 20x20x20 Å, exhaustiveness=8, GPU 0
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE="${SCRIPT_DIR}/../.."
RECEPTOR="/home/farmasi/OneDrive/UiO_OneDrive/PROGRAMS/CLAUDE_productivity/TEST_SKILLS/vina_docking_test/without_skill/receptor_naive.pdbqt"
PDBQT_DIR="${BASE}/03_library_preparation_v2/naive/pdbqt"
OUT_DIR="/home/farmasi/vina_bench_tmp/v2/naive"

mkdir -p "$OUT_DIR"

# Activate conda
eval "$(conda shell.bash hook)"
conda activate vina_dock

# Write ligand index file (known-working pattern from v1)
find "$PDBQT_DIR" -maxdepth 1 -name "*.pdbqt" -type f | sort > "$OUT_DIR/ligand_index.txt"
N=$(wc -l < "$OUT_DIR/ligand_index.txt")
echo "Running Uni-Dock (naive) on $N ligands"
echo "Receptor: $RECEPTOR"
echo "Output: $OUT_DIR"
echo "Config: 20Å box, exh=8"
echo "Started: $(date)"

START=$(date +%s)

CUDA_VISIBLE_DEVICES=0 unidock \
    --receptor "$RECEPTOR" \
    --ligand_index "$OUT_DIR/ligand_index.txt" \
    --center_x 81.893 --center_y 115.414 --center_z 96.832 \
    --size_x 20 --size_y 20 --size_z 20 \
    --exhaustiveness 8 --num_modes 9 \
    --dir "$OUT_DIR" \
    --verbosity 0 2>&1 | tee "${SCRIPT_DIR}/unidock_naive_v2.log"

END=$(date +%s)
echo "Finished: $(date) (elapsed $((END-START))s)"
N_RESULTS=$(ls "$OUT_DIR"/*.pdbqt 2>/dev/null | wc -l)
echo "PDBQT results: $N_RESULTS"
