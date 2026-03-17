#!/usr/bin/env bash
# Uni-Dock skill VS: 25x25x25 Å, exhaustiveness=32, GPU 1
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE="${SCRIPT_DIR}/../.."
RECEPTOR="/home/farmasi/OneDrive/UiO_OneDrive/PROGRAMS/CLAUDE_productivity/TEST_SKILLS/vina_docking_test/with_skill/receptor_skill.pdbqt"
PDBQT_DIR="${BASE}/03_library_preparation_v2/skill/pdbqt"
OUT_DIR="/home/farmasi/vina_bench_tmp/v2/skill"

mkdir -p "$OUT_DIR"

# Activate conda
eval "$(conda shell.bash hook)"
conda activate vina_dock

# Write ligand index file (known-working pattern from v1)
find "$PDBQT_DIR" -name "*.pdbqt" -type f | sort > "$OUT_DIR/ligand_index.txt"
N=$(wc -l < "$OUT_DIR/ligand_index.txt")
echo "Running Uni-Dock (skill) on $N ligands"
echo "Receptor: $RECEPTOR"
echo "Output: $OUT_DIR"
echo "Config: 25Å box, exh=32"
echo "Started: $(date)"

START=$(date +%s)

CUDA_VISIBLE_DEVICES=1 unidock \
    --receptor "$RECEPTOR" \
    --ligand_index "$OUT_DIR/ligand_index.txt" \
    --center_x 81.893 --center_y 115.414 --center_z 96.832 \
    --size_x 25 --size_y 25 --size_z 25 \
    --exhaustiveness 32 --num_modes 10 \
    --dir "$OUT_DIR" \
    --verbosity 0 2>&1 | tee "${SCRIPT_DIR}/unidock_skill_v2.log"

END=$(date +%s)
echo "Finished: $(date) (elapsed $((END-START))s)"
N_RESULTS=$(ls "$OUT_DIR"/*.pdbqt 2>/dev/null | wc -l)
echo "PDBQT results: $N_RESULTS"
