#!/usr/bin/env bash
# DiffDock naive VS: samples=10, steps=20
# Estimated: ~5-6h for 10,200 compounds on GPU
set -euo pipefail

DIFFDOCK_DIR="/home/farmasi/DiffDock"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE="${SCRIPT_DIR}/../.."
BATCH_CSV="${BASE}/03_library_preparation_v2/diffdock/batch_naive.csv"
OUT_DIR="/home/farmasi/vina_bench_tmp/v2/diffdock_naive"

# Activate diffdock environment
eval "$(conda shell.bash hook)"
conda activate diffdock

mkdir -p "$OUT_DIR"

N=$(tail -n +2 "$BATCH_CSV" | wc -l)
echo "Running DiffDock (naive) on $N compounds"
echo "samples_per_complex=10, inference_steps=20"
echo "Started: $(date)"

CUDA_VISIBLE_DEVICES=0 python "$DIFFDOCK_DIR/inference.py" \
    --config "$DIFFDOCK_DIR/default_inference_args.yaml" \
    --protein_ligand_csv "$BATCH_CSV" \
    --out_dir "$OUT_DIR" \
    --samples_per_complex 10 \
    --inference_steps 20 \
    --batch_size 8 \
    2>&1 | tee "${SCRIPT_DIR}/diffdock_naive_vs.log"

echo "Finished: $(date)"
echo "Results in: $OUT_DIR"
N_RESULTS=$(ls "$OUT_DIR" 2>/dev/null | wc -l)
echo "Result dirs: $N_RESULTS"
