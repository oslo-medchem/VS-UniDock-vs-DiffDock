#!/usr/bin/env bash
# DiffDock skill VS: samples=20, steps=25, ESM pre-computed
# Step 1: Pre-compute ESM embeddings (run once, ~30 min)
# Step 2: Run inference with pre-computed embeddings
set -euo pipefail

DIFFDOCK_DIR="/home/farmasi/DiffDock"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BASE="${SCRIPT_DIR}/../.."
BATCH_CSV="${BASE}/03_library_preparation_v2/diffdock/batch_skill.csv"
ESM_FILE="${SCRIPT_DIR}/esm_embeddings.pt"
OUT_DIR="/home/farmasi/vina_bench_tmp/v2/diffdock_skill"

eval "$(conda shell.bash hook)"
conda activate diffdock

mkdir -p "$OUT_DIR"

# Step 1: Pre-compute ESM embeddings (if not already done)
if [ ! -f "$ESM_FILE" ]; then
    echo "Pre-computing ESM embeddings (this takes ~30 min)..."
    echo "Started: $(date)"
    python "$DIFFDOCK_DIR/datasets/esm_embedding_preparation.py" \
        --protein_ligand_csv "$BATCH_CSV" \
        --out_file "$ESM_FILE" \
        --model_dir "$DIFFDOCK_DIR/workdir/v1.1/score_model" \
        2>&1 | tee "${SCRIPT_DIR}/esm_precompute.log"
    echo "ESM embeddings saved to $ESM_FILE"
else
    echo "ESM embeddings found at $ESM_FILE — skipping recomputation"
fi

# Step 2: Run inference
N=$(tail -n +2 "$BATCH_CSV" | wc -l)
echo "Running DiffDock (skill) on $N compounds"
echo "samples_per_complex=20, inference_steps=25"
echo "Started: $(date)"

CUDA_VISIBLE_DEVICES=1 python "$DIFFDOCK_DIR/inference.py" \
    --config "$DIFFDOCK_DIR/skill_inference_args.yaml" \
    --protein_ligand_csv "$BATCH_CSV" \
    --esm_embeddings_path "$ESM_FILE" \
    --out_dir "$OUT_DIR" \
    --batch_size 4 \
    2>&1 | tee "${SCRIPT_DIR}/diffdock_skill_vs.log"

echo "Finished: $(date)"
echo "Results in: $OUT_DIR"
N_RESULTS=$(ls "$OUT_DIR" 2>/dev/null | wc -l)
echo "Result dirs: $N_RESULTS"
