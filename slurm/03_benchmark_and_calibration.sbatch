#!/bin/bash
#SBATCH --job-name=oshv_calib
#SBATCH --account=srlab
#SBATCH --partition=gpu-h200
#SBATCH --qos=debug
#SBATCH --gpus=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=190G
#SBATCH --time=01:00:00
#SBATCH --output=logs/03_benchmark_%j.out

set -euo pipefail

REPO_ROOT="${SLURM_SUBMIT_DIR:-$(pwd)}"
source "${REPO_ROOT}/config/tillicum.env"

mkdir -p "${REPO_ROOT}/logs" "${REPO_ROOT}/results/phase3_benchmark" "${COFOLD_OUT_DIR}/benchmark"

echo "[$(date)] Phase 3: Tillicum H200 throughput & calibration benchmark (P + C + R1 slice)"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader

# Run 35 positive benchmarks (P), 50 shuffled controls (C), and 50 R1 background pairs
# to verify:
#   1. Empirical pairs / H200-hour (anchor prior ~120 pairs/h vs 48.6 on A40)
#   2. Zero sasa_failed and zero pae_shape_mismatch in metric extraction
#   3. Positive vs R1/C separation on ipSAE and interface pLDDT

export BOLTZ_CACHE="${BOLTZ_CACHE_DIR}"
START_TS=$(date +%s)

echo "TODO: Run Boltz-2 ${BOLTZ_VERSION} on benchmark manifest into ${COFOLD_OUT_DIR}/benchmark"

END_TS=$(date +%s)
ELAPSED=$((END_TS - START_TS))
echo "[$(date)] Benchmark finished in ${ELAPSED}s. Inspect results/phase3_benchmark/timing.tsv before submitting Phase 4 array."
