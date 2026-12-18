#!/bin/bash
#SBATCH --job-name=oshv_boltz2
#SBATCH --account=srlab
#SBATCH --partition=gpu-h200
#SBATCH --qos=normal
#SBATCH --gpus=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=190G
#SBATCH --time=08:00:00
#SBATCH --array=0-15
#SBATCH --output=logs/04_boltz2_%A_%a.out

set -euo pipefail

REPO_ROOT="${SLURM_SUBMIT_DIR:-$(pwd)}"
source "${REPO_ROOT}/config/tillicum.env"

SHARD_ID=$(printf "%02d" "${SLURM_ARRAY_TASK_ID:-0}")
SHARD_MANIFEST="${REPO_ROOT}/results/phase1_constructs/shards/pairs_shard_${SHARD_ID}.tsv"
SHARD_OUT="${COFOLD_OUT_DIR}/seed1/shard_${SHARD_ID}"
METRICS_OUT="${REPO_ROOT}/results/phase4_seed1/metrics_shard_${SHARD_ID}.tsv"

mkdir -p "${REPO_ROOT}/logs" "${REPO_ROOT}/results/phase4_seed1" "${SHARD_OUT}"

echo "[$(date)] Phase 4 shard ${SHARD_ID}: Boltz-2 ${BOLTZ_VERSION} seed=1 co-folding"
echo "Manifest: ${SHARD_MANIFEST}"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader

if [[ ! -f "${SHARD_MANIFEST}" ]]; then
    echo "ERROR: Shard manifest not found: ${SHARD_MANIFEST}" >&2
    exit 1
fi

export BOLTZ_CACHE="${BOLTZ_CACHE_DIR}"

# Production settings matching 101-caligus-ppi-v2:
#   - Boltz-2 2.2.1, seed=1, recycling_steps=${BOLTZ_RECYCLING_STEPS}, diffusion_samples=${BOLTZ_DIFFUSION_SAMPLES}
#   - Extract per-pair metrics cleanly: ipSAE, pDockQ2, if_pLDDT, cross_iptm, pDockQ, bsa_a2,
#     pae_shape_mismatch (must be 0), sasa_failed (must be 0), has_interface
echo "TODO: Execute Boltz-2 container on ${SHARD_MANIFEST} -> ${SHARD_OUT} -> ${METRICS_OUT}"
echo "[$(date)] Shard ${SHARD_ID} complete."
