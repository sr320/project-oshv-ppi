#!/bin/bash
#SBATCH --job-name=oshv_bench
#SBATCH --account=srlab
#SBATCH --partition=gpu-h200
#SBATCH --qos=normal
#SBATCH --gpus=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=190G
#SBATCH --time=02:00:00
#SBATCH --output=logs/bench_kernels_%j.out
set -euo pipefail
REPO_ROOT="${SLURM_SUBMIT_DIR:-$(pwd)}"
source "${REPO_ROOT}/config/tillicum.env"
mkdir -p "${REPO_ROOT}/logs" "${TMP_WORK_DIR}"
SIF="${CONTAINER_DIR}/boltz_${BOLTZ_VERSION}.sif"
nvidia-smi --query-gpu=name --format=csv,noheader
export BOLTZ_CMD="apptainer exec --nv -B /gpfs/scrubbed:/gpfs/scrubbed -B ${REPO_ROOT}:${REPO_ROOT} ${SIF} boltz"
python3 "${REPO_ROOT}/scripts/bench_kernels.py" --n "${BENCH_N:-8}" \
    --msa-dir "${MSA_DIR}" --cache "${BOLTZ_CACHE_DIR}" --work "${TMP_WORK_DIR}"
