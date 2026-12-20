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

# The missing piece was never a missing library: /usr/local/cuda/compat/
# lib.real holds libcuda.so, libcuda.so.1 and the 34 MB driver itself.
# NGC images ship the compat stack under lib.real and create the
# compat/lib symlink from an entrypoint script at container start --
# which `apptainer exec` does not run. So the files are present and
# nothing on the loader path points at them, and cuequivariance's error
# names compat/lib, a directory that never gets created.
#
# Pointing LD_LIBRARY_PATH at lib.real needs no rebuild. Caveat: this
# compat driver is 560.35.03 while the host is 620.70.10. CUDA forward
# compatibility is built for a host driver OLDER than the toolkit, not
# newer, so this may still be refused -- which is what the test is for.
export APPTAINERENV_LD_LIBRARY_PATH="/usr/local/cuda/compat/lib.real:\${LD_LIBRARY_PATH}"

export BOLTZ_CMD="apptainer exec --nv -B /gpfs/scrubbed:/gpfs/scrubbed -B ${REPO_ROOT}:${REPO_ROOT} ${SIF} boltz"
python3 "${REPO_ROOT}/scripts/bench_kernels.py" --n "${BENCH_N:-8}" ${BENCH_ONLY:+--only $BENCH_ONLY} \
    --msa-dir "${MSA_DIR}" --cache "${BOLTZ_CACHE_DIR}" --work "${TMP_WORK_DIR}"
