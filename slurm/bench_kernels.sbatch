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

# cuequivariance dlopens "libcuda.so", but NGC images ship only
# "libcuda.so.1" (under /usr/local/cuda/compat/lib) and Apptainer --nv
# injects the host driver under that same soname. With no bare
# libcuda.so anywhere on the search path the kernel loads and then dies
# at fold time asking for the symlink by name.
#
# The symlink is made on the host but POINTS AT AN IN-CONTAINER PATH, so
# it dangles outside and resolves inside the container namespace once the
# directory is bound in. That avoids rebuilding the image to test this.
CUDASHIM="${SCRATCH_DIR}/cuda_shim"
mkdir -p "${CUDASHIM}"
ln -sf /usr/local/cuda/compat/lib/libcuda.so.1 "${CUDASHIM}/libcuda.so"
export APPTAINERENV_LD_LIBRARY_PATH="/cuda_shim:/usr/local/cuda/compat/lib:\${LD_LIBRARY_PATH}"

export BOLTZ_CMD="apptainer exec --nv -B /gpfs/scrubbed:/gpfs/scrubbed -B ${REPO_ROOT}:${REPO_ROOT} -B ${CUDASHIM}:/cuda_shim ${SIF} boltz"
python3 "${REPO_ROOT}/scripts/bench_kernels.py" --n "${BENCH_N:-8}" ${BENCH_ONLY:+--only $BENCH_ONLY} \
    --msa-dir "${MSA_DIR}" --cache "${BOLTZ_CACHE_DIR}" --work "${TMP_WORK_DIR}"
