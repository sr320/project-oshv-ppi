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

# Error 803 settled what the compat stack can do: nothing. Its driver is
# 560.35.03 against a 620.70.10 host, and CUDA forward compatibility is
# for a host OLDER than the compat package, not newer.
#
# But Boltz folds fine with --no_kernels, so --nv IS injecting a usable
# host driver somewhere. The only thing cuequivariance needs is a bare
# "libcuda.so"; --nv provides the soname "libcuda.so.1" and no alias. So
# locate whatever --nv actually injected and point the symlink at THAT,
# rather than at the compat copy that cannot load.
HOSTCUDA="$(apptainer exec --nv "${SIF}" bash -c \
    'ldconfig -p 2>/dev/null | grep -m1 "libcuda\.so\.1 " | awk "{print \$NF}"' || true)"
if [[ -z "${HOSTCUDA}" ]]; then
    HOSTCUDA="$(apptainer exec --nv "${SIF}" bash -c \
        'ls /.singularity.d/libs/libcuda.so.1 2>/dev/null' || true)"
fi
echo "host libcuda as seen inside the container: ${HOSTCUDA:-NOT FOUND}"
if [[ -n "${HOSTCUDA}" ]]; then
    CUDASHIM="${SCRATCH_DIR}/cuda_shim"
    rm -rf "${CUDASHIM}"; mkdir -p "${CUDASHIM}"
    # dangles on the host, resolves inside the container namespace
    ln -sfn "${HOSTCUDA}" "${CUDASHIM}/libcuda.so"
    export APPTAINERENV_LD_LIBRARY_PATH="/cuda_shim:\${LD_LIBRARY_PATH}"
    SHIM_BIND="-B ${CUDASHIM}:/cuda_shim"
else
    echo "no host libcuda found; running the kernel arm unshimmed"
    SHIM_BIND=""
fi

export BOLTZ_CMD="apptainer exec --nv -B /gpfs/scrubbed:/gpfs/scrubbed -B ${REPO_ROOT}:${REPO_ROOT} ${SHIM_BIND} ${SIF} boltz"
python3 "${REPO_ROOT}/scripts/bench_kernels.py" --n "${BENCH_N:-8}" ${BENCH_ONLY:+--only $BENCH_ONLY} \
    --msa-dir "${MSA_DIR}" --cache "${BOLTZ_CACHE_DIR}" --work "${TMP_WORK_DIR}"
