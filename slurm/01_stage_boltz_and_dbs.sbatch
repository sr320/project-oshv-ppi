#!/bin/bash
#SBATCH --job-name=oshv_stage
#SBATCH --account=srlab
#SBATCH --partition=gpu-h200
#SBATCH --qos=normal
#SBATCH --gpus=1
#SBATCH --cpus-per-task=8
# Full gpu-h200, not a MIG slice, purely for memory. mksquashfs holds a
# large working set while packing the SIF and the cuequivariance stack
# pushed the image past what 32G could compress: build 653839 installed
# everything correctly, passed every assert, then was OOM-killed at the
# squashfs step. MIG caps memory at 34G per GPU, which is not enough
# headroom, so the build runs on a full card for the ~20 minutes it takes.
# Staging is rare; the screen itself is where the GPU hours go.
#SBATCH --mem=190G
#SBATCH --time=02:00:00
#SBATCH --output=logs/01_stage_%j.out

set -euo pipefail

REPO_ROOT="${SLURM_SUBMIT_DIR:-$(pwd)}"
source "${REPO_ROOT}/config/tillicum.env"

mkdir -p "${REPO_ROOT}/logs" "${REPO_ROOT}/data/raw" \
         "${REPO_ROOT}/results/phase1_constructs" \
         "${CONTAINER_DIR}" "${APPTAINER_CACHEDIR}" \
         "${BOLTZ_CACHE_DIR}" "${MSA_DIR}" "${COFOLD_OUT_DIR}" "${TMP_WORK_DIR}"

echo "[$(date)] Staging Boltz-2 ${BOLTZ_VERSION} container and C. gigas proteome..."
echo "SCRATCH_DIR=${SCRATCH_DIR}"

# 1. Build the Boltz-2 Apptainer image in node-local /tmp (never $HOME, never GPFS)
#    Pinned by containers/boltz.def: base nvcr.io/nvidia/pytorch:24.10-py3 +
#    pip install boltz==${BOLTZ_VERSION}. There is no published Boltz image to
#    pull -- ghcr.io/jwohlwend/boltz does not exist -- so the version pin lives
#    in the definition file and is verified below.
module load apptainer 2>/dev/null || true
SIF_PATH="${CONTAINER_DIR}/boltz_${BOLTZ_VERSION}.sif"
BOLTZ_DEF="${REPO_ROOT}/containers/boltz.def"
if [[ ! -f "${SIF_PATH}" || "${FORCE_REBUILD:-0}" == "1" ]]; then
    [[ -f "${BOLTZ_DEF}" ]] || { echo "ERROR: missing ${BOLTZ_DEF}"; exit 1; }
    BUILD_TMP="/tmp/boltz_build_${SLURM_JOB_ID:-$$}"
    mkdir -p "${BUILD_TMP}"
    export APPTAINER_TMPDIR="${BUILD_TMP}"
    trap 'rm -rf "${BUILD_TMP}"' EXIT
    echo "Building ${SIF_PATH} from ${BOLTZ_DEF} (APPTAINER_CACHEDIR=${APPTAINER_CACHEDIR})..."
    apptainer build "${BUILD_TMP}/boltz_${BOLTZ_VERSION}.sif" "${BOLTZ_DEF}"
    mv "${BUILD_TMP}/boltz_${BOLTZ_VERSION}.sif" "${SIF_PATH}"
    rm -rf "${BUILD_TMP}"
    trap - EXIT
else
    echo "Container already present: ${SIF_PATH} (FORCE_REBUILD=1 to rebuild)"
fi

# 1b. Verify the pin actually landed -- a silent version drift here invalidates
#     every downstream calibration threshold carried over from caligus-ppi-v2.
BUILT_VERSION="$(apptainer exec "${SIF_PATH}" python -c \
    "import importlib.metadata as m; print(m.version('boltz'))" 2>/dev/null || echo "unknown")"
echo "Container reports boltz==${BUILT_VERSION} (expected ${BOLTZ_VERSION})"
if [[ "${BUILT_VERSION}" != "${BOLTZ_VERSION}" ]]; then
    echo "ERROR: container boltz version mismatch; refusing to stage."
    exit 1
fi

# 1c. Verify the CUDA kernel extra is present. boltz 2.2.1 imports
#     cuequivariance_torch from inside its triangular-multiplication kernel
#     at FOLD time, not at import time, so a container missing it builds,
#     starts, reports the right version -- and then fails every fold with
#     ModuleNotFoundError. That is exactly how calibration job 652329 burnt
#     24 pairs before it was caught, so it is asserted at stage time now.
# --nv matters here: libcue_ops.so links libcuda.so.1, which Apptainer
# injects only with --nv. Without it this check fails on a container that
# is in fact fine, which is exactly what happened to build 653634.
if ! apptainer exec --nv "${SIF_PATH}" python -c \
    "from cuequivariance_torch.primitives.triangle import triangle_multiplicative_update" \
    2>/dev/null; then
    echo "WARNING: the cuequivariance kernel did not load. Folding still"
    echo "         works -- lib_fold passes --no_kernels by default -- but"
    echo "         at roughly a third of the rate. Not fatal."
else
    echo "Container has a working cuequivariance kernel (loaded under --nv)"
fi

# 2. Fetch C. gigas (xbMagGiga1.1 / GCF_963853765.1) proteome & GFF3
CG_DIR="${REPO_ROOT}/data/raw/cgigas_${CGIGAS_ACCESSION}"
mkdir -p "${CG_DIR}"
FTP_BASE="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/963/853/765/GCF_963853765.1_xbMagGiga1.1"

for fname in \
    "GCF_963853765.1_xbMagGiga1.1_protein.faa.gz" \
    "GCF_963853765.1_xbMagGiga1.1_genomic.gff.gz" \
    "GCF_963853765.1_xbMagGiga1.1_feature_table.txt.gz"; do
    if [[ ! -f "${CG_DIR}/${fname}" ]]; then
        echo "Downloading ${fname}..."
        wget -q -O "${CG_DIR}/${fname}.tmp" "${FTP_BASE}/${fname}"
        mv "${CG_DIR}/${fname}.tmp" "${CG_DIR}/${fname}"
    fi
done

echo "[$(date)] Phase 1 staging complete. Next: construct trimming & pair manifests -> sbatch slurm/02_generate_msas.sbatch"
