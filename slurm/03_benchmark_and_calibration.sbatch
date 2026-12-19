#!/bin/bash
#SBATCH --job-name=oshv_calib
#SBATCH --account=srlab
#SBATCH --partition=gpu-h200
#SBATCH --qos=normal
#SBATCH --gpus=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=190G
#SBATCH --time=08:00:00
#SBATCH --output=logs/03_calib_%j.out

# Phase 3: benchmark folding, metric extraction, threshold calibration.
#
# Folds arm P (positives), a slice of arm C (shuffled controls) and a slice
# of arm R1 (random background), then derives the ipSAE / interface-pLDDT
# cutoffs at 5% and 1% FPR against THIS campaign's own null. Runs on a full
# H200, unlike phases 1-2, because this is the throughput measurement that
# sizes the Phase 4 array -- a MIG slice would give a meaningless number.
#
# Gate before Phase 4: phase3_summary.json must report clean_extraction
# true (zero pae_shape_mismatch, zero sasa_failed).

set -euo pipefail

REPO_ROOT="${SLURM_SUBMIT_DIR:-$(pwd)}"
source "${REPO_ROOT}/config/tillicum.env"

mkdir -p "${REPO_ROOT}/logs" "${REPO_ROOT}/results/phase3_calibration" "${TMP_WORK_DIR}"

CHAINS="${REPO_ROOT}/results/phase1_constructs/unique_chains.faa"
PAIRS="${REPO_ROOT}/results/phase1_constructs/candidate_pairs.tsv"
DEPTH="${REPO_ROOT}/results/phase2_msas/msa_depth.tsv"
SIF="${CONTAINER_DIR}/boltz_${BOLTZ_VERSION}.sif"

for f in "${CHAINS}" "${PAIRS}" "${SIF}"; do
    [[ -s "$f" ]] || { echo "ERROR: missing $f" >&2; exit 1; }
done
if [[ ! -s "${DEPTH}" ]]; then
    echo "WARNING: ${DEPTH} missing -- Phase 2 incomplete. Depth-stratified" >&2
    echo "         nulls will be empty; thresholds still computed." >&2
fi

nvidia-smi --query-gpu=name,memory.total --format=csv,noheader
echo "[$(date)] Phase 3: calibration fold"

# Boltz runs inside the Apptainer image; bind scrubbed so the MSAs, weights
# cache and scratch are visible to it.
export BOLTZ_CMD="apptainer exec --nv -B /gpfs/scrubbed:/gpfs/scrubbed -B ${REPO_ROOT}:${REPO_ROOT} ${SIF} boltz"

python3 "${REPO_ROOT}/scripts/03_calibrate.py" \
    --msa-dir "${MSA_DIR}" \
    --cache "${BOLTZ_CACHE_DIR}" \
    --work "${TMP_WORK_DIR}" \
    --r1-slice "${R1_SLICE:-120}" \
    --c-slice "${C_SLICE:-120}" \
    --batch "${BOLTZ_BATCH:-6}" \
    --seed 1 \
    --stop-after-minutes "${STOP_AFTER_MIN:-450}"

echo "[$(date)] Phase 3 complete."
echo "Check results/phase3_calibration/structural_calibration.tsv and"
echo "phase3_summary.json (clean_extraction must be true) before Phase 4."
