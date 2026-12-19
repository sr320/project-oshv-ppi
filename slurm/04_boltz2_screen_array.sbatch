#!/bin/bash
#SBATCH --job-name=oshv_boltz2
#SBATCH --account=srlab
#SBATCH --partition=gpu-h200
#SBATCH --qos=normal
#SBATCH --gpus=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=190G
#SBATCH --time=23:00:00
#SBATCH --array=0-15%4
#SBATCH --output=logs/04_boltz2_%A_%a.out

# Phase 4: the seed-1 discovery screen, 11,589 pairs over 16 shards.
#
# Sized from Phase 3's MEASURED throughput, not the planning estimate.
# Phase 3 folded 271 pairs at 42.2 pairs/GPU-h -- a third of PLAN's 120/h
# assumption, because the campaign runs without the cuequivariance kernels
# (see lib_fold). So a 725-pair shard needs ~17.2 h, and the original 8 h
# walltime could not have finished one: every shard would have stopped
# early and needed three submissions. The QoS ceiling is 24 h, so the
# walltime is 23 h with a clean stop at 22 h.
#
# Whole screen: 11,589 pairs ~= 275 GPU-h. Throttled to 4 concurrent tasks
# (%4), that is ~69 h wall. The QoS allows 48 concurrent H200s, so %8 or
# %16 is permitted and proportionally faster when the queue is quiet --
# resubmit with --array=0-15%N.
#
# Each task is resumable. Rows are appended and fsynced after every batch
# and already-scored pair_ids are skipped on restart, so a task killed by
# the walltime is resumed by resubmitting the SAME array index -- no
# bookkeeping, no lost folds. --stop-after-minutes stops cleanly with
# margin to spare rather than being killed mid-batch.
#
# Gate: Phase 3 must have run. Without phase3_summary.json the screen falls
# back to the inherited caligus thresholds, which is a weaker claim; the
# source used is recorded in every shard summary.

set -euo pipefail

REPO_ROOT="${SLURM_SUBMIT_DIR:-$(pwd)}"
source "${REPO_ROOT}/config/tillicum.env"

SHARD_ID=$(printf "%02d" "${SLURM_ARRAY_TASK_ID:-0}")
SHARD_MANIFEST="${REPO_ROOT}/results/phase1_constructs/shards/pairs_shard_${SHARD_ID}.tsv"
SIF="${CONTAINER_DIR}/boltz_${BOLTZ_VERSION}.sif"

mkdir -p "${REPO_ROOT}/logs" "${REPO_ROOT}/results/phase4_seed1" "${TMP_WORK_DIR}"

echo "[$(date)] Phase 4 shard ${SHARD_ID}: Boltz-2 ${BOLTZ_VERSION} seed=1"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader

for f in "${SHARD_MANIFEST}" "${SIF}" \
         "${REPO_ROOT}/results/phase1_constructs/unique_chains.faa"; do
    [[ -s "$f" ]] || { echo "ERROR: missing $f" >&2; exit 1; }
done

P3="${REPO_ROOT}/results/phase3_calibration/phase3_summary.json"
if [[ -s "${P3}" ]]; then
    CLEAN=$(python3 -c "import json,sys;print(json.load(open('${P3}')).get('clean_extraction'))" 2>/dev/null || echo "unknown")
    echo "Phase 3 calibration present (clean_extraction=${CLEAN})"
    if [[ "${CLEAN}" != "True" ]]; then
        echo "ERROR: Phase 3 did not report clean extraction. Metric" >&2
        echo "       extraction is unverified; refusing to burn 11,589 folds." >&2
        echo "       Override with ALLOW_UNCALIBRATED=1 if deliberate." >&2
        [[ "${ALLOW_UNCALIBRATED:-0}" == "1" ]] || exit 1
    fi
else
    echo "WARNING: no Phase 3 calibration; falling back to inherited" >&2
    echo "         caligus thresholds. Threshold source is recorded per shard." >&2
    [[ "${ALLOW_UNCALIBRATED:-0}" == "1" ]] || {
        echo "ERROR: set ALLOW_UNCALIBRATED=1 to screen without calibration." >&2
        exit 1; }
fi

export BOLTZ_CMD="apptainer exec --nv -B /gpfs/scrubbed:/gpfs/scrubbed -B ${REPO_ROOT}:${REPO_ROOT} ${SIF} boltz"

python3 "${REPO_ROOT}/scripts/04_screen_shard.py" \
    --shard "${SLURM_ARRAY_TASK_ID:-0}" \
    --msa-dir "${MSA_DIR}" \
    --cache "${BOLTZ_CACHE_DIR}" \
    --work "${TMP_WORK_DIR}" \
    --batch "${BOLTZ_BATCH:-6}" \
    --seed 1 \
    --keep-hit-structures \
    --stop-after-minutes "${STOP_AFTER_MIN:-1320}"

echo "[$(date)] Shard ${SHARD_ID} done."
echo "Resubmit the same array index to resume if stopped_early or incomplete."
