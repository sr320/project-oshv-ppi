#!/bin/bash
#SBATCH --job-name=oshv_rep
#SBATCH --account=srlab
#SBATCH --partition=gpu-h200
#SBATCH --qos=normal
#SBATCH --gpus=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=190G
#SBATCH --time=12:00:00
#SBATCH --output=logs/05_replication_%j.out

# Phase 5: depth-stratified calibration, arm enrichment, seeds 2 and 3.
#
# Stages run in order and each resumes independently:
#   calibrate  merge Phase 4 shards -> structural_calibration.tsv,
#              arm_rates.tsv, replication_set.tsv
#   replicate  fold seeds 2 and 3 over the replication set
#   summarize  seed stability (n/3) and single-chain promiscuity
#
# ~1,300 replication folds at an unproven rate may not fit 12 h. The run
# stops cleanly at 660 min and resumes on resubmission, skipping folds
# already scored, so a second submission finishes whatever is left.
#
# Read arm_rates.tsv with the clustered CIs, not the Fisher column: pairs
# sharing a viral chain are not independent, and the Fisher test assumes
# they are. It is carried as a descriptive number only.

set -euo pipefail

REPO_ROOT="${SLURM_SUBMIT_DIR:-$(pwd)}"
source "${REPO_ROOT}/config/tillicum.env"

mkdir -p "${REPO_ROOT}/logs" "${REPO_ROOT}/results/phase5_calibration" \
         "${REPO_ROOT}/results/phase5_replication" "${TMP_WORK_DIR}"

SIF="${CONTAINER_DIR}/boltz_${BOLTZ_VERSION}.sif"
echo "[$(date)] Phase 5: calibration + seeds 2 & 3"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader

shopt -s nullglob
SHARDS=("${REPO_ROOT}/results/phase4_seed1"/metrics_shard_*.tsv)
shopt -u nullglob
if (( ${#SHARDS[@]} == 0 )); then
    echo "ERROR: no Phase 4 shard metrics found. Run Phase 4 first." >&2
    exit 1
fi
echo "Found ${#SHARDS[@]} Phase 4 shard metric files"

# Replicating a partial screen silently calibrates against a subset of the
# background, which is a different and weaker claim than calibrating
# against all of it.
INCOMPLETE=0
for f in "${REPO_ROOT}/results/phase4_seed1"/summary_shard_*.json; do
    [[ -e "$f" ]] || continue
    C=$(python3 -c "import json;print(json.load(open('$f')).get('complete'))" 2>/dev/null || echo False)
    [[ "$C" == "True" ]] || { echo "  shard not complete: $(basename "$f")"; INCOMPLETE=1; }
done
if (( INCOMPLETE )); then
    echo "ERROR: some Phase 4 shards are incomplete; calibrating on a" >&2
    echo "       partial background understates the null. Finish them, or" >&2
    echo "       set ALLOW_PARTIAL_SCREEN=1 to proceed deliberately." >&2
    [[ "${ALLOW_PARTIAL_SCREEN:-0}" == "1" ]] || exit 1
fi

export BOLTZ_CMD="apptainer exec --nv -B /gpfs/scrubbed:/gpfs/scrubbed -B ${REPO_ROOT}:${REPO_ROOT} ${SIF} boltz"

python3 "${REPO_ROOT}/scripts/05_replicate_and_calibrate.py" \
    --stage "${P5_STAGE:-all}" \
    --seeds 2 3 \
    --msa-dir "${MSA_DIR}" \
    --cache "${BOLTZ_CACHE_DIR}" \
    --work "${TMP_WORK_DIR}" \
    --batch "${BOLTZ_BATCH:-6}" \
    --stop-after-minutes "${STOP_AFTER_MIN:-660}"

echo "[$(date)] Phase 5 done."
echo "  results/phase5_calibration/structural_calibration.tsv"
echo "  results/phase5_calibration/arm_rates.tsv  (use the clustered CIs)"
echo "  results/phase5_replication/seed_stability.tsv"
echo "Resubmit to resume if replication stopped early."
