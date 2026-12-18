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

set -euo pipefail

REPO_ROOT="${SLURM_SUBMIT_DIR:-$(pwd)}"
source "${REPO_ROOT}/config/tillicum.env"

mkdir -p "${REPO_ROOT}/logs" \
         "${REPO_ROOT}/results/phase5_calibration" \
         "${REPO_ROOT}/results/phase5_replication" \
         "${REPO_ROOT}/results/phase6_triage" \
         "${COFOLD_OUT_DIR}/replication"

echo "[$(date)] Phase 5: Calibration + Seeds 2 & 3 replication"
nvidia-smi --query-gpu=name,memory.total --format=csv,noheader

# 1. Merge shard metrics from results/phase4_seed1/metrics_shard_*.tsv
# 2. Derive depth-stratified calibration against R1 (depth>=500, 50-500, <50) + R2 + C + P:
#      writes results/phase5_calibration/structural_calibration.tsv
#      writes results/phase5_calibration/arm_rates.tsv (with viral-chain-clustered bootstrap 95% CIs)
# 3. Select all seed-1 passing pairs + equal arm-matched non-hits for seeds 2 & 3:
#      folds with Boltz-2 2.2.1 seeds 2 & 3 -> results/phase5_replication/replication_set.tsv
# 4. Run Phase 6 four-axis priming triage -> results/phase6_triage/priming_candidates.tsv

echo "TODO: Merge seed-1 metrics, run calibration + seed 2-3 replication, and generate priming_candidates.tsv"
echo "[$(date)] Phase 5 & 6 complete. Run python3 scripts/sync_to_gannet.py from the login node."
