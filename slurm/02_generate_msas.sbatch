#!/bin/bash
#SBATCH --job-name=oshv_msas
#SBATCH --account=srlab
#SBATCH --partition=gpu-h200-mig
#SBATCH --qos=normal
#SBATCH --gpus=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=20:00:00
#SBATCH --output=logs/02_msas_%j.out

# Phase 2: per-chain MSAs, Malacoherpesviridae augmentation, depth audit.
#
# Network-bound, not compute-bound: it spends almost all of its wall time
# waiting on the ColabFold MMseqs2 server, so it takes the cheapest MIG
# slice rather than a whole H200.
#
# RESUMABLE. A chain whose .a3m already exists is skipped, so if this hits
# the walltime or the proxy drops, just resubmit the same script.

set -euo pipefail

REPO_ROOT="${SLURM_SUBMIT_DIR:-$(pwd)}"
source "${REPO_ROOT}/config/tillicum.env"

mkdir -p "${REPO_ROOT}/logs" "${REPO_ROOT}/results/phase2_msas" "${MSA_DIR}"

CHAINS="${REPO_ROOT}/results/phase1_constructs/unique_chains.faa"
if [[ ! -s "${CHAINS}" ]]; then
    echo "ERROR: ${CHAINS} missing. Run slurm/01b_construct_hygiene.sbatch first." >&2
    exit 1
fi

echo "[$(date)] Phase 2: MSAs for $(grep -c '^>' "${CHAINS}") chains"
echo "MSA_DIR=${MSA_DIR}"
echo "already cached: $(find "${MSA_DIR}" -name '*.a3m' -size +0 2>/dev/null | wc -l)"

# Submit with REAUGMENT_VIRAL=1 to rebuild the Malacoherpesviridae rows on
# cached viral .a3m files and rewrite shuffled controls as query-only. Needed
# whenever arm composition or the augmentation logic has changed: a cached
# chain is otherwise skipped on the strength of the file existing, so shuffled
# controls built before they were split out keep a real MSA and stop being a
# null. A plain resume after a walltime or proxy drop does not want it.
REAUGMENT="${REAUGMENT_VIRAL:+--reaugment-viral}"
[[ -n "${REAUGMENT}" ]] && echo "re-augmenting viral and shuffled chains"

python3 "${REPO_ROOT}/scripts/02_generate_msas.py" \
    --msa-dir "${MSA_DIR}" \
    --mode env \
    --delay 1.0 ${REAUGMENT}

echo "[$(date)] Phase 2 complete. Verify results/phase2_msas/msa_depth.tsv, then: sbatch slurm/03_benchmark_and_calibration.sbatch"
