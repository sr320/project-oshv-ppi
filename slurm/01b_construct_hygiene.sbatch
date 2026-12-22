#!/bin/bash
#SBATCH --job-name=oshv_hygiene
#SBATCH --account=srlab
#SBATCH --partition=gpu-h200-mig
#SBATCH --qos=normal
#SBATCH --gpus=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH --output=logs/01b_hygiene_%j.out

# Phase 1b: construct hygiene + campaign pair manifests.
#
# CPU-only work. Tillicum exposes no CPU partition, so this takes the cheapest
# thing available (a 1g.18gb MIG slice) rather than a whole H200.
#
# Produces, under results/phase1_constructs/:
#   unique_chains.faa      <- required by slurm/02_generate_msas.sbatch
#   candidate_pairs.tsv    <- required by slurm/02_generate_msas.sbatch
#   chain_metadata.tsv     per-chain topology + how each boundary was decided
#   phase1_summary.json    arm counts and which methods were actually used
#   shards/pairs_shard_NN.tsv  <- required by slurm/04_boltz2_screen_array.sbatch

set -euo pipefail

REPO_ROOT="${SLURM_SUBMIT_DIR:-$(pwd)}"
source "${REPO_ROOT}/config/tillicum.env"

mkdir -p "${REPO_ROOT}/logs" "${REPO_ROOT}/results/phase1_constructs"

# cd-hit (and seqkit) live in a conda env on scrubbed scratch; it is purged
# after 60 days, so recreate it with:
#   /gpfs/software/miniforge3/25.3.1-3/bin/conda create -y \
#       -p ${SCRATCH_DIR}/conda_envs/hygiene -c conda-forge -c bioconda cd-hit=4.8.1 seqkit
HYGIENE_ENV="${SCRATCH_DIR}/conda_envs/hygiene"
if [[ -d "${HYGIENE_ENV}/bin" ]]; then
    export PATH="${HYGIENE_ENV}/bin:${PATH}"
    echo "Using hygiene env: ${HYGIENE_ENV}"
else
    echo "WARNING: ${HYGIENE_ENV} not found; cd-hit unavailable, script will fall back." >&2
fi

# Arm P benchmarks are discovered from RCSB (needs outbound HTTPS). Built
# once and cached as results/phase1_constructs/arm_p_benchmarks.json.
if [[ ! -s "${REPO_ROOT}/results/phase1_constructs/arm_p_benchmarks.json" ]]; then
    echo "Building arm P benchmark set from RCSB..."
    # --target 60 rather than the plan's 35, which yields 30 positives:
    # bir_caspase 3, ring_e2 10, prr_ligand 5, viral_host 12. The BIR and PRR
    # pools really are small (37 and ~27 search hits, mostly peptides), but
    # RING-E2 is not: it was capped at 3 by a dedupe signature that truncated
    # names to 24 characters, exactly the length of "E3 ubiquitin-protein
    # ligase", so every RING E3 x E2 complex collapsed onto the first one kept.
    python3 "${REPO_ROOT}/scripts/01c_build_arm_p.py" --target 60 || \
        echo "WARNING: arm P build failed; continuing without benchmarks." >&2
fi

echo "[$(date)] Phase 1b: construct hygiene (sp/tm=${SPTM_METHOD:-heuristic}, id=0.90, cap=${MAX_COMPLEX_LEN})"
command -v cd-hit || echo "cd-hit: NOT FOUND"

python3 "${REPO_ROOT}/scripts/01_construct_hygiene.py" \
    --raw-dir "${REPO_ROOT}/data/raw/cgigas_${CGIGAS_ACCESSION}" \
    --sptm "${SPTM_METHOD:-heuristic}" \
    --identity 0.90 \
    --max-complex "${MAX_COMPLEX_LEN}" \
    --pfam-db "${SCRATCH_DIR}/pfam/Pfam-A.hmm" \
    --shards 16 \
    --seed 1

echo "[$(date)] Phase 1b complete. Next: sbatch slurm/02_generate_msas.sbatch"
