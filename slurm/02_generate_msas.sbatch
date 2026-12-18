#!/bin/bash
#SBATCH --job-name=oshv_msas
#SBATCH --account=srlab
#SBATCH --partition=gpu-h200-mig
#SBATCH --qos=normal
#SBATCH --gpus=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=06:00:00
#SBATCH --output=logs/02_msas_%j.out

set -euo pipefail

REPO_ROOT="${SLURM_SUBMIT_DIR:-$(pwd)}"
source "${REPO_ROOT}/config/tillicum.env"

mkdir -p "${REPO_ROOT}/logs" "${REPO_ROOT}/results/phase2_msas" "${MSA_DIR}"

echo "[$(date)] Phase 2: Generating per-chain MSAs (~960 unique chains)..."
echo "MSA_DIR=${MSA_DIR}"

# Expected inputs produced by Phase 1 construct hygiene:
#   results/phase1_constructs/unique_chains.faa
#   results/phase1_constructs/candidate_pairs.tsv
CHAINS_FASTA="${REPO_ROOT}/results/phase1_constructs/unique_chains.faa"
PAIRS_TSV="${REPO_ROOT}/results/phase1_constructs/candidate_pairs.tsv"

if [[ ! -f "${CHAINS_FASTA}" || ! -f "${PAIRS_TSV}" ]]; then
    echo "ERROR: Missing Phase 1 outputs (${CHAINS_FASTA} / ${PAIRS_TSV})." >&2
    exit 1
fi

# 1. Generate MSAs via ColabFold MMseqs2 API / local DB + Malacoherpesviridae augmentation
#    Custom viral augmentation aligns each OsHV-1 ORF against NC_005881.2, KY242785.1,
#    MG561751.2, OM811578.1, and AbHV to mitigate shallow public MSA depth.
#    Writes per-chain depth summary to results/phase2_msas/msa_depth.tsv:
#      chain_id  species  arm_set  length_aa  msa_depth  depth_stratum  a3m_path

echo "TODO: Invoke project MSA generator / ColabFold search into ${MSA_DIR}"
echo "[$(date)] Phase 2 complete. Verify results/phase2_msas/msa_depth.tsv before Phase 3."
