# project-oshv-ppi

Structural protein–protein interaction (PPI) screen between **Ostreid herpesvirus 1** (`NC_005881.2` / µVar `KY242785.1`) and the **Pacific oyster** (*Crassostrea gigas* / *Magallana gigas*, `GCF_963853765.1` / `xbMagGiga1.1`) on **UW Hyak Tillicum** NVIDIA H200 GPUs, adapting the calibrated Boltz-2 framework from [`101-caligus-ppi-v2`](https://sr320.github.io/tumbling-oysters/posts/101-caligus-ppi-v2/) to discover immune-priming targets for oyster **seed** (bath-deliverable ectodomains) and **broodstock** (trans-generational immune priming, TGIP).

## Dashboard
[**sr320.github.io/project-oshv-ppi**](https://sr320.github.io/project-oshv-ppi/) — live project tracker modeled on [project-pec-pro](https://sr320.github.io/project-pec-pro/) and [project-red-whale](https://sr320.github.io/project-red-whale/). Rebuilt automatically by `scripts/build_dashboard.py` (`.github/workflows/pages.yml`) on every push to `main` and every three hours.

Preview locally:
```bash
python3 scripts/00_fetch_and_triage.py
python3 scripts/build_dashboard.py
python3 -m http.server --directory site 8777
```

## Quickstart on UW Hyak Tillicum
1. Review `config/tillicum.env` (`srlab`, `gpu-h200`, `/gpfs/scrubbed/$USER/project-oshv-ppi`) and `PLAN.md`.
2. Run Phase 0 triage (requires only Python 3 stdlib + internet access to NCBI):
   ```bash
   python3 scripts/00_fetch_and_triage.py
   ```
3. Stage container, Boltz-2 caches, and *C. gigas* proteome on Tillicum:
   ```bash
   sbatch slurm/01_stage_boltz_and_dbs.sbatch
   ```
4. Generate per-chain MSAs & log depth stratification (`results/phase2_msas/msa_depth.tsv`):
   ```bash
   sbatch slurm/02_generate_msas.sbatch
   ```
5. Run 1-hour calibration/throughput benchmark (`--qos=debug` or `normal`), then launch the sharded seed-1 array and seed 2–3 replication:
   ```bash
   sbatch slurm/03_benchmark_and_calibration.sbatch
   sbatch slurm/04_boltz2_screen_array.sbatch
   sbatch slurm/05_seed_replication.sbatch
   ```
6. Mirror summary TSVs to `gannet` and refresh `metadata/results_snapshot/` from the Tillicum login node:
   ```bash
   python3 scripts/sync_to_gannet.py
   ```

## Directory Layout
```text
project-oshv-ppi/
├── PLAN.md                             # Full scientific & Tillicum H200 execution plan
├── README.md                           # Quickstart & repository map
├── config/tillicum.env                 # srlab account, gpu-h200, GPFS & Boltz-2 settings
├── data/phases.yaml                    # Phase status, arm definitions, open decisions
├── metadata/
│   ├── phase0_snapshot.json            # Committed Phase 0 NCBI triage snapshot
│   └── results_snapshot/               # Committed lightweight phase 2–6 TSV snapshots
├── scripts/
│   ├── 00_fetch_and_triage.py          # Phase 0: NCBI fetch, repeat dedup, µVar mapping
│   ├── build_dashboard.py              # Compiles site/data.json from repo/gannet/snapshots
│   └── sync_to_gannet.py               # Mirrors lightweight TSVs to gannet + snapshots
├── slurm/
│   ├── 01_stage_boltz_and_dbs.sbatch   # Boltz-2 Apptainer build & C. gigas proteome fetch
│   ├── 02_generate_msas.sbatch         # Per-chain MSAs + Malacoherpesviridae augmentation
│   ├── 03_benchmark_and_calibration.sbatch # H200 timing & positive/shuffled calibration
│   ├── 04_boltz2_screen_array.sbatch   # Sharded Boltz-2 seed-1 array (12,025 pairs)
│   └── 05_seed_replication.sbatch      # Seeds 2–3 replication + final calibration/triage
├── site/
│   ├── index.html                      # Interactive dashboard (zero external dependencies)
│   └── data.json                       # Generated dashboard data payload
└── .github/workflows/pages.yml         # Automated GitHub Pages rebuild & deploy
```
