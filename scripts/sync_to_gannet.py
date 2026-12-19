#!/usr/bin/env python3
"""Mirror lightweight Phase 0-6 summary TSVs to gannet and refresh committed snapshots.

Run from the UW Hyak Tillicum login node after Slurm jobs complete so that:
  1. Large CIF/PAE/a3m files stay on /gpfs/scrubbed (or curated hits go to gannet).
  2. Summary TSVs are synced to $GANNET_RSYNC and copied into metadata/results_snapshot/
     so GitHub Actions (`scripts/build_dashboard.py`) updates the live dashboard.
"""

from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
SNAPSHOT = ROOT / "metadata" / "results_snapshot"

LIGHTWEIGHT_TABLES = [
    "phase0_triage/oshv1_uvar_orfs.tsv",
    "phase1_constructs/chain_metadata.tsv",
    "phase1_constructs/phase1_summary.json",
    "phase2_msas/msa_depth.tsv",
    "phase2_msas/phase2_summary.json",
    "phase3_calibration/structural_calibration.tsv",
    "phase3_calibration/phase3_summary.json",
    "phase5_calibration/arm_rates.tsv",
    "phase5_calibration/structural_calibration.tsv",
    "phase5_calibration/phase5_calibration_summary.json",
    "phase5_replication/replication_set.tsv",
    "phase5_replication/seed_stability.tsv",
    "phase6_triage/priming_candidates.tsv",
]


def load_env(path: Path) -> dict[str, str]:
    env: dict[str, str] = {}
    if not path.exists():
        return env
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("export "):
            line = line[7:].strip()
        if "=" in line:
            k, v = line.split("=", 1)
            env[k.strip()] = v.strip().strip('"').strip("'")
    return env


def main() -> None:
    SNAPSHOT.mkdir(parents=True, exist_ok=True)
    copied = 0
    for rel in LIGHTWEIGHT_TABLES:
        src = RESULTS / rel
        if src.exists():
            dst = SNAPSHOT / rel
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(src, dst)
            copied += 1
            print(f"Snapshotted: {rel} ({src.stat().st_size:,} bytes)")

    if copied == 0:
        print("No downstream TSVs found in results/ yet.")

    env_cfg = load_env(ROOT / "config" / "tillicum.env")
    gannet_rsync = os.environ.get("GANNET_RSYNC") or env_cfg.get("GANNET_RSYNC")
    if gannet_rsync and RESULTS.exists():
        print(f"Syncing lightweight TSVs to {gannet_rsync}...")
        cmd = [
            "rsync",
            "-avz",
            "--include=*/",
            "--include=*.tsv",
            "--include=*.json",
            "--exclude=*",
            f"{RESULTS}/",
            f"{gannet_rsync}/results/",
        ]
        try:
            subprocess.run(cmd, check=True)
            print("Gannet rsync complete.")
        except (subprocess.CalledProcessError, FileNotFoundError) as exc:
            print(f"Note: rsync to gannet skipped or failed ({exc}). Snapshot still updated locally.")


if __name__ == "__main__":
    main()
