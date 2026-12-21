#!/usr/bin/env python3
"""Phase 4: fold one shard of the seed-1 discovery screen.

Each Slurm array task folds its own shard of
results/phase1_constructs/shards/pairs_shard_NN.tsv and appends scored rows
to results/phase4_seed1/metrics_shard_NN.tsv.

Built for interruption, because this is the long one. 11,589 pairs across 16
shards is ~725 pairs per task, and an 8 h walltime at an unproven throughput
will not always be enough:

  - rows are appended and flushed after every batch, never held in memory
    until the end, so a kill loses at most one batch
  - on restart, pair_ids already present in the output are skipped
  - so a task that times out is resumed by resubmitting the same array index

Folding and scoring come from scripts/lib_fold.py, the same path Phase 3
calibrated on. If the two diverged, the thresholds would stop applying.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import os
import shutil
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
CONSTRUCTS = REPO / "results" / "phase1_constructs"
OUT = REPO / "results" / "phase4_seed1"

_spec = importlib.util.spec_from_file_location("lf", REPO / "scripts" / "lib_fold.py")
LF = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(LF)
log = LF.log


MIN_IPSAE_FLOOR = 0.25
MIN_PLDDT_FLOOR = 65.0


def load_thresholds(explicit_ipsae, explicit_plddt, p3_path: Path | None = None):
    """Phase 3's calibrated cutoffs if present, guarded against degenerate nulls.

    If Phase 3's 5% FPR ipSAE cutoff is < 0.10 (degenerate null piled near 0),
    switches to the 1% FPR cutoff. Auto-loaded thresholds are then floored at
    (MIN_IPSAE_FLOOR, MIN_PLDDT_FLOOR) so a noisy/shallow null cannot flood
    Phase 4 with near-zero false positives. Explicit CLI arguments bypass the
    guardrail. Which source was used is recorded in the shard summary.
    """
    if explicit_ipsae is not None and explicit_plddt is not None:
        return explicit_ipsae, explicit_plddt, "explicit"
    p3 = p3_path if p3_path is not None else (REPO / "results" / "phase3_calibration" / "phase3_summary.json")
    if p3.exists():
        try:
            cal = json.loads(p3.read_text()).get("calibration", {})
            i5 = cal.get("ipsae", {}).get("cutoff_5pct_fpr")
            i1 = cal.get("ipsae", {}).get("cutoff_1pct_fpr")
            d5 = cal.get("interface_plddt", {}).get("cutoff_5pct_fpr")
            d1 = cal.get("interface_plddt", {}).get("cutoff_1pct_fpr")
            src = "phase3_5pct_fpr"
            i, d = i5, d5
            if i5 is not None and float(i5) < 0.10 and i1 is not None:
                i = i1
                d = d1 if d1 is not None else d5
                src = "phase3_1pct_fpr"
            if i is not None and d is not None:
                fi, fd = float(i), float(d)
                floored = False
                if fi < MIN_IPSAE_FLOOR:
                    fi = MIN_IPSAE_FLOOR
                    floored = True
                if fd < MIN_PLDDT_FLOOR:
                    fd = MIN_PLDDT_FLOOR
                    floored = True
                if floored:
                    src += "_floored"
                return fi, fd, src
        except (json.JSONDecodeError, TypeError, ValueError):
            pass
    return LF.INHERITED["ipsae"], LF.INHERITED["interface_plddt"], "inherited_caligus"


def already_done(path: Path, cols):
    """pair_ids that need no refold, after dropping rows worth retrying.

    A pair whose fold produced no output -- an OOM, a node that died, a
    batch that never ran -- is NOT done. Caching those as complete would
    make a transient GPU failure permanent: the pair would be skipped by
    every later resume and silently vanish from the screen. Such rows are
    dropped from the file and refolded.

    `no_interface` is a real result, not a failure, and is kept.
    """
    if not path.exists() or path.stat().st_size == 0:
        return set(), 0
    keep, retry = [], 0
    with path.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if not r.get("pair_id"):
                continue
            if r.get("status") == "missing_output":
                retry += 1
                continue
            keep.append(r)
    if retry:
        tmp = path.with_suffix(".tsv.tmp")
        with tmp.open("w") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in keep:
                fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
        os.replace(tmp, path)
    return {r["pair_id"] for r in keep}, retry


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--shard", type=int,
                    default=int(os.environ.get("SLURM_ARRAY_TASK_ID", 0)))
    ap.add_argument("--shards", type=int, default=16)
    ap.add_argument("--msa-dir", default=os.environ.get("MSA_DIR", ""))
    ap.add_argument("--cache", default=os.environ.get("BOLTZ_CACHE_DIR", ""))
    ap.add_argument("--boltz-cmd", default=os.environ.get("BOLTZ_CMD", "boltz"))
    ap.add_argument("--work", default=os.environ.get("TMP_WORK_DIR", "/tmp/oshv_p4"))
    ap.add_argument("--batch", type=int, default=6)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--recycling", type=int,
                    default=int(os.environ.get("BOLTZ_RECYCLING_STEPS", 3)))
    ap.add_argument("--samples", type=int,
                    default=int(os.environ.get("BOLTZ_DIFFUSION_SAMPLES", 1)))
    ap.add_argument("--ipsae-threshold", type=float, default=None)
    ap.add_argument("--plddt-threshold", type=float, default=None)
    ap.add_argument("--keep-hit-structures", action="store_true")
    ap.add_argument("--limit", type=int, default=0,
                    help="fold at most N pairs (0 = no limit)")
    ap.add_argument("--dry-run", action="store_true",
                    help="report what would be folded, write nothing, fold nothing")
    ap.add_argument("--stop-after-minutes", type=float, default=0,
                    help="stop cleanly before the walltime kills the task")
    args = ap.parse_args()

    sid = f"{args.shard:02d}"
    manifest = CONSTRUCTS / "shards" / f"pairs_shard_{sid}.tsv"
    if not manifest.exists():
        raise SystemExit(f"Missing shard manifest: {manifest}")
    OUT.mkdir(parents=True, exist_ok=True)
    metrics_path = OUT / f"metrics_shard_{sid}.tsv"
    work = Path(args.work) / f"p4_{sid}"
    work.mkdir(parents=True, exist_ok=True)
    msa_dir = Path(args.msa_dir) if args.msa_dir else CONSTRUCTS / "msa"

    ipsae_t, plddt_t, thr_src = load_thresholds(args.ipsae_threshold,
                                                args.plddt_threshold)
    log(f"[shard {sid}] thresholds ipSAE>={ipsae_t:.4f} "
        f"if_pLDDT>={plddt_t:.2f} (source: {thr_src})")

    seqs = {n.split()[0]: s
            for n, s in LF.read_fasta((CONSTRUCTS / "unique_chains.faa").open())}
    depth = {}
    dpath = REPO / "results" / "phase2_msas" / "msa_depth.tsv"
    if dpath.exists():
        for r in csv.DictReader(dpath.open(), delimiter="\t"):
            depth[r["chain_id"]] = int(r["msa_depth"])

    pairs = list(csv.DictReader(manifest.open(), delimiter="\t"))
    done, retrying = already_done(metrics_path, LF.ROW_COLS + ["hit"])
    if retrying:
        log(f"[shard {sid}] {retrying} earlier rows had no output; refolding them")
    todo = [p for p in pairs if p["pair_id"] not in done]
    if args.limit:
        todo = todo[:args.limit]
    log(f"[shard {sid}] {len(pairs)} pairs, {len(done)} already scored, "
        f"{len(todo)} to fold")
    if not todo:
        log(f"[shard {sid}] nothing to do")
        return 0

    missing = [p["pair_id"] for p in todo
               if p["viral_chain"] not in seqs or p["host_chain"] not in seqs]
    if missing:
        raise SystemExit(f"{len(missing)} pairs reference unknown chains, "
                         f"e.g. {missing[:3]}")

    if args.dry_run:
        have_msa = sum(1 for p in todo
                       if (msa_dir / f"{LF.safe(p['viral_chain'])}.a3m").exists()
                       and (msa_dir / f"{LF.safe(p['host_chain'])}.a3m").exists())
        log(f"[shard {sid}] DRY RUN: {len(todo)} pairs would be folded; "
            f"{have_msa} have an MSA for both chains; "
            f"max complex {max(int(p['complex_len']) for p in todo)} aa")
        log(f"[shard {sid}] nothing written")
        return 0

    new_file = not metrics_path.exists() or metrics_path.stat().st_size == 0
    fh = metrics_path.open("a")
    if new_file:
        fh.write("\t".join(LF.ROW_COLS + ["hit"]) + "\n")
        fh.flush()

    hits_dir = OUT / "hit_structures"
    if args.keep_hit_structures:
        hits_dir.mkdir(exist_ok=True)

    t0, folded, hits, failed = time.time(), 0, 0, 0
    stopped_early = False
    for i in range(0, len(todo), args.batch):
        if args.stop_after_minutes and (time.time() - t0) / 60.0 > args.stop_after_minutes:
            log(f"[shard {sid}] stopping cleanly at "
                f"{args.stop_after_minutes} min; resubmit to resume")
            stopped_early = True
            break
        batch = todo[i:i + args.batch]
        stage = work / f"b{i:05d}"
        sin, sout = stage / "in", stage / "out"
        sin.mkdir(parents=True, exist_ok=True)
        sout.mkdir(parents=True, exist_ok=True)
        for p in batch:
            LF.build_yaml(sin / f"{p['pair_id']}.yaml", p, seqs, msa_dir)
        rc, out = LF.run_boltz(args.boltz_cmd.split(), sin, sout, args.cache,
                               args.seed, args.recycling, args.samples)
        if rc != 0:
            log(f"[shard {sid}] batch {i} rc={rc}: {out[-300:]}")
        for p in batch:
            cif, conf, pae = LF.find_outputs(sout, p["pair_id"])
            d = (depth.get(p["viral_chain"], 0), depth.get(p["host_chain"], 0))
            row = LF.score(p["pair_id"], p, cif, conf, pae, int(p["viral_len"]), d)
            try:
                hit = int(float(row.get("ipsae") or 0) >= ipsae_t
                          and float(row.get("interface_plddt") or 0) >= plddt_t)
            except ValueError:
                hit = 0
            hits += hit
            if row["status"] != "ok":
                failed += 1
            if hit and args.keep_hit_structures and cif and cif.exists():
                shutil.copyfile(cif, hits_dir / f"{p['pair_id']}.cif")
            fh.write("\t".join(str(row.get(c, "")) for c in LF.ROW_COLS)
                     + f"\t{hit}\n")
            folded += 1
        fh.flush()
        os.fsync(fh.fileno())      # survive a hard kill, not just a clean exit
        shutil.rmtree(stage, ignore_errors=True)
        el = (time.time() - t0) / 3600.0
        log(f"[shard {sid}] {folded}/{len(todo)} folded, {el*60:.1f} min, "
            f"{folded/el if el else 0:.1f} pairs/GPU-h, {hits} hits")
    fh.close()

    el = (time.time() - t0) / 3600.0
    summary = {
        "shard": sid, "pairs_in_shard": len(pairs),
        "already_scored_on_entry": len(done),
        "folded_this_run": folded, "hits_this_run": hits,
        "failed_rows": failed,
        "failure_rate_this_run": round(failed / folded, 4) if folded else None,
        "retried_from_previous_run": retrying,
        "elapsed_hours": round(el, 3),
        "throughput_pairs_per_gpu_h": round(folded / el, 1) if el else None,
        "ipsae_threshold": ipsae_t, "plddt_threshold": plddt_t,
        "threshold_source": thr_src,
        "stopped_early": stopped_early,
        # Every fold failing is a broken run, not a finished one. Marking it
        # complete would let the screen move on from a shard with no usable
        # structures in it.
        "complete": ((len(done) + folded) >= len(pairs)
                     and not (folded and failed == folded)),
        "seed": args.seed,
    }
    (OUT / f"summary_shard_{sid}.json").write_text(json.dumps(summary, indent=2) + "\n")
    log(json.dumps(summary, indent=2))
    if folded and failed == folded:
        log(f"[shard {sid}] ERROR: every fold in this run failed. "
            f"Check the GPU, the container and the weights cache before "
            f"resubmitting; the shard is NOT marked complete.")
        return 1
    if folded and failed / folded > 0.10:
        log(f"[shard {sid}] WARNING: {failed}/{folded} folds failed "
            f"({failed/folded:.1%}).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
