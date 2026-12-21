#!/usr/bin/env python3
"""Phase 3: benchmark folding, metric extraction, and threshold calibration.

Folds the positive benchmarks (arm P), the shuffled controls (arm C), and a
slice of the random background grid (arm R1), extracts interface metrics, and
derives the decision thresholds the rest of the campaign depends on.

Three things this establishes before 12,000 production folds are launched:
  1. empirical H200 throughput (pairs/GPU-h), to size Phase 4
  2. that metric extraction is clean -- zero pae_shape_mismatch, zero
     sasa_failed -- which is the failure mode that silently wasted runs in
     101-caligus-ppi-v2
  3. ipSAE / interface-pLDDT cutoffs at 5% and 1% FPR against THIS campaign's
     own null, reported alongside the inherited caligus thresholds rather
     than assuming they transfer

Shuffled controls are folded with `msa: empty`. Reusing a scrambled chain's
alignment would reintroduce the evolutionary signal the shuffle exists to
destroy, and the control would stop being a control.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
CONSTRUCTS = REPO / "results" / "phase1_constructs"
OUT = REPO / "results" / "phase3_calibration"

_spec = importlib.util.spec_from_file_location("lf", REPO / "scripts" / "lib_fold.py")
LF = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(LF)

LM = LF.LM
INHERITED, METRICS = LF.INHERITED, LF.METRICS
log, safe, read_fasta = LF.log, LF.safe, LF.read_fasta
build_yaml, run_boltz, find_outputs, score = (
    LF.build_yaml, LF.run_boltz, LF.find_outputs, LF.score)


# ------------------------------------------------------------- calibration

def auroc(pos, neg):
    if not pos or not neg:
        return None
    allv = [(v, 1) for v in pos] + [(v, 0) for v in neg]
    allv.sort(key=lambda t: t[0])
    ranks, i, n = {}, 0, len(allv)
    while i < n:
        j = i
        while j + 1 < n and allv[j + 1][0] == allv[i][0]:
            j += 1
        r = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[k] = r
        i = j + 1
    rsum = sum(ranks[k] for k, (_, lab) in enumerate(allv) if lab == 1)
    np_, nn = len(pos), len(neg)
    return (rsum - np_ * (np_ + 1) / 2.0) / (np_ * nn)


def threshold_at_fpr(neg, fpr):
    """Smallest cutoff whose false-positive rate on the null is <= fpr.

    Ties are the whole difficulty. Taking the k-th largest value works
    only when values are distinct; when the null piles up on one value it
    does not. Phase 3's real R1 null had 115 of 120 ipSAE values at
    exactly 0.0, so the k-th largest WAS 0.0 -- a cutoff that admits every
    null, a 100% FPR reported as 5%, and a gate that would have passed
    all 11,589 pairs in Phase 4.

    So walk the distinct values downward instead and take the smallest one
    whose count of nulls at-or-above it still fits the budget. Returns
    None when even the largest value exceeds it, which means no cutoff
    achieves this FPR on a null this coarse -- a fact worth reporting
    rather than papering over with a number that does not hold.
    """
    if not neg:
        return None
    k = int(len(neg) * fpr)
    if k <= 0:
        return None
    s = sorted(neg, reverse=True)
    best = None
    for i, v in enumerate(s):
        if i + 1 < len(s) and s[i + 1] == v:
            continue                      # not the last of its tied block
        if i + 1 <= k:                    # count(>= v) == i + 1
            best = v
        else:
            break
    return best


def sensitivity(pos, cutoff):
    return sum(1 for v in pos if v >= cutoff) / len(pos) if pos else None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--msa-dir", default=os.environ.get("MSA_DIR", ""))
    ap.add_argument("--cache", default=os.environ.get("BOLTZ_CACHE_DIR", ""))
    ap.add_argument("--boltz-cmd", default=os.environ.get("BOLTZ_CMD", "boltz"))
    ap.add_argument("--work", default=os.environ.get("TMP_WORK_DIR", "/tmp/oshv_p3"))
    ap.add_argument("--r1-slice", type=int, default=120)
    ap.add_argument("--c-slice", type=int, default=120)
    ap.add_argument("--batch", type=int, default=6)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--recycling", type=int,
                    default=int(os.environ.get("BOLTZ_RECYCLING_STEPS", 3)))
    ap.add_argument("--samples", type=int,
                    default=int(os.environ.get("BOLTZ_DIFFUSION_SAMPLES", 1)))
    ap.add_argument("--score-only", action="store_true")
    ap.add_argument("--stop-after-minutes", type=float, default=0,
                    help="stop cleanly before the walltime kills the job")
    args = ap.parse_args()

    OUT.mkdir(parents=True, exist_ok=True)
    msa_dir = Path(args.msa_dir) if args.msa_dir else CONSTRUCTS / "msa"
    work = Path(args.work) / "phase3"
    work.mkdir(parents=True, exist_ok=True)

    seqs = {n.split()[0]: s for n, s in read_fasta((CONSTRUCTS / "unique_chains.faa").open())}
    pairs = list(csv.DictReader((CONSTRUCTS / "candidate_pairs.tsv").open(), delimiter="\t"))
    depth = {}
    dpath = REPO / "results" / "phase2_msas" / "msa_depth.tsv"
    if dpath.exists():
        for r in csv.DictReader(dpath.open(), delimiter="\t"):
            depth[r["chain_id"]] = int(r["msa_depth"])

    sel = ([p for p in pairs if p["arm"] == "P"]
           + [p for p in pairs if p["arm"] == "C"][:args.c_slice]
           + [p for p in pairs if p["arm"] == "R1"][:args.r1_slice])
    log(f"[1/4] calibration set: {len(sel)} pairs "
        f"(P={sum(1 for p in sel if p['arm']=='P')}, "
        f"C={sum(1 for p in sel if p['arm']=='C')}, "
        f"R1={sum(1 for p in sel if p['arm']=='R1')})")

    missing = [p["pair_id"] for p in sel
               if p["viral_chain"] not in seqs or p["host_chain"] not in seqs]
    if missing:
        raise SystemExit(f"{len(missing)} pairs reference unknown chains, e.g. {missing[:3]}")

    boltz_cmd = args.boltz_cmd.split()
    mp = OUT / "metrics.tsv"
    cols = LF.ROW_COLS

    # Rows are written as they are scored, not held until the end. An 8 h
    # walltime against an unmeasured throughput -- the very thing this
    # phase exists to measure -- is exactly the case where a kill at hour
    # 7 would otherwise throw away every fold. Pairs whose fold produced
    # no output are dropped and refolded, as in Phase 4; a transient
    # failure must not be cached as a result.
    done_ids = set()
    if mp.exists() and mp.stat().st_size:
        keep_rows = []
        for r in csv.DictReader(mp.open(), delimiter="\t"):
            if r.get("pair_id") and r.get("status") != "missing_output":
                keep_rows.append(r)
        tmp = mp.with_suffix(".tsv.tmp")
        with tmp.open("w") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in keep_rows:
                fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
        os.replace(tmp, mp)
        done_ids = {r["pair_id"] for r in keep_rows}
        log(f"[2/4] resuming: {len(done_ids)} pairs already scored")

    rows, t0, folded = [], time.time(), 0
    todo = [p for p in sel if p["pair_id"] not in done_ids]
    if not args.score_only:
        log(f"[2/4] folding {len(todo)} of {len(sel)}")
        new_file = not mp.exists() or not mp.stat().st_size
        mfh = mp.open("a")
        if new_file:
            mfh.write("\t".join(cols) + "\n")
            mfh.flush()
        for i in range(0, len(todo), args.batch):
            if args.stop_after_minutes and (
                    time.time() - t0) / 60 > args.stop_after_minutes:
                log("    clean stop; resubmit to resume")
                break
            batch = todo[i:i + args.batch]
            stage = work / f"b{i:05d}"
            sin, sout = stage / "in", stage / "out"
            sin.mkdir(parents=True, exist_ok=True)
            sout.mkdir(parents=True, exist_ok=True)
            for p in batch:
                build_yaml(sin / f"{p['pair_id']}.yaml", p, seqs, msa_dir)
            rc, out = run_boltz(boltz_cmd, sin, sout, args.cache, args.seed,
                                args.recycling, args.samples)
            if rc != 0:
                log(f"    batch {i} rc={rc}: {out[-400:]}")
            for p in batch:
                cif, conf, pae = find_outputs(sout, p["pair_id"])
                d = (depth.get(p["viral_chain"], 0), depth.get(p["host_chain"], 0))
                row = score(p["pair_id"], p, cif, conf, pae,
                            int(p["viral_len"]), d)
                rows.append(row)
                mfh.write("\t".join(str(row.get(c, "")) for c in cols) + "\n")
                folded += 1
            mfh.flush()
            os.fsync(mfh.fileno())
            keep = OUT / "structures"
            keep.mkdir(exist_ok=True)
            for p in batch:
                cif, _, _ = find_outputs(sout, p["pair_id"])
                if cif and p["arm"] == "P":
                    shutil.copyfile(cif, keep / f"{p['pair_id']}.cif")
            shutil.rmtree(stage, ignore_errors=True)
            el = (time.time() - t0) / 3600.0
            log(f"    {folded}/{len(todo)} folded, {el*60:.1f} min, "
                f"{folded/el if el else 0:.1f} pairs/GPU-h")
        mfh.close()

    elapsed_h = (time.time() - t0) / 3600.0
    # Calibrate over everything scored so far, this run and earlier ones.
    if mp.exists() and mp.stat().st_size:
        rows = list(csv.DictReader(mp.open(), delimiter="\t"))
    log("[3/4] calibrating")
    def vals(arm, metric):
        out = []
        for r in rows:
            if r["arm"] != arm:
                continue
            if r.get("status") == "missing_output":
                continue
            v = r.get(metric, "")
            if v not in ("", None):
                try:
                    out.append(float(v))
                except ValueError:
                    pass
            elif r.get("status") == "no_interface":
                # A folded pair with no contact interface scores 0.0 on
                # contact/interface metrics so denominators stay identical.
                out.append(0.0)
        return out

    calib, lines = {}, []
    for metric in METRICS:
        P, R1, C = vals("P", metric), vals("R1", metric), vals("C", metric)
        a_r1, a_c = auroc(P, R1), auroc(P, C)
        t5, t1 = threshold_at_fpr(R1, 0.05), threshold_at_fpr(R1, 0.01)
        calib[metric] = {
            "n_P": len(P), "n_R1": len(R1), "n_C": len(C),
            "auroc_P_vs_R1": a_r1, "auroc_P_vs_C": a_c,
            "cutoff_5pct_fpr": t5, "cutoff_1pct_fpr": t1,
            "sensitivity_at_5pct": sensitivity(P, t5) if t5 is not None else None,
            "sensitivity_at_1pct": sensitivity(P, t1) if t1 is not None else None,
            "inherited_threshold": INHERITED.get(metric),
            "sensitivity_at_inherited": (sensitivity(P, INHERITED[metric])
                                         if metric in INHERITED else None),
            "fpr_at_inherited": (sum(1 for v in R1 if v >= INHERITED[metric]) / len(R1)
                                 if metric in INHERITED and R1 else None),
        }
        lines.append([metric] + [("" if calib[metric][k] is None
                                  else f"{calib[metric][k]:.4g}")
                                 for k in ("auroc_P_vs_R1", "auroc_P_vs_C",
                                           "cutoff_5pct_fpr", "cutoff_1pct_fpr",
                                           "sensitivity_at_5pct", "sensitivity_at_1pct",
                                           "inherited_threshold",
                                           "sensitivity_at_inherited",
                                           "fpr_at_inherited")])

    with (OUT / "structural_calibration.tsv").open("w") as fh:
        fh.write("\t".join(["metric", "auroc_P_vs_R1", "auroc_P_vs_C",
                            "cutoff_5pct_fpr", "cutoff_1pct_fpr",
                            "sens_at_5pct", "sens_at_1pct", "inherited",
                            "sens_at_inherited", "fpr_at_inherited"]) + "\n")
        for ln in lines:
            fh.write("\t".join(ln) + "\n")

    # depth-stratified null, per PLAN 2.3 (all key metrics + legacy ipsae key)
    strat = defaultdict(list)
    strat_all = {m: defaultdict(list) for m in ("ipsae", "interface_plddt", "pdockq2")}
    for r in rows:
        if r["arm"] != "R1" or r.get("status") == "missing_output":
            continue
        d = min(int(r.get("msa_depth_a") or 0), int(r.get("msa_depth_b") or 0))
        b = "lt50" if d < 50 else ("50_500" if d < 500 else "ge500")
        for m in ("ipsae", "interface_plddt", "pdockq2"):
            v = r.get(m, "")
            if v not in ("", None):
                fv = float(v)
                strat_all[m][b].append(fv)
                if m == "ipsae":
                    strat[b].append(fv)
            elif r.get("status") == "no_interface":
                strat_all[m][b].append(0.0)
                if m == "ipsae":
                    strat[b].append(0.0)
    depth_tbl = {k: {"n": len(v), "cutoff_5pct_fpr": threshold_at_fpr(v, 0.05),
                     "cutoff_1pct_fpr": threshold_at_fpr(v, 0.01)}
                 for k, v in strat.items()}
    depth_tbl_all = {
        m: {k: {"n": len(v), "cutoff_5pct_fpr": threshold_at_fpr(v, 0.05),
                "cutoff_1pct_fpr": threshold_at_fpr(v, 0.01)}
            for k, v in bins.items()}
        for m, bins in strat_all.items()
    }

    bad_pae = sum(int(r["pae_shape_mismatch"]) for r in rows)
    bad_sasa = sum(int(r["sasa_failed"]) for r in rows)
    no_if = sum(1 for r in rows if not int(r["has_interface"]))
    # A pair whose fold produced nothing never reaches the PAE or SASA
    # code, so those counters read zero for it. Judging extraction clean
    # on them alone would call a run of total failures clean -- and this
    # flag is the gate Phase 4 checks before committing 11,589 folds.
    missing = sum(1 for r in rows if r.get("status") == "missing_output")
    summary = {
        "pairs_folded": folded, "rows": len(rows),
        "elapsed_hours": round(elapsed_h, 3),
        "throughput_pairs_per_gpu_h": round(folded / elapsed_h, 1) if elapsed_h else None,
        "pae_shape_mismatch": bad_pae, "sasa_failed": bad_sasa,
        "no_interface": no_if,
        # A run with no rows has not demonstrated anything: reporting it as
        # clean would be a false green light for Phase 4.
        "missing_output": missing,
        "clean_extraction": (bool(rows) and bad_pae == 0 and bad_sasa == 0
                             and missing == 0),
        "calibration": calib,
        "depth_stratified_ipsae_null": depth_tbl,
        "depth_stratified_null": depth_tbl_all,
        "seed": args.seed, "recycling_steps": args.recycling,
        "diffusion_samples": args.samples,
    }
    (OUT / "phase3_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    log("[4/4] done")
    log(json.dumps({k: v for k, v in summary.items()
                    if k not in ("calibration", "depth_stratified_ipsae_null")}, indent=2))
    for ln in lines:
        log("    " + "\t".join(ln))
    if not rows:
        log("\nNOTE: no rows scored (--score-only or nothing folded); "
            "clean_extraction is false by definition.")
    if bad_pae or bad_sasa or missing:
        log(f"\nWARNING: extraction not clean (pae_shape_mismatch={bad_pae}, "
            f"sasa_failed={bad_sasa}, missing_output={missing}). "
            f"Phase 4 is gated on all three being zero.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
