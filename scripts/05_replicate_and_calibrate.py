#!/usr/bin/env python3
"""Phase 5: depth-stratified calibration, arm enrichment, seed replication.

Three stages, run in order by the sbatch and separately resumable:

  calibrate  merge the Phase 4 shards, derive cutoffs within each MSA-depth
             stratum, and compute per-arm hit rates with clustered bootstrap
             CIs -> structural_calibration.tsv, arm_rates.tsv
  replicate  fold seeds 2 and 3 on every seed-1 hit plus an arm-matched
             sample of non-hits -> replication metrics
  summarize  per-pair seed stability and single-chain promiscuity
             -> seed_stability.tsv

Two statistical choices here are load-bearing, both inherited from what
went wrong in caligus-ppi-v2 (PLAN.md 2.3, 2.4):

1. Depth-stratified cutoffs. Viral chains have far shallower MSAs than
   oyster chains, and MSA depth inflates interface confidence on its own.
   A single global cutoff therefore prices in a confound rather than a
   signal. Cutoffs are derived within each stratum and reported separately.

2. Bootstrap clustered on the viral chain, not the pair. Pairs sharing a
   viral chain are not independent observations -- one sticky viral protein
   that folds plausibly against anything produces a cluster of correlated
   hits. Resampling pairs would treat those as independent evidence and
   shrink the CI toward a confident wrong answer. The resampling unit is
   the viral chain.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import math
import os
import random
import shutil
import sys
import time
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
CONSTRUCTS = REPO / "results" / "phase1_constructs"
PHASE3 = REPO / "results" / "phase3_calibration"
SEED1 = REPO / "results" / "phase4_seed1"
CAL = REPO / "results" / "phase5_calibration"
REP = REPO / "results" / "phase5_replication"

_spec = importlib.util.spec_from_file_location("lf", REPO / "scripts" / "lib_fold.py")
LF = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(LF)
log = LF.log

DEPTH_STRATA = [("lt50", 0, 50), ("50_500", 50, 500), ("ge500", 500, 10 ** 9)]
N_BOOT = 2000


def fnum(row, key):
    v = row.get(key, "")
    if v in ("", None):
        return None
    try:
        return float(v)
    except ValueError:
        return None


def merge_seed1():
    """Merge Phase 4 shard metrics plus Phase 3 Arm P / Arm C (and unseen R1)."""
    rows = []
    seen_ids = set()
    for f in sorted(SEED1.glob("metrics_shard_*.tsv")):
        with f.open() as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                rows.append(r)
                if r.get("pair_id"):
                    seen_ids.add(r["pair_id"])
    p3_metrics = PHASE3 / "metrics.tsv"
    if p3_metrics.exists() and p3_metrics.stat().st_size:
        with p3_metrics.open() as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                arm = r.get("arm", "")
                pid = r.get("pair_id", "")
                if arm in ("P", "C") or (arm == "R1" and pid and pid not in seen_ids):
                    rows.append(r)
                    if pid:
                        seen_ids.add(pid)
    return rows


def stratum_of(row):
    a, b = row.get("msa_depth_a") or 0, row.get("msa_depth_b") or 0
    d = min(int(a), int(b))
    for name, lo, hi in DEPTH_STRATA:
        if lo <= d < hi:
            return name
    return "ge500"


# ----------------------------------------------------------- calibration

def auroc(pos, neg):
    if not pos or not neg:
        return None
    allv = sorted([(v, 1) for v in pos] + [(v, 0) for v in neg], key=lambda t: t[0])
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
    return (rsum - len(pos) * (len(pos) + 1) / 2.0) / (len(pos) * len(neg))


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


def calibrate(rows, metric="ipsae"):
    """Cutoffs overall and within each depth stratum, per null arm."""
    out = []
    pos = [fnum(r, metric) for r in rows if r["arm"] == "P"]
    pos = [v for v in pos if v is not None]
    for null_arm in ("R1", "R2", "C"):
        pool = [r for r in rows if r["arm"] == null_arm]
        groups = {"all": pool}
        for name, _, _ in DEPTH_STRATA:
            groups[name] = [r for r in pool if stratum_of(r) == name]
        for gname, grp in groups.items():
            vals = [fnum(r, metric) for r in grp]
            vals = [v for v in vals if v is not None]
            t5, t1 = threshold_at_fpr(vals, 0.05), threshold_at_fpr(vals, 0.01)
            out.append({
                "metric": metric, "null_arm": null_arm, "depth_stratum": gname,
                "n_null": len(vals), "n_pos": len(pos),
                "cutoff_5pct_fpr": t5, "cutoff_1pct_fpr": t1,
                "auroc_P_vs_null": auroc(pos, vals),
                "inherited": LF.INHERITED.get(metric),
                "fpr_at_inherited": (sum(1 for v in vals if v >= LF.INHERITED[metric])
                                     / len(vals)
                                     if metric in LF.INHERITED and vals else None),
            })
    return out


# ------------------------------------------------- clustered bootstrap

def clustered_bootstrap(pairs, n_boot=N_BOOT, seed=1):
    """95% CI on a hit rate, resampling VIRAL CHAINS rather than pairs.

    pairs: list of (viral_chain, hit_0_or_1).

    Pairs sharing a viral chain are correlated: a promiscuous viral protein
    contributes a block of hits that is really one observation about one
    protein. Resampling pairs independently would understate that and
    produce a CI far too narrow.
    """
    if not pairs:
        return None, None, None
    by_chain = defaultdict(list)
    for chain, hit in pairs:
        by_chain[chain].append(hit)
    chains = list(by_chain)
    point = sum(h for v in by_chain.values() for h in v) / len(pairs)
    if len(chains) < 2:
        return point, None, None
    rng = random.Random(seed)
    stats = []
    for _ in range(n_boot):
        num = den = 0
        for _ in range(len(chains)):
            blk = by_chain[chains[rng.randrange(len(chains))]]
            num += sum(blk)
            den += len(blk)
        if den:
            stats.append(num / den)
    stats.sort()
    lo = stats[int(0.025 * len(stats))]
    hi = stats[min(len(stats) - 1, int(0.975 * len(stats)))]
    return point, lo, hi


def arm_rates(rows, ipsae_t, plddt_t, strat_cuts=None):
    """Per-arm hit rates on the global gate and, separately, a depth-aware one.

    The global gate is the campaign's headline rule and stays comparable
    with caligus-ppi-v2. But a single cutoff cannot be right for both a
    shallow viral MSA and a deep oyster one: the same ipSAE means different
    things at depth 10 and depth 900. The stratified columns re-call every
    pair against the cutoff for its own depth stratum, so the enrichment
    can be read with the confound priced out as well as in. If the two
    disagree, the depth confound is doing the work, not the biology.
    """
    def is_hit(r):
        i, p = fnum(r, "ipsae"), fnum(r, "interface_plddt")
        return int(i is not None and p is not None and i >= ipsae_t and p >= plddt_t)

    def is_hit_strat(r):
        if not strat_cuts:
            return None
        cut = strat_cuts.get(stratum_of(r))
        if not cut or cut[0] is None or cut[1] is None:
            return None
        i, p = fnum(r, "ipsae"), fnum(r, "interface_plddt")
        return int(i is not None and p is not None
                   and i >= cut[0] and p >= cut[1])

    out = []
    by_arm = defaultdict(list)
    for r in rows:
        by_arm[r["arm"]].append(r)
    base = [(r["viral_chain"], is_hit(r)) for r in by_arm.get("R1", [])]
    b_rate, b_lo, b_hi = clustered_bootstrap(base)
    if not base:
        log("[arm_rates] WARNING: no R1 rows; every enrichment is undefined.")
    elif b_rate == 0:
        log("[arm_rates] WARNING: R1 baseline hit rate is 0. Enrichment "
            "ratios are undefined; judge arms on their own CIs.")
    for arm in sorted(by_arm):
        grp = by_arm[arm]
        pr = [(r["viral_chain"], is_hit(r)) for r in grp]
        rate, lo, hi = clustered_bootstrap(pr)
        n_hit = sum(h for _, h in pr)
        # Fisher exact vs R1, descriptive only: it treats pairs as
        # independent, which the clustered CI exists precisely to avoid.
        p_fisher = None
        if arm != "R1" and base:
            try:
                from math import comb
                a, b = n_hit, len(pr) - n_hit
                c, d = sum(h for _, h in base), len(base) - sum(h for _, h in base)
                tot = a + b + c + d
                p_fisher = sum(
                    comb(a + c, k) * comb(b + d, a + b - k) / comb(tot, a + b)
                    for k in range(a, min(a + c, a + b) + 1))
                p_fisher = min(1.0, p_fisher)
            except (ValueError, ZeroDivisionError):
                p_fisher = None
        sp = [(r["viral_chain"], is_hit_strat(r)) for r in grp]
        sp = [(c, h) for c, h in sp if h is not None]
        s_rate, s_lo, s_hi = clustered_bootstrap(sp) if sp else (None, None, None)
        out.append({
            "arm": arm, "n_pairs": len(pr), "n_viral_chains": len({c for c, _ in pr}),
            "n_hits": n_hit, "hit_rate": rate,
            "n_hits_depth_stratified": sum(h for _, h in sp) if sp else None,
            "hit_rate_depth_stratified": s_rate,
            "ci95_lo_stratified": s_lo, "ci95_hi_stratified": s_hi,
            "ci95_lo": lo, "ci95_hi": hi,
            "r1_baseline_rate": b_rate, "r1_ci95_lo": b_lo, "r1_ci95_hi": b_hi,
            # A zero R1 baseline makes enrichment undefined rather than
            # absent, and the whole enrichment claim rests on it -- say so
            # instead of emitting an empty cell.
            "enrichment_vs_r1": (
                None if rate is None or b_rate is None
                else (rate / b_rate) if b_rate > 0
                else ("inf" if rate > 0 else "undefined_0_over_0")),
            "fisher_p_vs_r1_unclustered": p_fisher,
        })
    return out


# ------------------------------------------------------- replication set

def _cut_for_row(r, ipsae_t, plddt_t, strat_cuts=None):
    """Return (ipsae_cut, plddt_cut) for row r using its depth stratum if available."""
    if strat_cuts:
        cut = strat_cuts.get(stratum_of(r))
        if cut and cut[0] is not None and cut[1] is not None:
            return cut[0], cut[1]
    return ipsae_t, plddt_t


def select_replication(rows, ipsae_t, plddt_t, seed=1, strat_cuts=None):
    """All seed-1 hits (using depth-stratified cutoffs when available), plus arm-matched non-hits."""
    def is_hit(r):
        ci, cp = _cut_for_row(r, ipsae_t, plddt_t, strat_cuts)
        i, p = fnum(r, "ipsae"), fnum(r, "interface_plddt")
        return i is not None and p is not None and i >= ci and p >= cp

    hits = [r for r in rows if is_hit(r)]
    by_arm_hits = defaultdict(int)
    for r in hits:
        by_arm_hits[r["arm"]] += 1
    rng = random.Random(seed)
    nonhits = []
    for arm, k in by_arm_hits.items():
        pool = [r for r in rows if r["arm"] == arm and not is_hit(r)
                and r["status"] == "ok"]
        rng.shuffle(pool)
        nonhits.extend(pool[:k])
    for r in hits:
        r["_class"] = "hit"
    for r in nonhits:
        r["_class"] = "nonhit"
    return hits + nonhits


def write_tsv(path, rows, cols):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(
                "" if r.get(c) is None else
                (f"{r[c]:.6g}" if isinstance(r.get(c), float) else str(r.get(c, "")))
                for c in cols) + "\n")


# ------------------------------------------------------------- stages

def stage_calibrate(args, rows):
    CAL.mkdir(parents=True, exist_ok=True)
    cal = []
    for metric in ("ipsae", "interface_plddt", "pdockq2"):
        cal.extend(calibrate(rows, metric))
    write_tsv(CAL / "structural_calibration.tsv", cal,
              ["metric", "null_arm", "depth_stratum", "n_null", "n_pos",
               "cutoff_5pct_fpr", "cutoff_1pct_fpr", "auroc_P_vs_null",
               "inherited", "fpr_at_inherited"])
    log(f"[calibrate] {len(cal)} rows -> structural_calibration.tsv")

    ipsae_t, plddt_t = args.ipsae_threshold, args.plddt_threshold
    if ipsae_t is None or plddt_t is None:
        g = [c for c in cal if c["null_arm"] == "R1" and c["depth_stratum"] == "all"]
        gi = next((c["cutoff_5pct_fpr"] for c in g if c["metric"] == "ipsae"), None)
        gp = next((c["cutoff_5pct_fpr"] for c in g
                   if c["metric"] == "interface_plddt"), None)
        ipsae_t = ipsae_t if ipsae_t is not None else (gi if gi is not None
                                                       else LF.INHERITED["ipsae"])
        plddt_t = plddt_t if plddt_t is not None else (
            gp if gp is not None else LF.INHERITED["interface_plddt"])
    log(f"[calibrate] hit gate: ipSAE>={ipsae_t:.4f} if_pLDDT>={plddt_t:.2f}")

    strat_cuts = {}
    for name, _, _ in DEPTH_STRATA:
        gi = next((c["cutoff_5pct_fpr"] for c in cal
                   if c["metric"] == "ipsae" and c["null_arm"] == "R1"
                   and c["depth_stratum"] == name), None)
        gp = next((c["cutoff_5pct_fpr"] for c in cal
                   if c["metric"] == "interface_plddt" and c["null_arm"] == "R1"
                   and c["depth_stratum"] == name), None)
        strat_cuts[name] = (gi, gp)
        if gi is not None and gp is not None:
            log(f"    stratum {name:>7}: ipSAE>={gi:.4f} if_pLDDT>={gp:.2f}")

    rates = arm_rates(rows, ipsae_t, plddt_t, strat_cuts)
    write_tsv(CAL / "arm_rates.tsv", rates,
              ["arm", "n_pairs", "n_viral_chains", "n_hits", "hit_rate",
               "ci95_lo", "ci95_hi", "n_hits_depth_stratified",
               "hit_rate_depth_stratified", "ci95_lo_stratified",
               "ci95_hi_stratified", "r1_baseline_rate", "r1_ci95_lo",
               "r1_ci95_hi", "enrichment_vs_r1", "fisher_p_vs_r1_unclustered"])
    for r in rates:
        log(f"    {r['arm']:>3} n={r['n_pairs']:>5} chains={r['n_viral_chains']:>4} "
            f"hits={r['n_hits']:>4} rate="
            f"{'' if r['hit_rate'] is None else format(r['hit_rate'], '.4f')} "
            f"CI=[{'' if r['ci95_lo'] is None else format(r['ci95_lo'], '.4f')},"
            f"{'' if r['ci95_hi'] is None else format(r['ci95_hi'], '.4f')}]")

    repset = select_replication(rows, ipsae_t, plddt_t, seed=args.seed, strat_cuts=strat_cuts)
    REP.mkdir(parents=True, exist_ok=True)
    write_tsv(REP / "replication_set.tsv", repset,
              ["pair_id", "arm", "kind", "viral_chain", "host_chain",
               "complex_len", "_class", "ipsae", "interface_plddt"])
    n_hit = sum(1 for r in repset if r["_class"] == "hit")
    log(f"[calibrate] replication set: {len(repset)} pairs "
        f"({n_hit} hits + {len(repset)-n_hit} arm-matched non-hits)")
    (CAL / "phase5_calibration_summary.json").write_text(json.dumps({
        "seed1_rows": len(rows), "ipsae_threshold": ipsae_t,
        "plddt_threshold": plddt_t,
        "strat_cuts": {k: list(v) for k, v in strat_cuts.items()},
        "n_replication_pairs": len(repset),
        "n_seed1_hits": n_hit, "n_bootstrap": N_BOOT,
        "bootstrap_unit": "viral_chain",
    }, indent=2) + "\n")
    return ipsae_t, plddt_t, strat_cuts


def stage_replicate(args):
    setf = REP / "replication_set.tsv"
    if not setf.exists():
        raise SystemExit("replication_set.tsv missing; run the calibrate stage first")
    pairs = list(csv.DictReader(setf.open(), delimiter="\t"))
    seqs = {n.split()[0]: s
            for n, s in LF.read_fasta((CONSTRUCTS / "unique_chains.faa").open())}
    msa_dir = Path(args.msa_dir) if args.msa_dir else CONSTRUCTS / "msa"
    depth = {}
    dpath = REPO / "results" / "phase2_msas" / "msa_depth.tsv"
    if dpath.exists():
        for r in csv.DictReader(dpath.open(), delimiter="\t"):
            depth[r["chain_id"]] = int(r["msa_depth"])

    for sd in args.seeds:
        mp = REP / f"metrics_seed{sd}.tsv"
        done = set()
        if mp.exists() and mp.stat().st_size:
            keep, retry = [], 0
            with mp.open() as rfh:
                for r in csv.DictReader(rfh, delimiter="\t"):
                    if not r.get("pair_id"):
                        continue
                    if r.get("status") == "missing_output":
                        retry += 1
                        continue
                    keep.append(r)
            if retry:
                tmp = mp.with_suffix(".tsv.tmp")
                with tmp.open("w") as wfh:
                    wfh.write("\t".join(LF.ROW_COLS) + "\n")
                    for r in keep:
                        wfh.write("\t".join(str(r.get(c, "")) for c in LF.ROW_COLS) + "\n")
                os.replace(tmp, mp)
                log(f"[replicate] seed {sd}: stripped {retry} earlier missing_output rows for retry")
            done = {r["pair_id"] for r in keep}
        todo = [p for p in pairs if p["pair_id"] not in done]
        log(f"[replicate] seed {sd}: {len(todo)} of {len(pairs)} to fold")
        if not todo:
            continue
        new = not mp.exists() or not mp.stat().st_size
        fh = mp.open("a")
        if new:
            fh.write("\t".join(LF.ROW_COLS) + "\n")
            fh.flush()
        work = Path(args.work) / f"p5_s{sd}"
        work.mkdir(parents=True, exist_ok=True)
        t0 = time.time()
        for i in range(0, len(todo), args.batch):
            if args.stop_after_minutes and (time.time() - t0) / 60 > args.stop_after_minutes:
                log(f"[replicate] seed {sd}: clean stop; resubmit to resume")
                break
            batch = todo[i:i + args.batch]
            stage = work / f"b{i:05d}"
            sin, sout = stage / "in", stage / "out"
            sin.mkdir(parents=True, exist_ok=True)
            sout.mkdir(parents=True, exist_ok=True)
            for p in batch:
                LF.build_yaml(sin / f"{p['pair_id']}.yaml", p, seqs, msa_dir)
            rc, out = LF.run_boltz(args.boltz_cmd.split(), sin, sout, args.cache,
                                   sd, args.recycling, args.samples)
            if rc != 0:
                log(f"[replicate] seed {sd} batch {i} rc={rc}: {out[-300:]}")
            for p in batch:
                cif, conf, pae = LF.find_outputs(sout, p["pair_id"])
                d = (depth.get(p["viral_chain"], 0), depth.get(p["host_chain"], 0))
                vlen = len(seqs.get(p["viral_chain"], ""))
                row = LF.score(p["pair_id"], p, cif, conf, pae, vlen, d)
                fh.write("\t".join(str(row.get(c, "")) for c in LF.ROW_COLS) + "\n")
            fh.flush()
            os.fsync(fh.fileno())
            shutil.rmtree(stage, ignore_errors=True)
            el = (time.time() - t0) / 3600
            log(f"[replicate] seed {sd}: {min(i+args.batch,len(todo))}/{len(todo)}, "
                f"{el*60:.1f} min")
        fh.close()


def stage_summarize(args, rows, ipsae_t, plddt_t, strat_cuts=None):
    """Seed stability (n/3) and single-chain promiscuity."""
    def hit_of(r):
        ci, cp = _cut_for_row(r, ipsae_t, plddt_t, strat_cuts)
        i, p = fnum(r, "ipsae"), fnum(r, "interface_plddt")
        return int(i is not None and p is not None and i >= ci and p >= cp)

    seed_hits = {1: {r["pair_id"]: hit_of(r) for r in rows}}
    for sd in args.seeds:
        mp = REP / f"metrics_seed{sd}.tsv"
        if mp.exists():
            seed_hits[sd] = {r["pair_id"]: hit_of(r)
                             for r in csv.DictReader(mp.open(), delimiter="\t")}
    setf = REP / "replication_set.tsv"
    if not setf.exists():
        log("[summarize] no replication set; nothing to summarize")
        return
    pairs = list(csv.DictReader(setf.open(), delimiter="\t"))

    # promiscuity measured on the full seed-1 screen, not the replication
    # subset, which is enriched for hits by construction
    chain_tot, chain_hit = defaultdict(int), defaultdict(int)
    for r in rows:
        chain_tot[r["viral_chain"]] += 1
        chain_hit[r["viral_chain"]] += hit_of(r)

    out = []
    for p in pairs:
        pid = p["pair_id"]
        per = {sd: seed_hits.get(sd, {}).get(pid) for sd in (1, *args.seeds)}
        have = [v for v in per.values() if v is not None]
        n_hit = sum(have)
        vc = p["viral_chain"]
        prom = chain_hit[vc] / chain_tot[vc] if chain_tot[vc] else None
        out.append({
            "pair_id": pid, "arm": p["arm"], "seed1_class": p["_class"],
            "viral_chain": vc, "host_chain": p["host_chain"],
            "seeds_scored": len(have), "seeds_hit": n_hit,
            "seed_stable_3of3": int(len(have) == 3 and n_hit == 3),
            "viral_chain_pairs": chain_tot[vc],
            "viral_chain_hit_rate": prom,
            "promiscuous_chain": int(prom is not None and prom > 0.5
                                     and chain_tot[vc] >= 10),
        })
    write_tsv(REP / "seed_stability.tsv", out,
              ["pair_id", "arm", "seed1_class", "viral_chain", "host_chain",
               "seeds_scored", "seeds_hit", "seed_stable_3of3",
               "viral_chain_pairs", "viral_chain_hit_rate", "promiscuous_chain"])
    stable = sum(r["seed_stable_3of3"] for r in out)
    prom_n = sum(r["promiscuous_chain"] for r in out)
    log(f"[summarize] {len(out)} pairs; {stable} are 3/3 seed-stable; "
        f"{prom_n} flagged on a promiscuous viral chain")
    incomplete = sum(1 for r in out if r["seeds_scored"] < 3)
    if incomplete:
        log(f"[summarize] NOTE: {incomplete} pairs lack all 3 seeds; "
            f"their 3/3 flag is false by default, not by evidence.")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="all",
                    choices=["all", "calibrate", "replicate", "summarize"])
    ap.add_argument("--seeds", type=int, nargs="+", default=[2, 3])
    ap.add_argument("--msa-dir", default=os.environ.get("MSA_DIR", ""))
    ap.add_argument("--cache", default=os.environ.get("BOLTZ_CACHE_DIR", ""))
    ap.add_argument("--boltz-cmd", default=os.environ.get("BOLTZ_CMD", "boltz"))
    ap.add_argument("--work", default=os.environ.get("TMP_WORK_DIR", "/tmp/oshv_p5"))
    ap.add_argument("--batch", type=int, default=6)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--recycling", type=int,
                    default=int(os.environ.get("BOLTZ_RECYCLING_STEPS", 3)))
    ap.add_argument("--samples", type=int,
                    default=int(os.environ.get("BOLTZ_DIFFUSION_SAMPLES", 1)))
    ap.add_argument("--ipsae-threshold", type=float, default=None)
    ap.add_argument("--plddt-threshold", type=float, default=None)
    ap.add_argument("--stop-after-minutes", type=float, default=0)
    args = ap.parse_args()

    rows = merge_seed1()
    if not rows:
        raise SystemExit(f"No seed-1 metrics in {SEED1}; run Phase 4 first.")
    ok = [r for r in rows if r.get("status") == "ok"]
    log(f"[merge] {len(rows)} seed-1 rows, {len(ok)} scored ok")

    it, pt = args.ipsae_threshold, args.plddt_threshold
    strat_cuts = None
    if args.stage in ("all", "calibrate"):
        it, pt, strat_cuts = stage_calibrate(args, rows)
    if it is None or pt is None or strat_cuts is None:
        s = CAL / "phase5_calibration_summary.json"
        if s.exists():
            d = json.loads(s.read_text())
            it = it if it is not None else d["ipsae_threshold"]
            pt = pt if pt is not None else d["plddt_threshold"]
            if strat_cuts is None and isinstance(d.get("strat_cuts"), dict):
                strat_cuts = {k: tuple(v) for k, v in d["strat_cuts"].items()}
        else:
            it = it if it is not None else LF.INHERITED["ipsae"]
            pt = pt if pt is not None else LF.INHERITED["interface_plddt"]
    if args.stage in ("all", "replicate"):
        stage_replicate(args)
    if args.stage in ("all", "summarize"):
        stage_summarize(args, rows, it, pt, strat_cuts=strat_cuts)
    return 0


if __name__ == "__main__":
    sys.exit(main())
