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

_spec = importlib.util.spec_from_file_location("lm", REPO / "scripts" / "lib_metrics.py")
LM = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(LM)

INHERITED = {"ipsae": 0.7007, "interface_plddt": 78.39}
METRICS = ["ipsae", "pdockq2", "interface_plddt", "iptm_groups", "pdockq", "buried_sasa"]


def log(m):
    print(m, flush=True)


def safe(cid):
    return re.sub(r"[^A-Za-z0-9_.:-]", "_", cid)


def read_fasta(fh):
    name, buf = None, []
    for line in fh:
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(buf)
            name, buf = line[1:], []
        else:
            buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


def build_yaml(path, pair, seqs, msa_dir):
    """One Boltz YAML. Shuffled chains deliberately get no MSA."""
    lines = ["version: 1", "sequences:"]
    for label, cid in (("A", pair["viral_chain"]), ("B", pair["host_chain"])):
        seq = seqs[cid]
        lines += ["  - protein:", f"      id: {label}", f"      sequence: {seq}"]
        if cid.endswith("|shuf") or "|shuf" in cid:
            lines.append("      msa: empty")
        else:
            a3m = msa_dir / f"{safe(cid)}.a3m"
            lines.append(f"      msa: {a3m}" if a3m.exists() and a3m.stat().st_size
                         else "      msa: empty")
    path.write_text("\n".join(lines) + "\n")


def run_boltz(boltz_cmd, in_dir, out_dir, cache, seed, recycling, samples):
    cmd = boltz_cmd + ["predict", str(in_dir), "--out_dir", str(out_dir),
                       "--cache", str(cache), "--seed", str(seed),
                       "--output_format", "mmcif", "--write_full_pae",
                       "--recycling_steps", str(recycling),
                       "--diffusion_samples", str(samples)]
    log("    " + " ".join(cmd[:6]) + " ...")
    p = subprocess.run(cmd, capture_output=True, text=True)
    return p.returncode, (p.stdout or "") + (p.stderr or "")


def find_outputs(out_dir, uid):
    base = Path(out_dir)
    hits = list(base.rglob(f"{uid}_model_0.cif")) or list(base.rglob(f"{uid}*.cif"))
    cif = hits[0] if hits else None
    conf = next(iter(base.rglob(f"confidence_{uid}_model_0.json")), None)
    pae = next(iter(base.rglob(f"pae_{uid}_model_0.npz")), None)
    return cif, conf, pae


def score(uid, pair, cif, conf_path, pae_path, len_a, depth):
    row = {"pair_id": uid, "arm": pair["arm"], "kind": pair["kind"],
           "viral_chain": pair["viral_chain"], "host_chain": pair["host_chain"],
           "complex_len": pair["complex_len"], "status": "ok",
           "pae_shape_mismatch": 0, "sasa_failed": 0, "has_interface": 1}
    for k in METRICS + ["iptm", "ptm", "mean_plddt", "n_interface_contacts"]:
        row.setdefault(k, "")
    if not cif or not cif.exists():
        row["status"] = "missing_output"
        row["has_interface"] = 0
        return row
    conf = {}
    if conf_path and conf_path.exists():
        try:
            conf = json.loads(conf_path.read_text())
        except json.JSONDecodeError:
            conf = {}
    for src, dst in (("iptm", "iptm"), ("ptm", "ptm")):
        if src in conf:
            row[dst] = f"{float(conf[src]):.5g}"
    if "complex_plddt" in conf:
        row["mean_plddt"] = f"{LM.norm_plddt(float(conf['complex_plddt'])):.5g}"
    cg = LM.cross_group_iptm(conf)
    if cg is not None:
        row["iptm_groups"] = f"{float(cg):.5g}"

    chains = LM.residues(cif)
    ifA, ifB, contacts = LM.interface(chains)
    row["n_interface_contacts"] = contacts
    if not ifA or not ifB:
        row["status"] = "no_interface"
        row["has_interface"] = 0
        return row
    ifp = sum(LM.norm_plddt(r["plddt"]) for r in ifA + ifB) / len(ifA + ifB)
    row["interface_plddt"] = f"{ifp:.5g}"
    row["pdockq"] = f"{LM.pdockq(ifp, contacts):.5g}"

    if pae_path and pae_path.exists():
        pdq2, ipsae = LM.pae_scores(pae_path, ifA, ifB, len_a, ifp)
        if pdq2 is None and ipsae is None:
            row["pae_shape_mismatch"] = 1
        else:
            row["pdockq2"] = f"{pdq2:.5g}"
            row["ipsae"] = f"{ipsae:.5g}"
    else:
        row["pae_shape_mismatch"] = 1

    bsa = LM.buried_sasa(cif)
    if bsa is None:
        row["sasa_failed"] = 1
    else:
        row["buried_sasa"] = f"{bsa:.6g}"
    row["msa_depth_a"], row["msa_depth_b"] = depth
    return row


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

    s[k] would be the (k+1)-th largest, which lets k+1 nulls through and
    overshoots the target rate by one observation; the k-th largest, s[k-1],
    is the correct cutoff. With k == 0 no cutoff achieves the rate on a null
    this small, so the maximum is returned and the realised FPR is reported
    alongside it.
    """
    if not neg:
        return None
    s = sorted(neg, reverse=True)
    k = int(len(s) * fpr)
    if k <= 0:
        return s[0]
    return s[k - 1]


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
    rows, t0, folded = [], time.time(), 0
    if not args.score_only:
        log("[2/4] folding")
        for i in range(0, len(sel), args.batch):
            batch = sel[i:i + args.batch]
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
                rows.append(score(p["pair_id"], p, cif, conf, pae,
                                  int(p["viral_len"]), d))
                folded += 1
            keep = OUT / "structures"
            keep.mkdir(exist_ok=True)
            for p in batch:
                cif, _, _ = find_outputs(sout, p["pair_id"])
                if cif and p["arm"] == "P":
                    shutil.copyfile(cif, keep / f"{p['pair_id']}.cif")
            shutil.rmtree(stage, ignore_errors=True)
            el = (time.time() - t0) / 3600.0
            log(f"    {folded}/{len(sel)} folded, {el*60:.1f} min, "
                f"{folded/el if el else 0:.1f} pairs/GPU-h")

    elapsed_h = (time.time() - t0) / 3600.0
    cols = (["pair_id", "arm", "kind", "viral_chain", "host_chain", "complex_len",
             "status", "has_interface", "pae_shape_mismatch", "sasa_failed",
             "n_interface_contacts", "iptm", "ptm", "mean_plddt",
             "msa_depth_a", "msa_depth_b"] + METRICS)
    mp = OUT / "metrics.tsv"
    with mp.open("w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")

    log("[3/4] calibrating")
    def vals(arm, metric):
        out = []
        for r in rows:
            if r["arm"] != arm:
                continue
            v = r.get(metric, "")
            if v not in ("", None):
                try:
                    out.append(float(v))
                except ValueError:
                    pass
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

    # depth-stratified null, per PLAN 2.3
    strat = defaultdict(list)
    for r in rows:
        if r["arm"] != "R1" or not r.get("ipsae"):
            continue
        d = min(int(r.get("msa_depth_a") or 0), int(r.get("msa_depth_b") or 0))
        b = "lt50" if d < 50 else ("50_500" if d < 500 else "ge500")
        strat[b].append(float(r["ipsae"]))
    depth_tbl = {k: {"n": len(v), "cutoff_5pct_fpr": threshold_at_fpr(v, 0.05)}
                 for k, v in strat.items()}

    bad_pae = sum(int(r["pae_shape_mismatch"]) for r in rows)
    bad_sasa = sum(int(r["sasa_failed"]) for r in rows)
    no_if = sum(1 for r in rows if not int(r["has_interface"]))
    summary = {
        "pairs_folded": folded, "rows": len(rows),
        "elapsed_hours": round(elapsed_h, 3),
        "throughput_pairs_per_gpu_h": round(folded / elapsed_h, 1) if elapsed_h else None,
        "pae_shape_mismatch": bad_pae, "sasa_failed": bad_sasa,
        "no_interface": no_if,
        # A run with no rows has not demonstrated anything: reporting it as
        # clean would be a false green light for Phase 4.
        "clean_extraction": bool(rows) and bad_pae == 0 and bad_sasa == 0,
        "calibration": calib, "depth_stratified_ipsae_null": depth_tbl,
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
    if bad_pae or bad_sasa:
        log(f"\nWARNING: extraction not clean "
            f"(pae_shape_mismatch={bad_pae}, sasa_failed={bad_sasa}). "
            f"PLAN 4 requires both to be zero before Phase 4.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
