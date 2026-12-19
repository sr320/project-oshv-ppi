#!/usr/bin/env python3
"""Time the same pairs with and without the cuequivariance kernels.

Phase 3 measured 42.2 pairs/GPU-h with --no_kernels, and that number sized
the whole screen at ~275 GPU-h. This folds ONE set of pairs both ways in
one job, on one GPU, so the comparison is not confounded by complex size,
node or queue. Writes nothing into the campaign's results.
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import os
import shutil
import time
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
_s = importlib.util.spec_from_file_location("lf", REPO / "scripts" / "lib_fold.py")
LF = importlib.util.module_from_spec(_s)
_s.loader.exec_module(LF)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=8)
    ap.add_argument("--msa-dir", default=os.environ.get("MSA_DIR", ""))
    ap.add_argument("--cache", default=os.environ.get("BOLTZ_CACHE_DIR", ""))
    ap.add_argument("--boltz-cmd", default=os.environ.get("BOLTZ_CMD", "boltz"))
    ap.add_argument("--work", default=os.environ.get("TMP_WORK_DIR", "/tmp/bench"))
    ap.add_argument("--only", choices=["kernels", "no_kernels"], default=None,
                    help="run one arm; the other baseline is already known")
    a = ap.parse_args()

    con = REPO / "results" / "phase1_constructs"
    seqs = {n.split()[0]: s for n, s in LF.read_fasta((con / "unique_chains.faa").open())}
    pairs = list(csv.DictReader(
        (con / "shards" / "pairs_shard_00.tsv").open(), delimiter="\t"))[:a.n]
    msa_dir = Path(a.msa_dir)
    mean_len = sum(int(p["complex_len"]) for p in pairs) / len(pairs)
    LF.log(f"benchmark: {len(pairs)} pairs, mean complex {mean_len:.0f} aa")

    out = {}
    arms = [("kernels", "0"), ("no_kernels", "1")]
    if a.only:
        arms = [x for x in arms if x[0] == a.only]
    for label, nk in arms:
        os.environ["BOLTZ_NO_KERNELS"] = nk
        stage = Path(a.work) / f"bench_{label}"
        shutil.rmtree(stage, ignore_errors=True)
        sin, sout = stage / "in", stage / "out"
        sin.mkdir(parents=True, exist_ok=True)
        sout.mkdir(parents=True, exist_ok=True)
        for p in pairs:
            LF.build_yaml(sin / f"{p['pair_id']}.yaml", p, seqs, msa_dir)
        t0 = time.time()
        rc, log = LF.run_boltz(a.boltz_cmd.split(), sin, sout, a.cache, 1, 3, 1)
        el = time.time() - t0
        ok = sum(1 for p in pairs if LF.find_outputs(sout, p["pair_id"])[0])
        rate = (ok / (el / 3600.0)) if el and ok else 0.0
        out[label] = {"rc": rc, "seconds": round(el, 1), "folded_ok": ok,
                      "pairs_per_gpu_h": round(rate, 1)}
        LF.log(f"  {label:11} rc={rc} {el/60:.1f} min, {ok}/{len(pairs)} ok, "
               f"{rate:.1f} pairs/GPU-h")
        if rc != 0:
            LF.log(f"    tail: {log[-300:]}")
        shutil.rmtree(stage, ignore_errors=True)

    k, n = out.get("kernels"), out.get("no_kernels")
    if k and n and k["folded_ok"] and n["folded_ok"] and k["pairs_per_gpu_h"]:
        out["speedup_kernels_vs_none"] = round(
            k["pairs_per_gpu_h"] / n["pairs_per_gpu_h"], 2) if n["pairs_per_gpu_h"] else None
    out["mean_complex_aa"] = round(mean_len)
    out["n_pairs"] = len(pairs)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
