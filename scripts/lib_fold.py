#!/usr/bin/env python3
"""Shared folding and scoring path for project-oshv-ppi phases 3-5.

Phase 3 (calibration), Phase 4 (the 11,589-pair screen) and Phase 5
(seed replication) all fold pairs the same way and score them the same way.
They import that path from here so the three cannot drift: a change to how
an interface is scored, or to how a shuffled control is handled, lands in
all of them at once.
"""

from __future__ import annotations

import importlib.util
import os
import json
import re
import subprocess
import time
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
CONSTRUCTS = REPO / "results" / "phase1_constructs"

_spec = importlib.util.spec_from_file_location("lm", REPO / "scripts" / "lib_metrics.py")
LM = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(LM)

INHERITED = {"ipsae": 0.7007, "interface_plddt": 78.39}
METRICS = ["ipsae", "pdockq2", "interface_plddt", "iptm_groups", "pdockq", "buried_sasa"]

ROW_COLS = (["pair_id", "arm", "kind", "viral_chain", "host_chain", "complex_len",
             "status", "has_interface", "pae_shape_mismatch", "sasa_failed",
             "n_interface_contacts", "iptm", "ptm", "mean_plddt",
             "msa_depth_a", "msa_depth_b"] + METRICS)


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
    # Run without the cuequivariance kernels by default. The ops wheel
    # imports but fails to load its backend against this image's NGC torch
    # 2.5 -- an ABI mismatch -- and every fold dies in
    # triangle_multiplicative_update. The kernels are a speed optimisation,
    # not a correctness one, so the fallback path is the campaign's
    # production path. It is applied in every phase rather than patched
    # into one, so the throughput Phase 3 measures is the throughput Phase
    # 4 will actually get. Set BOLTZ_NO_KERNELS=0 if a future container
    # fixes the ABI.
    if os.environ.get("BOLTZ_NO_KERNELS", "1") == "1":
        cmd.append("--no_kernels")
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


