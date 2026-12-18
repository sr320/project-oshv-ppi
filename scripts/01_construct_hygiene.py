#!/usr/bin/env python3
"""Phase 1b: construct hygiene and campaign pair manifests for project-oshv-ppi.

Consumes Phase 0 viral ORFs and the staged C. gigas proteome, then produces the
two files Phase 2 requires and the 16 shard manifests Phase 4 requires:

    results/phase1_constructs/unique_chains.faa      (one record per folded chain)
    results/phase1_constructs/candidate_pairs.tsv    (all arms, one row per pair)
    results/phase1_constructs/shards/pairs_shard_NN.tsv

Implements the construct-hygiene rules in PLAN.md section 2.5:
  - terminal-repeat dedup            (already applied in Phase 0)
  - signal-peptide / TM trimming     (--sptm signalp6|deeptmhmm|heuristic)
  - host canonical isoform selection (longest protein per GeneID)
  - host redundancy collapse         (CD-HIT 90%, or internal fallback)
  - complex length cap <= 1500 aa    (window split for over-length chains)

Every chain records how its boundaries were decided (sptm_method, split_method)
so that a heuristic run is never mistaken for a SignalP 6 / DeepTMHMM run.

Deterministic: all sampling uses --seed (default 1).
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
PHASE0 = REPO / "results" / "phase0_triage"
OUT = REPO / "results" / "phase1_constructs"

# ---------------------------------------------------------------- constants

# Kyte-Doolittle hydropathy.
KD = {
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
    "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
    "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
    "X": 0.0, "B": -3.5, "Z": -3.5, "U": 2.5, "O": -3.9,
}

TM_WINDOW = 19
TM_THRESHOLD = 1.6
# Signal-peptide h-regions are shorter and less hydrophobic than TM helices,
# so they need their own window/threshold: the TM settings miss most SPs
# (e.g. human preproinsulin, whose h-region is broken up by R6/G19/P20).
SP_WINDOW = 12
SP_THRESHOLD = 1.5
SP_MAX_CLEAVAGE = 40
MIN_CHAIN_AA = 50

# Planned arm sizing (PLAN.md section 3).
ARM_PLAN = {
    "A1": {"viral": 20, "host": 160},
    "A2": {"viral": 24, "host": 130},
    "A3": {"viral": 15, "host": 110},
    "A4": {"viral": 15, "host": 80},
    "R1": {"viral": 48, "host": 40},
}
R2_PAIRS = 600
C_PAIRS = 300

# Host functional categories. Matched case-insensitively against the RefSeq
# product name. Order matters: first match wins, so the more specific
# intracellular/apoptosis patterns are tested before the broad A1 patterns.
HOST_CATEGORIES = [
    ("A3", [
        r"\bcaspase\b", r"\bbcl-2\b", r"\bbcl2\b", r"\bbax\b", r"\bbak\b",
        r"apoptosis", r"apoptotic", r"\bfadd\b", r"\btradd\b",
        r"inhibitor of apoptosis", r"\bbir\b",
        r"ubiquitin-conjugating enzyme e2", r"e3 ubiquitin",
        r"ubiquitin-protein ligase", r"\bcullin\b", r"\bskp[12]\b",
        r"baculoviral iap",
    ]),
    ("A2", [
        r"myd88", r"\btraf\d?\b", r"interferon regulatory factor", r"\birf\d\b",
        r"stimulator of interferon", r"\bsting\b", r"\brig-i\b", r"\bddx58\b",
        r"\bifih1\b", r"melanoma differentiation", r"\btbk1\b",
        r"inhibitor of nuclear factor kappa", r"\bikk\b",
        r"janus kinase", r"\bjak\d?\b", r"signal transducer and activator",
        r"\bstat\d\b", r"viperin", r"\brsad2\b",
        r"double-stranded rna-specific adenosine deaminase", r"\badar\b",
        r"2'-5'-oligoadenylate", r"\boas\d?\b",
        r"eukaryotic translation initiation factor 2-alpha kinase",
        r"autophagy", r"\batg\d+\b", r"beclin", r"\bdicer\b", r"argonaute",
        r"nuclear factor nf-kappa-b", r"\brelish\b", r"\bcgas\b",
        r"interferon-induced",
    ]),
    ("A1", [
        r"toll-like receptor", r"toll receptor", r"\btlr\d*\b",
        r"c1q", r"complement c1q", r"c-type lectin", r"galectin",
        r"\blectin\b", r"\bintegrin\b", r"scavenger receptor",
        r"fibrinogen-related", r"fibrinogen c domain",
        r"peptidoglycan recognition", r"\bpgrp\b",
        r"gram-negative bacteria-binding", r"\bcd109\b",
        r"complement component", r"macrophage mannose receptor",
        r"\bficolin\b", r"collectin",
    ]),
    ("A4", [
        r"heat shock", r"\bhsp\d+\b", r"lysozyme", r"defensin",
        r"bactericidal", r"superoxide dismutase", r"\bcatalase\b",
        r"glutathione peroxidase", r"glutathione s-transferase",
        r"\bcathepsin\b", r"\bferritin\b", r"metallothionein",
        r"\bperoxiredoxin\b", r"thioredoxin",
    ]),
]

IMMUNE_ANY = [re.compile(p, re.I) for _, pats in HOST_CATEGORIES for p in pats]

# Product names that are never useful folding targets.
HOST_EXCLUDE = re.compile(
    r"uncharacterized|hypothetical|\bLOW QUALITY\b|partial|"
    r"ribosomal protein|mitochondrial.{0,12}ribosom|transposon|"
    r"retrovirus-related|reverse transcriptase",
    re.I,
)


# ---------------------------------------------------------------- utilities

def log(msg: str) -> None:
    print(msg, flush=True)


def read_fasta(handle):
    name, buf = None, []
    for line in handle:
        if isinstance(line, bytes):
            line = line.decode()
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(buf)
            name, buf = line[1:], []
        else:
            buf.append(line.strip())
    if name is not None:
        yield name, "".join(buf)


def write_fasta(path: Path, records) -> None:
    with path.open("w") as fh:
        for rid, desc, seq in records:
            fh.write(f">{rid} {desc}\n" if desc else f">{rid}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")


# ------------------------------------------------------- SP / TM prediction

def kd_profile(seq: str, window: int = TM_WINDOW):
    if len(seq) < window:
        return []
    vals = [KD.get(a, 0.0) for a in seq.upper()]
    out, run = [], sum(vals[:window])
    out.append(run / window)
    for i in range(window, len(vals)):
        run += vals[i] - vals[i - window]
        out.append(run / window)
    return out


def predict_tm_segments(seq: str):
    """Hydrophobic-window TM helix caller. Returns [(start, end)] 0-based, end exclusive."""
    prof = kd_profile(seq)
    if not prof:
        return []
    hits = [i for i, v in enumerate(prof) if v >= TM_THRESHOLD]
    if not hits:
        return []
    segs, s, prev = [], hits[0], hits[0]
    for i in hits[1:]:
        if i - prev > 1:
            segs.append((s, prev + TM_WINDOW))
            s = i
        prev = i
    segs.append((s, prev + TM_WINDOW))
    return [(a, min(b, len(seq))) for a, b in segs if (min(b, len(seq)) - a) >= 17]


def predict_signal_peptide(seq: str):
    """von Heijne-style N-terminal signal peptide call.

    Looks for an h-region (hydrophobic SP_WINDOW-mer) beginning in the n-region
    (first ~15 residues), then picks a c-region cleavage site with a small
    residue at -1. Returns the 0-based cleavage index, or None.
    """
    if len(seq) < 30:
        return None
    prof = kd_profile(seq[:SP_MAX_CLEAVAGE + 10], window=SP_WINDOW)
    if not prof:
        return None
    h_start = next((i for i, v in enumerate(prof[:16]) if v >= SP_THRESHOLD), None)
    if h_start is None:
        return None
    h_end = h_start + SP_WINDOW
    while h_end - SP_WINDOW < len(prof) and prof[h_end - SP_WINDOW] >= SP_THRESHOLD - 0.4:
        h_end += 1
        if h_end >= SP_MAX_CLEAVAGE + 5:
            break
    # c-region: small residue at -1, within a few residues of the h-region end.
    for cleave in range(max(h_end, 15), min(len(seq), SP_MAX_CLEAVAGE + 1)):
        if seq[cleave - 1] in "AGSCT":
            return cleave
    return None


def run_external_sptm(method: str, records):
    """Hook for SignalP 6 / DeepTMHMM. Returns None when the tool is unavailable."""
    exe = {"signalp6": "signalp6", "deeptmhmm": "deeptmhmm"}.get(method)
    if not exe or shutil.which(exe) is None:
        return None
    raise SystemExit(
        f"{method} was found on PATH but no parser is wired up yet. "
        f"Re-run with --sptm heuristic, or add a parser for {exe} output."
    )


def annotate_topology(seq: str, method: str):
    sp = predict_signal_peptide(seq)
    body_off = sp or 0
    tms = [(a, b) for a, b in predict_tm_segments(seq) if a >= body_off]
    return {"sp_cleavage": sp, "tm_segments": tms, "sptm_method": method}


def ectodomain(seq: str, topo):
    """Largest soluble extracellular stretch: drop the signal peptide and TM anchors."""
    start = topo["sp_cleavage"] or 0
    tms = topo["tm_segments"]
    if not tms:
        return seq[start:], "sp_trim" if start else "none"
    pieces, cur = [], start
    for a, b in tms:
        if a > cur:
            pieces.append((cur, a))
        cur = max(cur, b)
    if cur < len(seq):
        pieces.append((cur, len(seq)))
    if not pieces:
        return "", "all_tm"
    a, b = max(pieces, key=lambda p: p[1] - p[0])
    return seq[a:b], "ecto_trim"


def mature(seq: str, topo):
    start = topo["sp_cleavage"] or 0
    return seq[start:], ("sp_trim" if start else "none")


# ----------------------------------------------------------------- CD-HIT

def cdhit_collapse(records, identity: float, cdhit_bin: str | None):
    """Collapse to representatives at `identity`. Falls back to exact-dedup + a
    prefix/length heuristic when cd-hit is unavailable (recorded by the caller)."""
    if cdhit_bin:
        tmp = Path(tempfile.mkdtemp(prefix="cdhit_"))
        try:
            fin, fout = tmp / "in.faa", tmp / "out.faa"
            write_fasta(fin, [(r["id"], "", r["seq"]) for r in records])
            word = 5 if identity >= 0.7 else 4
            subprocess.run(
                [cdhit_bin, "-i", str(fin), "-o", str(fout),
                 "-c", str(identity), "-n", str(word), "-M", "4000", "-T", "2", "-d", "0"],
                check=True, capture_output=True,
            )
            keep = {n.split()[0] for n, _ in read_fasta(fout.open())}
            return [r for r in records if r["id"] in keep], "cd-hit"
        except (subprocess.CalledProcessError, OSError) as exc:
            log(f"    cd-hit failed ({exc}); using internal fallback")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)

    seen, kept = set(), []
    for r in sorted(records, key=lambda x: -len(x["seq"])):
        key = (r["seq"][:60], len(r["seq"]) // 20)
        if r["seq"] in seen or key in seen:
            continue
        seen.add(r["seq"])
        seen.add(key)
        kept.append(r)
    return kept, "internal_fallback"


# ------------------------------------------------------------------ inputs

def load_viral():
    fa = PHASE0 / "oshv1_uvar_unique.faa"
    if not fa.exists():
        raise SystemExit(f"Missing {fa}. Run scripts/00_fetch_and_triage.py first.")
    out = []
    for name, seq in read_fasta(fa.open()):
        parts = name.split()
        meta = dict(
            p.split("=", 1) for p in parts[1:] if "=" in p
        )
        out.append({
            "id": parts[0],
            "orf": parts[1] if len(parts) > 1 and "=" not in parts[1] else "",
            "cls": meta.get("class", "uncharacterized"),
            "status": meta.get("status", ""),
            "seq": seq.rstrip("*"),
        })
    return out


def load_host(raw_dir: Path):
    faa = next(raw_dir.glob("*_protein.faa.gz"), None)
    ftb = next(raw_dir.glob("*_feature_table.txt.gz"), None)
    if not faa or not ftb:
        raise SystemExit(
            f"Missing proteome in {raw_dir}. Run slurm/01_stage_boltz_and_dbs.sbatch first."
        )

    # protein accession -> (GeneID, product name, product length)
    acc2gene, acc2name = {}, {}
    with gzip.open(ftb, "rt") as fh:
        hdr = fh.readline().lstrip("#").rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(hdr)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) <= idx["product_accession"]:
                continue
            acc = f[idx["product_accession"]]
            if not acc:
                continue
            acc2gene[acc] = f[idx["GeneID"]]
            acc2name[acc] = f[idx["name"]]

    prots = []
    with gzip.open(faa, "rt") as fh:
        for name, seq in read_fasta(fh):
            acc = name.split()[0]
            desc = name.split(" ", 1)[1] if " " in name else ""
            desc = re.sub(r"\s*\[.*?\]\s*$", "", desc)
            prots.append({
                "id": acc,
                "gene": acc2gene.get(acc, acc),
                "name": acc2name.get(acc) or desc,
                "seq": seq.rstrip("*"),
            })
    return prots


def canonical_per_gene(prots):
    best = {}
    for p in prots:
        cur = best.get(p["gene"])
        if cur is None or len(p["seq"]) > len(cur["seq"]):
            best[p["gene"]] = p
    return list(best.values())


def categorise_host(prots):
    cats = defaultdict(list)
    compiled = [(arm, [re.compile(p, re.I) for p in pats]) for arm, pats in HOST_CATEGORIES]
    for p in prots:
        nm = p["name"] or ""
        if HOST_EXCLUDE.search(nm):
            if not any(rx.search(nm) for rx in IMMUNE_ANY):
                cats["_excluded"].append(p)
                continue
        placed = False
        for arm, pats in compiled:
            if any(rx.search(nm) for rx in pats):
                cats[arm].append(p)
                placed = True
                break
        if not placed:
            if not any(rx.search(nm) for rx in IMMUNE_ANY):
                cats["_nonimmune"].append(p)
    return cats


# ------------------------------------------------------------------- build

def make_chain(cid, species, arm, seq, topo, trim, split="none", source=""):
    return {
        "chain_id": cid, "species": species, "arm": arm, "seq": seq,
        "length_aa": len(seq), "sp_cleavage": topo["sp_cleavage"] if topo else "",
        "n_tm": len(topo["tm_segments"]) if topo else 0,
        "sptm_method": topo["sptm_method"] if topo else "na",
        "trim_method": trim, "split_method": split, "source_protein": source,
    }


def window_split(seq, cap):
    """Split an over-length chain into overlapping windows (no Pfam available)."""
    step = cap - 100
    return [seq[i:i + cap] for i in range(0, len(seq), step) if len(seq[i:i + cap]) >= MIN_CHAIN_AA]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw-dir", default=None,
                    help="directory holding the staged C. gigas proteome")
    ap.add_argument("--sptm", choices=["heuristic", "signalp6", "deeptmhmm"],
                    default="heuristic")
    ap.add_argument("--identity", type=float, default=0.90)
    ap.add_argument("--max-complex", type=int, default=1500)
    ap.add_argument("--shards", type=int, default=16)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    rng = random.Random(args.seed)
    raw_dir = Path(args.raw_dir) if args.raw_dir else \
        REPO / "data" / "raw" / "cgigas_GCF_963853765.1"
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "shards").mkdir(exist_ok=True)

    cdhit_bin = shutil.which("cd-hit")
    log(f"[1/7] cd-hit: {cdhit_bin or 'NOT FOUND (internal fallback)'}")
    log(f"      sp/tm method: {args.sptm}")
    if args.sptm != "heuristic" and run_external_sptm(args.sptm, None) is None:
        raise SystemExit(
            f"--sptm {args.sptm} requested but '{args.sptm}' is not on PATH. "
            f"Install it, or re-run with --sptm heuristic."
        )

    log("[2/7] loading viral ORFs")
    viral = load_viral()
    log(f"      {len(viral)} unique OsHV-1 uVarA ORFs")

    log("[3/7] loading host proteome")
    host_all = load_host(raw_dir)
    log(f"      {len(host_all)} proteins")
    host = canonical_per_gene(host_all)
    log(f"      {len(host)} canonical (longest per GeneID)")

    cats = categorise_host(host)
    for arm in ("A1", "A2", "A3", "A4"):
        log(f"      {arm}: {len(cats[arm])} candidate host proteins")
    log(f"      non-immune pool: {len(cats['_nonimmune'])}")

    log("[4/7] topology + trimming")
    # --- viral chains, split by arm role -----------------------------------
    vtopo = {v["id"]: annotate_topology(v["seq"], args.sptm) for v in viral}

    cls2arm = {
        "membrane_envelope": "A1", "secreted": "A2",
        "iap_bir": "A3", "ring_zinc": "A3", "replication_structural": "A4",
    }
    pools = defaultdict(list)
    for v in viral:
        arm = cls2arm.get(v["cls"])
        t = vtopo[v["id"]]
        if arm is None:  # uncharacterized: route on predicted topology
            arm = "A1" if t["tm_segments"] else ("A2" if t["sp_cleavage"] else "A4")
        pools[arm].append(v)

    viral_chains, host_chains = [], []
    for arm in ("A1", "A2", "A3", "A4"):
        want = ARM_PLAN[arm]["viral"]
        cand = sorted(pools[arm], key=lambda v: -len(v["seq"]))[:want]
        for v in cand:
            t = vtopo[v["id"]]
            seq, trim = ectodomain(v["seq"], t) if arm == "A1" else mature(v["seq"], t)
            if len(seq) < MIN_CHAIN_AA:
                continue
            split = "none"
            if len(seq) > args.max_complex - 200:
                seq, split = window_split(seq, args.max_complex - 200)[0], "window"
            viral_chains.append(
                make_chain(f"{v['id']}|{arm}", "oshv1", arm, seq, t, trim, split, v["id"]))

    # --- host chains --------------------------------------------------------
    collapse_method = None
    for arm in ("A1", "A2", "A3", "A4"):
        want = ARM_PLAN[arm]["host"]
        kept, method = cdhit_collapse(cats[arm], args.identity, cdhit_bin)
        collapse_method = collapse_method or method
        kept = sorted(kept, key=lambda p: -len(p["seq"]))[:want]
        for p in kept:
            t = annotate_topology(p["seq"], args.sptm)
            seq, trim = ectodomain(p["seq"], t) if arm == "A1" else mature(p["seq"], t)
            if len(seq) < MIN_CHAIN_AA:
                continue
            split = "none"
            if len(seq) > args.max_complex - 200:
                seq, split = window_split(seq, args.max_complex - 200)[0], "window"
            host_chains.append(
                make_chain(f"{p['id']}|{arm}", "cgigas", arm, seq, t, trim, split, p["id"]))
    log(f"      host redundancy collapse: {collapse_method}")

    # --- R1 background grid -------------------------------------------------
    r1_host_pool = [p for p in cats["_nonimmune"] if MIN_CHAIN_AA <= len(p["seq"]) <= 900]
    r1_hosts = rng.sample(r1_host_pool, min(ARM_PLAN["R1"]["host"], len(r1_host_pool)))
    r1_virals = rng.sample(viral, min(ARM_PLAN["R1"]["viral"], len(viral)))
    for v in r1_virals:
        t = vtopo[v["id"]]
        seq, trim = mature(v["seq"], t)
        if len(seq) < MIN_CHAIN_AA:
            continue
        if len(seq) > args.max_complex - 200:
            seq, trim = window_split(seq, args.max_complex - 200)[0], "window"
        viral_chains.append(make_chain(f"{v['id']}|R1", "oshv1", "R1", seq, t, trim, "none", v["id"]))
    for p in r1_hosts:
        t = annotate_topology(p["seq"], args.sptm)
        seq, trim = mature(p["seq"], t)
        if len(seq) < MIN_CHAIN_AA:
            continue
        host_chains.append(make_chain(f"{p['id']}|R1", "cgigas", "R1", seq, t, trim, "none", p["id"]))

    log("[5/7] building pairs")
    by_arm_v, by_arm_h = defaultdict(list), defaultdict(list)
    for c in viral_chains:
        by_arm_v[c["arm"]].append(c)
    for c in host_chains:
        by_arm_h[c["arm"]].append(c)

    pairs, dropped = [], 0

    def add(arm, v, h, kind="screen"):
        nonlocal dropped
        total = v["length_aa"] + h["length_aa"]
        if total > args.max_complex:
            dropped += 1
            return
        pairs.append({
            "pair_id": f"{arm}_{len(pairs):06d}",
            "arm": arm, "kind": kind,
            "viral_chain": v["chain_id"], "host_chain": h["chain_id"],
            "viral_len": v["length_aa"], "host_len": h["length_aa"],
            "complex_len": total,
        })

    for arm in ("A1", "A2", "A3", "A4", "R1"):
        for v in by_arm_v[arm]:
            for h in by_arm_h[arm]:
                add(arm, v, h)

    # --- R2: depth/length-matched random, matched to A1-A4 complex lengths ---
    bio_lens = [p["complex_len"] for p in pairs if p["arm"] in ("A1", "A2", "A3", "A4")]
    if bio_lens and by_arm_v["R1"] and by_arm_h["R1"]:
        lo, hi = min(bio_lens), max(bio_lens)
        tries = 0
        while sum(1 for p in pairs if p["arm"] == "R2") < R2_PAIRS and tries < R2_PAIRS * 60:
            tries += 1
            v = rng.choice(by_arm_v["R1"])
            h = rng.choice(by_arm_h["R1"])
            if lo <= v["length_aa"] + h["length_aa"] <= hi:
                add("R2", v, h)

    # --- C: residue-shuffled viral chains from A1-A3 -------------------------
    c_src = [p for p in pairs if p["arm"] in ("A1", "A2", "A3")]
    vmap = {c["chain_id"]: c for c in viral_chains}
    hmap = {c["chain_id"]: c for c in host_chains}
    shuffled = {}
    for p in rng.sample(c_src, min(C_PAIRS, len(c_src))):
        v, h = vmap[p["viral_chain"]], hmap[p["host_chain"]]
        sid = f"{v['chain_id']}|shuf"
        if sid not in shuffled:
            s = list(v["seq"])
            rng.shuffle(s)
            sc = dict(v)
            sc.update({"chain_id": sid, "arm": "C", "seq": "".join(s),
                       "trim_method": "shuffled", "split_method": "none"})
            shuffled[sid] = sc
            viral_chains.append(sc)
        add("C", shuffled[sid], h, kind="control")

    log("[6/7] writing outputs")
    chains = viral_chains + host_chains
    seen, uniq = set(), []
    for c in chains:
        if c["chain_id"] in seen:
            continue
        seen.add(c["chain_id"])
        uniq.append(c)

    write_fasta(OUT / "unique_chains.faa",
                [(c["chain_id"],
                  f"species={c['species']} arm={c['arm']} len={c['length_aa']} "
                  f"trim={c['trim_method']} sptm={c['sptm_method']}",
                  c["seq"]) for c in uniq])

    cols = ["chain_id", "species", "arm", "length_aa", "sp_cleavage", "n_tm",
            "sptm_method", "trim_method", "split_method", "source_protein"]
    with (OUT / "chain_metadata.tsv").open("w") as fh:
        fh.write("\t".join(cols) + "\n")
        for c in uniq:
            fh.write("\t".join(str(c[k]) for k in cols) + "\n")

    pcols = ["pair_id", "arm", "kind", "viral_chain", "host_chain",
             "viral_len", "host_len", "complex_len"]
    with (OUT / "candidate_pairs.tsv").open("w") as fh:
        fh.write("\t".join(pcols) + "\n")
        for p in pairs:
            fh.write("\t".join(str(p[k]) for k in pcols) + "\n")

    screen = [p for p in pairs if p["arm"] != "C"]
    for s in range(args.shards):
        rows = screen[s::args.shards]
        with (OUT / "shards" / f"pairs_shard_{s:02d}.tsv").open("w") as fh:
            fh.write("\t".join(pcols) + "\n")
            for p in rows:
                fh.write("\t".join(str(p[k]) for k in pcols) + "\n")

    counts = defaultdict(int)
    for p in pairs:
        counts[p["arm"]] += 1
    summary = {
        "seed": args.seed,
        "sptm_method": args.sptm,
        "host_collapse_method": collapse_method,
        "identity": args.identity,
        "max_complex_len": args.max_complex,
        "viral_orfs_in": len(viral),
        "host_proteins_in": len(host_all),
        "host_canonical": len(host),
        "unique_chains": len(uniq),
        "pairs_by_arm": dict(sorted(counts.items())),
        "pairs_total": len(pairs),
        "pairs_dropped_over_cap": dropped,
        "shards": args.shards,
        "benchmark_arm_P": "not generated - requires a curated PDB complex list",
    }
    (OUT / "phase1_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    log("[7/7] done")
    log(json.dumps(summary, indent=2))
    if collapse_method != "cd-hit" or args.sptm == "heuristic":
        log("\nNOTE: this run used at least one fallback method "
            "(see sptm_method / host_collapse_method). Record that in phases.yaml.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
