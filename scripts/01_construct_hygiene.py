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
# PLAN.md 2.5: "Split multi-domain giant proteins (>1,000 aa) into annotated
# Pfam/InterPro domains prior to pairing."
SPLIT_THRESHOLD = 1000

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

# Subfamily buckets per arm for family-balanced host selection (avoids giant
# proteins crowding out compact effectors such as caspases, E2s, Bcl-2, C1qDC,
# lectins, lysozymes, and defensins).
HOST_SUBFAMILIES = {
    "A3": [
        ("caspase", [r"\bcaspase\b"]),
        ("bcl2", [r"\bbcl-2\b", r"\bbcl2\b", r"\bbax\b", r"\bbak\b"]),
        ("fadd_apop", [r"\bfadd\b", r"\btradd\b", r"apoptosis", r"apoptotic"]),
        ("iap_bir", [r"inhibitor of apoptosis", r"baculoviral iap", r"\bbir\b"]),
        ("e2_ub", [r"ubiquitin-conjugating enzyme e2"]),
        ("e3_cullin_skp", [r"e3 ubiquitin", r"ubiquitin-protein ligase", r"\bcullin\b", r"\bskp[12]\b"]),
    ],
    "A1": [
        ("tlr", [r"toll-like receptor", r"toll receptor", r"\btlr\d*\b"]),
        ("c1q", [r"c1q", r"complement c1q"]),
        ("lectin", [r"c-type lectin", r"galectin", r"\blectin\b", r"macrophage mannose receptor"]),
        ("integrin", [r"\bintegrin\b"]),
        ("scavenger", [r"scavenger receptor"]),
        ("ficolin_pgrp_comp", [
            r"fibrinogen-related", r"fibrinogen c domain", r"peptidoglycan recognition",
            r"\bpgrp\b", r"gram-negative bacteria-binding", r"\bcd109\b",
            r"complement component", r"\bficolin\b", r"collectin",
        ]),
    ],
    "A2": [
        ("myd88_traf_nfkb", [
            r"myd88", r"\btraf\d?\b", r"inhibitor of nuclear factor kappa",
            r"\bikk\b", r"nuclear factor nf-kappa-b", r"\brelish\b",
        ]),
        ("irf_sting_rigi", [
            r"interferon regulatory factor", r"\birf\d\b", r"stimulator of interferon",
            r"\bsting\b", r"\brig-i\b", r"\bddx58\b", r"\bifih1\b",
            r"melanoma differentiation", r"\btbk1\b", r"\bcgas\b",
        ]),
        ("jak_stat", [r"janus kinase", r"\bjak\d?\b", r"signal transducer and activator", r"\bstat\d\b"]),
        ("antiviral_isg", [
            r"viperin", r"\brsad2\b", r"double-stranded rna-specific adenosine deaminase",
            r"\badar\b", r"2'-5'-oligoadenylate", r"\boas\d?\b",
            r"eukaryotic translation initiation factor 2-alpha kinase", r"interferon-induced",
        ]),
        ("autophagy_rnai", [r"autophagy", r"\batg\d+\b", r"beclin", r"\bdicer\b", r"argonaute"]),
    ],
    "A4": [
        ("hsp", [r"heat shock", r"\bhsp\d+\b"]),
        ("amp", [r"lysozyme", r"defensin", r"bactericidal"]),
        ("antioxidant", [
            r"superoxide dismutase", r"\bcatalase\b", r"glutathione peroxidase",
            r"glutathione s-transferase", r"\bperoxiredoxin\b", r"thioredoxin",
        ]),
        ("cathepsin", [r"\bcathepsin\b"]),
        ("metal_iron", [r"\bferritin\b", r"metallothionein"]),
    ],
}

_COMPILED_SUBFAMILIES = {
    arm: [(bname, [re.compile(p, re.I) for p in pats]) for bname, pats in buckets]
    for arm, buckets in HOST_SUBFAMILIES.items()
}

R2_HOST_TARGET = 120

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
    """Select the likely extracellular stretch using SP/type-I and positive-inside rules.

    - If a signal peptide and a single TM helix are present, take the N-terminal
      region between SP cleavage and the TM helix (classic Type I ectodomain).
    - Otherwise, among non-TM segments >= MIN_CHAIN_AA, apply the positive-inside
      rule (cytosolic loops are enriched in K+R relative to extracellular regions),
      picking the longest segment within +0.03 of the lowest K+R fraction.
    """
    start = topo["sp_cleavage"] or 0
    tms = topo["tm_segments"]
    if not tms:
        return seq[start:], "sp_trim" if start else "none"
    if topo["sp_cleavage"] and len(tms) == 1:
        a, b = start, tms[0][0]
        if b - a >= MIN_CHAIN_AA:
            return seq[a:b], "ecto_sp_type1"
    pieces, cur = [], start
    for a, b in tms:
        if a > cur:
            pieces.append((cur, a))
        cur = max(cur, b)
    if cur < len(seq):
        pieces.append((cur, len(seq)))
    if not pieces:
        return "", "all_tm"
    cand = [p for p in pieces if p[1] - p[0] >= MIN_CHAIN_AA]
    if not cand:
        a, b = max(pieces, key=lambda p: p[1] - p[0])
        return seq[a:b], "ecto_pos_inside"
    def kr_frac(p):
        sub = seq[p[0]:p[1]].upper()
        return (sub.count("K") + sub.count("R")) / len(sub)
    scored = [(kr_frac(p), p[1] - p[0], p) for p in cand]
    min_kr = min(s[0] for s in scored)
    near_min = [s for s in scored if s[0] <= min_kr + 0.03]
    _, _, (a, b) = max(near_min, key=lambda s: s[1])
    return seq[a:b], "ecto_pos_inside"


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


# ----------------------------------------------------------- domain parsing

# Region names that carry no domain information and must not drive a split.
_REGION_JUNK = re.compile(
    r"^(provisional|validated|reviewed|putative conserved domain|"
    r"uncharacteri[sz]ed|hypothetical|region)\b", re.I)


def pfam_domains(seqs, pfam_db, hmmscan, cpus=2, evalue=1e-5):
    """Run hmmscan against Pfam-A and return {id: [(start0, end, name)]}.

    Used for the chains that exceed SPLIT_THRESHOLD. The RefSeq GenPept file
    for this assembly carries essentially no CDD Region features (51,045
    records, 1 Region line), so annotated domains have to be computed.
    """
    if not seqs or not hmmscan or not pfam_db or not Path(pfam_db).exists():
        return {}
    tmp = Path(tempfile.mkdtemp(prefix="pfam_"))
    try:
        fin, tblout = tmp / "in.faa", tmp / "dom.tbl"
        write_fasta(fin, [(k, "", v) for k, v in seqs.items()])
        subprocess.run(
            [hmmscan, "--cpu", str(cpus), "--domE", str(evalue), "--noali",
             "--domtblout", str(tblout), str(pfam_db), str(fin)],
            check=True, capture_output=True,
        )
        out = defaultdict(list)
        for line in tblout.open():
            if line.startswith("#"):
                continue
            f = line.split()
            if len(f) < 23:
                continue
            # domtblout: 0 target(Pfam) 3 query 12 i-Evalue 19 env_from 20 env_to
            try:
                if float(f[12]) > evalue:
                    continue
                out[f[3]].append((int(f[19]) - 1, int(f[20]), f[0]))
            except ValueError:
                continue
        return dict(out)
    except (subprocess.CalledProcessError, OSError) as exc:
        log(f"    hmmscan failed ({exc}); falling back to window split")
        return {}
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


def load_domains(gpff_path: Path):
    """Parse NCBI GenPept Region features into per-accession domain boundaries.

    Returns {accession: [(start0, end, name), ...]} using NCBI's curated
    CDD/Pfam annotations, which is what PLAN.md means by splitting giants on
    annotated Pfam/InterPro domains. Coordinates in the file are 1-based
    inclusive; they are returned 0-based half-open.
    """
    if not gpff_path or not gpff_path.exists():
        return {}
    doms: dict[str, list] = defaultdict(list)
    acc = None
    pending = None           # (start0, end) awaiting its /region_name
    name_buf = None          # accumulating a wrapped /region_name value
    opener = gzip.open if gpff_path.suffix == ".gz" else open

    def flush():
        nonlocal pending, name_buf
        if pending and name_buf:
            nm = name_buf.strip().strip('"')
            nm = nm.split(";")[0].strip()
            if nm and not _REGION_JUNK.match(nm):
                doms[acc].append((pending[0], pending[1], nm))
        pending, name_buf = None, None

    with opener(gpff_path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("VERSION"):
                flush()
                parts = line.split()
                acc = parts[1] if len(parts) > 1 else None
            elif line.startswith("     Region "):
                flush()
                m = re.search(r"(\d+)\.\.(\d+)", line)
                if m and acc:
                    pending = (int(m.group(1)) - 1, int(m.group(2)))
            elif pending is not None and '/region_name="' in line:
                name_buf = line.split('/region_name="', 1)[1].rstrip("\n")
                if name_buf.endswith('"'):
                    flush()
            elif name_buf is not None and line.startswith(" " * 21):
                name_buf += " " + line.strip()
                if name_buf.endswith('"'):
                    flush()
            elif line.startswith("//"):
                flush()
                acc = None
    flush()
    return dict(doms)


def split_on_domains(seq, cap, domains, pad=20):
    """Split an over-length chain on annotated domain boundaries.

    Returns (pieces, method). Each piece is (subsequence, label). Falls back to
    overlapping windows -- keeping ALL of them, not just the first -- when the
    accession has no usable annotation.
    """
    usable = [
        (a, b, nm) for a, b, nm in sorted(domains or [])
        if MIN_CHAIN_AA <= (b - a) <= cap and not (a == 0 and b >= len(seq) - 5)
    ]
    merged = []
    for a, b, nm in usable:
        a2, b2 = max(0, a - pad), min(len(seq), b + pad)
        if merged and a2 <= merged[-1][1] and (b2 - merged[-1][0]) <= cap:
            merged[-1] = (merged[-1][0], max(merged[-1][1], b2),
                          merged[-1][2] + "+" + nm)
        else:
            merged.append((a2, b2, nm))
    if merged:
        pieces = [(seq[a:b], re.sub(r"[^A-Za-z0-9]+", "", nm)[:18] or "dom")
                  for a, b, nm in merged if (b - a) >= MIN_CHAIN_AA]
        if pieces:
            return pieces, "pfam_domain"
    step = max(cap - 100, 100)
    wins = [(seq[i:i + cap], f"w{j + 1}")
            for j, i in enumerate(range(0, len(seq), step))
            if len(seq[i:i + cap]) >= MIN_CHAIN_AA]
    return (wins or [(seq[:cap], "w1")]), "window"


# ------------------------------------------------------------------ inputs

def load_viral():
    fa = PHASE0 / "oshv1_uvar_unique.faa"
    if not fa.exists():
        raise SystemExit(f"Missing {fa}. Run scripts/00_fetch_and_triage.py first.")
    meta_by_id = {}
    tsv = PHASE0 / "oshv1_uvar_orfs.tsv"
    if tsv.exists():
        import csv
        with tsv.open() as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                pid = r.get("protein_id", "")
                if pid:
                    try:
                        pct_id = float(r.get("pct_identity_vs_refseq") or 0.0)
                    except ValueError:
                        pct_id = 0.0
                    meta_by_id[pid] = {
                        "pct_identity_vs_refseq": pct_id,
                        "ref_protein_id": r.get("ref_protein_id", ""),
                        "uvar_status": r.get("uvar_status", ""),
                    }
    out = []
    for name, seq in read_fasta(fa.open()):
        parts = name.split()
        meta = dict(
            p.split("=", 1) for p in parts[1:] if "=" in p
        )
        pid = parts[0]
        tmeta = meta_by_id.get(pid, {})
        out.append({
            "id": pid,
            "orf": parts[1] if len(parts) > 1 and "=" not in parts[1] else "",
            "cls": meta.get("class", "uncharacterized"),
            "status": tmeta.get("uvar_status") or meta.get("status", ""),
            "pct_identity_vs_refseq": tmeta.get("pct_identity_vs_refseq", 100.0),
            "ref_protein_id": tmeta.get("ref_protein_id", ""),
            "seq": seq.rstrip("*"),
        })
    return out


def load_viral_refseq():
    """Load deduplicated OsHV-1 RefSeq (NC_005881.2) proteins keyed by protein_id."""
    fa = PHASE0 / "oshv1_refseq_unique.faa"
    if not fa.exists():
        return {}
    out = {}
    for name, seq in read_fasta(fa.open()):
        parts = name.split()
        out[parts[0]] = {
            "id": parts[0],
            "orf": parts[1] if len(parts) > 1 else "",
            "seq": seq.rstrip("*"),
        }
    return out


def select_balanced_host(kept, arm: str, want: int, rng: random.Random):
    """Round-robin across subfamily buckets, preferring compact/moderate proteins."""
    buckets = defaultdict(list)
    rules = _COMPILED_SUBFAMILIES.get(arm, [])
    for p in kept:
        nm = p.get("name") or ""
        bname = "other"
        for name, pats in rules:
            if any(rx.search(nm) for rx in pats):
                bname = name
                break
        buckets[bname].append(p)

    # Prefer compact/moderate proteins (<= 900 aa first, then closest to 350 aa)
    def pref_key(p):
        ln = len(p["seq"])
        return (0 if ln <= 900 else 1, abs(ln - 350), p["id"])

    order = [b for b, _ in rules if b in buckets] + (["other"] if "other" in buckets else [])
    for b in order:
        buckets[b].sort(key=pref_key)

    selected = []
    idx = {b: 0 for b in order}
    while len(selected) < want:
        progressed = False
        for b in order:
            if len(selected) >= want:
                break
            i = idx[b]
            if i < len(buckets[b]):
                selected.append(buckets[b][i])
                idx[b] = i + 1
                progressed = True
        if not progressed:
            break
    return selected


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


def load_arm_p(path: Path):
    """Load the verified PDB benchmark complexes built by 01c_build_arm_p.py."""
    if not path.exists():
        return []
    try:
        data = json.loads(path.read_text())
    except json.JSONDecodeError:
        return []
    return data.get("complexes", [])


# ------------------------------------------------------------------- build

def make_chain(cid, species, arm, seq, topo, trim, split="none", source=""):
    return {
        "chain_id": cid, "species": species, "arm": arm, "seq": seq,
        "length_aa": len(seq), "sp_cleavage": topo["sp_cleavage"] if topo else "",
        "n_tm": len(topo["tm_segments"]) if topo else 0,
        "sptm_method": topo["sptm_method"] if topo else "na",
        "trim_method": trim, "split_method": split, "source_protein": source,
    }


def emit_pieces(base_id, seq, cap, domains):
    """Yield (chain_id, subsequence, split_method) for one trimmed protein.

    Short chains pass through whole. Over-length chains are split on annotated
    domains where possible, and EVERY resulting piece becomes its own foldable
    chain -- keeping only the first would silently discard C-terminal domains.
    """
    budget = min(SPLIT_THRESHOLD, cap - 200)
    if len(seq) <= budget:
        return [(base_id, seq, "none")]
    pieces, method = split_on_domains(seq, budget, domains)
    out, used = [], set()
    for sub, label in pieces:
        lab, n = label, 1
        while lab in used:
            n += 1
            lab = f"{label}{n}"
        used.add(lab)
        out.append((f"{base_id}:{lab}", sub, method))
    return out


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
    ap.add_argument("--pfam-db", default=os.environ.get("PFAM_DB", ""),
                    help="path to a hmmpress-ed Pfam-A.hmm, for domain splitting")
    ap.add_argument("--cpus", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", 2)))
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
    refseq_viral = load_viral_refseq()
    log(f"      {len(viral)} unique OsHV-1 uVarA ORFs ({len(refseq_viral)} RefSeq alleles loaded)")

    log("[3/7] loading host proteome")
    host_all = load_host(raw_dir)
    log(f"      {len(host_all)} proteins")
    host = canonical_per_gene(host_all)
    log(f"      {len(host)} canonical (longest per GeneID)")

    gpff = next(raw_dir.glob("*_protein.gpff.gz"), None)
    domains = load_domains(gpff)
    if domains:
        log(f"      domain annotations: {len(domains)} accessions, "
            f"{sum(len(v) for v in domains.values())} regions ({gpff.name})")
    else:
        log("      domain annotations: NONE (no *_protein.gpff.gz) -> window split")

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

    # Stage trimmed chains first, then resolve domains for the over-length
    # ones in a single hmmscan, then emit. hmmscan runs on the TRIMMED
    # sequence so domain coordinates need no offset correction.
    staged = []   # (base_id, species, arm, seq, topo, trim, source_id)

    for arm in ("A1", "A2", "A3", "A4"):
        want = ARM_PLAN[arm]["viral"]
        if arm == "A4":
            # Prioritize uVar-unique and most divergent ORFs (not longest).
            # Pair divergent ORFs with their RefSeq allele so A4 can actually
            # test uVar vs RefSeq polymorphism sensitivity.
            def a4_key(v):
                st = v.get("status", "")
                rank = 0 if st == "uvar_unique" else (1 if st == "divergent_uvar" else 2)
                return (rank, float(v.get("pct_identity_vs_refseq", 100.0)), 0 if len(v["seq"]) <= 900 else 1, v["id"])
            # Include all divergent/uVar-unique ORFs from the genome, preferring A4 pool
            a4_pool = sorted(
                pools["A4"] + [v for v in viral if v["status"] in ("uvar_unique", "divergent_uvar") and v not in pools["A4"]],
                key=a4_key,
            )
            seen_a4 = set()
            uvar_cap = max(1, want // 2) if refseq_viral else want
            a4_added = 0
            for v in a4_pool:
                if a4_added >= uvar_cap or v["id"] in seen_a4:
                    continue
                t = vtopo[v["id"]]
                seq, trim = mature(v["seq"], t)
                if len(seq) < MIN_CHAIN_AA:
                    continue
                seen_a4.add(v["id"])
                staged.append((f"{v['id']}|A4", "oshv1", "A4", seq, t, trim, v["id"]))
                a4_added += 1
                ref_id = v.get("ref_protein_id", "")
                if v.get("status") == "divergent_uvar" and ref_id and ref_id in refseq_viral:
                    rv = refseq_viral[ref_id]
                    rt = annotate_topology(rv["seq"], args.sptm)
                    rseq, rtrim = mature(rv["seq"], rt)
                    if len(rseq) >= MIN_CHAIN_AA:
                        staged.append((f"{ref_id}|A4ref", "oshv1", "A4", rseq, rt, rtrim, ref_id))
        else:
            def bio_v_key(v):
                return (0 if v["cls"] != "uncharacterized" else 1, 0 if len(v["seq"]) <= 900 else 1, v["id"])
            for v in sorted(pools[arm], key=bio_v_key)[:want]:
                t = vtopo[v["id"]]
                seq, trim = ectodomain(v["seq"], t) if arm == "A1" else mature(v["seq"], t)
                if len(seq) >= MIN_CHAIN_AA:
                    staged.append((f"{v['id']}|{arm}", "oshv1", arm, seq, t, trim, v["id"]))

    collapse_method = None
    for arm in ("A1", "A2", "A3", "A4"):
        want = ARM_PLAN[arm]["host"]
        kept, method = cdhit_collapse(cats[arm], args.identity, cdhit_bin)
        collapse_method = collapse_method or method
        for p in select_balanced_host(kept, arm, want, rng):
            t = annotate_topology(p["seq"], args.sptm)
            seq, trim = ectodomain(p["seq"], t) if arm == "A1" else mature(p["seq"], t)
            if len(seq) >= MIN_CHAIN_AA:
                staged.append((f"{p['id']}|{arm}", "cgigas", arm, seq, t, trim, p["id"]))
    log(f"      host redundancy collapse: {collapse_method}")

    # R1 background grid
    r1_host_pool = [p for p in cats["_nonimmune"] if MIN_CHAIN_AA <= len(p["seq"]) <= 900]
    r1_hosts = rng.sample(r1_host_pool, min(ARM_PLAN["R1"]["host"], len(r1_host_pool)))
    r1_host_ids = {p["id"] for p in r1_hosts}
    r1_virals = rng.sample(viral, min(ARM_PLAN["R1"]["viral"], len(viral)))
    for v in r1_virals:
        t = vtopo[v["id"]]
        seq, trim = mature(v["seq"], t)
        if len(seq) >= MIN_CHAIN_AA:
            staged.append((f"{v['id']}|R1", "oshv1", "R1", seq, t, trim, v["id"]))
    for p in r1_hosts:
        t = annotate_topology(p["seq"], args.sptm)
        seq, trim = mature(p["seq"], t)
        if len(seq) >= MIN_CHAIN_AA:
            staged.append((f"{p['id']}|R1", "cgigas", "R1", seq, t, trim, p["id"]))

    # R2 independent host pool (disjoint from R1), length-matched to A1-A4 host lengths
    bio_host_lens = sorted(len(sq) for _, sp, am, sq, _, _, _ in staged
                           if sp == "cgigas" and am in ("A1", "A2", "A3", "A4"))
    r2_host_cand = [p for p in cats["_nonimmune"]
                    if p["id"] not in r1_host_ids and MIN_CHAIN_AA <= len(p["seq"]) <= args.max_complex]
    r2_kept, _ = cdhit_collapse(r2_host_cand, args.identity, cdhit_bin)
    if bio_host_lens and r2_kept:
        def qtile(xs, q):
            return xs[min(len(xs) - 1, int(q * len(xs)))]
        edges = [qtile(bio_host_lens, q) for q in (0.0, 0.25, 0.5, 0.75, 1.0)]
        r2_bins = [[] for _ in range(4)]
        for p in r2_kept:
            ln = len(p["seq"])
            for bi in range(4):
                lo_e = edges[bi]
                hi_e = edges[bi + 1] + (1 if bi == 3 else 0)
                if lo_e <= ln < hi_e:
                    r2_bins[bi].append(p)
                    break
        per_bin = max(1, R2_HOST_TARGET // 4)
        r2_hosts = []
        for b in r2_bins:
            rng.shuffle(b)
            r2_hosts.extend(b[:per_bin])
        if len(r2_hosts) < R2_HOST_TARGET:
            picked = {p["id"] for p in r2_hosts}
            rest = [p for p in r2_kept if p["id"] not in picked]
            rng.shuffle(rest)
            r2_hosts.extend(rest[: R2_HOST_TARGET - len(r2_hosts)])
    else:
        r2_hosts = rng.sample(r2_kept, min(R2_HOST_TARGET, len(r2_kept)))
    for p in r2_hosts:
        t = annotate_topology(p["seq"], args.sptm)
        seq, trim = mature(p["seq"], t)
        if len(seq) >= MIN_CHAIN_AA:
            staged.append((f"{p['id']}|R2", "cgigas", "R2", seq, t, trim, p["id"]))

    # Resolve domains for everything above the split threshold.
    oversize = {b: sq for b, _, _, sq, _, _, _ in staged if len(sq) > SPLIT_THRESHOLD}
    dom_by_base = {}
    domain_source = "none"
    if oversize:
        log(f"      {len(oversize)} chains exceed {SPLIT_THRESHOLD} aa; resolving domains")
        hs = shutil.which("hmmscan")
        hits = pfam_domains(oversize, args.pfam_db, hs, cpus=args.cpus)
        if hits:
            dom_by_base, domain_source = hits, "pfam_hmmscan"
            log(f"      hmmscan: domains for {len(hits)}/{len(oversize)} chains")
        else:
            # NCBI GenPept fallback (coordinates are on the untrimmed protein,
            # so only usable when trimming removed nothing).
            gp = {b: domains.get(src) for b, _, _, sq, _, tr, src in staged
                  if len(sq) > SPLIT_THRESHOLD and tr == "none" and domains.get(src)}
            if gp:
                dom_by_base, domain_source = gp, "ncbi_gpff"
            else:
                domain_source = "window_fallback"
                log("      no domain source available; using overlapping windows")

    viral_chains, host_chains = [], []
    for base, species, arm, seq, t, trim, src in staged:
        for cid, sub, split in emit_pieces(base, seq, args.max_complex,
                                           dom_by_base.get(base)):
            ch = make_chain(cid, species, arm, sub, t, trim, split, src)
            (viral_chains if species == "oshv1" else host_chains).append(ch)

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

    # --- R2: independent host pool x A1-A4 viral chains, length-matched -----
    # Uses an independent non-immune host pool (disjoint from R1) and samples
    # viral chains from A1-A4 proportionally so R2 matches both the viral
    # MSA-depth distribution and the complex-length quartile distribution of
    # A1-A4, without replacement and without overlapping R1.
    bio_pairs = [p for p in pairs if p["arm"] in ("A1", "A2", "A3", "A4")]
    bio_v_chains = [c for am in ("A1", "A2", "A3", "A4") for c in by_arm_v[am]]
    r1_keys = {(p["viral_chain"], p["host_chain"]) for p in pairs if p["arm"] == "R1"}
    r1_src_keys = {(p["viral_chain"].split("|", 1)[0], p["host_chain"].split("|", 1)[0])
                   for p in pairs if p["arm"] == "R1"}
    if bio_pairs and bio_v_chains and by_arm_h["R2"]:
        bio_lens = sorted(p["complex_len"] for p in bio_pairs)
        def qtile(xs, q):
            return xs[min(len(xs) - 1, int(q * len(xs)))]
        edges = [qtile(bio_lens, q) for q in (0.0, 0.25, 0.5, 0.75, 1.0)]
        bin_target = R2_PAIRS // 4
        bin_counts = [0, 0, 0, 0]
        # Build pair pool grouped by complex-length quartile
        cand_bins = [[], [], [], []]
        v_used = list({c["chain_id"]: c for c in bio_v_chains}.values())
        for v in v_used:
            v_src = v["chain_id"].split("|", 1)[0]
            for h in by_arm_h["R2"]:
                h_src = h["chain_id"].split("|", 1)[0]
                tot = v["length_aa"] + h["length_aa"]
                if tot > args.max_complex:
                    continue
                if (v["chain_id"], h["chain_id"]) in r1_keys or (v_src, h_src) in r1_src_keys:
                    continue
                for bi in range(4):
                    lo_e = edges[bi]
                    hi_e = edges[bi + 1] + (1 if bi == 3 else 0)
                    if lo_e <= tot < hi_e:
                        cand_bins[bi].append((v, h))
                        break
        used_r2 = set()
        for bi in range(4):
            rng.shuffle(cand_bins[bi])
            for v, h in cand_bins[bi]:
                if bin_counts[bi] >= bin_target:
                    break
                key = (v["chain_id"], h["chain_id"])
                if key in used_r2:
                    continue
                used_r2.add(key)
                add("R2", v, h)
                bin_counts[bi] += 1
        # Top up if any quartile had fewer available pairs
        if len(used_r2) < R2_PAIRS:
            leftover = [vh for b in cand_bins for vh in b if (vh[0]["chain_id"], vh[1]["chain_id"]) not in used_r2]
            rng.shuffle(leftover)
            for v, h in leftover:
                if len(used_r2) >= R2_PAIRS:
                    break
                used_r2.add((v["chain_id"], h["chain_id"]))
                add("R2", v, h)

    # --- P: positive PDB benchmarks -----------------------------------------
    p_complexes = load_arm_p(OUT / "arm_p_benchmarks.json")
    p_kept = 0
    for cx in p_complexes:
        c0, c1 = cx["chains"][0], cx["chains"][1]
        if len(c0["seq"]) + len(c1["seq"]) > args.max_complex:
            continue
        ids = []
        for side, ch in (("1", c0), ("2", c1)):
            cid = f"{cx['pdb_id']}_{ch['entity_id']}|P"
            chain = make_chain(cid, "pdb_benchmark", "P", ch["seq"], None,
                               "pdb_asis", "none", cx["pdb_id"])
            (viral_chains if side == "1" else host_chains).append(chain)
            ids.append(chain)
        add("P", ids[0], ids[1], kind="benchmark")
        p_kept += 1
    log(f"      arm P: {p_kept}/{len(p_complexes)} benchmark complexes")

    # --- C: residue-shuffled viral chains from A1-A3 -------------------------
    c_src = [p for p in pairs if p["arm"] in ("A1", "A2", "A3")]
    # (arm P is excluded: shuffling a benchmark would destroy the positive)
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
            sc.update({"chain_id": sid, "species": "oshv1_shuffled", "arm": "C", "seq": "".join(s),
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

    # Phase 3 folds the benchmarks (P) and shuffled controls (C);
    # the Phase 4 shards carry the discovery screen only.
    screen = [p for p in pairs if p["arm"] not in ("C", "P")]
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
        "domain_source": domain_source,
        "split_threshold_aa": SPLIT_THRESHOLD,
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
        "benchmark_arm_P": (f"{p_kept} verified RCSB complexes"
                            if p_kept else
                            "not generated - run scripts/01c_build_arm_p.py"),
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
