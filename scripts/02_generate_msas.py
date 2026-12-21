#!/usr/bin/env python3
"""Phase 2: per-chain MSAs + Malacoherpesviridae augmentation + depth audit.

For every chain in results/phase1_constructs/unique_chains.faa this:
  1. fetches an MSA from the ColabFold MMseqs2 server (UniRef + environmental),
  2. for OsHV-1 chains, prepends homologs from a multi-isolate
     Malacoherpesviridae protein set (OsHV-1 RefSeq, uVarA, MG561751.2,
     OM811578.1, and abalone herpesvirus NC_018874.1), and
  3. logs depth per chain to results/phase2_msas/msa_depth.tsv.

Step 2 matters because PLAN.md section 2.3 identifies shallow viral MSAs as
the main confounder for this campaign: Malacoherpesviridae are taxonomically
isolated, so many OsHV-1 ORFs have almost no public homologs and would
otherwise be scored against a far thinner alignment than their host partners.

Resumable: a chain whose .a3m already exists is skipped, so the job can be
requeued after a walltime or network failure without losing work.
"""

from __future__ import annotations

import argparse
import importlib.util
import io
import json
import os
import random
import re
import sys
import tarfile
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
CHAINS = REPO / "results" / "phase1_constructs" / "unique_chains.faa"
OUTDIR = REPO / "results" / "phase2_msas"

CF_API = "https://api.colabfold.com"
UA = "project-oshv-ppi/1.0"

# Malacoherpesviridae isolates for viral MSA augmentation (PLAN.md 2.3).
# Every accession verified against NCBI esummary before use.
MALACO = {
    "NC_005881.2": "OsHV-1 RefSeq",
    "KY242785.1": "OsHV-1 uVar variant A",
    "MG561751.2": "OsHV-1 isolate (MG561751)",
    "OM811578.1": "OsHV-1 isolate Br_ind4",
    "NC_018874.1": "Abalone herpesvirus Victoria/AUS/2009",
}

DEPTH_BINS = [(0, 50, "lt50"), (50, 500, "50_500"), (500, 10 ** 9, "ge500")]


def log(m):
    print(m, flush=True)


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


# ------------------------------------------------- Malacoherpesviridae set

def phase0_module():
    spec = importlib.util.spec_from_file_location(
        "p0", REPO / "scripts" / "00_fetch_and_triage.py")
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def build_malaco_db(cache_dir: Path) -> list[tuple[str, str]]:
    """Fetch CDS translations for each isolate; returns [(label, seq)]."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    out_fa = cache_dir / "malacoherpesviridae_proteins.faa"
    if out_fa.exists():
        return [(n, s) for n, s in read_fasta(out_fa.open())]

    p0 = phase0_module()
    recs = []
    for acc, label in MALACO.items():
        gb = cache_dir / f"{acc}.gb"
        url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
               f"?db=nuccore&id={acc}&rettype=gb&retmode=text")
        try:
            text = p0.fetch_text(url, gb)
        except Exception as exc:                       # noqa: BLE001
            log(f"    WARNING: could not fetch {acc}: {exc}")
            continue
        cds = p0.parse_genbank_cds(text, acc)
        for c in cds:
            seq = (c.get("seq") or "").rstrip("*")
            if len(seq) >= 40:
                recs.append((f"{acc}_{c.get('protein_id') or c.get('orf_label')}", seq))
        log(f"    {acc} ({label}): {len(cds)} CDS")
        time.sleep(0.5)

    seen, uniq = set(), []
    for n, s in recs:
        if s not in seen:
            seen.add(s)
            uniq.append((n, s))
    with out_fa.open("w") as fh:
        for n, s in uniq:
            fh.write(f">{n}\n{s}\n")
    log(f"    Malacoherpesviridae protein set: {len(uniq)} unique sequences")
    return uniq


def nw_align(a: str, b: str, gap: int = -6):
    """Needleman-Wunsch with a linear gap penalty and a BLOSUM-free score.

    Only used to place a handful of close Malacoherpesviridae homologs onto
    each viral query, where identity is typically >95%, so a simple
    match/mismatch score is sufficient and keeps this dependency-free.
    """
    n, m = len(a), len(b)
    prev = [gap * j for j in range(m + 1)]
    ptr = [[0] * (m + 1) for _ in range(n + 1)]
    for j in range(m + 1):
        ptr[0][j] = 1
    for i in range(1, n + 1):
        cur = [gap * i] + [0] * m
        ptr[i][0] = 2
        ai = a[i - 1]
        for j in range(1, m + 1):
            diag = prev[j - 1] + (4 if ai == b[j - 1] else -2)
            up = prev[j] + gap
            left = cur[j - 1] + gap
            best = diag
            p = 0
            if up > best:
                best, p = up, 2
            if left > best:
                best, p = left, 1
            cur[j] = best
            ptr[i][j] = p
        prev = cur
    i, j, A, B = n, m, [], []
    while i > 0 or j > 0:
        p = ptr[i][j]
        if p == 0 and i > 0 and j > 0:
            A.append(a[i - 1]); B.append(b[j - 1]); i -= 1; j -= 1
        elif p == 2 and i > 0:
            A.append(a[i - 1]); B.append("-"); i -= 1
        else:
            A.append("-"); B.append(b[j - 1]); j -= 1
    return "".join(reversed(A)), "".join(reversed(B))


def to_a3m_row(query: str, hit: str) -> str:
    """Convert a pairwise alignment into one a3m row against the query."""
    qa, ha = nw_align(query, hit)
    out = []
    for qc, hc in zip(qa, ha):
        if qc == "-":
            if hc != "-":
                out.append(hc.lower())      # insertion relative to query
        else:
            out.append(hc if hc != "-" else "-")
    return "".join(out)


def kmer_overlap(a: str, b: str, k: int = 4) -> float:
    if len(a) < k or len(b) < k:
        return 0.0
    sa = {a[i : i + k] for i in range(len(a) - k + 1)}
    sb = {b[i : i + k] for i in range(len(b) - k + 1)}
    return len(sa & sb) / max(1, min(len(sa), len(sb)))


def augment_viral(chain_seq: str, malaco, max_add: int = 40, min_id: float = 0.35,
                  existing_seqs: set[str] | None = None):
    """Add verified Malacoherpesviridae homologs as extra a3m rows.

    Uses length-ratio and 4-mer prefilters, a strict identity and gap cutoff,
    and a deterministic shuffle control for borderline identities (0.35-0.55)
    so unrelated proteins of similar length are never injected into viral MSAs.
    """
    rows = []
    seen = set(existing_seqs) if existing_seqs else set()
    qlen = len(chain_seq)
    if qlen < 40:
        return []
    for name, seq in malaco:
        if seq == chain_seq or seq in seen:
            continue
        slen = len(seq)
        if slen < 40:
            continue
        if min(slen, qlen) / max(slen, qlen) < 0.50:
            continue
        if kmer_overlap(chain_seq, seq, k=4) < 0.05:
            continue
        row = to_a3m_row(chain_seq, seq)
        aligned_no_ins = re.sub(r"[a-z]", "", row)
        if aligned_no_ins in seen:
            continue
        gap_frac = aligned_no_ins.count("-") / max(1, qlen)
        if gap_frac > 0.40:
            continue
        ident = sum(1 for q, h in zip(chain_seq, aligned_no_ins) if q == h) / max(1, qlen)
        if ident < min_id:
            continue
        if ident < 0.55:
            shuf_list = list(seq)
            random.Random(0).shuffle(shuf_list)
            shuf_row = re.sub(r"[a-z]", "", to_a3m_row(chain_seq, "".join(shuf_list)))
            shuf_ident = sum(1 for q, h in zip(chain_seq, shuf_row) if q == h) / max(1, qlen)
            if ident - shuf_ident < 0.15:
                continue
        seen.add(seq)
        seen.add(aligned_no_ins)
        rows.append((ident, name, row))
    rows.sort(reverse=True)
    return [(n, r) for _, n, r in rows[:max_add]]


# ------------------------------------------------------- ColabFold client

# The public ColabFold MSA server is a free shared resource. A 429 is it
# asking us to slow down, so it gets a real backoff rather than the flat
# retry a transient error gets: honour Retry-After when sent, otherwise
# double from RL_BASE. Treating a rate limit as an ordinary failure means
# every remaining chain walks into the same wall and the run ends with a
# pile of empty alignments it never had to lose.
RL_BASE = 30.0
RL_CAP = 900.0
RL_TRIES = 6


class RateLimited(Exception):
    """The server asked us to back off and kept asking."""


def _retry_after(err) -> float | None:
    v = err.headers.get("Retry-After") if getattr(err, "headers", None) else None
    if not v:
        return None
    try:
        return max(0.0, float(v.strip()))
    except (TypeError, ValueError):
        pass
    try:                                   # HTTP-date form
        from email.utils import parsedate_to_datetime
        import datetime as _dt
        when = parsedate_to_datetime(v)
        if when is None:
            return None
        if when.tzinfo is None:
            when = when.replace(tzinfo=_dt.timezone.utc)
        return max(0.0, (when - _dt.datetime.now(_dt.timezone.utc)).total_seconds())
    except Exception:                                   # noqa: BLE001
        return None


def cf_open(req, timeout):
    """urlopen with 429-aware backoff. Raises RateLimited when it persists."""
    wait = RL_BASE
    for attempt in range(1, RL_TRIES + 1):
        try:
            return urllib.request.urlopen(req, timeout=timeout)
        except urllib.error.HTTPError as err:
            if err.code not in (429, 503):
                raise
            if attempt == RL_TRIES:
                raise RateLimited(f"HTTP {err.code} after {RL_TRIES} attempts")
            nap = _retry_after(err)
            # Floor it: a server sending Retry-After: 0 would otherwise
            # turn the backoff into a busy loop against the thing that
            # just asked us to stop.
            nap = max(1.0, min(RL_CAP, nap if nap is not None else wait))
            log(f"      HTTP {err.code}; backing off {nap:.0f}s "
                f"(attempt {attempt}/{RL_TRIES})")
            time.sleep(nap)
            wait = min(RL_CAP, wait * 2)
    raise RateLimited("exhausted retries")


def cf_submit(seq: str, mode: str) -> str | None:
    data = urllib.parse.urlencode({"q": f">query\n{seq}\n", "mode": mode}).encode()
    req = urllib.request.Request(f"{CF_API}/ticket/msa", data=data,
                                 headers={"User-Agent": UA})
    with cf_open(req, 120) as fh:
        return json.load(fh).get("id")


def cf_wait(tid: str, poll: int, timeout_s: int) -> str:
    waited = 0
    while waited < timeout_s:
        time.sleep(poll)
        waited += poll
        req = urllib.request.Request(f"{CF_API}/ticket/{tid}",
                                     headers={"User-Agent": UA})
        try:
            st = json.load(cf_open(req, 60)).get("status")
        except RateLimited:
            raise
        except Exception:                               # noqa: BLE001
            continue
        if st in ("COMPLETE", "ERROR"):
            return st
    return "TIMEOUT"


def cf_download(tid: str) -> list[str]:
    req = urllib.request.Request(f"{CF_API}/result/download/{tid}",
                                 headers={"User-Agent": UA})
    blob = cf_open(req, 300).read()
    a3ms = []
    with tarfile.open(fileobj=io.BytesIO(blob), mode="r:gz") as tf:
        for mem in tf.getmembers():
            if mem.name.endswith(".a3m"):
                f = tf.extractfile(mem)
                if f:
                    a3ms.append(f.read().decode(errors="replace"))
    return a3ms


def merge_a3m(blocks, query_id, query_seq):
    """Merge ColabFold a3m blocks, dropping duplicate and null rows."""
    out, seen = [f">{query_id}", query_seq], {query_seq}
    for blk in blocks:
        name = None
        for line in blk.splitlines():
            if line.startswith("#"):
                continue
            if line.startswith(">"):
                name = line
            elif name is not None and line.strip():
                if line not in seen:
                    seen.add(line)
                    out.append(name)
                    out.append(line)
                name = None
    return out


def stratum(d):
    for lo, hi, label in DEPTH_BINS:
        if lo <= d < hi:
            return label
    return "ge500"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--msa-dir", default=os.environ.get("MSA_DIR", ""))
    ap.add_argument("--mode", default="env", choices=["env", "all"])
    ap.add_argument("--poll", type=int, default=5)
    ap.add_argument("--timeout", type=int, default=900)
    ap.add_argument("--rl-abort", type=int, default=5,
                    help="stop after this many consecutive rate limits")
    ap.add_argument("--delay", type=float, default=1.0,
                    help="pause between submissions; the MSA server is a shared "
                         "free resource, so do not drive this to zero")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--no-augment", action="store_true")
    ap.add_argument("--reaugment-viral", action="store_true",
                    help="strip old >malaco| rows from cached viral .a3m files and re-run strict augmentation")
    args = ap.parse_args()

    if not CHAINS.exists():
        raise SystemExit(f"Missing {CHAINS}. Run Phase 1b first.")
    msa_dir = Path(args.msa_dir) if args.msa_dir else OUTDIR / "a3m"
    msa_dir.mkdir(parents=True, exist_ok=True)
    OUTDIR.mkdir(parents=True, exist_ok=True)

    chains = []
    for name, seq in read_fasta(CHAINS.open()):
        parts = name.split()
        meta = dict(p.split("=", 1) for p in parts[1:] if "=" in p)
        chains.append({"id": parts[0], "seq": seq,
                       "species": meta.get("species", "?"),
                       "arm": meta.get("arm", "?")})
    if args.limit:
        chains = chains[:args.limit]
    log(f"[1/3] {len(chains)} chains to process")

    malaco = []
    if not args.no_augment:
        log("[2/3] building Malacoherpesviridae augmentation set")
        malaco = build_malaco_db(REPO / "data" / "raw" / "malacoherpes")

    log("[3/3] fetching MSAs (resumable)")
    rows, done, failed, skipped = [], 0, 0, 0
    t0 = time.time()
    consecutive_rl, aborted_rl = 0, False
    for i, c in enumerate(chains, 1):
        safe = re.sub(r"[^A-Za-z0-9_.:-]", "_", c["id"])
        path = msa_dir / f"{safe}.a3m"
        is_shuffled = (c["arm"] == "C" or "|shuf" in c["id"]
                       or c["species"] == "oshv1_shuffled")
        if is_shuffled:
            # Shuffled controls are folded with msa: empty; write a query-only
            # .a3m (depth 1) without querying ColabFold or augmenting.
            if not path.exists() or path.stat().st_size == 0 or args.reaugment_viral:
                path.write_text(f">{c['id']}\n{c['seq']}\n")
                done += 1
            else:
                skipped += 1
        elif path.exists() and path.stat().st_size > 0:
            if args.reaugment_viral and malaco and c["species"] == "oshv1":
                kept_lines, seen_seqs = [], set()
                cur_hdr = None
                for ln in path.read_text().splitlines():
                    if ln.startswith(">"):
                        cur_hdr = ln
                    elif cur_hdr is not None and ln.strip():
                        if not cur_hdr.startswith(">malaco|"):
                            kept_lines.extend([cur_hdr, ln.strip()])
                            seen_seqs.add(ln.strip())
                        cur_hdr = None
                for nm, row in augment_viral(c["seq"], malaco, existing_seqs=seen_seqs):
                    kept_lines.extend([f">malaco|{nm}", row])
                path.write_text("\n".join(kept_lines) + "\n")
                done += 1
            else:
                skipped += 1
        else:
            try:
                tid = cf_submit(c["seq"], args.mode)
                if not tid:
                    raise RuntimeError("no ticket id")
                st = cf_wait(tid, args.poll, args.timeout)
                if st != "COMPLETE":
                    raise RuntimeError(f"ticket {st}")
                blocks = cf_download(tid)
                lines = merge_a3m(blocks, c["id"], c["seq"])
                if malaco and c["species"] == "oshv1":
                    existing = {ln for ln in lines if not ln.startswith(">")}
                    for nm, row in augment_viral(c["seq"], malaco, existing_seqs=existing):
                        lines += [f">malaco|{nm}", row]
                path.write_text("\n".join(lines) + "\n")
                done += 1
            except RateLimited as exc:
                failed += 1
                consecutive_rl += 1
                log(f"    [{i}/{len(chains)}] {c['id']}: RATE-LIMITED {exc}")
                if consecutive_rl >= args.rl_abort:
                    # Persistent 429s mean a quota, not congestion. Pressing
                    # on would fail every remaining chain and teach us
                    # nothing; stopping leaves them for a later resume,
                    # which costs only the queue wait.
                    log(f"    {consecutive_rl} consecutive rate limits: "
                        f"stopping so the rest can be resumed later. "
                        f"{len(chains) - i} chains not attempted.")
                    aborted_rl = True
                    break
                time.sleep(min(RL_CAP, RL_BASE * (2 ** consecutive_rl)))
                continue
            except Exception as exc:                    # noqa: BLE001
                failed += 1
                log(f"    [{i}/{len(chains)}] {c['id']}: FAILED {exc!r:.90}")
                time.sleep(args.delay * 3)
                continue
            consecutive_rl = 0
            time.sleep(args.delay)

        depth = sum(1 for ln in path.open() if ln.startswith(">"))
        rows.append({
            "chain_id": c["id"], "species": c["species"], "arm_set": c["arm"],
            "length_aa": len(c["seq"]), "msa_depth": depth,
            "depth_stratum": stratum(depth), "a3m_path": str(path),
        })
        if i % 25 == 0 or i == len(chains):
            el = time.time() - t0
            log(f"    [{i}/{len(chains)}] new={done} cached={skipped} "
                f"failed={failed} elapsed={el/60:.1f}m")

    cols = ["chain_id", "species", "arm_set", "length_aa", "msa_depth",
            "depth_stratum", "a3m_path"]
    tsv = OUTDIR / "msa_depth.tsv"
    with tsv.open("w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[k]) for k in cols) + "\n")

    by_stratum, by_species = {}, {}
    for r in rows:
        by_stratum[r["depth_stratum"]] = by_stratum.get(r["depth_stratum"], 0) + 1
        by_species.setdefault(r["species"], []).append(r["msa_depth"])
    summary = {
        "chains_total": len(chains), "msas_written": len(rows),
        "new": done, "cached": skipped, "failed": failed,
        # A run stopped by the rate limiter is incomplete, not finished:
        # say so, or a later reader sees only a short chain count.
        "aborted_rate_limited": aborted_rl,
        "complete": (not aborted_rl) and (len(rows) >= len(chains)),
        "mode": args.mode, "viral_augmented": bool(malaco),
        "malaco_sequences": len(malaco),
        "depth_strata": by_stratum,
        "median_depth_by_species": {
            k: sorted(v)[len(v) // 2] for k, v in by_species.items() if v},
    }
    (OUTDIR / "phase2_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    log(json.dumps(summary, indent=2))
    log(f"wrote {tsv}")
    return 1 if failed and not rows else 0


if __name__ == "__main__":
    sys.exit(main())
