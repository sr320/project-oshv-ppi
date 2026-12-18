#!/usr/bin/env python3
"""Build arm P: positive structural benchmarks for Phase 3 calibration.

PLAN.md sizes arm P at ~35 PDB viral-host, BIR-caspase, RING-E2 and
PRR-ligand complexes. Rather than hard-coding accessions from memory, this
DISCOVERS candidates through the RCSB search API and then VERIFIES each one
against the data API, keeping only entries that really are two-protein
hetero-complexes within the campaign's length budget. Every retained entry
carries the query that found it, so the set is auditable.

Writes results/phase1_constructs/arm_p_benchmarks.json, which
scripts/01_construct_hygiene.py folds into the main manifests as arm P.

Needs outbound access to rcsb.org (available on the Tillicum login node).
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
OUT = REPO / "results" / "phase1_constructs"

SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
DATA = "https://data.rcsb.org/rest/v1/core"
UA = "project-oshv-ppi/1.0"

# Antibody-derived binders are a different interaction class from the
# virus-host and domain-domain contacts this campaign screens: their
# interfaces are CDR-loop driven, so a positive set padded with them would
# calibrate the ipSAE / interface-pLDDT thresholds against the wrong physics.
ANTIBODY = re.compile(
    r"nanobody|\bnb[\s_-]?\d|sybody|\bsb\d+\b|single[- ]chain variable|"
    r"\bscfv\b|\bfab\b|\bvhh\b|antibody|immunoglobulin|"
    r"heavy chain variable|light chain variable|\bigg\b", re.I)

# Category -> structured RCSB queries. Pfam-domain and taxonomy predicates
# are used instead of full-text, which matched any entry merely MENTIONING a
# term and pulled in PI3K subunits and hemagglutinin HA1/HA2 under
# "Toll-like receptor ectodomain complex".
def _pfam(pf):
    return {"type": "terminal", "service": "text", "parameters": {
        "attribute": "rcsb_polymer_entity_annotation.annotation_id",
        "operator": "exact_match", "value": pf}}


def _lineage(name):
    return {"type": "terminal", "service": "text", "parameters": {
        "attribute": "rcsb_entity_source_organism.taxonomy_lineage.name",
        "operator": "exact_match", "value": name}}


CATEGORIES = {
    # BIR / IAP complexes -- the direct analogue of OsHV-1 ORF42/87/99/106.
    "bir_caspase": {"queries": [("Pfam PF00653 BIR", _pfam("PF00653"), "PF00653")],
                    "require": "one_sided_pfam"},
    # E2 ubiquitin-conjugating enzyme complexes -- analogue of the viral
    # RING-finger E3s in arm A3.
    "ring_e2": {"queries": [("Pfam PF00179 UBC", _pfam("PF00179"), "PF00179")],
                "require": "one_sided_pfam"},
    # Pattern-recognition / innate-immune receptor folds, matching the host
    # side of arm A1.
    "prr_ligand": {"queries": [
        ("Pfam PF00059 Lectin_C", _pfam("PF00059"), "PF00059"),
        ("Pfam PF01582 TIR", _pfam("PF01582"), "PF01582"),
        ("Pfam PF00386 C1q", _pfam("PF00386"), "PF00386"),
        ("Pfam PF00147 Fibrinogen_C", _pfam("PF00147"), "PF00147"),
    ], "require": "one_sided_pfam"},
    # Genuine virus x host complexes: entry touches a viral lineage, and the
    # two entities are verified to be one viral and one non-viral.
    "viral_host": {"queries": [
        ("taxonomy Viruses + Eukaryota",
         {"type": "group", "logical_operator": "and",
          "nodes": [_lineage("Viruses"), _lineage("Eukaryota")]}),
    ], "require": "cross_kingdom"},
}


def post(url, payload, retries=4):
    body = json.dumps(payload).encode()
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                url, data=body,
                headers={"Content-Type": "application/json", "User-Agent": UA})
            with urllib.request.urlopen(req, timeout=60) as fh:
                return json.load(fh)
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as exc:
            if attempt == retries - 1:
                print(f"    search failed: {exc}", file=sys.stderr)
                return {}
            time.sleep(2 * (attempt + 1))
    return {}


def get(url, retries=4):
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": UA})
            with urllib.request.urlopen(req, timeout=60) as fh:
                return json.load(fh)
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                return {}
            if attempt == retries - 1:
                return {}
            time.sleep(2 * (attempt + 1))
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError):
            if attempt == retries - 1:
                return {}
            time.sleep(2 * (attempt + 1))
    return {}


def search_entries(node, rows=25):
    """Entries with exactly two distinct protein entities, experimental only."""
    q = {
        "query": {"type": "group", "logical_operator": "and", "nodes": [
            node,
            {"type": "terminal", "service": "text", "parameters": {
                "attribute": "rcsb_entry_info.polymer_entity_count_protein",
                "operator": "equals", "value": 2}},
            {"type": "terminal", "service": "text", "parameters": {
                "attribute": "rcsb_entry_info.selected_polymer_entity_types",
                "operator": "exact_match", "value": "Protein (only)"}},
        ]},
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": rows},
                            "results_content_type": ["experimental"]},
    }
    return [h["identifier"] for h in post(SEARCH, q).get("result_set", [])]


def identity(a, b):
    """Cheap identity proxy on equal-length prefix, to reject homodimers."""
    n = min(len(a), len(b))
    if n == 0:
        return 0.0
    same = sum(1 for i in range(n) if a[i] == b[i])
    return same / n


def fetch_complex(pdb_id, min_aa, max_chain, max_complex):
    entry = get(f"{DATA}/entry/{pdb_id}")
    if not entry:
        return None
    eids = entry.get("rcsb_entry_container_identifiers", {}).get("polymer_entity_ids", [])
    if len(eids) != 2:
        return None
    title = (entry.get("struct", {}) or {}).get("title", "")
    chains = []
    for eid in eids:
        ent = get(f"{DATA}/polymer_entity/{pdb_id}/{eid}")
        if not ent:
            return None
        poly = ent.get("entity_poly", {}) or {}
        seq = (poly.get("pdbx_seq_one_letter_code_can") or "").replace("\n", "").upper()
        seq = re.sub(r"[^A-Z]", "", seq)
        if poly.get("rcsb_entity_polymer_type") not in (None, "Protein"):
            return None
        name = ((ent.get("rcsb_polymer_entity", {}) or {}).get("pdbx_description")
                or f"entity{eid}")
        pfams = {a.get("annotation_id") for a in (ent.get("rcsb_polymer_entity_annotation") or [])
                 if (a.get("type") or "").lower() == "pfam"}
        srcs = ent.get("rcsb_entity_source_organism") or []
        organism = (srcs[0].get("ncbi_scientific_name") if srcs else "") or ""
        lineage = []
        for sdict in srcs:
            lineage += [x.get("name", "") for x in (sdict.get("taxonomy_lineage") or [])]
        is_viral = any(x == "Viruses" for x in lineage)
        if not (min_aa <= len(seq) <= max_chain):
            return None
        chains.append({"entity_id": eid, "name": name, "seq": seq,
                       "organism": organism, "is_viral": is_viral,
                       "pfam": sorted(x for x in pfams if x)})
    if len(chains) != 2:
        return None
    if chains[0]["seq"] + chains[1]["seq"] == "" :
        return None
    if len(chains[0]["seq"]) + len(chains[1]["seq"]) > max_complex:
        return None
    if identity(chains[0]["seq"], chains[1]["seq"]) > 0.9:
        return None            # effectively a homodimer
    if any(ANTIBODY.search(c["name"]) for c in chains):
        return None            # antibody/nanobody binder, wrong interface class
    return {"pdb_id": pdb_id, "title": title, "chains": chains}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", type=int, default=35)
    ap.add_argument("--min-aa", type=int, default=50)
    ap.add_argument("--max-chain", type=int, default=1200)
    ap.add_argument("--max-complex", type=int, default=1500)
    ap.add_argument("--rows", type=int, default=60)
    args = ap.parse_args()

    OUT.mkdir(parents=True, exist_ok=True)
    per_cat = max(1, args.target // len(CATEGORIES))

    kept, seen, sigs = [], set(), set()
    for cat, spec in CATEGORIES.items():
        got = 0
        print(f"[{cat}] target {per_cat}")
        for qspec in spec["queries"]:
            qtext, node = qspec[0], qspec[1]
            qpfam = qspec[2] if len(qspec) > 2 else None
            if got >= per_cat:
                break
            ids = search_entries(node, rows=args.rows)
            # RCSB returns score/accession-ordered hits, so recent depositions
            # of one complex sit adjacent. Walk the list with a deterministic
            # stride to sample across it instead of taking a leading run.
            if len(ids) > per_cat * 2:
                stride = max(1, len(ids) // (per_cat * 3))
                ids = [ids[i] for i in range(0, len(ids), stride)] + ids
            print(f"    query {qtext}: {len(ids)} entries")
            for pid in ids:
                if got >= per_cat or pid in seen:
                    continue
                seen.add(pid)
                rec = fetch_complex(pid, args.min_aa, args.max_chain, args.max_complex)
                if not rec:
                    continue
                if spec["require"] == "one_sided_pfam" and qpfam:
                    carriers = sum(1 for c in rec["chains"] if qpfam in c["pfam"])
                    if carriers != 1:
                        # both subunits share the fold (e.g. snake-venom
                        # lectin alpha/beta): a homotypic pair, not
                        # receptor x ligand
                        continue
                if spec["require"] == "cross_kingdom":
                    vir = [c["is_viral"] for c in rec["chains"]]
                    if sorted(vir) != [False, True]:
                        continue      # viral-viral or host-host, not virus x host
                # Dedupe on sequence AND on the normalised description pair:
                # successive depositions of one complex (e.g. VP1 x M6 across
                # 12PG/12TX/12TY/12TZ) differ by a few residues and would
                # otherwise consume most of a category's slots.
                seqsig = tuple(sorted(c["seq"][:80] for c in rec["chains"]))
                namesig = tuple(sorted(
                    re.sub(r"[^a-z0-9]+", "", c["name"].lower())[:24]
                    for c in rec["chains"]))
                if seqsig in sigs or namesig in sigs:
                    continue
                sigs.add(seqsig)
                sigs.add(namesig)
                rec["category"] = cat
                rec["found_by"] = qtext
                kept.append(rec)
                got += 1
                c0, c1 = rec["chains"]
                tag = " [virus x host]" if spec["require"] == "cross_kingdom" else ""
                print(f"      + {pid}  {c0['name'][:32]!r} x {c1['name'][:32]!r}  "
                      f"{len(c0['seq'])}+{len(c1['seq'])} aa{tag}")
        if got < per_cat:
            print(f"    WARNING: {cat} yielded {got}/{per_cat}")

    out = OUT / "arm_p_benchmarks.json"
    out.write_text(json.dumps({
        "generated_by": "scripts/01c_build_arm_p.py",
        "source": "RCSB search + data API (every entry verified, none recalled)",
        "filters": {"min_aa": args.min_aa, "max_chain": args.max_chain,
                    "max_complex": args.max_complex,
                    "two_protein_entities": True, "max_pairwise_identity": 0.9,
                    "antibody_binders_excluded": True,
                    "redepositions_collapsed": True,
                    "query_mode": "structured Pfam / taxonomy, not full-text",
                    "one_sided_pfam": "exactly one entity carries the query Pfam",
                    "viral_host_partner": "eukaryotic, verified per entity"},
        "n": len(kept),
        "by_category": {c: sum(1 for k in kept if k["category"] == c)
                        for c in CATEGORIES},
        "complexes": kept,
    }, indent=2) + "\n")
    print(f"\nwrote {out} with {len(kept)} verified complexes")
    for c in CATEGORIES:
        print(f"  {c}: {sum(1 for k in kept if k['category'] == c)}")
    return 0 if kept else 1


if __name__ == "__main__":
    sys.exit(main())
