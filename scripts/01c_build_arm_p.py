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
import http.client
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

# A search that errors returns no ids, which is indistinguishable from a query
# that matched nothing. The set would then be silently short, and 01b caches
# whatever was written. Failures are recorded so main() can refuse to write.
SEARCH_FAILURES: list[str] = []

# Anything that can come back from a socket mid-request. http.client exceptions
# (IncompleteRead, RemoteDisconnected) are not URLError, and before Python 3.10
# a socket timeout during read() is not TimeoutError either.
TRANSPORT = (urllib.error.URLError, TimeoutError, json.JSONDecodeError,
             http.client.HTTPException, OSError)

# Antibody-derived binders are a different interaction class from the
# virus-host and domain-domain contacts this campaign screens: their
# interfaces are CDR-loop driven, so a positive set padded with them would
# calibrate the ipSAE / interface-pLDDT thresholds against the wrong physics.
ANTIBODY = re.compile(
    r"nanobody|\bnb[\s_-]?\d|sybody|\bsb\d+\b|single[- ]chain variable|"
    r"\bscfv\b|\bfab\b|\bvhh\d*\b|antibody|immunoglobulin|"
    r"heavy chain variable|light chain variable|\bigg\b", re.I)

# Reject non-natural, drug-induced, covalent, phage-toxin, and glycan-mediated
# complexes that fall outside protein-only 1:1 host-pathogen binding.
EXCLUDE_ARTIFACT = re.compile(
    r"\bprotac\b|ternary complex|compound\s+\d|molecular glue|degrader|"
    r"sumo[- ]?modified|(?<!non-)(?<!non )covalent|suicide|"
    r"cross[- ]?linked|thioester[- ]?(?:bond|linked|intermediate|adduct)|"
    r"\bsynthetic\b|phage display|affibody|darpin|monobody|"
    r"\bphage\b|bacteriophage|staphylokinase|dc-sign|cd209|"
    r"adhiron|affimer|anticalin|knottin", re.I)

RING_PFAMS = {"PF00097", "PF13639", "PF13920", "PF14634"}

# A bacteriophage carries "Viruses" in its lineage exactly as a herpesvirus
# does, so lineage alone admitted a Clostridium toxin (2A78) as virus x host.
# Phage taxon and strain names say so in words; eukaryotic viruses never do.
PHAGE = re.compile(r"phage|Caudovir|Microvir|Inovir|Tectivir|Levivir", re.I)

# A PROTAC or molecular glue creates an interface between two proteins that do
# not otherwise touch, so the complex is not a protein-protein positive. 8DSO
# (BTK x cIAP1, ligand TOO at 1108 Da) passed every name-based filter; its
# siblings 6W7O/6W8I were caught only because their titles say "Ternary".
# Natural cofactors are kept: the heaviest here, FAD, is 785 Da.
LIGAND_MAX_DA = 900.0
COFACTORS = {
    "ATP", "ADP", "AMP", "ANP", "ACP", "AGS", "GTP", "GDP", "GNP", "GSP",
    "NAD", "NAI", "NAP", "NDP", "FAD", "FMN", "HEM", "HEC", "SAM", "SAH",
    "COA", "ACO", "BTN", "TPP", "PLP", "B12", "CLA", "BCL", "MGD", "UDP",
    "UTP", "CTP", "CDP", "F6P", "G6P", "PEP", "GSH", "GTT",
}
CHEMCOMP_WT: dict[str, float] = {}


def bridging_ligand(pdb_id, entry):
    """Heaviest non-cofactor ligand in the entry, or 0.0 if there is none."""
    ids = (entry.get("rcsb_entry_container_identifiers", {})
           .get("non_polymer_entity_ids") or [])
    worst = 0.0
    for nid in ids:
        ne = get(f"{DATA}/nonpolymer_entity/{pdb_id}/{nid}")
        comp = ((ne.get("pdbx_entity_nonpoly") or {}).get("comp_id") or "").upper()
        if not comp or comp in COFACTORS:
            continue
        if comp not in CHEMCOMP_WT:
            ci = get(f"{DATA}/chemcomp/{comp}")
            CHEMCOMP_WT[comp] = float(
                ((ci.get("chem_comp") or {}).get("formula_weight") or 0.0))
        worst = max(worst, CHEMCOMP_WT[comp])
    return worst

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
    # RING-finger E3 x E2 ubiquitin-conjugating enzyme complexes -- direct
    # analogue of the viral RING-finger E3s in arm A3.
    "ring_e2": {"queries": [("Pfam PF00179 UBC + RING", {
                    "type": "group", "logical_operator": "and",
                    "nodes": [
                        _pfam("PF00179"),
                        {"type": "group", "logical_operator": "or",
                         "nodes": [_pfam(pf) for pf in sorted(RING_PFAMS)]},
                    ],
                }, ("PF00179", RING_PFAMS))],
                "require": "paired_pfam"},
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
                raw = fh.read()
                # RCSB answers a search with no hits with 204 No Content and an
                # empty body. json.load() then raised, the call was retried four
                # times, and the category was reported as "search failed" when it
                # had simply matched nothing.
                if getattr(fh, "status", 200) == 204 or not raw.strip():
                    return {}
                return json.loads(raw)
        except urllib.error.HTTPError as exc:
            if 400 <= exc.code < 500 and exc.code != 429:
                # A malformed query fails the same way every time; retrying it
                # four times only adds 12 s of sleep before the same answer.
                SEARCH_FAILURES.append(f"HTTP {exc.code} {url}")
                print(f"    search failed, not retried: HTTP {exc.code}", file=sys.stderr)
                return {}
            if attempt == retries - 1:
                SEARCH_FAILURES.append(f"HTTP {exc.code} {url}")
                print(f"    search failed: {exc}", file=sys.stderr)
                return {}
            time.sleep(2 * (attempt + 1))
        except TRANSPORT as exc:
            if attempt == retries - 1:
                SEARCH_FAILURES.append(f"{type(exc).__name__} {url}")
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
        except TRANSPORT:
            if attempt == retries - 1:
                return {}
            time.sleep(2 * (attempt + 1))
    return {}


def search_entries(node, rows=25):
    """Entries with exactly two distinct protein entities in a 1:1 assembly."""
    q = {
        "query": {"type": "group", "logical_operator": "and", "nodes": [
            node,
            {"type": "terminal", "service": "text", "parameters": {
                "attribute": "rcsb_entry_info.polymer_entity_count_protein",
                "operator": "equals", "value": 2}},
            {"type": "terminal", "service": "text", "parameters": {
                "attribute": "rcsb_entry_info.selected_polymer_entity_types",
                "operator": "exact_match", "value": "Protein (only)"}},
            {"type": "terminal", "service": "text", "parameters": {
                "attribute": "rcsb_assembly_info.polymer_entity_instance_count",
                "operator": "equals", "value": 2}},
        ]},
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": rows},
                            "results_content_type": ["experimental"]},
    }
    return [h["identifier"] for h in post(SEARCH, q).get("result_set", [])]


def kmer_overlap(a: str, b: str, k: int = 4) -> float:
    if len(a) < k or len(b) < k:
        return 0.0
    sa = {a[i : i + k] for i in range(len(a) - k + 1)}
    sb = {b[i : i + k] for i in range(len(b) - k + 1)}
    return len(sa & sb) / max(1, min(len(sa), len(sb)))


def is_redundant_complex(chains, kept_complexes, threshold: float = 0.70) -> bool:
    """Reject if both chains match an already-kept complex at >threshold 4-mer overlap."""
    s0, s1 = chains[0]["seq"], chains[1]["seq"]
    for prev in kept_complexes:
        p0, p1 = prev["chains"][0]["seq"], prev["chains"][1]["seq"]
        direct = kmer_overlap(s0, p0) > threshold and kmer_overlap(s1, p1) > threshold
        swapped = kmer_overlap(s0, p1) > threshold and kmer_overlap(s1, p0) > threshold
        if direct or swapped:
            return True
    return False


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
    if ANTIBODY.search(title) or EXCLUDE_ARTIFACT.search(title):
        return None
    lig = bridging_ligand(pdb_id, entry)
    if lig >= LIGAND_MAX_DA:
        return None          # degrader / molecular glue, not a natural interface
    asm = get(f"{DATA}/assembly/{pdb_id}/1")
    if not asm:
        return None          # unverifiable stoichiometry is not a positive
    inst_cnt = (asm.get("rcsb_assembly_info") or {}).get("polymer_entity_instance_count")
    if inst_cnt is None or int(inst_cnt) != 2:
        return None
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
        orgs = {(x.get("ncbi_scientific_name") or "") for x in srcs} - {""}
        if len(orgs) > 1:
            # One entity, two source organisms: a fusion construct. 28ZB tethers
            # an HCMV IE1 peptide to HLA-DR beta, and taking srcs[0] labelled a
            # host MHC subunit viral, turning an alpha x beta heterodimer into a
            # virus x host positive.
            return None
        lineage = []
        for sdict in srcs:
            lineage += [x.get("name", "") for x in (sdict.get("taxonomy_lineage") or [])]
        is_viral = any(x == "Viruses" for x in lineage)
        is_eukaryote = any(x == "Eukaryota" for x in lineage)
        is_phage = bool(PHAGE.search(organism)) or any(PHAGE.search(x) for x in lineage)
        if not (min_aa <= len(seq) <= max_chain):
            return None
        if re.search(r"[^ACDEFGHIKLMNPQRSTVWY]", seq):
            return None            # reject non-standard residues (e.g. 'X')
        chains.append({"entity_id": eid, "name": name, "seq": seq,
                       "organism": organism, "is_viral": is_viral,
                       "is_eukaryote": is_eukaryote, "is_phage": is_phage,
                       "pfam": sorted(x for x in pfams if x)})
    if len(chains) != 2:
        return None
    if chains[0]["seq"] + chains[1]["seq"] == "" :
        return None
    if len(chains[0]["seq"]) + len(chains[1]["seq"]) > max_complex:
        return None
    if identity(chains[0]["seq"], chains[1]["seq"]) > 0.9:
        return None            # effectively a homodimer
    if any(ANTIBODY.search(c["name"]) or EXCLUDE_ARTIFACT.search(c["name"]) for c in chains):
        return None            # antibody/PROTAC/covalent/artifact binder, wrong class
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
                    if not all(c["pfam"] for c in rec["chains"]):
                        # An unannotated chain cannot be shown to LACK the query
                        # domain. Reading the gap as absence admitted the snaclec
                        # alpha/beta pair (7QAJ) and the RPS4/RRS1 TIR-TIR
                        # heterodimer (4C6T), both homotypic fold pairings.
                        continue
                    carriers = sum(1 for c in rec["chains"] if qpfam in c["pfam"])
                    if carriers != 1:
                        # both subunits share the fold (e.g. snake-venom
                        # lectin alpha/beta): a homotypic pair, not
                        # receptor x ligand
                        continue
                if spec["require"] == "paired_pfam" and qpfam:
                    pf_a, pf_b_set = qpfam
                    p0, p1 = set(rec["chains"][0]["pfam"]), set(rec["chains"][1]["pfam"])
                    ok_pair = ((pf_a in p0 and bool(p1 & pf_b_set))
                               or (pf_a in p1 and bool(p0 & pf_b_set)))
                    if not ok_pair:
                        continue
                if spec["require"] == "cross_kingdom":
                    vir = [c["is_viral"] for c in rec["chains"]]
                    if sorted(vir) != [False, True]:
                        continue      # viral-viral or host-host, not virus x host
                    v = next(c for c in rec["chains"] if c["is_viral"])
                    h = next(c for c in rec["chains"] if not c["is_viral"])
                    if v["is_phage"]:
                        continue      # bacteriophage toxin, not a eukaryotic virus
                    if not h["is_eukaryote"]:
                        continue      # the campaign screens viral x eukaryotic host
                # Dedupe on sequence, normalised description pair, AND pairwise
                # 4-mer similarity (collapses mouse/human ortholog duplicates
                # like 1KPS/2GRN as well as redepositions).
                seqsig = tuple(sorted(c["seq"][:80] for c in rec["chains"]))
                # Not truncated: "E3 ubiquitin-protein ligase <gene>" is exactly
                # 24 characters before the gene name, so a 24-char cut made every
                # RING E3 x E2 complex a duplicate of the first one kept.
                namesig = tuple(sorted(
                    re.sub(r"[^a-z0-9]+", "", c["name"].lower())
                    for c in rec["chains"]))
                if seqsig in sigs or namesig in sigs:
                    continue
                if is_redundant_complex(rec["chains"], kept, threshold=0.70):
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

    if SEARCH_FAILURES:
        print(f"\nERROR: {len(SEARCH_FAILURES)} search(es) failed; refusing to write "
              f"a benchmark set that would be silently short:", file=sys.stderr)
        for f in SEARCH_FAILURES:
            print(f"  {f}", file=sys.stderr)
        return 1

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
                    "one_sided_pfam": "exactly one entity carries the query Pfam, "
                                      "both entities Pfam-annotated",
                    "fusion_constructs_excluded": True,
                    "max_ligand_da": LIGAND_MAX_DA,
                    "degrader_glue_complexes_excluded": True,
                    "viral_host_partner": "eukaryotic virus x eukaryotic host, "
                                          "bacteriophage excluded"},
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
