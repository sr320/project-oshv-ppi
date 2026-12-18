#!/usr/bin/env python3
"""Phase 0: Fetch OsHV-1 (NC_005881.2, KY242785.1) and C. gigas (GCF_963853765.1)
from NCBI, deduplicate terminal-repeat CDS, transfer functional annotations from
RefSeq onto OsHV-1 uVarA, quantify uVar divergence, and write Phase 0 triage files.

Uses Python 3 standard library only.
"""

from __future__ import annotations

import csv
import datetime as dt
import difflib
import json
import re
import urllib.request
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RAW_DIR = ROOT / "data" / "raw"
OUT_DIR = ROOT / "results" / "phase0_triage"
META_DIR = ROOT / "metadata"

OSHV_REF = "NC_005881.2"
OSHV_UVAR = "KY242785.1"
CGIGAS_ACC = "GCF_963853765.1"

LENGTH_BINS = [
    ("0–100", 0, 100),
    ("100–200", 100, 200),
    ("200–300", 200, 300),
    ("300–500", 300, 500),
    ("500–800", 500, 800),
    ("800–1.2k", 800, 1200),
    ("1.2k+", 1200, 100000),
]

CLASS_META = {
    "membrane_envelope": {
        "label": "Membrane & envelope",
        "arm": "A1",
        "note": "Class I membrane glycoproteins and transmembrane virion proteins (seed bath candidates)",
    },
    "secreted": {
        "label": "Secreted effectors",
        "arm": "A2",
        "note": "Predicted viral secreted immunomodulators",
    },
    "iap_bir": {
        "label": "IAP / BIR domains",
        "arm": "A3",
        "note": "Viral inhibitor-of-apoptosis proteins (ORF42/87/99/106)",
    },
    "ring_zinc": {
        "label": "RING-finger / E3 ligases",
        "arm": "A3",
        "note": "RING/zinc-finger ubiquitin-pathway modulators",
    },
    "replication_structural": {
        "label": "Enzymes & core viral",
        "arm": "A4",
        "note": "Polymerase, helicases, RNR, dUTPase, terminase, and structural core",
    },
    "uncharacterized": {
        "label": "Uncharacterized / dark matter",
        "arm": "A2/A4",
        "note": "Hypothetical ORFs prioritized by uVar divergence and size",
    },
}


def fetch_text(url: str, cache_path: Path | None = None) -> str:
    if cache_path and cache_path.exists() and cache_path.stat().st_size > 0:
        return cache_path.read_text(encoding="utf-8", errors="replace")
    req = urllib.request.Request(url, headers={"User-Agent": "project-oshv-ppi/1.0"})
    with urllib.request.urlopen(req, timeout=45) as resp:
        txt = resp.read().decode("utf-8", errors="replace")
    if cache_path:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(txt, encoding="utf-8")
    return txt


def parse_genbank_cds(gb_text: str, accession: str) -> list[dict]:
    """Parse CDS records from a GenBank flat file."""
    blocks = re.split(r"\n     CDS             ", gb_text)[1:]
    records = []
    for idx, raw in enumerate(blocks, start=1):
        # Stop at next feature at indent 5 or ORIGIN
        m_end = re.search(r"\n     [A-Za-z_'-]{2,15} |\nORIGIN", raw)
        block = raw[: m_end.start()] if m_end else raw
        loc = block.splitlines()[0].strip()

        def grab(qual: str) -> str:
            m = re.search(rf'/{qual}="([^"]*)"', block, re.S)
            if not m:
                return ""
            val = re.sub(r"\s+", " ", m.group(1)).strip()
            return val

        protein_id = grab("protein_id") or f"{accession}_CDS_{idx}"
        gene = grab("gene")
        product = grab("product")
        note = grab("note")
        transl_raw = grab("translation")
        seq = re.sub(r"[^A-Za-z*]", "", transl_raw).rstrip("*").upper()
        if not seq:
            continue

        # Identify canonical ORF label if present in gene, product, or note
        orf_label = ""
        for src in (gene, product, note):
            m_orf = re.search(r"\b(ORF[A-Za-z0-9._-]+)\b", src)
            if m_orf:
                orf_label = m_orf.group(1)
                break
        if not orf_label:
            orf_label = product or gene or protein_id

        records.append(
            {
                "accession": accession,
                "protein_id": protein_id,
                "orf_label": orf_label,
                "gene": gene,
                "product": product,
                "note": note,
                "location": loc,
                "length_aa": len(seq),
                "seq": seq,
            }
        )
    return records


def deduplicate_cds(records: list[dict]) -> list[dict]:
    """Collapse identical amino acid sequences (e.g., OsHV-1 terminal repeat copies)."""
    by_seq: dict[str, list[dict]] = defaultdict(list)
    for r in records:
        by_seq[r["seq"]].append(r)

    unique = []
    for seq, group in by_seq.items():
        # Prefer primary / lowest ORF number as representative
        def sort_key(x: dict) -> tuple[int, str]:
            m = re.search(r"ORF(\d+)", x["orf_label"])
            return (int(m.group(1)) if m else 9999, x["protein_id"])

        group_sorted = sorted(group, key=sort_key)
        rep = dict(group_sorted[0])
        rep["copy_count"] = len(group_sorted)
        rep["all_orfs"] = ",".join(dict.fromkeys(x["orf_label"] for x in group_sorted))
        rep["all_protein_ids"] = ",".join(dict.fromkeys(x["protein_id"] for x in group_sorted))
        unique.append(rep)

    unique.sort(key=lambda x: (
        int(re.search(r"ORF(\d+)", x["orf_label"]).group(1))
        if re.search(r"ORF(\d+)", x["orf_label"])
        else 9999,
        x["protein_id"],
    ))
    return unique


def classify_orf(product: str, note: str) -> str:
    txt = f"{product} {note}".lower()
    if any(k in txt for k in ("bir ", "bir-", "apoptosis", "iap")):
        return "iap_bir"
    if any(k in txt for k in ("ring finger", "ring-type", "zinc-finger", "zinc finger")):
        return "ring_zinc"
    if any(k in txt for k in ("membrane", "transmembrane", "glycoprotein", "envelope")):
        return "membrane_envelope"
    if "secreted" in txt or "signal peptide" in txt:
        return "secreted"
    if any(
        k in txt
        for k in (
            "polymerase",
            "helicase",
            "primase",
            "reductase",
            "dutpase",
            "protease",
            "capsid",
            "terminase",
            "kinase",
            "methyltransferase",
            "exonuclease",
            "nuclease",
            "rhadinovirus",
            "cytomegalovirus",
            "cysteine-rich",
            "atpase",
        )
    ):
        return "replication_structural"
    return "uncharacterized"


def seq_identity(a: str, b: str) -> float:
    if a == b:
        return 100.0
    sm = difflib.SequenceMatcher(None, a, b, autojunk=False)
    return round(100.0 * sm.ratio(), 2)


def kmer_overlap(a: str, b: str, k: int = 4) -> float:
    if len(a) < k or len(b) < k:
        return 0.0
    sa = {a[i : i + k] for i in range(len(a) - k + 1)}
    sb = {b[i : i + k] for i in range(len(b) - k + 1)}
    return len(sa & sb) / max(1, min(len(sa), len(sb)))


def map_uvar_to_refseq(
    uvar_unique: list[dict], ref_unique: list[dict]
) -> list[dict]:
    ref_by_seq = {r["seq"]: r for r in ref_unique}
    ref_by_orf: dict[str, dict] = {}
    for r in ref_unique:
        for tok in r["all_orfs"].split(","):
            ref_by_orf[tok.upper()] = r

    mapped = []
    for u in uvar_unique:
        row = dict(u)
        match = None
        match_method = "none"
        pct_id = 0.0

        # 1. Exact sequence match
        if u["seq"] in ref_by_seq:
            match = ref_by_seq[u["seq"]]
            match_method = "exact_seq"
            pct_id = 100.0
        else:
            # 2. Direct ORF label match verified by sequence identity
            lbl = u["orf_label"].upper()
            if lbl in ref_by_orf:
                cand = ref_by_orf[lbl]
                pid = seq_identity(u["seq"], cand["seq"])
                if pid >= 45.0:
                    match = cand
                    match_method = "orf_label"
                    pct_id = pid

            # 3. Best k-mer + alignment match fallback
            if match is None:
                best_k = 0.0
                best_cand = None
                for cand in ref_unique:
                    ko = kmer_overlap(u["seq"], cand["seq"], k=4)
                    if ko > best_k:
                        best_k = ko
                        best_cand = cand
                if best_cand is not None and best_k >= 0.25:
                    pid = seq_identity(u["seq"], best_cand["seq"])
                    if pid >= 50.0:
                        match = best_cand
                        match_method = "seq_sim"
                        pct_id = pid

        if match is not None:
            row["ref_protein_id"] = match["protein_id"]
            row["ref_orf"] = match["orf_label"]
            row["ref_note"] = match["note"]
            row["ref_length_aa"] = match["length_aa"]
            row["pct_identity_vs_refseq"] = pct_id
            row["len_diff_aa"] = u["length_aa"] - match["length_aa"]
            row["uvar_status"] = "exact_refseq" if pct_id == 100.0 else "divergent_uvar"
            row["match_method"] = match_method
            ann_prod = match["product"] or u["product"]
            ann_note = match["note"] or u["note"]
        else:
            row["ref_protein_id"] = ""
            row["ref_orf"] = ""
            row["ref_note"] = ""
            row["ref_length_aa"] = 0
            row["pct_identity_vs_refseq"] = 0.0
            row["len_diff_aa"] = u["length_aa"]
            row["uvar_status"] = "uvar_unique"
            row["match_method"] = "none"
            ann_prod = u["product"]
            ann_note = u["note"]

        fclass = classify_orf(ann_prod, ann_note)
        row["functional_class"] = fclass
        row["assigned_arm"] = CLASS_META[fclass]["arm"]
        row["annotation_summary"] = ann_note or ann_prod or "uncharacterized"
        if fclass == "uncharacterized" and row["uvar_status"] in ("divergent_uvar", "uvar_unique"):
            row["assigned_arm"] = "A4"
        mapped.append(row)

    return mapped


def fetch_cgigas_summary() -> dict:
    url = f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{CGIGAS_ACC}/dataset_report"
    txt = fetch_text(url, RAW_DIR / f"{CGIGAS_ACC}_report.json")
    data = json.loads(txt)
    rep = data["reports"][0]
    ann = rep.get("annotation_info", {})
    stats = rep.get("assembly_stats", {})
    gcounts = ann.get("stats", {}).get("gene_counts", {})
    busco = ann.get("busco", {})
    return {
        "accession": CGIGAS_ACC,
        "organism": rep.get("organism", {}).get("organism_name", "Magallana gigas"),
        "common_name": rep.get("organism", {}).get("common_name", "Pacific oyster"),
        "assembly_name": rep.get("assembly_info", {}).get("assembly_name", "xbMagGiga1.1"),
        "assembly_level": rep.get("assembly_info", {}).get("assembly_level", "Chromosome"),
        "release_date": rep.get("assembly_info", {}).get("release_date", ""),
        "annotation_name": ann.get("name", ""),
        "total_genes": gcounts.get("total", 0),
        "protein_coding_genes": gcounts.get("protein_coding", 0),
        "non_coding_genes": gcounts.get("non_coding", 0),
        "chromosomes": stats.get("total_number_of_chromosomes", 10),
        "genome_bp": int(stats.get("total_sequence_length", 0)),
        "busco_complete_pct": round(100.0 * busco.get("complete", 0.0), 1),
        "busco_lineage": busco.get("busco_lineage", "mollusca_odb10"),
    }


def main() -> None:
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    META_DIR.mkdir(parents=True, exist_ok=True)

    print("Fetching OsHV-1 RefSeq (NC_005881.2) and uVarA (KY242785.1) from NCBI...")
    ref_gb = fetch_text(
        f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={OSHV_REF}&rettype=gb&retmode=text",
        RAW_DIR / f"{OSHV_REF}.gb",
    )
    uvar_gb = fetch_text(
        f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={OSHV_UVAR}&rettype=gb&retmode=text",
        RAW_DIR / f"{OSHV_UVAR}.gb",
    )

    ref_raw = parse_genbank_cds(ref_gb, OSHV_REF)
    uvar_raw = parse_genbank_cds(uvar_gb, OSHV_UVAR)
    ref_unique = deduplicate_cds(ref_raw)
    uvar_unique = deduplicate_cds(uvar_raw)

    mapped = map_uvar_to_refseq(uvar_unique, ref_unique)
    cgigas = fetch_cgigas_summary()

    # Write FASTAs
    with (OUT_DIR / "oshv1_refseq_unique.faa").open("w", encoding="utf-8") as fh:
        for r in ref_unique:
            fh.write(f">{r['protein_id']} {r['orf_label']} copies={r['copy_count']}\n{r['seq']}\n")

    with (OUT_DIR / "oshv1_uvar_unique.faa").open("w", encoding="utf-8") as fh:
        for r in mapped:
            fh.write(
                f">{r['protein_id']} {r['orf_label']} class={r['functional_class']} "
                f"arm={r['assigned_arm']} status={r['uvar_status']}\n{r['seq']}\n"
            )

    # Write annotated TSV
    tsv_cols = [
        "protein_id",
        "orf_label",
        "all_orfs",
        "copy_count",
        "length_aa",
        "functional_class",
        "assigned_arm",
        "uvar_status",
        "pct_identity_vs_refseq",
        "len_diff_aa",
        "ref_protein_id",
        "ref_orf",
        "match_method",
        "annotation_summary",
    ]
    with (OUT_DIR / "oshv1_uvar_orfs.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=tsv_cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in mapped:
            w.writerow(r)

    # Build Phase 0 snapshot
    status_counts = Counter(r["uvar_status"] for r in mapped)
    class_counts = Counter(r["functional_class"] for r in mapped)
    class_breakdown = []
    for key, meta in CLASS_META.items():
        subset = [r for r in mapped if r["functional_class"] == key]
        div_cnt = sum(1 for r in subset if r["uvar_status"] != "exact_refseq")
        class_breakdown.append(
            {
                "id": key,
                "label": meta["label"],
                "arm": meta["arm"],
                "n": len(subset),
                "divergent_or_unique": div_cnt,
                "note": meta["note"],
            }
        )

    length_hist = []
    for label, lo, hi in LENGTH_BINS:
        band = [r for r in mapped if lo <= r["length_aa"] < hi]
        div = sum(1 for r in band if r["uvar_status"] != "exact_refseq")
        length_hist.append(
            {
                "label": label,
                "lo": lo,
                "hi": hi,
                "total": len(band),
                "divergent": div,
                "conserved": len(band) - div,
            }
        )

    # Priority viral ORFs table: include all A1/A2/A3 annotated effectors + divergent A4 ORFs
    priority_orfs = [
        {
            "protein_id": r["protein_id"],
            "orf_label": r["orf_label"],
            "copy_count": r["copy_count"],
            "length_aa": r["length_aa"],
            "functional_class": r["functional_class"],
            "assigned_arm": r["assigned_arm"],
            "uvar_status": r["uvar_status"],
            "pct_identity_vs_refseq": r["pct_identity_vs_refseq"],
            "ref_orf": r["ref_orf"],
            "annotation": r["annotation_summary"],
        }
        for r in mapped
        if r["functional_class"] in ("membrane_envelope", "secreted", "iap_bir", "ring_zinc")
        or r["uvar_status"] == "uvar_unique"
        or (r["uvar_status"] == "divergent_uvar" and r["pct_identity_vs_refseq"] < 99.0)
    ]

    snapshot = {
        "generated_at": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "source": "results/phase0_triage/oshv1_uvar_orfs.tsv",
        "viral": {
            "refseq_accession": OSHV_REF,
            "uvar_accession": OSHV_UVAR,
            "refseq_total_cds": len(ref_raw),
            "refseq_unique_orfs": len(ref_unique),
            "uvar_total_cds": len(uvar_raw),
            "uvar_unique_orfs": len(mapped),
            "uvar_exact_refseq": status_counts["exact_refseq"],
            "uvar_divergent": status_counts["divergent_uvar"],
            "uvar_unique_no_refseq": status_counts["uvar_unique"],
            "uvar_gt_1200aa": sum(1 for r in mapped if r["length_aa"] > 1200),
            "max_orf_aa": max(r["length_aa"] for r in mapped),
            "median_orf_aa": sorted(r["length_aa"] for r in mapped)[len(mapped) // 2],
        },
        "host": cgigas,
        "class_breakdown": class_breakdown,
        "length_hist": length_hist,
        "priority_orfs": priority_orfs,
    }

    (META_DIR / "phase0_snapshot.json").write_text(
        json.dumps(snapshot, indent=2) + "\n", encoding="utf-8"
    )

    print(
        f"RefSeq {OSHV_REF}: {len(ref_raw)} CDS -> {len(ref_unique)} unique | "
        f"uVarA {OSHV_UVAR}: {len(uvar_raw)} CDS -> {len(mapped)} unique"
    )
    print(
        f"uVarA vs RefSeq: {status_counts['exact_refseq']} exact, "
        f"{status_counts['divergent_uvar']} divergent, "
        f"{status_counts['uvar_unique']} uVar-unique"
    )
    print("Class breakdown:", dict(class_counts))
    print(
        f"Host {cgigas['accession']} ({cgigas['assembly_name']}): "
        f"{cgigas['protein_coding_genes']:,} protein-coding genes, "
        f"{cgigas['busco_complete_pct']}% BUSCO complete"
    )
    print(f"Wrote {META_DIR / 'phase0_snapshot.json'} ({len(priority_orfs)} priority ORFs listed)")


if __name__ == "__main__":
    main()
