#!/usr/bin/env python3
"""Build site/data.json for the project-oshv-ppi GitHub Pages dashboard.

Reads:
  - data/phases.yaml
  - config/tillicum.env
  - metadata/phase0_snapshot.json
  - Downstream TSVs from results/ -> metadata/results_snapshot/ -> $GANNET_URL
  - Live reachability checks on NCBI & gannet inputs
"""

from __future__ import annotations

import csv
import datetime as dt
import io
import json
import os
import subprocess
import urllib.error
import urllib.request
from collections import Counter
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parent.parent
SITE = ROOT / "site"
RESULTS = ROOT / "results"
SNAPSHOT = ROOT / "metadata" / "results_snapshot"
PHASE0_SNAP = ROOT / "metadata" / "phase0_snapshot.json"

REPO_URL = "https://github.com/sr320/project-oshv-ppi"
STAGES = [
    {"id": "designed", "label": "Constructs trimmed and pair manifest generated"},
    {"id": "msas", "label": "Per-chain MSAs and Malacoherpesviridae alignments complete"},
    {"id": "folded", "label": "Boltz-2 seed-1 structures and interface metrics extracted"},
    {"id": "calibrated", "label": "Depth-stratified FPR thresholds & bootstrap CI computed"},
    {"id": "replicated", "label": "Seeds 2-3 replication finished on hits and matched non-hits"},
]
STAGE_INDEX = {s["id"]: i for i, s in enumerate(STAGES)}


def load_env(path: Path) -> dict[str, str]:
    env: dict[str, str] = {}
    if not path.exists():
        return env
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("export "):
            line = line[7:].strip()
        if "=" in line:
            k, v = line.split("=", 1)
            env[k.strip()] = v.strip().strip('"').strip("'")
    return env


def git_commit() -> str | None:
    try:
        out = subprocess.check_output(
            ["git", "rev-parse", "--short", "HEAD"],
            cwd=ROOT,
            stderr=subprocess.DEVNULL,
            text=True,
        ).strip()
        return out or None
    except Exception:
        return None


def http_get(url: str, timeout: int = 8) -> str | None:
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "project-oshv-ppi-dashboard/1.0"})
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            if 200 <= resp.status < 300:
                return resp.read().decode("utf-8", errors="replace")
    except Exception:
        return None
    return None


def check_url(url: str, timeout: int = 6) -> bool | None:
    for method in ("HEAD", "GET"):
        try:
            req = urllib.request.Request(
                url,
                method=method,
                headers={"User-Agent": "project-oshv-ppi-dashboard/1.0"},
            )
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return 200 <= resp.status < 400
        except urllib.error.HTTPError as e:
            if method == "HEAD" and e.code in (403, 405):
                continue
            return False
        except Exception:
            return False
    return False


def load_tsv(rel_path: str, gannet_url: str | None) -> tuple[list[dict], str | None]:
    """Load TSV rows from results/, metadata/results_snapshot/, or $GANNET_URL."""
    for base_name, base in (("results", RESULTS), ("snapshot", SNAPSHOT)):
        p = base / rel_path
        if p.exists() and p.stat().st_size > 0:
            txt = p.read_text(encoding="utf-8", errors="replace")
            return list(csv.DictReader(io.StringIO(txt), delimiter="\t")), f"{base_name}/{rel_path}"

    if gannet_url:
        txt = http_get(f"{gannet_url.rstrip('/')}/results/{rel_path}")
        if txt:
            return list(csv.DictReader(io.StringIO(txt), delimiter="\t")), f"gannet/{rel_path}"

    return [], None


def num(val: str | None, default: float | None = None) -> float | None:
    if val is None or val == "" or str(val).lower() in ("na", "nan", "none"):
        return default
    try:
        return float(val)
    except ValueError:
        return default


def parse_msa_depth(rows: list[dict], where: str) -> dict:
    strata = {"<50": 0, "50–500": 0, "≥500": 0}
    by_species: dict[str, list[int]] = {"viral": [], "host": []}
    for r in rows:
        d = int(num(r.get("msa_depth"), 0) or 0)
        if d < 50:
            strata["<50"] += 1
        elif d < 500:
            strata["50–500"] += 1
        else:
            strata["≥500"] += 1
        sp = (r.get("species") or "").lower()
        if "oshv" in sp or "viral" in sp:
            by_species["viral"].append(d)
        else:
            by_species["host"].append(d)

    def med(xs: list[int]) -> int | None:
        if not xs:
            return None
        s = sorted(xs)
        return s[len(s) // 2]

    return {
        "where": where,
        "n_chains": len(rows),
        "strata": [{"label": k, "n": v} for k, v in strata.items()],
        "median_viral": med(by_species["viral"]),
        "median_host": med(by_species["host"]),
    }


def parse_calibration(rows: list[dict], where: str) -> dict:
    items = []
    for r in rows:
        items.append(
            {
                "metric": r.get("metric", ""),
                "primary_null": r.get("primary_null", ""),
                "target_fpr": num(r.get("target_fpr")),
                "threshold": num(r.get("threshold")),
                "sens_pos": num(r.get("sens_pos")),
                "auroc_depth": num(r.get("AUROC_depth_matched") or r.get("AUROC_v2_R1_depth1000")),
                "auroc_all": num(r.get("AUROC_R1_all") or r.get("AUROC_v2_R1_all")),
                "auroc_shuffled": num(r.get("AUROC_shuffled") or r.get("AUROC_v2_shuffled_C")),
            }
        )
    return {"where": where, "rows": items}


def parse_replication(rows: list[dict], where: str) -> dict:
    hits = [r for r in rows if str(r.get("seed1_pass", "")).lower() in ("1", "true", "yes", "hit")]
    non_hits = [r for r in rows if r not in hits]
    c_seeds = Counter(int(num(r.get("seeds_passed"), 0) or 0) for r in hits)
    promoted = sum(1 for r in non_hits if (num(r.get("seeds_passed"), 0) or 0) >= 1)
    return {
        "where": where,
        "n_runs": len(rows) * 2,
        "n_hits": len(hits),
        "hits_3of3": c_seeds[3],
        "hits_2of3": c_seeds[2],
        "hits_1of3": c_seeds[1],
        "n_non_hits": len(non_hits),
        "non_hits_promoted": promoted,
    }


def parse_candidates(rows: list[dict], where: str) -> dict:
    items = []
    for r in rows:
        items.append(
            {
                "band": r.get("band", ""),
                "modality": r.get("modality", ""),
                "arm": r.get("arm", ""),
                "viral_protein": r.get("viral_protein", ""),
                "viral_orf": r.get("viral_orf", ""),
                "host_protein": r.get("host_protein", ""),
                "host_gene": r.get("host_gene", ""),
                "ipsae": num(r.get("ipsae")),
                "if_plddt": num(r.get("if_plddt")),
                "pdockq2": num(r.get("pdockq2")),
                "seeds_passed": int(num(r.get("seeds_passed"), 0) or 0),
                "uvar_status": r.get("uvar_status", ""),
                "host_priming_fc": num(r.get("host_priming_log2fc")),
                "rationale": r.get("rationale", ""),
            }
        )
    return {"where": where, "n": len(items), "rows": items}


def main() -> None:
    SITE.mkdir(parents=True, exist_ok=True)
    cfg = load_env(ROOT / "config" / "tillicum.env")
    phases_doc = yaml.safe_load((ROOT / "data" / "phases.yaml").read_text(encoding="utf-8"))

    gannet_url = os.environ.get("GANNET_URL") or cfg.get("GANNET_URL")
    gannet_ok = bool(check_url(gannet_url)) if gannet_url else False

    phase0 = None
    if PHASE0_SNAP.exists():
        phase0 = json.loads(PHASE0_SNAP.read_text(encoding="utf-8"))
        phase0["from_snapshot"] = not (RESULTS / "phase0_triage" / "oshv1_uvar_orfs.tsv").exists()

    msa_rows, msa_where = load_tsv("phase2_msas/msa_depth.tsv", gannet_url if gannet_ok else None)
    arm_rows, arm_where = load_tsv("phase5_calibration/arm_rates.tsv", gannet_url if gannet_ok else None)
    cal_rows, cal_where = load_tsv("phase5_calibration/structural_calibration.tsv", gannet_url if gannet_ok else None)
    rep_rows, rep_where = load_tsv("phase5_replication/replication_set.tsv", gannet_url if gannet_ok else None)
    cand_rows, cand_where = load_tsv("phase6_triage/priming_candidates.tsv", gannet_url if gannet_ok else None)

    arm_rates_map = {r.get("arm"): r for r in arm_rows if r.get("arm")}

    arms = []
    for a in phases_doc.get("arms", []):
        arm_id = a["id"]
        stage = a.get("stage", "designed")
        if rep_rows:
            stage = "replicated"
        elif cal_rows or arm_rows:
            stage = "calibrated"
        elif msa_rows and stage == "designed":
            stage = "msas"

        rate_rec = arm_rates_map.get(arm_id, {})
        arms.append(
            {
                **a,
                "stage": stage,
                "stage_index": STAGE_INDEX.get(stage, 0),
                "runs": int(num(rate_rec.get("n_pairs"), 0) or 0) if rate_rec else None,
                "hits": int(num(rate_rec.get("n_hits"), 0) or 0) if rate_rec else None,
                "rate_pct": num(rate_rec.get("rate_pct")) if rate_rec else None,
                "ci_lo": num(rate_rec.get("cluster_ci_lo")) if rate_rec else None,
                "ci_hi": num(rate_rec.get("cluster_ci_hi")) if rate_rec else None,
            }
        )

    phases = phases_doc.get("phases", [])
    done_count = sum(1 for p in phases if p.get("status") == "done")
    in_prog = [p["title"] for p in phases if p.get("status") == "in_progress"]

    total_seed1_pairs = sum(a.get("planned_pairs", 0) for a in arms)
    total_new_msas = sum(a.get("new_msas", 0) for a in arms)
    total_seed1_h200_h = round(sum(float(a.get("est_h200_h", 0.0)) for a in arms), 1)
    rep_summary = parse_replication(rep_rows, rep_where) if rep_rows else None

    sources = [
        {
            "what": f"OsHV-1 RefSeq ({cfg.get('OSHV_REF_ACCESSION', 'NC_005881.2')})",
            "url": f"https://www.ncbi.nlm.nih.gov/nuccore/{cfg.get('OSHV_REF_ACCESSION', 'NC_005881.2')}",
            "found": check_url(
                f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=nuccore&id={cfg.get('OSHV_REF_ACCESSION', 'NC_005881.2')}&retmode=json"
            ),
        },
        {
            "what": f"OsHV-1 uVarA ({cfg.get('OSHV_UVAR_ACCESSION', 'KY242785.1')})",
            "url": f"https://www.ncbi.nlm.nih.gov/nuccore/{cfg.get('OSHV_UVAR_ACCESSION', 'KY242785.1')}",
            "found": check_url(
                f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=nuccore&id={cfg.get('OSHV_UVAR_ACCESSION', 'KY242785.1')}&retmode=json"
            ),
        },
        {
            "what": f"C. gigas xbMagGiga1.1 ({cfg.get('CGIGAS_ACCESSION', 'GCF_963853765.1')})",
            "url": f"https://www.ncbi.nlm.nih.gov/datasets/genome/{cfg.get('CGIGAS_ACCESSION', 'GCF_963853765.1')}/",
            "found": check_url(
                f"https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{cfg.get('CGIGAS_ACCESSION', 'GCF_963853765.1')}/dataset_report"
            ),
        },
        {
            "what": "Gannet results mirror",
            "url": gannet_url,
            "found": gannet_ok if gannet_url else None,
        },
    ]

    payload = {
        "generated_at": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "commit": git_commit(),
        "repo_url": REPO_URL,
        "gannet_url": gannet_url,
        "gannet_available": gannet_ok,
        "compute": {
            "cluster": "UW Hyak Tillicum",
            "account": cfg.get("HYAK_ACCOUNT", "srlab"),
            "partition": cfg.get("GPU_PARTITION", "gpu-h200"),
            "gpu": "NVIDIA H200 141 GB HBM3",
            "boltz_version": cfg.get("BOLTZ_VERSION", "2.2.1"),
            "ipsae_threshold": float(cfg.get("IPSAE_THRESHOLD", "0.7007")),
            "if_plddt_threshold": float(cfg.get("IF_PLDDT_THRESHOLD", "78.39")),
            "free_gpu_hours": 100,
            "rate_usd_per_gpu_h": 0.90,
        },
        "stages": STAGES,
        "totals": {
            "phases": len(phases),
            "phases_done": done_count,
            "in_progress": in_prog,
            "planned_seed1_pairs": total_seed1_pairs,
            "planned_replication_runs": 1300,
            "planned_new_msas": total_new_msas,
            "est_seed1_h200_h": total_seed1_h200_h,
            "est_total_h200_h": round(total_seed1_h200_h + 12.7, 1),
            "seed_stable_hits": rep_summary["hits_3of3"] if rep_summary else None,
        },
        "phases": phases,
        "arms": arms,
        "phase0": phase0,
        "msa_depth": parse_msa_depth(msa_rows, msa_where) if msa_rows else None,
        "calibration": parse_calibration(cal_rows, cal_where) if cal_rows else None,
        "replication": rep_summary,
        "candidates": parse_candidates(cand_rows, cand_where) if cand_rows else None,
        "sources": sources,
        "open_decisions": phases_doc.get("open_decisions", []),
    }

    (SITE / "data.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(
        f"Built site/data.json ({len(arms)} arms, {total_seed1_pairs:,} planned seed-1 pairs, "
        f"{done_count}/{len(phases)} phases done)"
    )


if __name__ == "__main__":
    main()
