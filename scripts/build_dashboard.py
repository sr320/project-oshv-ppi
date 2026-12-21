#!/usr/bin/env python3
"""Build site/data.json for the project-oshv-ppi GitHub Pages dashboard.

Reads:
  - data/phases.yaml
  - config/tillicum.env
  - metadata/phase0_snapshot.json
  - Downstream TSVs and phase summaries from results/ ->
    metadata/results_snapshot/ (nested or flat) -> $GANNET_URL
  - Live reachability checks on NCBI & gannet inputs
"""

from __future__ import annotations

import csv
import datetime as dt
import io
import json
import os
import shlex
import statistics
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
            try:
                parts = shlex.split(v, comments=True)
            except ValueError:
                parts = [v.strip().strip('"').strip("'")]
            env[k.strip()] = parts[0] if parts else ""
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


def _local_candidates(rel_paths: list[str]):
    """Yield (label, path) for each place a result file may live locally.

    results/ mirrors the pipeline layout. metadata/results_snapshot/ is tried
    both nested (as scripts/sync_to_gannet.py writes it) and flat (as files
    committed by hand have been), so either layout reaches the dashboard.
    """
    for rel in rel_paths:
        yield f"results/{rel}", RESULTS / rel
    for rel in rel_paths:
        yield f"snapshot/{rel}", SNAPSHOT / rel
    seen = set()
    for rel in rel_paths:
        name = Path(rel).name
        if name not in seen:
            seen.add(name)
            yield f"snapshot/{name}", SNAPSHOT / name


def load_text(rel_paths: list[str], gannet_url: str | None) -> tuple[str | None, str | None]:
    for label, p in _local_candidates(rel_paths):
        if p.exists() and p.stat().st_size > 0:
            return p.read_text(encoding="utf-8", errors="replace"), label
    if gannet_url:
        for rel in rel_paths:
            txt = http_get(f"{gannet_url.rstrip('/')}/results/{rel}")
            if txt:
                return txt, f"gannet/{rel}"
    return None, None


def load_tsv(rel_paths: list[str] | str, gannet_url: str | None) -> tuple[list[dict], str | None]:
    """Load TSV rows from the first of rel_paths found locally or on gannet."""
    if isinstance(rel_paths, str):
        rel_paths = [rel_paths]
    txt, where = load_text(rel_paths, gannet_url)
    if not txt:
        return [], None
    return list(csv.DictReader(io.StringIO(txt), delimiter="\t")), where


def load_json(rel_paths: list[str] | str, gannet_url: str | None) -> tuple[dict | None, str | None]:
    if isinstance(rel_paths, str):
        rel_paths = [rel_paths]
    txt, where = load_text(rel_paths, gannet_url)
    if not txt:
        return None, None
    try:
        return json.loads(txt), where
    except json.JSONDecodeError:
        return None, None


def num(val: str | None, default: float | None = None) -> float | None:
    if val is None or val == "" or str(val).lower() in ("na", "nan", "none"):
        return default
    try:
        return float(val)
    except ValueError:
        return default


def parse_msa_depth(rows: list[dict], where: str) -> dict:
    strata = {"<50": 0, "50–500": 0, "≥500": 0}
    names = ("viral", "host", "benchmark", "shuffled")
    groups = {g: dict(strata) for g in names}
    depths: dict[str, list[int]] = {g: [] for g in names}
    for r in rows:
        d = int(num(r.get("msa_depth"), 0) or 0)
        label = "<50" if d < 50 else "50–500" if d < 500 else "≥500"
        strata[label] += 1
        sp = (r.get("species") or "").lower()
        # Residue-shuffled controls (species oshv1_shuffled, or arm C in older
        # manifests) fold with a query-only MSA; counting them as viral would
        # drag the viral depth median toward 1.
        arm = (r.get("arm_set") or r.get("arm") or "").strip()
        if "shuf" in sp or "|shuf" in (r.get("chain_id") or "") or arm == "C":
            g = "shuffled"
        elif "oshv" in sp or "viral" in sp:
            g = "viral"
        elif "pdb" in sp or "benchmark" in sp:
            g = "benchmark"
        else:
            g = "host"
        groups[g][label] += 1
        depths[g].append(d)

    def med(xs: list[int]) -> float | None:
        return statistics.median(xs) if xs else None

    return {
        "where": where,
        "n_chains": len(rows),
        "strata": [
            {
                "label": k,
                "n": v,
                "viral": groups["viral"][k],
                "host": groups["host"][k],
                "benchmark": groups["benchmark"][k],
                "shuffled": groups["shuffled"][k],
            }
            for k, v in strata.items()
        ],
        "n_viral": len(depths["viral"]),
        "n_host": len(depths["host"]),
        "n_benchmark": len(depths["benchmark"]),
        "n_shuffled": len(depths["shuffled"]),
        "median_viral": med(depths["viral"]),
        "median_host": med(depths["host"]),
        "median_benchmark": med(depths["benchmark"]),
    }


def parse_calibration(rows: list[dict], where: str) -> dict:
    """Normalise either calibration layout into one row shape.

    Phase 3 (scripts/03_calibrate.py) writes one row per metric against the R1
    null. Phase 5 (scripts/05_replicate_and_calibrate.py) writes one row per
    metric x null arm x depth stratum and carries no sensitivity columns.
    """
    items = []
    for r in rows:
        items.append(
            {
                "metric": r.get("metric", ""),
                "null_arm": r.get("null_arm") or "R1",
                "depth_stratum": r.get("depth_stratum") or "all",
                "n_null": num(r.get("n_null")),
                "auroc": num(r.get("auroc_P_vs_null") or r.get("auroc_P_vs_R1")),
                "auroc_shuffled": num(r.get("auroc_P_vs_C")),
                "cutoff_5pct": num(r.get("cutoff_5pct_fpr")),
                "cutoff_1pct": num(r.get("cutoff_1pct_fpr")),
                "sens_5pct": num(r.get("sens_at_5pct")),
                "sens_1pct": num(r.get("sens_at_1pct")),
                "inherited": num(r.get("inherited")),
                "sens_inherited": num(r.get("sens_at_inherited")),
                "fpr_inherited": num(r.get("fpr_at_inherited")),
            }
        )
    phase = "5" if "phase5" in (where or "") or any(r.get("null_arm") for r in rows) else "3"
    return {"where": where, "phase": phase, "rows": items}


def parse_replication(rows: list[dict], where: str) -> dict:
    """Summarise results/phase5_replication/seed_stability.tsv."""
    hits = [r for r in rows if (r.get("seed1_class") or "").lower() == "hit"]
    non_hits = [r for r in rows if (r.get("seed1_class") or "").lower() != "hit"]
    c_seeds = Counter(int(num(r.get("seeds_hit"), 0) or 0) for r in hits)
    promoted = sum(1 for r in non_hits if (num(r.get("seeds_hit"), 0) or 0) >= 1)
    return {
        "where": where,
        "n_runs": sum(max(int(num(r.get("seeds_scored"), 0) or 0) - 1, 0) for r in rows),
        "n_hits": len(hits),
        "hits_3of3": sum(int(num(r.get("seed_stable_3of3"), 0) or 0) for r in hits),
        "hits_2of3": c_seeds[2],
        "hits_1of3": c_seeds[1],
        "n_non_hits": len(non_hits),
        "non_hits_promoted": promoted,
        "promiscuous": sum(int(num(r.get("promiscuous_chain"), 0) or 0) for r in rows),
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

    g = gannet_url if gannet_ok else None
    msa_rows, msa_where = load_tsv("phase2_msas/msa_depth.tsv", g)
    arm_rows, arm_where = load_tsv("phase5_calibration/arm_rates.tsv", g)
    # Phase 5's depth-stratified calibration supersedes Phase 3's once it exists.
    cal_rows, cal_where = load_tsv(
        ["phase5_calibration/structural_calibration.tsv", "phase3_calibration/structural_calibration.tsv"], g
    )
    rep_rows, rep_where = load_tsv("phase5_replication/seed_stability.tsv", g)
    cand_rows, cand_where = load_tsv("phase6_triage/priming_candidates.tsv", g)
    p1, _ = load_json("phase1_constructs/phase1_summary.json", g)
    p2, _ = load_json("phase2_msas/phase2_summary.json", g)
    p3, _ = load_json("phase3_calibration/phase3_summary.json", g)
    p1, p2, p3 = p1 or {}, p2 or {}, p3 or {}

    arm_rates_map = {r.get("arm"): r for r in arm_rows if r.get("arm")}
    built_pairs = p1.get("pairs_by_arm") or {}
    throughput = num(str(p3.get("throughput_pairs_per_gpu_h", "")))
    msas_done = bool(p2.get("complete")) or bool(msa_rows)
    replicated_arms = {r.get("arm") for r in rep_rows}

    def pct(v: str | None) -> float | None:
        x = num(v)
        return None if x is None else round(x * 100, 4)

    arms = []
    for a in phases_doc.get("arms", []):
        arm_id = a["id"]
        rate_rec = arm_rates_map.get(arm_id, {})
        # Stage is per arm. Arm P is folded in full by Phase 3; every other arm
        # is only sampled there, so it counts as folded once Phase 4/5 score it.
        stage = a.get("stage", "designed")
        if arm_id in replicated_arms:
            stage = "replicated"
        elif rate_rec:
            stage = "calibrated"
        elif arm_id == "P" and p3.get("pairs_folded"):
            stage = "folded"
        elif msas_done:
            stage = "msas"

        pairs = built_pairs.get(arm_id)
        est_h = a.get("est_h200_h")
        if throughput and pairs is not None:
            est_h = round(pairs / throughput, 1)
        arms.append(
            {
                **a,
                "pairs": pairs if pairs is not None else a.get("planned_pairs", 0),
                "pairs_built": pairs,
                "est_h200_h": est_h,
                "stage": stage,
                "stage_index": STAGE_INDEX.get(stage, 0),
                "runs": int(num(rate_rec.get("n_pairs"), 0) or 0) if rate_rec else None,
                "hits": int(num(rate_rec.get("n_hits"), 0) or 0) if rate_rec else None,
                "rate_pct": pct(rate_rec.get("hit_rate")) if rate_rec else None,
                "ci_lo": pct(rate_rec.get("ci95_lo")) if rate_rec else None,
                "ci_hi": pct(rate_rec.get("ci95_hi")) if rate_rec else None,
                "enrichment": num(rate_rec.get("enrichment_vs_r1")) if rate_rec else None,
            }
        )

    phases = phases_doc.get("phases", [])
    done_count = sum(1 for p in phases if p.get("status") == "done")
    in_prog = [p["title"] for p in phases if p.get("status") == "in_progress"]
    next_phase = next((p for p in phases if p.get("status") != "done"), None)

    planned_pairs = sum(a.get("planned_pairs", 0) for a in arms)
    total_pairs = sum(a["pairs"] for a in arms)
    total_new_msas = p2.get("chains_total") or sum(a.get("new_msas", 0) for a in arms)
    rep_summary = parse_replication(rep_rows, rep_where) if rep_rows else None
    planned_rep_runs = 1300

    # GPU budget. With a measured Phase 3 throughput every figure derives from
    # it; before that, fall back to the plan's per-arm estimates.
    free_h = 100
    if throughput:
        # P and C are scored by Phase 3, so the Phase 4 screen is the rest.
        screen_pairs = sum(a["pairs"] for a in arms if a["id"] not in ("P", "C"))
        budget = {
            "measured": True,
            "throughput_pairs_per_gpu_h": throughput,
            "calibration_h": round(float(p3.get("elapsed_hours") or 0), 1),
            "screen_pairs": screen_pairs,
            "screen_h": round(screen_pairs / throughput, 1),
            "replication_h": round(planned_rep_runs / throughput, 1),
        }
    else:
        budget = {
            "measured": False,
            "throughput_pairs_per_gpu_h": None,
            "calibration_h": 0.0,
            "screen_pairs": total_pairs,
            "screen_h": round(sum(float(a.get("est_h200_h") or 0) for a in arms), 1),
            "replication_h": 12.7,
        }
    budget["total_h"] = round(budget["calibration_h"] + budget["screen_h"] + budget["replication_h"], 1)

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
    ]
    snapshot_loaded = [w for w in (msa_where, cal_where, arm_where, rep_where, cand_where) if w]

    payload = {
        "generated_at": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "commit": git_commit(),
        "repo_url": REPO_URL,
        "gannet_url": gannet_url,
        "gannet_available": gannet_ok,
        "results_from": sorted({w.split("/", 1)[0] for w in snapshot_loaded}),
        "compute": {
            "cluster": "UW Hyak Tillicum",
            "account": cfg.get("HYAK_ACCOUNT", "srlab"),
            "partition": cfg.get("GPU_PARTITION", "gpu-h200"),
            "gpu": "NVIDIA H200 141 GB HBM3",
            "boltz_version": cfg.get("BOLTZ_VERSION", "2.2.1"),
            "ipsae_threshold": float(cfg.get("IPSAE_THRESHOLD", "0.7007")),
            "if_plddt_threshold": float(cfg.get("IF_PLDDT_THRESHOLD", "78.39")),
            "free_gpu_hours": free_h,
            "rate_usd_per_gpu_h": 0.90,
        },
        "stages": STAGES,
        "totals": {
            "phases": len(phases),
            "phases_done": done_count,
            "in_progress": in_prog,
            "next_phase": {"id": next_phase["id"], "title": next_phase["title"]} if next_phase else None,
            "pairs": total_pairs,
            "pairs_are_built": bool(built_pairs),
            "planned_seed1_pairs": planned_pairs,
            "pairs_dropped_over_cap": p1.get("pairs_dropped_over_cap"),
            "unique_chains": p1.get("unique_chains"),
            "planned_replication_runs": planned_rep_runs,
            "msas": total_new_msas,
            "msas_complete": bool(p2.get("complete")),
            "seed_stable_hits": rep_summary["hits_3of3"] if rep_summary else None,
        },
        "budget": budget,
        "phase3": (
            {
                "pairs_folded": p3.get("pairs_folded"),
                "no_interface": p3.get("no_interface"),
                "clean_extraction": p3.get("clean_extraction"),
                "throughput_pairs_per_gpu_h": throughput,
                "n_P": (p3.get("calibration") or {}).get("ipsae", {}).get("n_P"),
                "n_R1": (p3.get("calibration") or {}).get("ipsae", {}).get("n_R1"),
                "n_C": (p3.get("calibration") or {}).get("ipsae", {}).get("n_C"),
                "depth_stratified_ipsae_null": p3.get("depth_stratified_ipsae_null"),
            }
            if p3
            else None
        ),
        "phases": phases,
        "arms": arms,
        "phase0": phase0,
        "msa_depth": parse_msa_depth(msa_rows, msa_where) if msa_rows else None,
        "calibration": parse_calibration(cal_rows, cal_where) if cal_rows else None,
        "replication": rep_summary,
        "candidates": parse_candidates(cand_rows, cand_where) if cand_rows else None,
        "sources": sources,
        "open_decisions": phases_doc.get("open_decisions", []),
        "resolved_decisions": phases_doc.get("resolved_decisions", []),
    }

    (SITE / "data.json").write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(
        f"Built site/data.json ({len(arms)} arms, {total_pairs:,} seed-1 pairs, {budget['total_h']} GPU-h est., "
        f"{done_count}/{len(phases)} phases done)"
    )


if __name__ == "__main__":
    main()
