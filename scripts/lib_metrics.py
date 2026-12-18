#!/usr/bin/env python3
"""Interface metric extraction for project-oshv-ppi.

VENDORED from project-shell-fold/bundle_src/scripts/collect_metrics.py and
trimmed to the scoring functions. Reused rather than reimplemented so that
ipSAE / interface-pLDDT values stay numerically comparable with the
101-caligus-ppi-v2 campaign that produced the inherited calibration
thresholds (ipSAE >= 0.7007, interface pLDDT >= 78.39).

Carries forward that campaign's measured finding, restated in PLAN.md 2.4:
pDockQ saturates and is anti-predictive here, so it is a descriptive column
and is never thresholded. Buried surface area likewise.
"""
import csv
import json
import math
import os
from pathlib import Path

CONTACT_A = 8.0
INTERFACE_A = 10.0
IPSAE_PAE_CUTOFF = 10.0

COLS = ["uid", "arm", "seed", "viral_protein_id", "host_protein_id", "status",
        "iptm", "ptm", "iptm_groups", "pdockq2", "ipsae",
        "interface_plddt", "mean_plddt", "pdockq", "buried_sasa",
        "n_interface_contacts", "msa_depth_a", "msa_depth_b", "oom_fallback"]


def norm_plddt(val):
    """Normalize pLDDT to [0, 100] regardless of whether the source wrote [0, 1] or [0, 100]."""
    return val * 100.0 if val <= 1.0 else val


def fasta_lengths(path):
    out, acc, n = {}, None, 0
    if not path.exists():
        return out
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if acc:
                out[acc] = n
            acc, n = line[1:].split()[0], 0
        else:
            n += len(line.strip())
    if acc:
        out[acc] = n
    return out


def residues(cif_path):
    """CB (CA for glycine) per chain, with pLDDT in the B-factor column."""
    chains = {}
    txt = Path(cif_path).read_text()
    if txt.lstrip().startswith("data_"):
        hdr, rows_started, idx = [], False, {}
        for line in txt.splitlines():
            s = line.strip()
            if s.startswith("_atom_site."):
                hdr.append(s.split(".", 1)[1])
                continue
            if hdr and not rows_started:
                if s.startswith("#") or not s:
                    continue
                idx = {k: i for i, k in enumerate(hdr)}
                rows_started = True
            if rows_started:
                if s.startswith("#") or not s:
                    break
                f = s.split()
                if len(f) < len(hdr):
                    continue
                try:
                    atom = f[idx.get("label_atom_id", 0)]
                    comp = f[idx.get("label_comp_id", 0)]
                    ch = f[idx.get("label_asym_id", 0)]
                    if atom != ("CA" if comp == "GLY" else "CB"):
                        continue
                    chains.setdefault(ch, []).append({
                        "id": int(float(f[idx["label_seq_id"]])),
                        "xyz": (float(f[idx["Cartn_x"]]), float(f[idx["Cartn_y"]]),
                                float(f[idx["Cartn_z"]])),
                        "plddt": float(f[idx.get("B_iso_or_equiv", 0)]),
                    })
                except (KeyError, ValueError, IndexError):
                    continue
    else:
        for line in txt.splitlines():
            if not line.startswith("ATOM"):
                continue
            name, comp = line[12:16].strip(), line[17:20].strip()
            if name != ("CA" if comp == "GLY" else "CB"):
                continue
            try:
                chains.setdefault(line[21], []).append({
                    "id": int(line[22:26]),
                    "xyz": (float(line[30:38]), float(line[38:46]), float(line[46:54])),
                    "plddt": float(line[60:66])})
            except ValueError:
                continue
    return chains


def interface(chains):
    ids = sorted(chains)
    if len(ids) < 2:
        return [], [], 0
    A, B = chains[ids[0]], chains[ids[1]]
    contacts, inA, inB = 0, set(), set()
    for i, a in enumerate(A):
        for j, b in enumerate(B):
            d = math.dist(a["xyz"], b["xyz"])
            if d <= CONTACT_A:
                contacts += 1
            if d <= INTERFACE_A:
                inA.add(i)
                inB.add(j)
    return [A[i] for i in sorted(inA)], [B[j] for j in sorted(inB)], contacts


def pdockq(if_plddt, n_contacts):
    """Carried for description only. Saturates at 0.742 and reads 0.728 at 50 contacts."""
    if n_contacts <= 0:
        return 0.0
    x = if_plddt * math.log(n_contacts)
    return 0.724 / (1 + math.exp(-0.052 * (x - 152.611))) + 0.018


def cross_group_iptm(conf):
    """pair_chains_iptm restricted to (side-A, side-B) pairs.

    Global ipTM averages in intra-side interfaces that were never perturbed, so it
    reads high on a complex whose actual interface is nonsense.
    """
    m = conf.get("pair_chains_iptm")
    if not isinstance(m, dict):
        return conf.get("iptm")
    keys = sorted(m)
    if len(keys) < 2:
        return conf.get("iptm")
    a, b = keys[0], keys[1]
    vals = []
    for x, y in ((a, b), (b, a)):
        row = m.get(x)
        if isinstance(row, dict) and y in row:
            try:
                vals.append(float(row[y]))
            except (TypeError, ValueError):
                pass
    return sum(vals) / len(vals) if vals else conf.get("iptm")


def pae_scores(pae_path, ifA, ifB, n_res_a, if_plddt):
    """Compute pDockQ2 (Zhu 2023) and ipSAE (Dunbrack 2025) from the full PAE matrix."""
    try:
        import numpy as np
    except ImportError:
        return None, None
    try:
        z = np.load(pae_path)
        M = z[z.files[0]]
    except Exception:
        return None, None
    if M.ndim != 2 or n_res_a <= 0 or n_res_a >= M.shape[0]:
        return None, None

    # --- ipSAE (Dunbrack 2025) ---
    # Directional max over aligned residues with PAE_ij < IPSAE_PAE_CUTOFF (10 A),
    # with d0 parameterized by each residue's count of low-PAE partner residues.
    def _dir_ipsae(sub):
        best = 0.0
        for row in sub:
            valid = row[row < IPSAE_PAE_CUTOFF]
            n0 = len(valid)
            if n0 == 0:
                continue
            d0 = max(1.0, 1.24 * (n0 - 15) ** (1.0 / 3.0) - 1.8) if n0 > 15 else 1.0
            sc = float(np.mean(1.0 / (1.0 + (valid / d0) ** 2)))
            if sc > best:
                best = sc
        return best

    ipsae = max(_dir_ipsae(M[:n_res_a, n_res_a:]), _dir_ipsae(M[n_res_a:, :n_res_a]))

    # --- pDockQ2 (Zhu et al. 2023) ---
    # Sigmoid on x = mean_if_plddt * mean(1 / (1 + (PAE_ij / 10)^2)) over interface residues.
    ia = [r["id"] - 1 for r in ifA if 0 <= r["id"] - 1 < n_res_a]
    ib = [r["id"] - 1 + n_res_a for r in ifB if n_res_a <= r["id"] - 1 + n_res_a < M.shape[1]]
    if not ia or not ib:
        return 0.0, ipsae
    pae_ab = M[np.ix_(ia, ib)]
    pae_ba = M[np.ix_(ib, ia)]
    pae_mean_scaled = 0.5 * (
        float(np.mean(1.0 / (1.0 + (pae_ab / 10.0) ** 2)))
        + float(np.mean(1.0 / (1.0 + (pae_ba / 10.0) ** 2)))
    )
    x = norm_plddt(if_plddt) * pae_mean_scaled
    pdq2 = 1.31 / (1.0 + math.exp(-0.084 * (x - 84.733))) + 0.005
    return pdq2, ipsae




# --------------------------------------------------------------- buried SASA

def _sphere(n=92):
    """Golden-spiral points on a unit sphere, for Shrake-Rupley."""
    import math as _m
    pts = []
    off = 2.0 / n
    inc = _m.pi * (3.0 - _m.sqrt(5.0))
    for k in range(n):
        y = k * off - 1.0 + off / 2.0
        r = _m.sqrt(max(0.0, 1.0 - y * y))
        phi = k * inc
        pts.append((_m.cos(phi) * r, y, _m.sin(phi) * r))
    return pts


VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "H": 1.20}


def all_atoms(cif_path):
    """All heavy atoms per chain: (chain, element, x, y, z)."""
    out = {}
    txt = Path(cif_path).read_text()
    if not txt.lstrip().startswith("data_"):
        return out
    hdr, started, idx = [], False, {}
    for line in txt.splitlines():
        s = line.strip()
        if s.startswith("_atom_site."):
            hdr.append(s.split(".", 1)[1])
            continue
        if hdr and not started:
            if s.startswith("#") or not s:
                continue
            idx = {k: i for i, k in enumerate(hdr)}
            started = True
        if started:
            if s.startswith("#") or not s:
                break
            f = s.split()
            if len(f) < len(hdr):
                continue
            try:
                el = f[idx.get("type_symbol", 0)].upper()
                if el == "H":
                    continue
                out.setdefault(f[idx["label_asym_id"]], []).append(
                    (el, float(f[idx["Cartn_x"]]), float(f[idx["Cartn_y"]]),
                     float(f[idx["Cartn_z"]])))
            except (KeyError, ValueError, IndexError):
                continue
    return out


def buried_sasa(cif_path, probe=1.4, n_pts=92):
    """BSA = SASA(A) + SASA(B) - SASA(AB), by Shrake-Rupley.

    Descriptive only. PLAN.md 2.4 excludes BSA from thresholding because it
    was anti-predictive in caligus-ppi-v2 (AUROC 0.351).
    """
    try:
        import numpy as np
    except ImportError:
        return None
    chains = all_atoms(cif_path)
    ids = sorted(chains)
    if len(ids) < 2:
        return None
    sph = np.array(_sphere(n_pts))

    def sasa(atoms):
        if not atoms:
            return 0.0
        xyz = np.array([[a[1], a[2], a[3]] for a in atoms])
        rad = np.array([VDW.get(a[0], 1.70) for a in atoms]) + probe
        total = 0.0
        for i in range(len(atoms)):
            d = np.linalg.norm(xyz - xyz[i], axis=1)
            near = np.where((d < rad + rad[i]) & (d > 0))[0]
            if len(near) == 0:
                total += 4.0 * np.pi * rad[i] ** 2
                continue
            pts = xyz[i] + sph * rad[i]
            dd = np.linalg.norm(pts[:, None, :] - xyz[near][None, :, :], axis=2)
            acc = np.all(dd >= rad[near][None, :], axis=1)
            total += 4.0 * np.pi * rad[i] ** 2 * acc.mean()
        return float(total)

    A, B = chains[ids[0]], chains[ids[1]]
    try:
        return max(0.0, sasa(A) + sasa(B) - sasa(A + B))
    except Exception:                                      # noqa: BLE001
        return None
