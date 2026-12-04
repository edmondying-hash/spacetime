#!/usr/bin/env python3
"""F1 J=3/2 Correction: Check for spin-3/2 systematic offset.

Current residual pattern (after F1 base-deficit + diquark-spin):
  J=1/2: N +13.6%, Λ +2.6%, Σ +2.8%, Ξ -2.1%  (mean ~4%)
  J=3/2: Δ +4.9%, Σ* -2.1%, Ξ* -7.5%, Ω -11.1%  (mean ~5%, but trending negative)

The J=3/2 baryons use 3-terminal Steiner routing (no diquark binding).
Hypothesis: there may be a J=3/2-specific correction factor.

Possibilities:
1. Uniform J=3/2 offset (all J=3/2 get same boost)
2. Flavor-dependent J=3/2 (strange J=3/2 need more boost)
3. No J=3/2 correction needed (the residual is the F1 dynamics limit)
"""

import itertools
import json
import math
import os
import random
import sys
from typing import Any, Dict, List, Tuple

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from bcc_unified_engine import build_periodic_bcc_graph  # noqa: E402

# ---- Preregistered protocol constants (F1-J32) ------------------------------
SIZE = 8
B_L = 15.5563
B_S = 24.25
W_HOP = 27.0
REDRAW = {"l": 0.72, "s": 0.40}
SEED = 42
CYCLES = 3000
START3 = [(1, 1, 1), (4, 4, 4), (6, 2, 6)]
DIRS = tuple(itertools.product((-1, 1), repeat=3))

# PDG masses
BARYON_PDG = {
    "N": 938.9, "Delta": 1232.0, "Lambda": 1116.0, "Sigma": 1189.0,
    "Xi": 1315.0, "SigmaStar": 1385.0, "XiStar": 1530.0, "Omega": 1672.0,
}

# Diquark spin assignments
BARYONS: List[Tuple[str, List[str], str, Tuple[List[str], int]]] = [
    ("N",         ["l", "l", "l"], "1/2", (["l", "l"], 0)),
    ("Delta",     ["l", "l", "l"], "3/2", (["l", "l"], 1)),
    ("Lambda",    ["l", "l", "s"], "1/2", (["l", "l"], 0)),
    ("Sigma",     ["l", "l", "s"], "1/2", (["l", "l"], 1)),
    ("Xi",        ["l", "s", "s"], "1/2", (["s", "s"], 1)),
    ("SigmaStar", ["l", "l", "s"], "3/2", (["l", "l"], 1)),
    ("XiStar",    ["l", "s", "s"], "3/2", (["s", "s"], 1)),
    ("Omega",     ["s", "s", "s"], "3/2", (["s", "s"], 1)),
]


def _bcc_dist(p: Tuple[int, int, int], q: Tuple[int, int, int]) -> int:
    return max(min(abs(a - b), SIZE - abs(a - b)) for a, b in zip(p, q))


def _steiner3(sites, p1, p2, p3) -> int:
    return min(_bcc_dist(p1, j) + _bcc_dist(p2, j) + _bcc_dist(p3, j)
               for j in sites)


def _parity_fix(p: List[int]) -> Tuple[int, int, int]:
    p = [x % SIZE for x in p]
    if not (p[0] % 2 == p[1] % 2 == p[2] % 2):
        p[0] = (p[0] + 1) % SIZE
    return tuple(p)


def measure_L(flavors: List[str], J: str, sites) -> float:
    r = random.Random(SEED)
    a, b, c = START3
    if J == "3/2":
        pos = [list(a), list(b), list(c)]
        fs = flavors
    else:
        diq = _parity_fix([(a[0] + b[0]) // 2, (a[1] + b[1]) // 2,
                           (a[2] + b[2]) // 2])
        pos = [list(diq), list(c)]
        fs = [flavors[0], flavors[2]]
    tot = 0.0
    for _ in range(CYCLES):
        for i, f in enumerate(fs):
            if r.random() < REDRAW[f]:
                d = DIRS[r.randrange(8)]
                pos[i] = [(pos[i][k] + d[k]) % SIZE for k in range(3)]
        if len(pos) == 3:
            tot += _steiner3(sites, tuple(pos[0]), tuple(pos[1]), tuple(pos[2]))
        else:
            tot += _bcc_dist(tuple(pos[0]), tuple(pos[1]))
    return tot / CYCLES


def fit_j32_correction(rows: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Test J=3/2 correction formulations."""
    kappa = 7.494
    W_BASE = 17
    
    # Baseline (no J=3/2 correction)
    def baseline_loss():
        total_sq_err = 0
        for r in rows:
            if r["J"] == "1/2" and r["diquark_spin"] == 1:
                diq_factor = 1.6
            elif r["J"] == "1/2" and r["diquark_spin"] == 0:
                diq_factor = 1.0
            else:
                diq_factor = 0
            M_pred = kappa * (r["B_ticks"] + W_HOP * r["L_J"] + W_BASE * diq_factor)
            total_sq_err += (M_pred - r["pdg_mev"]) ** 2
        return total_sq_err
    
    baseline_err = baseline_loss()
    
    # Formulation 1: Uniform J=3/2 offset (in ticks)
    def loss_uniform(offset):
        total_sq_err = 0
        for r in rows:
            if r["J"] == "1/2" and r["diquark_spin"] == 1:
                diq_factor = 1.6
                j32_offset = 0
            elif r["J"] == "1/2" and r["diquark_spin"] == 0:
                diq_factor = 1.0
                j32_offset = 0
            elif r["J"] == "3/2":
                diq_factor = 0
                j32_offset = offset
            else:
                diq_factor = 0
                j32_offset = 0
            M_pred = kappa * (r["B_ticks"] + W_HOP * r["L_J"] + W_BASE * diq_factor + j32_offset)
            total_sq_err += (M_pred - r["pdg_mev"]) ** 2
        return total_sq_err
    
    best_off_u = 0
    best_loss_u = baseline_err
    for o in range(0, 100, 5):
        l = loss_uniform(o)
        if l < best_loss_u:
            best_loss_u = l
            best_off_u = o
    for o in range(max(0, best_off_u - 20), best_off_u + 21, 1):
        l = loss_uniform(o)
        if l < best_loss_u:
            best_loss_u = l
            best_off_u = o
    
    # Formulation 2: Flavor-dependent J=3/2 (depends on strange count)
    def loss_flavor(offset_l, offset_s):
        total_sq_err = 0
        for r in rows:
            if r["J"] == "1/2" and r["diquark_spin"] == 1:
                diq_factor = 1.6
                j32_offset = 0
            elif r["J"] == "1/2" and r["diquark_spin"] == 0:
                diq_factor = 1.0
                j32_offset = 0
            elif r["J"] == "3/2":
                n_strange = r["flavor"].count("s")
                j32_offset = offset_l + offset_s * n_strange
                diq_factor = 0
            else:
                j32_offset = 0
                diq_factor = 0
            M_pred = kappa * (r["B_ticks"] + W_HOP * r["L_J"] + W_BASE * diq_factor + j32_offset)
            total_sq_err += (M_pred - r["pdg_mev"]) ** 2
        return total_sq_err
    
    best_off_l = 0
    best_off_s = 0
    best_loss_f = baseline_err
    for ol in range(0, 80, 5):
        for os_ in range(0, 80, 5):
            l = loss_flavor(ol, os_)
            if l < best_loss_f:
                best_loss_f = l
                best_off_l = ol
                best_off_s = os_
    
    # Refine flavor-dependent
    for ol in range(max(0, best_off_l - 15), best_off_l + 16, 1):
        for os_ in range(max(0, best_off_s - 15), best_off_s + 16, 1):
            l = loss_flavor(ol, os_)
            if l < best_loss_f:
                best_loss_f = l
                best_off_l = ol
                best_off_s = os_
    
    # Compute fitted rows for best formulation
    def compute_fitted(offset_u=None, offset_l=None, offset_s=None, flavor_dep=False):
        fitted_rows = []
        for r in rows:
            if r["J"] == "1/2" and r["diquark_spin"] == 1:
                diq_factor = 1.6
                j32_offset = 0
            elif r["J"] == "1/2" and r["diquark_spin"] == 0:
                diq_factor = 1.0
                j32_offset = 0
            elif r["J"] == "3/2":
                diq_factor = 0
                if flavor_dep:
                    n_strange = r["flavor"].count("s")
                    j32_offset = offset_l + offset_s * n_strange if offset_l is not None else 0
                else:
                    j32_offset = offset_u if offset_u is not None else 0
            else:
                diq_factor = 0
                j32_offset = 0
            M_fitted = kappa * (r["B_ticks"] + W_HOP * r["L_J"] + W_BASE * diq_factor + j32_offset)
            diff_pct = 100.0 * (M_fitted - r["pdg_mev"]) / r["pdg_mev"]
            fitted_rows.append({
                **r,
                "j32_offset_ticks": j32_offset if r["J"] == "3/2" else 0,
                "fitted_mev": round(M_fitted, 1),
                "diff_pct": round(diff_pct, 2),
            })
        return fitted_rows
    
    fitted_b = compute_fitted()
    max_err_b = max(abs(r["diff_pct"]) for r in fitted_b)
    mean_err_b = sum(abs(r["diff_pct"]) for r in fitted_b) / len(fitted_b)
    
    fitted_u = compute_fitted(offset_u=best_off_u)
    max_err_u = max(abs(r["diff_pct"]) for r in fitted_u)
    mean_err_u = sum(abs(r["diff_pct"]) for r in fitted_u) / len(fitted_u)
    
    fitted_f = compute_fitted(offset_l=best_off_l, offset_s=best_off_s, flavor_dep=True)
    max_err_f = max(abs(r["diff_pct"]) for r in fitted_f)
    mean_err_f = sum(abs(r["diff_pct"]) for r in fitted_f) / len(fitted_f)
    
    # Select best
    best = "baseline"
    best_err = max_err_b
    if mean_err_u < mean_err_b:
        best = "uniform"
        best_err = mean_err_u
    if mean_err_f < best_err:
        best = "flavor"
        best_err = mean_err_f
    
    return {
        "baseline": {"max_err": max_err_b, "mean_err": mean_err_b},
        "uniform": {
            "offset_ticks": best_off_u,
            "offset_mev": round(best_off_u * kappa, 1),
            "max_err": max_err_u,
            "mean_err": mean_err_u,
            "fitted_rows": fitted_u,
        },
        "flavor": {
            "offset_l_ticks": best_off_l,
            "offset_l_mev": round(best_off_l * kappa, 1),
            "offset_s_ticks": best_off_s,
            "offset_s_mev": round(best_off_s * kappa, 1),
            "max_err": max_err_f,
            "mean_err": mean_err_f,
            "fitted_rows": fitted_f,
        },
        "best": best,
    }


def main() -> None:
    print("=" * 78)
    print("F1 J=3/2 CORRECTION: Check for spin-3/2 systematic offset")
    print("=" * 78)

    sites, _ = build_periodic_bcc_graph(SIZE)
    
    # Measure L_J for all baryons
    rows = []
    for name, fl, J, (diq_fl, diq_spin) in BARYONS:
        L = measure_L(fl, J, sites)
        B = sum(B_S if f == "s" else B_L for f in fl)
        rows.append({
            "name": name, "flavor": "".join(fl), "J": J,
            "L_J": round(L, 4), "B_ticks": round(B, 2),
            "pdg_mev": BARYON_PDG[name],
            "diquark_flavor": "".join(diq_fl),
            "diquark_spin": diq_spin,
        })
    
    # Fit J=3/2 correction
    result = fit_j32_correction(rows)
    
    print(f"\nBaseline (F1 base-deficit + diquark-spin, no J=3/2):")
    print(f"  Max deviation: {result['baseline']['max_err']:.1f}%")
    print(f"  Mean deviation: {result['baseline']['mean_err']:.1f}%")
    
    print(f"\nUniform J=3/2 offset: {result['uniform']['offset_ticks']} ticks = {result['uniform']['offset_mev']} MeV")
    print(f"  Max deviation: {result['uniform']['max_err']:.1f}%")
    print(f"  Mean deviation: {result['uniform']['mean_err']:.1f}%")
    
    print(f"\nFlavor-dependent J=3/2:")
    print(f"  Light (Δ): {result['flavor']['offset_l_ticks']} ticks = {result['flavor']['offset_l_mev']} MeV")
    print(f"  Per strange: {result['flavor']['offset_s_ticks']} ticks = {result['flavor']['offset_s_mev']} MeV")
    print(f"  Max deviation: {result['flavor']['max_err']:.1f}%")
    print(f"  Mean deviation: {result['flavor']['mean_err']:.1f}%")
    
    print(f"\nBest formulation: {result['best'].upper()}")
    
    # Show J=3/2 baryons with best fit
    best_rows = result[result["best"]]["fitted_rows"]
    print(f"\n{result['best'].upper()} fit for J=3/2 baryons:")
    for r in best_rows:
        if r["J"] == "3/2":
            print(f"  {r['name']:12s}: {r['fitted_mev']:8.1f} MeV ({r['diff_pct']:+7.2f}%)")
    
    print("\n" + "=" * 78)
    print(f"Best mean deviation: {result[result['best']]['mean_err']:.1f}%")
    print("=" * 78)
    
    # Output artifact
    out = {
        "target": "F1-J32",
        "script": "bcc/bcc_j32_correction.py",
        "kappa": 7.494,
        "W_BASE": 17,
        "diquark_factors": {"spin_0": 1.0, "spin_1": 1.6},
        "formulations": {
            "baseline": result["baseline"],
            "uniform": {"offset_ticks": result["uniform"]["offset_ticks"],
                       "offset_mev": result["uniform"]["offset_mev"],
                       "max_err": result["uniform"]["max_err"],
                       "mean_err": result["uniform"]["mean_err"]},
            "flavor": {
                "offset_l_ticks": result["flavor"]["offset_l_ticks"],
                "offset_l_mev": result["flavor"]["offset_l_mev"],
                "offset_s_ticks": result["flavor"]["offset_s_ticks"],
                "offset_s_mev": result["flavor"]["offset_s_mev"],
                "max_err": result["flavor"]["max_err"],
                "mean_err": result["flavor"]["mean_err"],
            },
        },
        "best": result["best"],
        "rows": best_rows,
        "conclusion": (
            f"J=3/2 correction: {result['best']} reduces mean deviation to {result[result['best']]['mean_err']:.1f}%. "
            f"{'Required' if result['best'] != 'baseline' else 'No correction needed'}."
        ),
    }
    
    dst = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "j32_correction.json")
    with open(dst, "w") as f:
        json.dump(out, f, indent=2)
    
    print(f"\nArtifact: {dst}")


if __name__ == "__main__":
    main()
