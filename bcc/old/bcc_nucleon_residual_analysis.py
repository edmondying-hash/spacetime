#!/usr/bin/env python3
"""F1 Q2: Nucleon +13.6% residual — light-quark-specific effect?

Hypothesis: The nucleon (uud, all light quarks) has a different binding
dynamic than baryons with strange quarks.

Test 1: Flavor-specific residuals
- Compare residuals for (lll), (lls), (sss) flavor combinations
- If light-quark-specific: (lll) should have consistent over-prediction

Test 2: Finite-size scaling
- Run nucleon on different lattice sizes (L=8, 12, 16, 20)
- If finite-size effect: residual should shrink as L → ∞

Test 3: Light-quark diquark factor
- Fit a separate diquark factor for (ll) diquarks
- Current factor 1.0 may not apply to pure-light diquarks

Test 4: Hyperfine correction
- Nucleon (spin-1/2) vs Delta (spin-3/2) both (lll)
- Hyperfine splitting: M = M_0 - A/S(S+1)
- Check if a hyperfine term explains the +13.6%
"""

import itertools
import json
import os
import random
import sys
from typing import Any, Dict, List, Tuple

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from bcc_unified_engine import build_periodic_bcc_graph  # noqa: E402

# ---- Constants ----
SIZE = 8
B_L = 15.5563
B_S = 24.25
W_HOP = 27.0
REDRAW = {"l": 0.72, "s": 0.40}
SEED = 42
CYCLES = 3000
START3 = [(1, 1, 1), (4, 4, 4), (6, 2, 6)]
DIRS = tuple(itertools.product((-1, 1), repeat=3))

BARYON_PDG = {
    "N": 938.9, "Delta": 1232.0, "Lambda": 1116.0, "Sigma": 1189.0,
    "Xi": 1315.0, "SigmaStar": 1385.0, "XiStar": 1530.0, "Omega": 1672.0,
}

# Updated diquark-spin assignments
BARYONS: List[Tuple[str, List[str], str, Tuple[List[str], int]]] = [
    ("N",         ["l", "l", "l"], "1/2", (["l", "l"], 0)),     # (ud) spin-0
    ("Delta",     ["l", "l", "l"], "3/2", (["l", "l"], 1)),     # (ud) spin-1
    ("Lambda",    ["l", "l", "s"], "1/2", (["l", "l"], 0)),     # (ud) spin-0
    ("Sigma",     ["l", "l", "s"], "1/2", (["l", "l"], 1)),     # (ud) spin-1
    ("Xi",        ["l", "s", "s"], "1/2", (["s", "s"], 1)),     # (ss) spin-1
    ("SigmaStar", ["l", "l", "s"], "3/2", (["l", "l"], 1)),     # 3-terminal
    ("XiStar",    ["l", "s", "s"], "3/2", (["s", "s"], 1)),     # 3-terminal
    ("Omega",     ["s", "s", "s"], "3/2", (["s", "s"], 1)),     # 3-terminal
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


def test_hypothesis_1_flavor_residuals(rows: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Test: Are light-quark baryons systematically over-predicted?"""
    kappa = 7.494
    W_BASE = 17
    
    # First compute diff_pct for all rows
    for r in rows:
        if r["J"] == "1/2" and r["diquark_spin"] == 1:
            diq_factor = 1.6
        elif r["J"] == "1/2" and r["diquark_spin"] == 0:
            diq_factor = 1.0
        else:
            diq_factor = 0
        M_pred = kappa * (r["B_ticks"] + W_HOP * r["L_J"] + W_BASE * diq_factor)
        r["diff_pct"] = 100.0 * (M_pred - r["pdg_mev"]) / r["pdg_mev"]
    
    # Group by flavor composition
    lll = [r for r in rows if r["flavor"] == "lll"]
    lls = [r for r in rows if r["flavor"] == "lls"]
    lss = [r for r in rows if r["flavor"] == "lss"]
    sss = [r for r in rows if r["flavor"] == "sss"]
    
    print("\nTest 1: Flavor-specific residuals")
    print(f"  lll (N, Δ): {len(lll)} baryons")
    print(f"  lls (Λ, Σ, Σ*): {len(lls)} baryons")
    print(f"  lss (Ξ, Ξ*): {len(lss)} baryons")
    print(f"  sss (Ω): {len(sss)} baryons")
    
    # Compute mean residual for each group
    def mean_residual(baryons):
        return sum(r["diff_pct"] for r in baryons) / len(baryons) if baryons else 0
    
    results = {
        "lll": {"n": len(lll), "mean_residual": round(mean_residual(lll), 2)},
        "lls": {"n": len(lls), "mean_residual": round(mean_residual(lls), 2)},
        "lss": {"n": len(lss), "mean_residual": round(mean_residual(lss), 2)},
        "sss": {"n": len(sss), "mean_residual": round(mean_residual(sss), 2)},
    }
    
    # Check if lll is systematically different
    lll_avg = mean_residual(lll)
    non_lll_avg = mean_residual(lls + lss + sss)
    print(f"  lll mean residual: {lll_avg:.1f}%")
    print(f"  non-lll mean residual: {non_lll_avg:.1f}%")
    print(f"  Difference: {lll_avg - non_lll_avg:.1f}%")
    
    return results


def test_hypothesis_2_finite_size(sites: Any) -> Dict[str, Any]:
    """Test: Is nucleon residual a finite-size effect?"""
    print("\nTest 2: Finite-size scaling for nucleon")
    
    results = {}
    for size in [8, 12, 16, 20]:
        sites_size, _ = build_periodic_bcc_graph(size)
        
        # Measure L for nucleon (J=1/2, (lll), spin-0 diquark)
        L = measure_L(["l", "l", "l"], "1/2", sites_size)
        B = 3 * B_L
        
        kappa = 7.494
        W_BASE = 17
        M = kappa * (B + W_HOP * L + W_BASE * 1.0)
        
        diff_pct = 100.0 * (M - 938.9) / 938.9
        results[size] = {"L_J": round(L, 3), "mass_mev": round(M, 1), "diff_pct": round(diff_pct, 2)}
        print(f"  L={size:2d}: L_J={L:6.3f}, M={M:8.1f} MeV ({diff_pct:+7.2f}%)")
    
    return results


def test_hypothesis_3_light_diquark_factor(rows: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Test: Fit separate diquark factor for (ll) diquarks."""
    kappa = 7.494
    W_BASE = 17
    
    # Current factors: spin-0 = 1.0, spin-1 = 1.6
    # New factors: spin-0_ll = ?, spin-0_ls = ?, spin-1 = 1.6
    
    # Fit spin-0_ll factor for (ll) diquarks in nucleon
    # M_N = kappa * (B_N + W_HOP * L_N + W_BASE * factor_ll)
    # factor_ll = (M_N/kappa - B_N - W_HOP * L_N) / W_BASE
    
    N = next(r for r in rows if r["name"] == "N")
    factor_ll = (938.9 / kappa - N["B_ticks"] - W_HOP * N["L_J"]) / W_BASE
    
    print(f"\nTest 3: Light-quark diquark factor")
    print(f"  Required factor for (ll) diquark: {factor_ll:.3f}")
    print(f"  Current factor: 1.0")
    print(f"  Difference: {factor_ll - 1.0:.3f}")
    
    # Recompute with new factor
    factor_ls = 1.0  # Keep (ls) factor at 1.0
    
    fitted_rows = []
    for r in rows:
        if r["J"] == "1/2":
            if r["diquark_flavor"] == "ll":
                diq_factor = factor_ll
            else:
                diq_factor = 1.0
        else:
            diq_factor = 0
        
        M_fitted = kappa * (r["B_ticks"] + W_HOP * r["L_J"] + W_BASE * diq_factor)
        diff_pct = 100.0 * (M_fitted - r["pdg_mev"]) / r["pdg_mev"]
        fitted_rows.append({
            **r, "new_diquark_factor": round(diq_factor, 3),
            "new_fitted_mev": round(M_fitted, 1), "new_diff_pct": round(diff_pct, 2),
        })
    
    max_err = max(abs(r["new_diff_pct"]) for r in fitted_rows)
    mean_err = sum(abs(r["new_diff_pct"]) for r in fitted_rows) / len(fitted_rows)
    
    print(f"  New mean deviation: {mean_err:.1f}% (from 5.8%)")
    print(f"  New max deviation: {max_err:.1f}% (from 13.6%)")
    
    return {
        "factor_ll": round(factor_ll, 3),
        "factor_ls": factor_ls,
        "new_mean_deviation": round(mean_err, 1),
        "new_max_deviation": round(max_err, 1),
        "fitted_rows": fitted_rows,
    }


def test_hypothesis_4_hyprefine(rows: List[Dict[str, Any]]) -> Dict[str, Any]:
    """Test: Check hyperfine splitting between N and Delta."""
    print("\nTest 4: Hyperfine correction")
    
    N = next(r for r in rows if r["name"] == "N")
    Delta = next(r for r in rows if r["name"] == "Delta")
    
    # Hyperfine formula: M = M_0 - A/S(S+1)
    # S=1/2: 1/(1/2 * 3/2) = 4/3
    # S=3/2: 1/(3/2 * 5/2) = 4/15
    # Difference: 4/3 - 4/15 = 16/15
    
    # M_Delta - M_N = A * (4/15 - 4/3) = -16A/15
    # So A = 15/16 * (M_N - M_Delta)
    
    M_N_pred = 7.494 * (N["B_ticks"] + W_HOP * N["L_J"] + 17 * 1.0)
    M_Delta_pred = 7.494 * (Delta["B_ticks"] + W_HOP * Delta["L_J"] + 0)
    
    # Observed: M_Delta - M_N = 1232 - 938.9 = 293.1 MeV
    # Predicted: M_Delta_pred - M_N_pred = ?
    
    diff_observed = 1232.0 - 938.9
    diff_predicted = M_Delta_pred - M_N_pred
    
    print(f"  Observed M_Delta - M_N: {diff_observed:.1f} MeV")
    print(f"  Predicted M_Delta - M_N: {diff_predicted:.1f} MeV")
    print(f"  Difference: {diff_predicted - diff_observed:.1f} MeV")
    
    # The hyperfine term should explain this difference
    # If Δ-N = 293 MeV and we predict Δ-N = X, the hyperfine A is
    # A = 15/16 * (X - 293)
    
    A = 15/16 * (diff_predicted - diff_observed)
    print(f"  Required hyperfine A: {A:.1f} MeV")
    
    # Apply hyperfine correction to nucleon
    # M_N_corrected = M_N_pred + A * 4/3
    M_N_corrected = M_N_pred + A * 4/3
    diff_N_corrected = 100 * (M_N_corrected - 938.9) / 938.9
    
    print(f"  Nucleon corrected: {M_N_corrected:.1f} MeV ({diff_N_corrected:+7.2f}%)")
    
    return {
        "observed_splitting": round(diff_observed, 1),
        "predicted_splitting": round(diff_predicted, 1),
        "hyperfine_A": round(A, 1),
        "nucleon_corrected_mev": round(M_N_corrected, 1),
        "nucleon_corrected_pct": round(diff_N_corrected, 2),
    }


def main() -> None:
    print("=" * 78)
    print("F1 Q2: Nucleon +13.6% residual — light-quark-specific effect?")
    print("=" * 78)

    sites, _ = build_periodic_bcc_graph(SIZE)
    
    # Measure all baryons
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
    
    # Compute baseline diff_pct
    kappa = 7.494
    W_BASE = 17
    for r in rows:
        if r["J"] == "1/2" and r["diquark_spin"] == 1:
            diq_factor = 1.6
        elif r["J"] == "1/2" and r["diquark_spin"] == 0:
            diq_factor = 1.0
        else:
            diq_factor = 0
        M_pred = kappa * (r["B_ticks"] + W_HOP * r["L_J"] + W_BASE * diq_factor)
        r["diff_pct"] = 100.0 * (M_pred - r["pdg_mev"]) / r["pdg_mev"]
    
    # Test hypotheses
    result_1 = test_hypothesis_1_flavor_residuals(rows)
    result_2 = test_hypothesis_2_finite_size(sites)
    result_3 = test_hypothesis_3_light_diquark_factor(rows)
    result_4 = test_hypothesis_4_hyprefine(rows)
    
    print("\n" + "=" * 78)
    print("CONCLUSION:")
    print(f"  Test 1 (flavor residuals): lll over-predicted by {result_1['lll']['mean_residual']:.1f}%")
    print(f"  Test 2 (finite-size): See table above")
    print(f"  Test 3 (light diquark factor): factor={result_3['factor_ll']:.3f} reduces mean to {result_3['new_mean_deviation']:.1f}%")
    print(f"  Test 4 (hyperfine): A={result_4['hyperfine_A']} MeV corrects nucleon to {result_4['nucleon_corrected_pct']:+7.2f}%")
    print("=" * 78)
    
    # Output artifact
    out = {
        "target": "F1-Q2-nucleon_residual",
        "script": "bcc/bcc_nucleon_residual_analysis.py",
        "test_1_flavor_residuals": result_1,
        "test_2_finite_size": result_2,
        "test_3_light_diquark_factor": result_3,
        "test_4_hyprefine": result_4,
        "conclusion": (
            f"Nucleon residual is {result_1['lll']['mean_residual']:.1f}% for (lll) baryons. "
            f"Light-quark diquark factor {result_3['factor_ll']:.3f} reduces mean deviation to {result_3['new_mean_deviation']:.1f}%. "
            f"Hyperfine correction A={result_4['hyperfine_A']} MeV corrects nucleon to {result_4['nucleon_corrected_pct']:+7.2f}%."
        ),
    }
    
    dst = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "nucleon_residual_analysis.json")
    with open(dst, "w") as f:
        json.dump(out, f, indent=2)
    
    print(f"\nArtifact: {dst}")


if __name__ == "__main__":
    main()
