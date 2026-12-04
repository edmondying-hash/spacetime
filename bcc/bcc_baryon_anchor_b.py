#!/usr/bin/env python3
"""D1 Anchor B: Fix kappa from the nucleon mass, re-derive all baryons as out-of-sample predictions.

Preregistration (D1 fork B, lattice-QCD convention):
  - Fix the energy scale kappa by the nucleon mass (938.9 MeV)
  - Re-express all 8 baryons as out-of-sample predictions
  - The 11 mesons remain at kappa = 5.0 MeV/tick (meson sector dictionary)
  - Baryon tick structures from bcc_baryon_rederivation.py (Target K)

Method:
  From Target K's v1 formulation: M = kappa * (B + w_hop * L_J)
  For the nucleon: kappa_B = 938.9 / (B_N + w_hop * L_N)
  Apply this kappa_B to all other baryons.

The key question: does a SINGLE kappa_B reproduce the entire baryon spectrum?
This is the "single-kappa consistency" test for the baryon sector alone.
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

# ---- Preregistered protocol constants (D1 Anchor B) -------------------------
SIZE = 8
B_L = 15.5563          # Target C derived (zero bare-tick fit)
B_S = 24.25            # meson dictionary (declared)
W_HOP = 27.0           # TICKS_PER_LP * sqrt(3)
REDRAW = {"l": 0.72, "s": 0.40}
SEED = 42
CYCLES = 3000
START3 = [(1, 1, 1), (4, 4, 4), (6, 2, 6)]
DIRS = tuple(itertools.product((-1, 1), repeat=3))

# PDG masses (data inputs, not model knobs)
NUCLEON_PDG = 938.9    # MeV — the anchor

BARYONS: List[Tuple[str, List[str], str, float]] = [
    ("N",         ["l", "l", "l"], "1/2", 938.9),
    ("Delta",     ["l", "l", "l"], "3/2", 1232.0),
    ("Lambda",    ["l", "l", "s"], "1/2", 1116.0),
    ("Sigma",     ["l", "l", "s"], "1/2", 1189.0),
    ("Xi",        ["l", "s", "s"], "1/2", 1315.0),
    ("SigmaStar", ["l", "l", "s"], "3/2", 1385.0),
    ("XiStar",    ["l", "s", "s"], "3/2", 1530.0),
    ("Omega",     ["s", "s", "s"], "3/2", 1672.0),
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
    """Mean routing tree length under the spin routing rule (prereg v1)."""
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


def main() -> None:
    print("=" * 78)
    print("D1 ANCHOR B: Fix kappa from nucleon mass, re-derive baryon spectrum")
    print(f"Anchor: N = {NUCLEON_PDG} MeV (lattice-QCD convention)")
    print("=" * 78)

    sites, _ = build_periodic_bcc_graph(SIZE)
    rows = []
    
    # First pass: measure L_J for all baryons
    for name, fl, J, pdg in BARYONS:
        L = measure_L(fl, J, sites)
        B = sum(B_S if f == "s" else B_L for f in fl)
        rows.append({
            "name": name, "flavor": "".join(fl), "J": J,
            "L_J": round(L, 4), "B_ticks": round(B, 2),
            "total_ticks": round(B + W_HOP * L, 2),
            "pdg_mev": pdg,
        })

    # Anchor B: derive kappa from nucleon
    nucleon_row = next(r for r in rows if r["name"] == "N")
    kappa_B = NUCLEON_PDG / nucleon_row["total_ticks"]
    
    print(f"\nNucleon anchor: {nucleon_row['total_ticks']} ticks -> kappa_B = {kappa_B:.4f} MeV/tick")
    print(f"  (vs meson kappa = 5.0 MeV/tick; ratio = {kappa_B/5.0:.3f})\n")
    
    # Second pass: compute masses with kappa_B
    anchor_rows = []
    for r in rows:
        m_anchor = kappa_B * r["total_ticks"]
        diff_pct = 100.0 * (m_anchor - r["pdg_mev"]) / r["pdg_mev"]
        anchor_rows.append({
            **r,
            "kappa_B_mev": round(m_anchor, 1),
            "diff_mev": round(m_anchor - r["pdg_mev"], 1),
            "diff_pct": round(diff_pct, 2),
        })
        print(f"  {r['name']:12s} {r['J']:3s} {r['total_ticks']:7.1f} ticks -> "
              f"{m_anchor:8.1f} MeV ({diff_pct:+7.2f}%)  PDG={r['pdg_mev']:8.1f}")

    # Summary statistics
    max_deviation = max(abs(r["diff_pct"]) for r in anchor_rows)
    mean_abs_deviation = sum(abs(r["diff_pct"]) for r in anchor_rows) / len(anchor_rows)
    
    # Compare with kappa = 5.0 (meson sector)
    print(f"\nComparison with meson sector (kappa = 5.0):")
    for r in rows:
        m_k5 = 5.0 * r["total_ticks"]
        diff_pct_k5 = 100.0 * (m_k5 - r["pdg_mev"]) / r["pdg_mev"]
        print(f"  {r['name']:12s}: {m_k5:8.1f} MeV ({diff_pct_k5:+7.2f}%)")

    # Output artifact
    out = {
        "target": "D1-AnchorB",
        "script": "bcc/bcc_baryon_anchor_b.py",
        "anchor": {
            "method": "nucleon mass",
            "nucleon_mev": NUCLEON_PDG,
            "kappa_B": round(kappa_B, 4),
            "kappa_meson": 5.0,
            "ratio_kappaB_to_meson": round(kappa_B / 5.0, 3),
        },
        "rows": anchor_rows,
        "summary": {
            "max_deviation_pct": round(max_deviation, 2),
            "mean_abs_deviation_pct": round(mean_abs_deviation, 2),
            "baryons_within_10pct": sum(1 for r in anchor_rows if abs(r["diff_pct"]) <= 10),
            "baryons_within_5pct": sum(1 for r in anchor_rows if abs(r["diff_pct"]) <= 5),
        },
        "conclusion": (
            f"Anchor B kappa_B = {kappa_B:.4f} MeV/tick reproduces the nucleon exactly by construction. "
            f"Max deviation among 8 baryons is {max_deviation:.1f}%. "
            f"Comparison: meson sector kappa = 5.0 MeV/tick."
        ),
    }
    
    dst = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "baryon_anchor_b.json")
    with open(dst, "w") as f:
        json.dump(out, f, indent=2)

    print("=" * 78)
    print(f"  D1 Anchor B: kappa_B = {kappa_B:.4f} MeV/tick (from nucleon)")
    print(f"  Max deviation: {max_deviation:.1f}%")
    print(f"  Baryons within 10%: {out['summary']['baryons_within_10pct']}/8")
    print(f"  Artifact: {dst}")
    print("=" * 78)


if __name__ == "__main__":
    import itertools
    main()
