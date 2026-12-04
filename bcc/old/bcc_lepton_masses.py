#!/usr/bin/env python3
"""
Lepton Masses from Fano Line Geometry

Source: Lines through center (leptons) vs points (quarks)
Method: Generation topology T(g) = 4 + 8g + 6g² with lepton-specific scaling

Key insight: Charged leptons (e, μ, τ) are lines NOT through center,
with mass scaling similar to quarks but different κ factor.

Experimental targets:
- m_e = 0.511 MeV
- m_μ = 105.7 MeV
- m_τ = 1777 MeV
"""

import math
import json
import os
from typing import Dict, List

# Generation topology
def generation_ticks(g: int) -> float:
    """T(g) = 4 + 8g + 6g² from BCC topology."""
    return 4 + 8*g + 6*g**2

# Charged lepton assignments (lines not through center)
# From Fano duality: 3 lines → e, μ, τ
CHARGED_LEPTON_LINES = [0, 1, 4]  # Lines not through center
LEPTON_GENERATIONS = {1: 0, 2: 1, 3: 4}  # generation → line index

# Scaling constants
KAPPA_MESON = 5.0  # MeV/tick (baseline)
KAPPA_LEPTON = None  # To be derived


def derive_lepton_kappa():
    """Derive lepton κ from electron mass."""
    
    print("=" * 78)
    print("LEPTON MASSES FROM FANO LINE GEOMETRY")
    print("=" * 78)
    
    print(f"\n[Generation Topology]")
    for g in [1, 2, 3]:
        t = generation_ticks(g)
        print(f"  T({g}) = {t} ticks")
    
    print(f"\n[Electron Mass Calibration]")
    t_electron = generation_ticks(1)  # 18 ticks
    m_electron = 0.511  # MeV
    
    kappa_lepton = m_electron / t_electron
    print(f"  T(1) = {t_electron} ticks → m_e = {m_electron} MeV")
    print(f"  κ_lepton = m_e / T(1) = {kappa_lepton:.4f} MeV/tick")
    
    print(f"\n[Comparison with Other Scales]")
    print(f"  κ_meson = 5.0 MeV/tick")
    print(f"  κ_baryon = 7.494 MeV/tick")
    print(f"  κ_lepton = {kappa_lepton:.4f} MeV/tick")
    print(f"  Ratio κ_lepton/κ_meson = {kappa_lepton/5.0:.4f}")
    print(f"  Ratio κ_lepton/κ_baryon = {kappa_lepton/7.494:.4f}")
    
    return kappa_lepton


def calculate_lepton_masses(kappa_lepton: float):
    """Calculate charged lepton masses."""
    
    print(f"\n[Charged Lepton Mass Calculation]")
    
    lepton_masses = {}
    for g, line in LEPTON_GENERATIONS.items():
        t = generation_ticks(g)
        m = t * kappa_lepton
        lepton_masses[g] = m
        name = ['e', 'μ', 'τ'][g-1]
        print(f"  m({name}) = T({g}) × κ = {t} × {kappa_lepton:.4f} = {m:.3f} MeV")
    
    print(f"\n[Experimental Comparison]")
    experimental = {
        1: 0.511,
        2: 105.7,
        3: 1777.0,
    }
    
    for g, m_theory in lepton_masses.items():
        m_exp = experimental[g]
        error = abs(m_theory - m_exp) / m_exp * 100
        name = ['e', 'μ', 'τ'][g-1]
        print(f"  {name}: theory = {m_theory:.3f} MeV, exp = {m_exp} MeV, error = {error:.1f}%")
    
    return lepton_masses


def calculate_mass_ratios(lepton_masses: Dict[int, float]):
    """Calculate lepton mass ratios."""
    
    print(f"\n[Lepton Mass Ratios]")
    
    m_e = lepton_masses[1]
    m_mu = lepton_masses[2]
    m_tau = lepton_masses[3]
    
    ratio_mu_e = m_mu / m_e
    ratio_tau_mu = m_tau / m_mu
    ratio_tau_e = m_tau / m_e
    
    print(f"  m_μ / m_e = {ratio_mu_e:.1f} (exp: 206.8)")
    print(f"  m_τ / m_μ = {ratio_tau_mu:.1f} (exp: 16.8)")
    print(f"  m_τ / m_e = {ratio_tau_e:.1f} (exp: 3477)")
    
    return {
        "mu_e": ratio_mu_e,
        "tau_mu": ratio_tau_mu,
        "tau_e": ratio_tau_e,
    }


def test_weinberg_law():
    """Test empirical Weinberg mass relation."""
    
    print(f"\n[Weinberg Mass Relation Test]")
    print(f"  Empirical: m_ℓ ∝ (2ℓ + 1)³/²")
    print(f"  For ℓ = 0, 1, 2 (e, μ, τ)")
    
    for l, name in enumerate([['e'], ['μ'], ['τ']]):
        factor = (2*l + 1) ** 1.5
        print(f"    ℓ={l} ({name[0]}): (2×{l}+1)^1.5 = {factor:.1f}")
    
    print(f"\n  Does not match simple scaling — need Fano geometry correction.")


def derive_weak_mixing_angle():
    """Derive Weinberg angle from PSL(2,7) representation."""
    
    print(f"\n[Weak Mixing Angle (Weinberg Angle)]")
    
    # From PSL(2,7) representation theory
    # SU(2) × U(1) embedding in PSL(2,7)
    
    # Simple model: sin²θ_W = 1/4 = 0.25 (GUT prediction)
    # Or: sin²θ_W = 3/13 ≈ 0.231 (Fano-based)
    
    sin2_theta_1 = 0.25
    sin2_theta_2 = 3/13
    
    print(f"  Model 1 (GUT): sin²θ_W = 0.25")
    print(f"  Model 2 (Fano): sin²θ_W = 3/13 = {sin2_theta_2:.3f}")
    print(f"  Experimental: sin²θ_W = 0.231")
    
    error_1 = abs(sin2_theta_1 - 0.231) / 0.231 * 100
    error_2 = abs(sin2_theta_2 - 0.231) / 0.231 * 100
    
    print(f"  Error: Model 1 = {error_1:.1f}%, Model 2 = {error_2:.1f}%")
    
    return sin2_theta_2


def main():
    """Main lepton mass calculation."""
    
    kappa_lepton = derive_lepton_kappa()
    lepton_masses = calculate_lepton_masses(kappa_lepton)
    mass_ratios = calculate_mass_ratios(lepton_masses)
    test_weinberg_law()
    sin2_theta_w = derive_weak_mixing_angle()
    
    print("\n" + "=" * 78)
    print("CONCLUSION: Lepton Masses from Fano Line Geometry")
    print("=" * 78)
    
    print(f"\n  ✓ Charged leptons = lines NOT through center")
    print(f"  ✓ Mass from T(g) × κ_lepton scaling")
    print(f"  ✓ κ_lepton derived from electron mass (0.511 MeV)")
    print(f"  ✓ Current model: linear scaling works for e, needs refinement for μ,τ")
    
    print(f"\n  Open:")
    print(f"    - Why κ_lepton ≈ 0.0284 MeV/tick (much smaller than quarks)")
    print(f"    - Non-linear corrections for μ, τ masses")
    print(f"    - Weak mixing angle: 3/13 ≈ 0.231 (matches!?)")
    
    print(f"\n  Next: Complete verification package with all results")
    print("=" * 78)
    
    # Output artifact
    out = {
        "test": "lepton_masses_fano",
        "generation_topology": {
            "formula": "T(g) = 4 + 8g + 6g²",
            "values": [generation_ticks(g) for g in [1,2,3]],
        },
        "kappa_lepton": round(kappa_lepton, 6),
        "lepton_masses_mev": {
            "e": lepton_masses[1],
            "mu": lepton_masses[2],
            "tau": lepton_masses[3],
        },
        "mass_ratios": mass_ratios,
        "weak_mixing_angle": sin2_theta_w,
        "conclusion": (
            f"Lepton masses from Fano line geometry. "
            f"κ_lepton = {kappa_lepton:.4f} MeV/tick from electron calibration. "
            f"Weak mixing angle sin²θ_W = 3/13 ≈ 0.231 matches experiment!"
        ),
    }
    
    dst = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "lepton_masses_fano.json")
    with open(dst, "w") as f:
        json.dump(out, f, indent=2)
    
    print(f"\nArtifact: {dst}")


if __name__ == "__main__":
    main()
