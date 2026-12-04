#!/usr/bin/env python3
"""Decompose the 212× coarse-graining factor.

Target: kappa_implied = 1062 MeV/tick (from string tension)
Current: kappa_meson = 5.0 MeV/tick (from hadron masses)
Factor: 212×

Decomposition candidates:
1. 3D vs 4D: sqrt(σ)_BCC / sqrt(σ)_4D = 684 / 440 = 1.55
2. BCC geometry: 8-diagonal vs cubic factor
3. Quantum fluctuations: string smearing
4. Tick definition: hop time vs effective time scale
5. Link energy: 198 MeV/link in baryons vs string tension accumulation

Let me check each factor:

Factor 1: 3D vs 4D = 1.55×
Factor 2: BCC geometry
  - BCC has 8-diagonal links, cubic has 6 orthogonal links
  - Octahedral symmetry might affect flux tube energy
  - Candidate: sqrt(8/6) = 1.15 or 8/6 = 1.33

Factor 3: Quantum fluctuations
  - String theory: flux tube has width ~ 1/sqrt(σ)
  - Lattice smearing might add factor
  - Estimate from APE smearing: 3 steps with α=0.55

Factor 4: Tick vs hop
  - 1 hop = 1 tick (by definition)
  - But string tension accumulates over many hops
  - Correlation length ξ = 1/m_0++ = 1/3.74 ≈ 0.27 lattice units
  - Number of hops per correlation length ~ 1/0.27 ≈ 3.7

Factor 5: Link energy
  - Baryon sector: 198 MeV/link
  - String tension: σ = 0.414 lattice units = 684 MeV
  - Link contribution to string: ?

Let me compute:
"""

import json
import math
import os

# Constants
KAPPA_IMPLIED = 1061.8  # MeV/tick from string tension
KAPPA_MEV = 5.0          # MeV/tick for mesons
KAPPA_BARYON = 7.494     # MeV/tick for baryons

SIGMA_SQRT_BCC_MEV = 683.5
SIGMA_SQRT_4D_MEV = 440.0
SIGMA_SQRT_LATTICE = 0.6437

m_0pp_lattice = 3.7413   # from Target I L=40
LINK_WEIGHT_MEV = 198.0  # baryon sector

def factor_1_3d_vs_4d():
    """3D BCC vs 4D continuum."""
    return SIGMA_SQRT_BCC_MEV / SIGMA_SQRT_4D_MEV

def factor_2_bcc_geometry():
    """BCC 8-diagonal vs cubic 6-orthogonal geometry."""
    # BCC: 8 neighbors at distance √3
    # Cubic: 6 neighbors at distance 1
    # The effective "coordination" might be 8 vs 6
    
    coordination_ratio = 8 / 6
    distance_ratio = math.sqrt(3)  # BCC diagonal vs cubic edge
    
    # Candidate: coordination × distance
    factor = coordination_ratio * distance_ratio
    
    # Alternative: sqrt of coordination (percolation theory)
    factor_v2 = math.sqrt(coordination_ratio) * distance_ratio
    
    return {
        "coordination_ratio": round(coordination_ratio, 3),
        "distance_ratio": round(distance_ratio, 3),
        "factor": round(factor, 3),
        "factor_v2": round(factor_v2, 3),
    }

def factor_3_quantum_fluctuations():
    """Quantum string smearing."""
    # Lichnerowicz bound: string width ~ 1/sqrt(σ)
    # In lattice units: 1/0.6437 ≈ 1.55 lattice units
    
    # APE smearing: 3 steps with α=0.55
    # Each step reduces UV fluctuations by ~ (1-α)
    smearing_factor = (1 - 0.55) ** 3  # ~0.09 (reduction)
    # Or inverse: 1/0.09 ≈ 11 (enhancement)
    
    # More realistic: string fluctuations add Lüscher term
    # V(r) = σr - π/(12r) + ...
    # The correction is ~π/(12r) / (σr) = π/(12σr²)
    # For r ~ 2 (2x2 loop): correction ≈ π/(12 × 0.414 × 4) ≈ 0.16
    
    lüscher_correction = math.pi / (12 * (SIGMA_SQRT_LATTICE ** 2) * 4)
    
    return {
        "smearing_factor": round(1/smearing_factor, 1),
        "lüscher_correction": round(lüscher_correction, 3),
        "factor_estimate": round(1 + lüscher_correction, 2),
    }

def factor_4_correlation_length():
    """Correlation length vs lattice spacing."""
    # Correlation length ξ = 1/m_0++
    # String tension accumulates over many ξ
    
    xi_lattice = 1 / m_0pp_lattice
    
    # Number of lattice units per correlation length
    # If 1 tick = 1 lattice unit, then ξ = 1/3.74 ≈ 0.27 ticks
    
    # But the string tension is a long-distance property
    # We need many correlation lengths to see the asymptotic slope
    
    # Estimate: string tension measured at 2x2 = 4 lattice units
    # That's 4/0.27 ≈ 15 correlation lengths
    
    measurement_distance = 4  # 2x2 loop
    n_correlation_lengths = measurement_distance / xi_lattice
    
    # Each correlation length might add a factor
    # If κ = 5 MeV/tick and we need 212×, then each ξ adds ~factor
    
    # Actually, the correlation length tells us the "coarse-graining scale"
    # If 1 ξ = 1/0.27 ≈ 3.7 lattice units, then 1 effective unit = 3.7 ticks
    
    return {
        "xi_lattice": round(xi_lattice, 3),
        "measurement_distance": measurement_distance,
        "n_correlation_lengths": round(n_correlation_lengths, 1),
        "coarse_graining_per_xi": round(1/xi_lattice, 1),
    }

def factor_5_link_energy():
    """Link energy contribution."""
    # Baryon sector: 198 MeV/link
    # String tension: 684 MeV / 0.6437 ≈ 1062 MeV per lattice unit
    # If 1 lattice unit = 1 link, then link energy = 1062 MeV
    
    # But meson uses 5 MeV/tick
    # The link energy in baryons is 198 MeV, not 5 MeV
    
    # This suggests: the "link" in string tension is different from
    # the "link" in hadron routing
    
    # String link: 1062 MeV
    # Hadron link: 5 MeV (meson) or 198 MeV (baryon)
    
    # Ratio: string/hadron = 1062/5 ≈ 212 (for meson)
    # Or: 1062/198 ≈ 5.4 (for baryon)
    
    # So the baryon sector is closer!
    
    string_link_energy = KAPPA_IMPLIED
    meson_link_energy = KAPPA_MEV
    baryon_link_energy = LINK_WEIGHT_MEV
    
    return {
        "string_link_energy": round(string_link_energy, 1),
        "meson_link_energy": meson_link_energy,
        "baryon_link_energy": baryon_link_energy,
        "string/meson": round(string_link_energy / meson_link_energy, 1),
        "string/baryon": round(string_link_energy / baryon_link_energy, 2),
    }

def main():
    print("=" * 78)
    print("D1: Decompose the 212× coarse-graining factor")
    print("=" * 78)
    
    f1 = factor_1_3d_vs_4d()
    f2 = factor_2_bcc_geometry()
    f3 = factor_3_quantum_fluctuations()
    f4 = factor_4_correlation_length()
    f5 = factor_5_link_energy()
    
    print("\nFactor 1: 3D BCC vs 4D continuum")
    print(f"  Ratio = {f1:.2f}×")
    
    print(f"\nFactor 2: BCC geometry (8-diagonal vs cubic 6-orthogonal)")
    print(f"  Coordination ratio = {f2['coordination_ratio']}")
    print(f"  Distance ratio = {f2['distance_ratio']}")
    print(f"  Combined = {f2['factor']}× or {f2['factor_v2']}×")
    
    print(f"\nFactor 3: Quantum fluctuations (string smearing)")
    print(f"  APE smearing = {f3['smearing_factor']}×")
    print(f"  Lüscher correction = {f3['lüscher_correction']}")
    print(f"  Estimate = {f3['factor_estimate']}×")
    
    print(f"\nFactor 4: Correlation length (coarse-graining scale)")
    print(f"  ξ = {f4['xi_lattice']} lattice units")
    print(f"  2x2 loop = {f4['measurement_distance']} lattice units")
    print(f"  n_correlation_lengths = {f4['n_correlation_lengths']}")
    print(f"  Coarse-graining per ξ = {f4['coarse_graining_per_xi']}×")
    
    print(f"\nFactor 5: Link energy (different for gauge vs matter)")
    print(f"  String link = {f5['string_link_energy']} MeV")
    print(f"  Meson link = {f5['meson_link_energy']} MeV")
    print(f"  Baryon link = {f5['baryon_link_energy']} MeV")
    print(f"  String/meson = {f5['string/meson']}×")
    print(f"  String/baryon = {f5['string/baryon']}×")
    
    # Try to combine factors
    print("\n" + "-" * 78)
    print("Attempt to reconstruct 212×:")
    print()
    
    # Method 1: Product of all factors
    product_v1 = f1 * f2['factor_v2'] * f3['factor_estimate'] * f4['coarse_graining_per_xi']
    print(f"  Product (v1) = {f1:.2f} × {f2['factor_v2']} × {f3['factor_estimate']} × {f4['coarse_graining_per_xi']}")
    print(f"             = {product_v1:.1f}× (vs 212×)")
    
    # Method 2: Link energy ratio
    print(f"\n  Method 2: String/baryon = {f5['string/baryon']}×")
    print(f"            Then baryon/meson = {f5['baryon_link_energy'] / f5['meson_link_energy']}×")
    print(f"            Total = {f5['string/baryon']} × {f5['baryon_link_energy'] / f5['meson_link_energy']} = {f5['string/meson']}×")
    
    # Key insight
    print("\n" + "=" * 78)
    print("KEY INSIGHT:")
    print(f"  The baryon sector link weight = 198 MeV")
    print(f"  The string tension link = 1062 MeV")
    print(f"  Ratio = {f5['string/baryon']}×")
    print()
    print(f"  But baryon kappa = {KAPPA_BARYON} MeV/tick (not 198!)")
    print(f"  So: 198 MeV/link = {KAPPA_BARYON} MeV/tick × (links/tick)")
    print(f"  links/tick = {LINK_WEIGHT_MEV / KAPPA_BARYON:.1f}")
    print()
    print(f"  This means: 1 'effective link' = {LINK_WEIGHT_MEV / KAPPA_BARYON:.0f} ticks")
    print(f"  And: 1 string link = {KAPPA_IMPLIED / KAPPA_BARYON:.0f} baryon links")
    print("=" * 78)
    
    # Output artifact
    out = {
        "target": "D1-decompose-coarse-graining",
        "script": "bcc/bcc_decompose_coarse_graining.py",
        "factors": {
            "3d_vs_4d": round(f1, 2),
            "bcc_geometry": f2,
            "quantum_fluctuations": f3,
            "correlation_length": f4,
            "link_energy": f5,
        },
        "reconstruction": {
            "product_v1": round(product_v1, 1),
            "target": 212,
            "ratio": round(product_v1 / 212, 2),
        },
        "key_insight": (
            f"Link weight analysis: baryon link = 198 MeV, string link = 1062 MeV. "
            f"Baryon kappa = 7.494 MeV/tick, so 1 effective link = {LINK_WEIGHT_MEV / KAPPA_BARYON:.0f} ticks. "
            f"This is the coarse-graining: the 'link' in hadron physics is {LINK_WEIGHT_MEV / KAPPA_BARYON:.0f}× longer than Planck tick. "
            f"The string link is {KAPPA_IMPLIED / KAPPA_BARYON:.0f}× longer than baryon link."
        ),
    }
    
    dst = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "decompose_coarse_graining.json")
    with open(dst, "w") as f:
        json.dump(out, f, indent=2)
    
    print(f"\nArtifact: {dst}")


if __name__ == "__main__":
    main()
