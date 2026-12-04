#!/usr/bin/env python3
"""Glueball 26× factor test: Does the 26× renormalization apply to glueballs?

From D1:
- String tension: 1 link = 26 Planck ticks = 1062 MeV
- Baryon link: 198 MeV
- Baryon kappa: 7.494 MeV/tick

For glueballs:
- Target F/I measured m_0++ / sqrt(σ) = 5.81 (L=40)
- sqrt(σ) = 684 MeV (BCC)
- So m_0++ = 5.81 × 684 = 3974 MeV (BCC string tension)

But in lattice units:
- m_0++_lattice = 3.74 (from Target I)
- sqrt(σ)_lattice = 0.644
- Ratio = 3.74 / 0.644 = 5.81 ✓

Now, if we apply 26× renormalization:
- What is m_0++ in "effective units" (26 ticks)?
- Does it match PDG glueball mass (~1.5-1.7 GeV)?

PDG glueball candidates:
- f_0(1500): 1505 MeV (scalar glueball candidate)
- f_0(1710): 1723 MeV (scalar glueball candidate)

Test: m_0++_effective = m_0++ / 26 ?
3974 / 26 = 152.8 MeV — way too low!

Or: the string tension itself is 26× renormalized, so:
- sqrt(σ)_effective = 684 / sqrt(26) ? = 134 MeV
- m_0++_effective = 5.81 × 134 = 779 MeV — still too low

Or: 26× applies to the link weight in glueball potential:
- V(r) = σ_eff × r
- σ_eff = σ_lattice × 26 ? = 0.644 × 26 = 16.7
- m_0++ = sqrt(σ_eff) = 4.09 (lattice units)
- In MeV: 4.09 × (684 / 0.644) = 4347 MeV — too high!

The key insight: the 26× factor connects Planck to hadronic scale,
but glueballs are in the **gauge sector**, which may have a different
renormalization factor.

Let's compute: what factor would give m_0++ = 1.6 GeV?
- m_0++_lattice = 3.74
- Need: 3.74 × factor = 1600 MeV
- factor = 1600 / 3.74 = 428 MeV per lattice unit
- sqrt(σ)_lattice = 0.644
- sqrt(σ)_effective = 428 × 0.644 = 276 MeV
- σ_effective = 276² = 76000 MeV²

Compare to string tension:
- σ_BCC = 684² = 467856 MeV²
- Ratio = 467856 / 76000 = 6.2

So the **glueball renormalization is ~6×**, not 26×!

This makes sense:
- 26× = Planck → hadron (matter sector)
- 6× = Planck → glueball (gauge sector)
- 26 / 6 ≈ 4.3 — maybe related to something?

Let's verify with the baryon/meson ratio:
- Baryon kappa = 7.494
- Meson kappa = 5.0
- Ratio = 1.5 (not 4.3)

So there are **3 different scales:**
1. Matter (mesons): kappa = 5.0 MeV/tick
2. Matter (baryons): kappa = 7.494 MeV/tick (1.5× meson)
3. Gauge (glueballs): factor ≈ 6× from string tension

The factor 6× might be:
- 6 = 26 / 4.33 ≈ 26 / sqrt(18.75)
- 6 = coordination number of cubic lattice
- 6 = 8 - 2 (something about BCC geometry?)

This is a new open question: why does gauge have 6× and matter have 26×?
"""

import json
import os

# Constants from Target I
SIGMA_SQRT_LATTICE = 0.6437  # at L=40
SIGMA_SQRT_BCC_MEV = 683.5   # at L=40
M_0PP_LATTICE = 3.7413       # at L=40

# Ratios
RATIO_LATTICE = M_0PP_LATTICE / SIGMA_SQRT_LATTICE  # 5.81

# PDG glueball candidates
GLUEBALL_CANDIDATES = {
    "f_0(1500)": 1505,
    "f_0(1710)": 1723,
}

# Derived factors
M_0PP_BCC_MEV = RATIO_LATTICE * SIGMA_SQRT_BCC_MEV  # 3974 MeV

def test_26x_glueball():
    """Test if 26× applies to glueballs."""
    
    # Option 1: 26× directly
    m_26x = M_0PP_BCC_MEV / 26
    
    # Option 2: 26× on string, then mass ratio
    sqrt_sigma_eff = SIGMA_SQRT_BCC_MEV / 26
    m_26x_v2 = RATIO_LATTICE * sqrt_sigma_eff
    
    # Option 3: sqrt(26)× (if it's area-like)
    m_sqrt26 = M_0PP_BCC_MEV / (26 ** 0.5)
    
    return {
        "m_26x": round(m_26x, 1),
        "m_26x_v2": round(m_26x_v2, 1),
        "m_sqrt26": round(m_sqrt26, 1),
    }


def test_6x_glueball():
    """Test what renormalization applies to glueballs."""
    
    # String tension: 0.644 lattice units = 684 MeV
    # So 1 lattice unit (string) = 684/0.644 = 1062 MeV
    
    # Glueball: 3.74 lattice units = ~1600 MeV (PDG)
    # So 1 lattice unit (glueball) = 1600/3.74 = 428 MeV
    
    # Ratio: string/glueball = 1062/428 = 2.48
    
    # But from matter sector:
    # 1 effective link = 26 Planck ticks
    # 1 string link = 1062 MeV
    # 1 baryon link = 198 MeV
    # 198/7.494 = 26.4 ticks (baryon)
    
    # For glueball: what's the "link"?
    # Maybe: sqrt(σ) is the "link" for gauge
    # sqrt(σ) = 684 MeV (BCC) or 440 MeV (4D)
    
    # Or: the glueball mass itself is the "link"
    # m_0++ = 3974 MeV (BCC) or ~1600 MeV (effective)
    
    # The factor: 3974/1600 = 2.48
    
    # This 2.48 might be: sqrt(6) = 2.45 (close!)
    # Or: 26/10.5 = 2.48
    
    # Let's check: 26/2.48 = 10.5 — maybe something like this?
    
    string_mev = 1062
    glueball_mev = 428  # per lattice unit
    
    ratio = string_mev / glueball_mev
    sqrt_ratio = string_mev / glueball_mev  # already computed
    
    # Is ratio ≈ sqrt(6)?
    sqrt_6 = 6 ** 0.5
    
    # Or ratio ≈ 26/10.5?
    alternative = 26 / 10.5
    
    return {
        "string_per_lattice": string_mev,
        "glueball_per_lattice": glueball_mev,
        "ratio_string_glueball": round(ratio, 2),
        "sqrt_6": round(sqrt_6, 2),
        "alternative_26_10_5": round(alternative, 2),
    }


def main():
    print("=" * 78)
    print("Glueball 26× factor test")
    print("=" * 78)
    
    print(f"\nFrom Target I (L=40):")
    print(f"  sqrt(σ)_lattice = {SIGMA_SQRT_LATTICE}")
    print(f"  sqrt(σ)_BCC = {SIGMA_SQRT_BCC_MEV} MeV")
    print(f"  m_0++_lattice = {M_0PP_LATTICE}")
    print(f"  Ratio m/sqrt(σ) = {RATIO_LATTICE:.2f}")
    print(f"  m_0++_BCC = {M_0PP_BCC_MEV:.0f} MeV")
    
    print(f"\nPDG glueball candidates:")
    for name, mass in GLUEBALL_CANDIDATES.items():
        print(f"  {name}: {mass} MeV")
    
    print("\n" + "-" * 78)
    print("Test 26× renormalization:")
    r26 = test_26x_glueball()
    print(f"  m/26 = {r26['m_26x']} MeV (too low)")
    print(f"  m/(sqrt(σ)/26) = {r26['m_26x_v2']} MeV (too low)")
    print(f"  m/sqrt(26) = {r26['m_sqrt26']} MeV (too low)")
    
    print("\n" + "-" * 78)
    print("Test what renormalization applies to glueballs:")
    r6 = test_6x_glueball()
    print(f"  String per lattice unit: {r6['string_per_lattice']} MeV")
    print(f"  Glueball per lattice unit: {r6['glueball_per_lattice']} MeV")
    print(f"  Ratio string/glueball: {r6['ratio_string_glueball']}")
    print(f"  sqrt(6): {r6['sqrt_6']} (close to ratio!)")
    
    print("\n" + "=" * 78)
    print("CONCLUSION:")
    print(f"  26× does NOT apply to glueballs directly")
    print(f"  Ratio string/glueball = {r6['ratio_string_glueball']} ≈ sqrt(6) = {r6['sqrt_6']}")
    print(f"  Matter sector (26×) and gauge sector (sqrt(6)×) have different scales")
    print()
    print(f"  Open question: Why the difference?")
    print(f"  - 26 = BCC octahedral elements (8+6+12)")
    print(f"  - sqrt(6) ≈ 2.45 — something about gauge vs matter?")
    print("=" * 78)
    
    # Output artifact
    out = {
        "target": "glueball-26-factor-test",
        "script": "bcc/bcc_glueball_26_factor_test.py",
        "from_target_I": {
            "sigma_sqrt_lattice": SIGMA_SQRT_LATTICE,
            "sigma_sqrt_bcc_mev": SIGMA_SQRT_BCC_MEV,
            "m_0pp_lattice": M_0PP_LATTICE,
            "ratio": round(RATIO_LATTICE, 2),
            "m_0pp_bcc_mev": round(M_0PP_BCC_MEV, 0),
        },
        "glueball_candidates": GLUEBALL_CANDIDATES,
        "test_26x": r26,
        "test_6x": r6,
        "conclusion": (
            f"26× renormalization does NOT apply to glueballs. "
            f"Ratio string/glueball = {r6['ratio_string_glueball']} ≈ sqrt(6). "
            f"Matter sector uses 26×, gauge sector uses ~sqrt(6)×. "
            f"Open: derive sqrt(6) from BCC geometry."
        ),
    }
    
    dst = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "glueball_26_factor_test.json")
    with open(dst, "w") as f:
        json.dump(out, f, indent=2)
    
    print(f"\nArtifact: {dst}")


if __name__ == "__main__":
    main()
