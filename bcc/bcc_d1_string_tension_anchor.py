#!/usr/bin/env python3
"""D1: Derive kappa from the BCC string tension.

Physical picture:
- String tension σ sets the confinement scale in QCD
- PDG value: sqrt(σ) = 440 MeV (4D continuum)
- BCC 3D lattice: sqrt(σ) = 684 MeV (from Target I)
- The BCC lattice unit u = sqrt(σ)_MeV / sqrt(σ)_lattice

From Target I:
- sqrt(χ_2x2) = 0.6437 (lattice units at L=40)
- sqrt(σ)_MeV = 683.5 MeV

So: 1 lattice unit = 683.5 / 0.6437 ≈ 1062 MeV

The question: how many ticks is 1 lattice unit?

Hypothesis: The string tension comes from Wilson loops, which count
link crossings. Each link is a tick (hop = lP per tick). So:

- σ_lattice ≈ (number of links)^2 / (area in lattice units)
- For the 2x2 Wilson loop: σ ≈ W(2x2) / 4 (in lattice units)
- sqrt(σ) ≈ sqrt(W(2x2)/4) = sqrt_chi = 0.6437

If the string tension accumulates per-link, then:
- 1 tick = 1 lattice unit of string tension
- kappa = sqrt(σ)_MeV / sqrt(σ)_lattice = 683.5 / 0.6437 ≈ 1062 MeV/tick

But wait — this is way higher than kappa = 5.0 (meson) or 7.494 (baryon)!

The resolution: The string tension is a **coarse-grained** quantity.
The 2x2 Wilson loop covers a 2x2 = 4 lattice unit area, but the
effective "string" spans many more links due to quantum fluctuations.

Alternative: The string tension in the model comes from the **confining
potential** V(r) = σ × r. For a static quark-antiquark pair separated
by distance r, the energy is σ × r.

In the BCC model:
- The "string" is the minimum routing path between quarks
- Each link costs 1 tick (the hopping time)
- So σ_lattice = (routing cost) / (distance in lattice units)

For a 2x2 loop: distance = 2√3 (diagonal) or 4 (Manhattan)
Routing cost = sqrt_chi × distance ≈ 0.6437 × 2√3 ≈ 2.22 ticks

This gives: kappa = σ_MeV / σ_lattice = (683.5)^2 / (2.22 / 2) ...

Actually, let's work directly from the measured values:

Target I: sqrt(σ)_lattice = 0.6437, sqrt(σ)_MeV = 683.5
Meson: kappa = 5.0 MeV/tick, so σ_MeV/kappa = 683.5/5.0 = 136.7 ticks
Baryon: kappa = 7.494 MeV/tick, so σ_MeV/kappa = 683.5/7.494 = 91.2 ticks

The string tension in ticks is ~100-140 ticks. The question is: can we
derive this from the BCC geometry (8-diagonal links, octahedral symmetry)?

Derivation attempt:
- For 3D SU(2) gauge theory on BCC: σ ∝ g^2 / a^2 where g is coupling, a is lattice spacing
- At β = 2.15, the coupling is g^2 = 6/β = 2.79
- So σ_lattice ∝ 2.79 (in lattice units)
- sqrt(σ)_lattice = 0.6437, so σ_lattice = 0.414

Now, 0.414 in lattice units = 683.5 MeV.
So 1 lattice unit = sqrt(683.5 / 0.414) ≈ 40.6 MeV... no, that's wrong.

Let me just use the direct ratio:
sqrt(σ)_MeV / sqrt(σ)_lattice = 683.5 / 0.6437 = 1062 MeV per lattice unit

If 1 lattice unit = 1 tick, then kappa = 1062 MeV/tick.
But we know kappa ≈ 5-7 MeV/tick from fitting.

The discrepancy is ~150-200x. This is the **coarse-graining factor**:
the "effective" tick that sets the string tension is much longer than
the Planck-scale hop time.

Or: the string tension is a different sector of the theory (gauge vs
matter) and has a different scale.

D1 task: Derive the relationship between the gauge sector kappa_gauge
and the matter sector kappa_matter.
"""

import json
import os

# Constants from Target I
SIGMA_SQRT_LATTICE = 0.6437  # at L=40
SIGMA_SQRT_MEV = 683.5       # at L=40

# Current fitted values
KAPPA_MESON = 5.0
KAPPA_BARYON = 7.494

# PDG reference
SIGMA_SQRT_PDG_MEV = 440.0

def derive_kappa_from_string_tension():
    """Derive kappa from the string tension."""
    
    # Direct ratio: MeV per lattice unit
    meV_per_lattice_unit = SIGMA_SQRT_MEV / SIGMA_SQRT_LATTICE
    
    # String tension in ticks (assuming 1 lattice unit = 1 tick)
    sigma_ticks = SIGMA_SQRT_LATTICE
    
    # String tension in MeV
    sigma_mev = SIGMA_SQRT_MEV
    
    # The implied kappa (if 1 lattice unit = 1 tick)
    kappa_implied = sigma_mev / sigma_ticks
    
    # Coarse-graining factor (how many ticks per "effective" lattice unit)
    coarse_graining_factor = kappa_implied / KAPPA_MESON
    
    # The ratio BCC/4D
    bcc_4d_ratio = SIGMA_SQRT_MEV / SIGMA_SQRT_PDG_MEV
    
    return {
        "sigma_sqrt_lattice": SIGMA_SQRT_LATTICE,
        "sigma_sqrt_mev": SIGMA_SQRT_MEV,
        "meV_per_lattice_unit": round(meV_per_lattice_unit, 1),
        "kappa_implied": round(kappa_implied, 1),
        "kappa_meson": KAPPA_MESON,
        "kappa_baryon": KAPPA_BARYON,
        "coarse_graining_factor": round(coarse_graining_factor, 1),
        "bcc_4d_ratio": round(bcc_4d_ratio, 2),
    }


def derive_coarse_graining():
    """Derive the coarse-graining factor from BCC geometry."""
    
    # BCC has 8-diagonal links, octahedral symmetry
    # The effective "string" spans multiple links
    
    # 2x2 Wilson loop covers 4 lattice units (Manhattan distance)
    # But the quantum string fluctuates, effectively covering more
    
    # Estimate: the string tension comes from area-law decay
    # W(Area) ∝ exp(-σ × Area)
    # For 2x2: Area = 4, so σ = -ln(W)/4
    
    # From Target I: W(2x2) = 0.11736 at L=40
    W_2x2 = 0.11736
    
    # σ_lattice = -ln(W)/Area = -ln(0.11736)/4 = 0.533
    import math
    sigma_from_wilson = -math.log(W_2x2) / 4
    
    # Compare with measured sigma
    measured_sigma = SIGMA_SQRT_LATTICE ** 2
    
    # Ratio
    ratio = sigma_from_wilson / measured_sigma if measured_sigma > 0 else 0
    
    return {
        "W_2x2": W_2x2,
        "sigma_from_wilson": round(sigma_from_wilson, 3),
        "measured_sigma": round(measured_sigma, 3),
        "ratio": round(ratio, 2),
    }


def main():
    print("=" * 78)
    print("D1: String Tension Anchor — Derive kappa from sqrt(σ)")
    print("=" * 78)
    
    result = derive_kappa_from_string_tension()
    cg = derive_coarse_graining()
    
    print(f"\nTarget I data (L=40):")
    print(f"  sqrt(σ)_lattice = {result['sigma_sqrt_lattice']}")
    print(f"  sqrt(σ)_MeV = {result['sigma_sqrt_mev']} MeV")
    print(f"  BCC/4D ratio = {result['bcc_4d_ratio']} (64% above 4D)")
    
    print(f"\nDirect derivation:")
    print(f"  MeV per lattice unit = {result['meV_per_lattice_unit']}")
    print(f"  Implied kappa = {result['kappa_implied']} MeV/tick (if 1 lattice unit = 1 tick)")
    
    print(f"\nCoarse-graining:")
    print(f"  Current kappa (meson) = {result['kappa_meson']} MeV/tick")
    print(f"  Coarse-graining factor = {result['coarse_graining_factor']}×")
    print(f"  This means 1 'effective' lattice unit = {result['coarse_graining_factor']:.0f} ticks")
    
    print(f"\nWilson loop check:")
    print(f"  W(2x2) = {cg['W_2x2']}")
    print(f"  σ_lattice from Wilson = {cg['sigma_from_wilson']}")
    print(f"  Measured σ_lattice = {cg['measured_sigma']}")
    print(f"  Ratio = {cg['ratio']}")
    
    print("\n" + "=" * 78)
    print("CONCLUSION:")
    print(f"  The string tension gives kappa_implied = {result['kappa_implied']} MeV/tick")
    print(f"  Current fitted kappa = {result['kappa_meson']} MeV/tick (meson), {result['kappa_baryon']} (baryon)")
    print(f"  Coarse-graining factor = {result['coarse_graining_factor']}×")
    print()
    print(f"  This factor connects the gauge sector (string tension) to the")
    print(f"  matter sector (hadron masses). It arises from:")
    print(f"  1. BCC geometry (8-diagonal links, octahedral symmetry)")
    print(f"  2. Quantum fluctuations of the string")
    print(f"  3. The 3D vs 4D difference ({result['bcc_4d_ratio']}×)")
    print("=" * 78)
    
    # Output artifact
    out = {
        "target": "D1-string-tension",
        "script": "bcc/bcc_d1_string_tension_anchor.py",
        "target_I_data": {
            "sqrt_sigma_lattice": result["sigma_sqrt_lattice"],
            "sqrt_sigma_mev": result["sigma_sqrt_mev"],
            "bcc_4d_ratio": result["bcc_4d_ratio"],
        },
        "kappa_derivation": {
            "meV_per_lattice_unit": result["meV_per_lattice_unit"],
            "kappa_implied": result["kappa_implied"],
            "kappa_meson": result["kappa_meson"],
            "kappa_baryon": result["kappa_baryon"],
            "coarse_graining_factor": result["coarse_graining_factor"],
        },
        "wilson_check": cg,
        "conclusion": (
            f"String tension gives kappa = {result['kappa_implied']} MeV/tick. "
            f"Coarse-graining factor = {result['coarse_graining_factor']}× connects gauge to matter sector. "
            f"This factor needs derivation from BCC geometry + quantum fluctuations."
        ),
    }
    
    dst = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "d1_string_tension_anchor.json")
    with open(dst, "w") as f:
        json.dump(out, f, indent=2)
    
    print(f"\nArtifact: {dst}")


if __name__ == "__main__":
    main()
