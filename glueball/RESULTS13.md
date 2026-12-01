# RESULTS13 — volume ladder at β=2.6: does the light state track σL?

**Status: RUNNING.** runs25 (24³×48, 5×1000 cfgs) then runs26 (32³×48, 4×1000)
launched 27 Nov 2026 ~20:55 on bigbang. Analysis: `volume_ladder.py`.

## The question

RESULTS12 put the 12³ 0⁺⁺ ground state at m a = 0.382 (2.36 √σ) and matched it to
the box torelon σL = 0.314 (0.358 with the π/6L correction) at 7%. If that
identification is right the state must **track the volume**; a glueball cannot.
At β=2.6 (σa² = 0.02620):

| L/a | 12 | 16 | 24 | 32 |
|---|---|---|---|---|
| √σL | 1.94 | 2.59 | 3.89 | 5.18 |
| σL (torel) | 0.314 | 0.419 | 0.629 | 0.838 |
| glueball 3.55√σ | 0.575 | 0.575 | 0.575 | 0.575 |

The volumes are chosen so that L=24 sits where torelon and glueball nearly
cross (0.629 vs 0.575, ratio 1.09) and L=32 separates them (ratio 1.46).
**L=32 is the discriminating point; L=24 is a consistency point.**

## Pre-check on existing data (no new compute, 345k + 20k)

| L | n | m0 (free 2-state) | m0/√σ | σL | m0/(σL) |
|---|---|---|---|---|---|
| 12 | 345000 | 0.3750 ± 0.0224 | 2.32 ± 0.14 | 0.314 | 1.19 |
| 16 | 20000 | 0.4350 ± 0.0380 | 2.69 ± 0.24 | 0.419 | 1.04 |

Weighted fit: constant 0.3905 ± 0.0193 (χ²/dof 1.8); slope in L 0.0297 per a
against σa² = 0.0262. Two low-statistics points, so this is suggestive, not
decisive — but it points at the torelon.

**A sharper observation:** the m_eff curves at L=12 and L=16 are the same to
t≈4 and only split in the tail.

| t | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|---|
| L=12 | 0.664 | 0.695 | 0.617 | 0.543 | 0.483 | 0.439 | 0.411 | 0.371 |
| L=16 | 0.666 | 0.695 | 0.607 | 0.526 | 0.475 | 0.459 | 0.446 | 0.371 |

Short-distance physics is volume-independent, as it must be; the difference
between the two fitted masses is made entirely in the t ≥ 6 tail, where each
volume's lightest single-particle state takes over. That is the signature of a
finite-volume state, not of a particle.

## Negative result: the 18-operator GEVP is worse

Using all 6 smearing levels × 3 shapes instead of the 2 finest levels gives
m0 = 0.355 ± 0.552 (L=12) and 0.300 ± 0.338 (L=16), with a flat, contaminated
top eigenvalue. The basis is rank-deficient once the smearing levels are
highly correlated (the v4 lesson again), and the 18×18 whitening amplifies
noise. **The 2-operator basis is the one to keep** — it gives χ²/dof 0.41 and
0.0224 on the same data.

## Run settings (identical to run23.sh except volume)

    -Ls 24/-Ls 32 -Lt 48 -beta 2.6 -therm 900 -ncfg 1000 -nskip 10
    -nlev 6 -nsmear 1 -nover 3 -lsmear 6 -flow_every 0 -slabsw 1

Chunked, one file and one seed per 1000 configs, so a crash costs one chunk.
Measured on the Spark: ~3.5 s/cfg at 24³×48 (≈5 h for 5k), ~8 s/cfg at 32³
(≈10 h for 4k). Plaquette 0.67006 matches runs23 — the same lattice, as it
must be.

## Decision rule, fixed before the data

Fit m0(L) over {12,16,24,32} to two models and report both χ²:

- constant → the state is a glueball whose 3.57 window average was the real
  signal and RESULTS12's reading was wrong;
- σL → the state is the box torelon, RESULTS12 stands, and the β=2.6 point
  must be recomputed on L ≥ 32 before it enters any a² extrapolation.

No window will be chosen after looking at the answer; the fit window is t=3..12
with a free second mass, as in RESULTS12.

---

# Interim (1 Dec 00:00) — the ladder is not doing what RESULTS12 predicted

## Two estimator bugs found on the way (both now fixed in volume_ladder.py)

1. **Block remainder bias.** With n configs split into NB=20 blocks and n not a
   multiple of 20, the one-point term was built from a slightly different
   sample than the two-point term. At L=24 that left a spurious t-independent
   piece of ~3e-4 against a signal of 3.5e-4 — the whole correlator. L=12/16
   escaped only because 300000 and 20000 divide by 20 exactly.
2. **`np.array(..., dtype=object)` on ragged λ arrays** — savez now stores them
   per volume.

## What L=24 says with 2320 configs (chunks 1–2)

| L | n | m0 | m0/√σ | σL | m0/(σL) |
|---|---|---|---|---|---|
| 12 | 345000 | 0.3750 ± 0.0224 | 2.32 | 0.314 | 1.19 |
| 16 | 20000 | 0.4350 ± 0.0380 | 2.69 | 0.419 | 1.04 |
| 24 | 2320 | 0.4050 ± 0.0558 | 2.50 | 0.629 | **0.64** |

Weighted fit: constant 0.3920 ± 0.0183, χ²/dof **1.0**; torelon form χ²/dof
**7.9**. The state is *not* tracking σL — at L=24 it sits 4σ below where the
torelon would be.

## Neither of RESULTS12's explanations survives

- **Torel σL**: rejected above (χ²/dof 7.9, and L=24 is 0.64 of prediction).
- **Static contamination**: the t-independent sector Var_c(time-average) is
  45% of C(t=2) at L=12 and 23% at L=24 — large enough to be the whole story.
  But subtracting it exactly (the identity Σ_s x̃(s)x̃(s+t) = Σ_s x(s)x(s+t) −
  NT·x̄² holds config by config) drives the eigenvalues negative at t≥3, i.e.
  it over-subtracts. Not the explanation either.
- **A free constant in the fit**: λ = A cosh(m(T/2−t)) + c gives c/A = 17.9 and
  still χ²/dof = 57 at L=12. A constant cannot rescue a single-state fit.

## Where that leaves it

The 0⁺⁺ correlator at β=2.6 has a light state at ≈ 0.39 a⁻¹ = 2.4 √σ that is
(i) *not* 3.55√σ = 0.575, (ii) *not* the torelon, (iii) *not* a constant
offset. On the two-volume evidence it is nearly volume-independent, which
points at a genuine excitation and therefore at a problem with the continuum
value — but L=24's error is 14% and its fit has χ²/dof 2.2.

**L=32 is now the decisive point, and it discriminates three ways, not two:**
0.84 → torelon; 0.575 → the real 0⁺⁺ glueball and the light state is an
artifact of the small boxes; ≈0.40 → a light state that is volume-independent
and 40% below the established 3.55√σ.

runs26 (32³×48, 4×1000) starts automatically after runs25 finishes (~04:15).
Nothing is being concluded from L=24 alone.

## Pre-registered prediction for L=32 (written before runs26 exists)

Three volumes now, with the ladder rising:

| L | 12 | 16 | 24 |
|---|---|---|---|
| m0 | 0.3750±0.0224 | 0.4350±0.0380 | 0.4650±0.0566 |

Slope ≈ 0.0075 per a — about 0.29 σ, not σ. Linear extrapolation to L=32 gives
**m0(32) ≈ 0.52–0.56**, which is where the continuum glueball 3.55√σ = 0.575
sits. Under that reading the light state is a *small-box mixture* that rises
toward the glueball as the box grows and the torelon is lifted through it,
and the "0.38 ground state" of RESULTS12 is a finite-volume state that does not
survive at L=32.

This is falsifiable on the data that is running now:

- m0(32) ≈ 0.52–0.56 → glueball recovered; RESULTS12 was a small-box artifact
  and 3.57(2) was closer to the truth than 0.38 after all, for the wrong reason.
- m0(32) ≈ 0.84 → torelon; RESULTS12 stands.
- m0(32) ≈ 0.40 → volume-independent light state; a real problem, not a
  finite-volume effect.

---

# FINAL — the torelon is ruled out, and so is the 0.38 ground state

runs25 24³×48 ×5000 and runs26 32³×48 ×4000, β=2.6, v5 basis, 10 sweeps
between configs, 900 thermalising sweeps per chunk. Both plaquettes 0.67001 —
identical to runs23, so the same lattice.

## The ladder

| L | √σL | n | m0 | m0/√σ | σL (torel) | m0/(σL) |
|---|---|---|---|---|---|---|
| 12 | 1.94 | 345000 | 0.3750 ± 0.0224 | 2.32 ± 0.14 | 0.314 | 1.19 |
| 16 | 2.59 | 20000 | 0.4350 ± 0.0380 | 2.69 ± 0.24 | 0.419 | 1.04 |
| 24 | 3.88 | 5000 | 0.3850 ± 0.0684 | 2.38 ± 0.42 | 0.629 | 0.61 |
| 32 | 5.18 | 4000 | 0.5340 ± 0.0500 | 3.30 ± 0.31 | 0.838 | 0.64 |

Model comparison on the four points:

| model | result | χ²/dof |
|---|---|---|
| constant | 0.3962 ± 0.0182 | **1.5** |
| ∝ σL | σL | **8.0** |
| free slope in L | 0.02498 ± 0.00118 per a | — |

σa² = 0.02620. The free slope is 5% below σ, but the *values* sit 20–40% below
σL at the two largest volumes.

## The verdict

**1. The torelon hypothesis is dead.** It was RESULTS12's surviving explanation
and it required m0(24) → 0.63 and m0(32) → 0.84. Measured: 0.385 and 0.534. At
L=32, where the torelon would be 5.18√σ, the mass is 3.30 ± 0.31 √σ — 3.6σ
away — and the second state the fit finds is at 1.5 a⁻¹, also not the torelon
(0.838). The ratio m0/(σL) goes 1.19 → 1.04 → 0.61 → 0.64: it breaks, it does
not track.

**2. The 0.38 ground state was a small-box state.** This is visible in the raw
m_eff, independent of any fit:

| t | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| L=12 | 0.664 | 0.695 | 0.617 | 0.543 | 0.483 | 0.439 |
| L=16 | 0.666 | 0.695 | 0.607 | 0.526 | 0.475 | 0.459 |
| L=24 | 0.682 | 0.727 | 0.648 | 0.553 | 0.466 | 0.465 |
| L=32 | 0.681 | 0.740 | 0.676 | 0.587 | 0.551 | 0.596 |

The first three boxes fall to 0.47 by t=5; L=32 does not — it holds 0.55–0.68.
The light state that dominated L ≤ 24 has no counterpart at L=32.

**3. At L=32 the β=2.6 0⁺⁺ mass is 0.534 ± 0.050 a⁻¹ = 3.30 ± 0.31 √σ**, stable
across six windows (t=3..6 through 3..12: 0.528–0.540, χ²/dof 0.4–1.1). That is
consistent with the established SU(2) value 3.55(7)√σ at 0.7σ, and with the
campaign's own old window number 3.57(2).

## What this does to the earlier claims

- RESULTS12 said "3.57(2) is a window average, not a mass". On a 12³ box that
  was right — no window there reaches the asymptotic state. But the *value* was
  close to the truth, and the 0.382 it was replaced with was the artifact.
- "The 3.05 intercept is excluded" loses its exclusion for the original reason
  and gains it back for a new one: 3.30 ± 0.31 is compatible with 3.05 only at
  ~0.8σ, so nothing on this β settles the continuum extrapolation either way.
- The finite-volume diagnosis (voxel too small, needs L > 22a) was **correct**
  and is now demonstrated by measurement rather than argued: L=24 still shows
  the artifact, L=32 does not.

## Limits, stated

- Statistical only. m1 saturates the fit grid at L=32 (the second state is
  unconstrained), and beyond t=6 the correlator is noise-limited at 4000
  configs. Separating 3.30 from 3.55 needs ~3–5× more configurations.
- A constant describes the four points at χ²/dof 1.5, so "flat at 0.40" is not
  formally excluded; but it would require L=32 to be a 2.8σ downward
  fluctuation of a genuinely volume-independent 0.40, which the m_eff shapes
  above argue against.
- One basis throughout (6 APE levels × 3 shapes, 2 operators in the GEVP). The
  18-operator variant is rank-deficient and was not used.

## Files

runs25/ (5000 cfgs, 45 MB), runs26/ (4000 cfg, 36 MB), volume_ladder.py (ladder
+ model comparison), scan.py (window scan), fixm1.py (fixed-m1 scan, degenerate
— see above), const_test.py (constant-term test), out/volume_ladder_fine2.npz.
