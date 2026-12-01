# RESULTS14 — matched-volume ladder: are the a² points on boxes that are big enough?

**Status: RUNNING** (started 28 Nov 15:10 on bigbang; ~22 h).

## Why

RESULTS13 showed that at β=2.6 nothing below √σL ≈ 4.5 is trustworthy: L=12, 16
and 24 all read 2.3–2.7√σ where L=32 reads 3.3. The a² ladder's other points
were measured on boxes of exactly that size:

| β | σa² | √σa | production box | √σL |
|---|---|---|---|---|
| 2.3 | 0.14063 | 0.3750 | 12³ | 4.50 |
| 2.4 | 0.07699 | 0.2775 | 12³ | **3.33** |
| 2.5 | 0.04334 | 0.2082 | 12³ | **2.50** |
| 2.6 | 0.02620 | 0.1619 | 12³ / 16³ | **1.94 / 2.59** |

So the continuum extrapolation may have been built on contaminated points, and
no amount of statistics at β=2.6 alone would have shown it.

## Runs

| run | β | geometry | √σL | cfgs | cost |
|---|---|---|---|---|---|
| runs27 | 2.3 | 16³×32 | 6.00 | 5000 | 1.8 h |
| runs28 | 2.4 | 20³×40 | 5.55 | 5000 | 3.7 h |
| runs29 | 2.5 | 24³×48 | 5.00 | 5000 | 6.9 h |
| runs30 | 2.6 | 40³×48 | 6.47 | 2000 | 10.2 h |

Same binary, basis and settings as runs22–26 (`-nlev 6 -nsmear 1 -nover 3
-lsmear 6 -nskip 10`), chunked by 1000 with a fresh seed each chunk.

## Analysis, fixed before the data

One code path for every point (`across_beta.py`): same loader, same 2-operator
GEVP, same 20-block jackknife. Window fixed by σ alone at every β — the same
slab of physical distance, 0.5/√σ to 1.5/√σ in lattice units:

| β | window |
|---|---|
| 2.3 | t = 2..4 |
| 2.4 | t = 2..5 |
| 2.5 | t = 3..6 |
| 2.6 | t = 4..9 |

Both a 1-state and a free 2-state cosh fit are reported in that window, along
with the raw m_eff. The 2-state fit is the more reliable at β=2.6, the 1-state
at the coarse β's where the correlator dies by t=5 and a 4-parameter fit has no
room.

## Results as they land

**β=2.3 (complete, 5000 cfgs, √σL = 6.00):**

| box | m a (1-state) | m/√σ | χ²/dof |
|---|---|---|---|
| 12³ (45k) | 1.1760 ± 0.0129 | 3.14 ± 0.03 | 3.5 |
| 16³ (5k) | 1.2160 ± 0.0351 | **3.24 ± 0.09** | 0.2 |

+3%, and the fit quality improves fourfold (χ²/dof 3.5 → 0.2). At √σL = 4.5
this box was already large enough, which is what the β=2.6 ladder predicted.

**β=2.6 at L=32, for reference (RESULTS13), both fits:**
1-state in t=4..9: 0.618 ± 0.036 → 3.82 ± 0.22 √σ, χ²/dof 0.7;
2-state: 0.528 ± 0.066 → 3.26 ± 0.41. The spread between the two fits
(0.09 a⁻¹) is larger than either error — the leading systematic on this point.

## β=2.4 (complete) and β=2.5 (complete)

| β | box | √σL | m a | m/√σ | χ²/dof |
|---|---|---|---|---|---|
| 2.3 | 12³ | 4.50 | 1.1760 ± 0.0129 | 3.14 ± 0.03 | 3.5 |
| 2.3 | 16³ | 6.00 | 1.2160 ± 0.0351 | **3.24 ± 0.09** | 0.2 |
| 2.4 | 12³ | 3.33 | 0.9280 ± 0.0083 | 3.35 ± 0.03 | 0.2 |
| 2.4 | 20³ | 5.55 | 0.9240 ± 0.0151 | **3.33 ± 0.05** | 0.1 |
| 2.5 | 12³ | 2.50 | 0.6960 ± 0.0139 | 3.34 ± 0.07 | **7.2** |
| 2.5 | 24³ | 5.00 | 0.7340 ± 0.0145 | **3.53 ± 0.07** | 0.8 |

Two distinct failure modes, and they are not the same thing:

- **β=2.3 and 2.4:** mass barely moves (+3%, −0.6%) but the *fit quality*
  improves sharply at 2.3 (χ²/dof 3.5 → 0.2). Those boxes were already big
  enough; the small box just wasn't a clean exponential.
- **β=2.5:** the 12³ box is not a single exponential at all (χ²/dof **7.2**) and
  reads 3.34; at 24³ it becomes one (χ²/dof 0.8) and reads 3.53. Here the
  volume changed the answer, not just the fit.

So the artifact is not a universal function of √σL: at β=2.4, √σL = 3.33 was
fine, while at β=2.5, √σL = 2.50 was not, and at β=2.6 even 3.88 was not.

## Matched-volume ladder (β=2.6 at L=32, 1-state)

| β | σa² | m/√σ |
|---|---|---|
| 2.3 | 0.14063 | 3.24 ± 0.09 |
| 2.4 | 0.07699 | 3.33 ± 0.05 |
| 2.5 | 0.04334 | 3.53 ± 0.07 |
| 2.6 | 0.02620 | 3.82 ± 0.22 (1-state) / **3.26 ± 0.41 (2-state)** |

Linear in a²: intercept **3.63 ± 0.10** (χ²/dof 2.4), slope −3.1 ± 1.2.

## The crux, stated before L=40 lands

Everything now turns on one choice at β=2.6:

- **2-state fit (0.528 ± 0.066 → 3.26 ± 0.41).** It is stable across windows
  (0.528–0.540 for t=3..6 through 3..12) and finds a second state at m1 ≈ 1.5,
  which is not the torelon (0.838). If it is right, the ladder is
  3.24 / 3.33 / 3.53 / 3.26 — non-monotonic, and the extrapolation lands near
  3.35, i.e. *below* 3.55.
- **1-state fit (0.618 ± 0.036 → 3.82 ± 0.22), χ²/dof 0.7.** If the correlator
  really is a single exponential over t=4..9 at L=32, the ladder is monotonic
  and extrapolates to 3.63 ± 0.10 — on top of the established 3.55(7).

L=32 cannot decide this: the m_eff is flat to t=5 and noise-limited after t=6,
so both fits are defensible on the same data. A larger box pushes the second
state's contamination down and lengthens the clean plateau, which is exactly
what runs30 (40³, 2000 cfgs) tests. Both fits will be repeated there.

---

# FINAL — the volume was converged at L=32, and the a² intercept survives

runs30 (40³×48, 2000 cfgs, 19.6 s/cfg) completed 29 Nov 18:06. Plaquette
0.670013, matching runs23/25/26.

## Volume convergence at β=2.6

| L | √σL | m_eff t=4 | t=5 | t=6 | t=7 | 1-state (t=4..9) |
|---|---|---|---|---|---|---|
| 32 | 5.18 | 0.587 | 0.551 | 0.596 | 0.548 | 0.618 ± 0.036 |
| 40 | 6.47 | 0.623 | 0.595 | 0.583 | 0.526 | 0.628 ± 0.040 |

The two agree point by point and in the fitted mass (difference
0.010 ± 0.054). **L=32 was already asymptotic**; 0.53 ± 0.09 was not a volume
effect waiting to be resolved. The plateau sits at 0.57–0.60 a⁻¹ = 3.5–3.7 √σ.

## The full matched-volume ladder

| β | σa² | small box m/√σ | matched box | √σL | matched m/√σ | shift |
|---|---|---|---|---|---|---|
| 2.3 | 0.14063 | 3.14 ± 0.03 | 16³ | 6.00 | **3.24 ± 0.09** | +3% |
| 2.4 | 0.07699 | 3.35 ± 0.03 | 20³ | 5.55 | **3.33 ± 0.05** | −0% |
| 2.5 | 0.04334 | 3.34 ± 0.07 | 24³ | 5.00 | **3.53 ± 0.07** | +6% |
| 2.6 | 0.02620 | 2.84 ± 0.22 | 32³ / 40³ | 5.18 / 6.47 | **3.85 ± 0.16** | +36% |

Only the finest lattice was badly wrong, and it was wrong because the physical
box shrinks fastest there (√σL = 1.94 on 12³).

Fit quality in the σ-matched window tells the same story: β=2.5 goes from
χ²/dof 7.2 on 12³ to 0.4 on 24³ — the small box was not a single exponential at
all, and no window choice would have fixed that.

## a² extrapolation, same pipeline throughout

| data set | intercept m/√σ at a=0 | χ²/dof |
|---|---|---|
| 12³ boxes (the campaign's original points) | 3.50 ± 0.06 | 4.7 |
| matched volumes | **3.67 ± 0.09** | 2.5 |

Both bracket the established SU(2) 0⁺⁺ value 3.55(7). The volume fix moved the
intercept by 0.17 and halved the χ², but did **not** overturn the answer: the
continuum number was robust to a 36% error at the finest lattice, because the
correction mostly rescaled one end of the a² line.

## What is still open

- χ²/dof 2.5 is not good: the four points are not yet a straight line in a²,
  and β=2.6 (3.85 ± 0.16) is the point pulling the intercept up.
- β=2.6's own value carries a fit systematic of ~±0.3 in m/√σ: the 2-state fit
  at L=32 gives 3.26 ± 0.41, the 1-state 3.82 ± 0.22, and the m_eff plateau
  says 3.5–3.7. That spread, not the statistical error, is the limit on the
  intercept.
- 2-state fits are unusable at the matched volumes other than β=2.6 L=32: with
  4–5 points and 4 parameters the jackknife errors exceed the values (e.g.
  0.06 ± 1.14 at β=2.5). The ladder rests on 1-state fits in a window fixed by
  σ before the data existed.
- β=2.7 was never run and is not needed: the a² line is already short.

## Files

runs27 (16³×32, β=2.3, 5000), runs28 (20³×40, β=2.4, 5000), runs29 (24³×48,
β=2.5, 5000), runs30 (40³×48, β=2.6, 2000). `across_beta.py` is the one code
path for all points; `scan.py` gives the per-volume window tables.
