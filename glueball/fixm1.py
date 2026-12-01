#!/usr/bin/env python3
"""fixm1.py -- at L=32 the two candidate heavy states are 0.575 (the continuum
glueball 3.55 sqrt(sigma)) and 0.838 (the torelon sigma*L).  With a few
thousand configurations a free 2-state fit cannot resolve them: m1 runs to the
grid edge and m0 absorbs the difference.

So hold m1 and see whether m0 is stable in it (informative) or tracks it
(degenerate).  Same test as RESULTS12, now at the volume where the two
candidates are 1.46 apart instead of 1.06.

Usage: python3 fixm1.py runs26 32
"""
import glob
import sys

import numpy as np
import volume_ladder as V

NB = V.NB
SQT = V.SQT


def fit_fixed(tt, T2, y, Cinv, m1):
    best = (np.inf, None, None)
    for a in np.arange(0.10, 0.95, 0.002):
        F = np.column_stack([np.cosh(a * (T2 - tt)), np.cosh(m1 * (T2 - tt))])
        FtSi = F.T @ Cinv
        try:
            c = np.linalg.solve(FtSi @ F, FtSi @ y)
        except np.linalg.LinAlgError:
            continue
        if np.any(c <= 0):
            continue
        r = y - F @ c
        v = float(r @ Cinv @ r)
        if v < best[0]:
            best = (v, a, c)
    return best


folder, L = sys.argv[1], int(sys.argv[2])
tmin = int(sys.argv[3]) if len(sys.argv) > 3 else 3
tmax = int(sys.argv[4]) if len(sys.argv) > 4 else 9
files = sorted(glob.glob(folder + '/*.bin'))
x, NT, plsum, LS, ntot = V.load_set(files, 'fine2')
n = x.shape[0]
bs = n // NB
n = bs * NB
x = x[:n]
Pb = [V.pieces(x[i * bs:(i + 1) * bs]) for i in range(NB)]
M = sum(p[0] for p in Pb)
TM = NT // 2
S = [sum(Pb[k][1][t] for k in range(NB)) for t in range(TM + 1)]
lam = V.lams(M, S, n, NT)
lam_jk = np.array([V.lams(M - Pb[k][0], [S[t] - Pb[k][1][t] for t in range(TM + 1)],
                          n - bs, NT) for k in range(NB)])
rows = np.arange(tmin, tmax + 1)
tt = rows.astype(float)
y = lam[tmin - 1:tmax]
Y = lam_jk[:, tmin - 1:tmax]
Cov = (NB - 1) / NB * (Y - Y.mean(axis=0)).T @ (Y - Y.mean(axis=0))
Cinv = np.linalg.inv(Cov)
T2 = NT / 2.0
print('L=%d  n=%d  window t=%d..%d' % (L, n, tmin, tmax))
print('  m1 fixed   m0      err      chi2/dof  amp1/amp0   m0/sqrt(s)')
for m1 in [0.50, 0.55, 0.575, 0.60, 0.65, 0.70, 0.75, 0.80, 0.838, 0.90, 1.00]:
    v, a, c = fit_fixed(tt, T2, y, Cinv, m1)
    if c is None:
        print('  %.3f      (no positive-amplitude solution)' % m1)
        continue
    reps = []
    for k in range(NB):
        yy = lam_jk[k, tmin - 1:tmax]
        vk, ak, ck = fit_fixed(tt, T2, yy, Cinv, m1)
        if np.isfinite(vk):
            reps.append(ak)
    r = np.array(reps)
    e = np.sqrt((len(r) - 1) / len(r) * ((r - r.mean()) ** 2).sum()) if len(r) > 1 else np.nan
    print('  %.3f     %.4f  %.4f    %5.2f      %6.3f     %5.2f'
          % (m1, a, e, v / (len(rows) - 3), c[1] / c[0], a / SQT))
print('  glueball 3.55 sqrt(s) = %.3f   torelon sigma*L = %.3f' % (3.55 * SQT, V.SIG_A2 * L))
