#!/usr/bin/env python3
"""const_test.py -- is the falling beta=2.6 m_eff a real light state, or a
t-independent contamination?

The two stories predict different things and only one survives a fit that is
allowed to carry a constant:

  real light state : lambda(t) = A cosh(m(T/2-t))           works, c = 0
  contamination    : lambda(t) = A cosh(m(T/2-t)) + c       c > 0 required

If the second, the fitted m is not the ground state: a constant drags m_eff
down without bound and the "plateau" of RESULTS12 was the crossover between the
true state and c.

Usage: python3 const_test.py runs25 24 [tmin tmax]
"""
import glob
import sys

import numpy as np
import volume_ladder as V

NB = V.NB


def fits(tt, T2, y, Cinv):
    out = {}

    def solve(cols, lo, hi, step):
        best = (np.inf, None, None)
        for m in np.arange(lo, hi, step):
            F = np.column_stack([f(m) for f in cols])
            FtSi = F.T @ Cinv
            try:
                c = np.linalg.solve(FtSi @ F, FtSi @ y)
            except np.linalg.LinAlgError:
                continue
            if c[0] <= 0 or (len(c) > 1 and c[1] < 0):
                continue
            r = y - F @ c
            v = float(r @ Cinv @ r)
            if v < best[0]:
                best = (v, m, c)
        return best

    c2, m, c = solve([lambda m: np.cosh(m * (T2 - tt))], 0.05, 1.2, 0.001)
    out['1s'] = (m, c2 / (len(tt) - 2), 0.0)
    c2, m, c = solve([lambda m: np.cosh(m * (T2 - tt)), lambda m: np.ones_like(tt)],
                     0.05, 1.2, 0.001)
    out['1s+c'] = (m, c2 / (len(tt) - 3), c[1] / c[0])

    best = (np.inf, None, None)
    for a in np.arange(0.10, 0.80, 0.005):
        for b in np.arange(a + 0.05, 1.9, 0.01):
            F = np.column_stack([np.cosh(a * (T2 - tt)), np.cosh(b * (T2 - tt))])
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
                best = (v, a, b)
    out['2s'] = (best[1], best[0] / (len(tt) - 4), best[2])
    return out


folder, L = sys.argv[1], int(sys.argv[2])
tmin = int(sys.argv[3]) if len(sys.argv) > 3 else 3
tmax = int(sys.argv[4]) if len(sys.argv) > 4 else 8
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
print('L=%d  n=%d  NT=%d  window t=%d..%d  plaq=%.6f'
      % (L, n, NT, tmin, tmax, plsum / ntot))
print('  m_eff: ' + ' '.join('%.3f' % v for v in
                             [np.log(lam[i] / lam[i + 1]) for i in range(min(9, len(lam) - 1))]))
r = fits(tt, T2, y, Cinv)
print('  1-state        m=%.4f          chi2/dof=%.2f' % (r['1s'][0], r['1s'][1]))
print('  1-state + c    m=%.4f   c/A=%.3f  chi2/dof=%.2f'
      % (r['1s+c'][0], r['1s+c'][2], r['1s+c'][1]))
print('  2-state        m0=%.4f  m1=%.3f   chi2/dof=%.2f'
      % (r['2s'][0], r['2s'][2], r['2s'][1]))
print('  c/A > 0.02 means a constant is needed; c/A ~ 0 means it is not.')
