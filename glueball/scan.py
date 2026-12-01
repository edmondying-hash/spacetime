#!/usr/bin/env python3
"""scan.py -- m0 per volume over several windows, to see whether the fit is
stable or just noise.

The single-window free 2-state fit at L=24 moved 0.405 -> 0.465 -> 0.365 as the
statistics grew from 2320 to 4000 configs, so a single number from a single
window is not evidence.  What counts is a plateau across windows with errors
that shrink with n.

Usage: python3 scan.py runs25 24 [3 12]
"""
import glob
import sys

import numpy as np
import volume_ladder as V

NB = V.NB
SQT = V.SQT


def fit2(tt, T2, y, Cinv):
    best = (np.inf, None, None)
    for a in np.arange(0.10, 0.85, 0.004):
        for b in np.arange(a + 0.05, 2.0, 0.01):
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
    return best


folder, L = sys.argv[1], int(sys.argv[2])
files = sorted(glob.glob(folder)) if '*' in folder else sorted(glob.glob(folder + '/*.bin'))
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
T2 = NT / 2.0
print('L=%-3d  n=%-6d  NT=%-3d  Ls=%-3d  plaq=%.6f' % (L, n, NT, LS, plsum / ntot))
print('  m_eff  ' + ' '.join('%6.3f' % v for v in
                             [np.log(lam[i] / lam[i + 1]) for i in range(min(10, len(lam) - 1))]))
Mj = np.log(lam_jk[:, :len(lam) - 1] / lam_jk[:, 1:len(lam)])
Ej = np.sqrt((NB - 1) / NB * ((Mj - Mj.mean(axis=0)) ** 2).sum(axis=0))
print('  err    ' + ' '.join('%6.3f' % v for v in Ej[:min(10, len(Ej))]))
print('\n  window     m0        err      m1      chi2/dof   m0/sqrt(s)  m0/(sigma L)')
mT = V.SIG_A2 * L
for tmin, tmax in [(2, 6), (3, 6), (3, 7), (3, 8), (4, 8), (3, 9), (3, 10), (3, 12)]:
    if tmax >= len(lam):
        continue
    rows = np.arange(tmin, tmax + 1)
    tt = rows.astype(float)
    y = lam[tmin - 1:tmax]
    Y = lam_jk[:, tmin - 1:tmax]
    Cov = (NB - 1) / NB * (Y - Y.mean(axis=0)).T @ (Y - Y.mean(axis=0))
    try:
        Cinv = np.linalg.inv(Cov)
    except np.linalg.LinAlgError:
        continue
    v, a, b = fit2(tt, T2, y, Cinv)
    reps = []
    for k in range(NB):
        yy = lam_jk[k, tmin - 1:tmax]
        vk, ak, bk = fit2(tt, T2, yy, Cinv)
        if np.isfinite(vk):
            reps.append(ak)
    r = np.array(reps)
    e = np.sqrt((len(r) - 1) / len(r) * ((r - r.mean()) ** 2).sum()) if len(r) > 1 else np.nan
    dof = max(len(rows) - 4, 1)
    print('  %2d..%-2d    %.4f   %.4f   %.3f    %6.2f      %5.2f       %5.2f'
          % (tmin, tmax, a, e, b, v / dof, a / SQT, a / mT))
print('\n  torelon sigma*L = %.4f (%.2f sqrt(s));  continuum glueball 3.55 sqrt(s) = %.4f'
      % (mT, mT / SQT, 3.55 * SQT))
