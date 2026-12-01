#!/usr/bin/env python3
"""across_beta.py -- uniform fixed-eigenvector GEVP analysis across beta.

Uses volume_ladder.py's SVD-truncated fixed-eigenvector GEVP, normalised cosh
fits, Hartlap-corrected covariance, and SU(2) literature defaults for sigma*a^2
and the continuum 0++ benchmark 3.781(23) sqrt(sigma).
"""
import glob

import numpy as np
import volume_ladder as V

# Physical fit window fixed by sqrt(sigma) alone across couplings:
# With proper 3D spatial smearing, effective masses plateau much earlier
# (t ~ 0.3..1.2 / sqrt(sigma)).
TLO, THI = 0.35, 1.35

# Literature 4D SU(2) Wilson-action sigma*a^2 (Teper 1998; Athenodorou & Teper 2021).
# Replace with your own sigma*a^2 once re-extracted from 3D-smeared Wilson loops
# or spatial Polyakov loops.
SIG = {
    2.3: 0.3687 ** 2,    # 0.13594
    2.4: 0.2673 ** 2,    # 0.07145
    2.5: 0.1860 ** 2,    # 0.03460
    2.6: 0.13283 ** 2,   # 0.01764
}

# (beta, L, label, pattern)
POINTS = [
    (2.3, 12, '12^3 (old)', 'runs14/b2.3_L12_v5*.bin'),
    (2.3, 16, '16^3 matched', 'runs27/*.bin'),
    (2.4, 12, '12^3 (old)', 'runs14/b2.4_L12_v5*.bin'),
    (2.4, 20, '20^3 matched', 'runs28/*.bin'),
    (2.5, 12, '12^3 (old)', 'runs14/b2.5_L12_v5*.bin'),
    (2.5, 24, '24^3 matched', 'runs29/*.bin'),
    (2.6, 12, '12^3 (old)', 'runs22/*.bin'),
    (2.6, 32, '32^3 matched', 'runs26/*.bin'),
    (2.6, 40, '40^3 check', 'runs30/*.bin'),
]


def measure(files, beta, mode='all'):
    x, NT, plsum, LS, ntot = V.load_set(files, mode)
    n = x.shape[0]
    nb = V.choose_nb(n)
    bs = n // nb
    n = bs * nb
    x = x[:n]
    Pb = [V.pieces(x[i * bs:(i + 1) * bs]) for i in range(nb)]
    M = sum(p[0] for p in Pb)
    TM = NT // 2
    S = [sum(Pb[k][1][t] for k in range(nb)) for t in range(TM + 1)]

    C_full = V.build_C(M, S, n, NT)
    rank = V.gevp_rank(C_full[V.GEVP_T0])
    lam = V.lams(M, S, n, NT, rank=rank)
    lam_jk = np.array([
        V.lams(M - Pb[k][0], [S[t] - Pb[k][1][t] for t in range(TM + 1)],
               n - bs, NT, rank=rank)
        for k in range(nb)
    ])

    sqa = np.sqrt(SIG[beta])
    tmin = max(1, int(np.ceil(TLO / sqa)))
    tmax = min(TM - 2, int(np.floor(THI / sqa)))
    if tmax - tmin < 2:
        tmax = min(TM - 1, tmin + 2)
    tt = np.arange(tmin, tmax + 1).astype(float)
    y = lam[tmin - 1:tmax]
    Y = lam_jk[:, tmin - 1:tmax]
    Cinv, is_corr, _ = V.fit_weights(Y)
    if Cinv is None:
        return None
    T2 = NT / 2.0

    v1, a1, _ = V.fit1(tt, T2, y, Cinv)
    r1 = []
    for k in range(nb):
        vk, mk, _ = V.fit1(tt, T2, Y[k], Cinv, step=0.004)
        if np.isfinite(vk):
            r1.append(mk)
    e1 = V.jk_error(r1, nb)

    if len(tt) >= 5:
        v2, a2, b2, _ = V.fit2(tt, T2, y, Cinv)
        r2 = []
        for k in range(nb):
            vk, ak, _, _ = V.fit2(tt, T2, Y[k], Cinv)
            if np.isfinite(vk):
                r2.append(ak)
        e2 = V.jk_error(r2, nb)
        chi2 = v2 / max(len(tt) - 4, 1)
    else:
        a2, e2, b2, chi2 = np.nan, np.nan, np.nan, np.nan

    meff = V.meff_cosh(lam, NT)[:min(9, len(lam) - 1)]
    return dict(n=n, nb=nb, rank=rank, NT=NT, m0=a2, em0=e2, m1=b2, chi2=chi2,
                m1s=a1, em1s=e1, chi1=v1 / max(len(tt) - 2, 1), is_corr=is_corr,
                plaq=plsum / ntot, meff=meff, win=(tmin, tmax))


if __name__ == '__main__':
    rows = []
    print('window = %.2f..%.2f / sqrt(sigma) in lattice units at every beta\n' % (TLO, THI))
    print('beta   L   sqrt(s)L   n      1-state m       m/sqrt(s)    chi2/dof  label')
    for beta, L, label, pat in POINTS:
        files = sorted(glob.glob(pat))
        if not files:
            print('%4.1f  %-3d  (no data yet)          %s' % (beta, L, label))
            continue
        r = measure(files, beta)
        if r is None:
            continue
        sq = np.sqrt(SIG[beta])
        rows.append((beta, L, r, sq))
        print('%4.1f  %-3d  %6.2f    %-6d %.4f+-%.4f   %5.2f+-%.2f    %5.2f   %s'
              % (beta, L, sq * L, r['n'], r['m1s'], r['em1s'], r['m1s'] / sq,
                 r['em1s'] / sq, r['chi1'], label))
        print('        win %d..%d  rank=%d  m_eff: %s'
              % (r['win'][0], r['win'][1], r['rank'],
                 ' '.join('%.3f' % v for v in r['meff'])))

    if rows:
        print('\n=== a^2 ladder, large volumes only (sqrt(sigma)L >= 4.0) ===')
        sel = [r for r in rows if r[3] * r[1] >= 4.0 and np.isfinite(r[2]['em1s'])]
        if len(sel) >= 2:
            a2 = np.array([SIG[r[0]] for r in sel])
            y = np.array([r[2]['m1s'] / r[3] for r in sel])
            e = np.array([r[2]['em1s'] / r[3] for r in sel])
            w = 1.0 / e ** 2
            A = np.column_stack([np.ones_like(a2), a2])
            W = np.diag(w)
            cov = np.linalg.inv(A.T @ W @ A)
            c = cov @ A.T @ W @ y
            chi2 = float((y - A @ c) @ W @ (y - A @ c)) / max(len(y) - 2, 1)
            print('  intercept m/sqrt(s) at a=0 : %.2f +- %.2f   (chi2/dof %.2f)'
                  % (c[0], np.sqrt(cov[0, 0]), chi2))
            print('  slope per unit sigma a^2   : %.2f +- %.2f' % (c[1], np.sqrt(cov[1, 1])))
            print('  SU(2) 0++ reference        : 3.781 +- 0.023 (Athenodorou & Teper 2021)')
            for r in sel:
                print('    beta=%.1f L=%-3d  %5.2f +- %.2f'
                      % (r[0], r[1], r[2]['m1s'] / r[3], r[2]['em1s'] / r[3]))
