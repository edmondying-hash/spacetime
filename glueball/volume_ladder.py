#!/usr/bin/env python3
"""volume_ladder.py -- fixed-eigenvector GEVP & finite-volume study for SU(2) 0++.

Key fixes over the original script:
  1. Disconnected subtraction uses the time-slice-averaged mean (fixing the
     per-slice variance and transpose mismatch).
  2. GEVP uses SVD truncation on C(t0) (dropping near-null modes instead of
     flooring them) with a FIXED rank across jackknife resamples, and projects
     onto fixed eigenvectors solved at (t0, td) -- eliminating order-statistic
     upward bias at large t and letting the full 18-operator basis work.
  3. Basis functions are normalised as cosh(m*(T/2 - t)) / cosh(m*T/2), so
     amplitudes are O(1) physical overlaps at t=0.
  4. Covariance matrix uses adaptive NB (default 50) + Hartlap correction, or
     falls back cleanly to diagonal weights with full jackknife propagation
     when NB is too small for the fit window.
  5. Failed jackknife fits are never silently dropped.
  6. Correct 4D SU(2) ditorelon energy 2*(sigma*L - pi/(3*L)) (a single
     torelon has nontrivial Z_2 center charge and cannot couple to 0++).

Usage: python3 volume_ladder.py [maxL] [modes]
"""
import glob
import os
import struct
import sys

import numpy as np
from scipy.optimize import minimize_scalar

# Literature SU(2) Wilson string tension at beta=2.6:
#   a*sqrt(sigma) = 0.13283(30)  (Athenodorou & Teper, JHEP 12 (2021) 082)
#   sigma*a^2     = 0.017644
# Replace with your own value once re-extracted from fixed 3D-smeared loops.
SIG_A2 = 0.017644
SQT = np.sqrt(SIG_A2)             # sqrt(sigma) a = 0.13283
STATIC = False
NB = 100                          # default jackknife blocks (adaptively clamped, min bs=50)
TMIN, TMAX = 2, 8
GEVP_T0, GEVP_TD = 0, 2           # variational reference pair (valid for 3D smearing)
GEVP_RCOND = 1e-5                 # SVD truncation threshold on correlation-normalised C(t0)


def load_v5(fn):
    with open(fn, 'rb') as f:
        magic, ncfg, NT, NOPS, LS, LT, NW, NLS = struct.unpack('8i', f.read(32))
        assert magic == 0x53553233, hex(magic)
        f.read(8)                               # beta
        nft = struct.unpack('i', f.read(4))[0]
        f.read(8 * nft)
        for _ in range(4):                      # LSMEAR[4]
            struct.unpack('i', f.read(4))[0]
        rec = 1 + NT * NOPS + NW * NW * NLS + nft
        buf = f.read()
    buf = buf[: len(buf) // 8 * 8]              # running job may be mid-record
    raw = np.frombuffer(buf, dtype=np.float64)
    raw = raw[: raw.size // rec * rec].reshape(-1, rec)
    ops = raw[:, 1:1 + NT * NOPS].reshape(-1, NT, NOPS)
    return ops, NT, LT, raw[:, 0], LS


def ops2(o):
    """Single most-smeared level (lv = NLEV-1), shapes 2x2 and 4x4."""
    lv = o.shape[2] // 3 - 1
    return np.ascontiguousarray(o[:, :, [3 * lv + 1, 3 * lv + 2]])


def ops_all(o):
    """All NLEV smearing levels x 3 shapes = full operator basis."""
    return np.ascontiguousarray(o)


def load_set(files, mode='all'):
    pick = ops_all if mode == 'all' else ops2
    xs, pl, NT, LS = [], [], None, None
    for fn in files:
        o, nt, lt, p, ls = load_v5(fn)
        xs.append(pick(o))
        pl.append(p.sum())
        NT, LS = nt, ls
    x = np.concatenate(xs, axis=0)
    return x, NT, float(np.sum(pl)), LS, int(sum(len(a) for a in xs))


def pieces(xx):
    """Per-block sufficient statistics: one-point M, two-point S[t], static SA/SAA."""
    NT = xx.shape[1]
    TM = NT // 2
    M = xx.sum(axis=0)                                     # (NT, Nop)
    cfg_mean = xx.mean(axis=1)                             # (n_blk, Nop)
    SA = cfg_mean.sum(axis=0)
    SAA = np.einsum('ni,nj->ij', cfg_mean, cfg_mean)
    S = []
    for t in range(TM + 1):
        A = np.einsum('nsi,nsj->ij', xx[:, : NT - t], xx[:, t:])
        if t:
            A = A + np.einsum('nsi,nsj->ij', xx[:, NT - t:], xx[:, :t])
        S.append(A)
    return M, S, SA, SAA


def build_C(M, S, nn, NT, K=None):
    """Connected, time-reversal-symmetrised correlator matrices C[0..NT//2]."""
    TM = NT // 2
    # Time-slice-averaged 1-point mean (exploits time-translation invariance)
    mbar = M.sum(axis=0) / (nn * NT)
    disc = np.outer(mbar, mbar)
    C = []
    for t in range(TM + 1):
        c = S[t] / (nn * NT) - disc
        if K is not None:
            c = c - K
        C.append(0.5 * (c + c.T))
    return C


def _corr_norm(C0):
    """Normalise C0 to unit diagonal (scale-invariant across smearing levels)."""
    d = np.sqrt(np.maximum(np.diag(C0), 1e-30))
    invd = 1.0 / d
    C0n = (C0 * invd[:, None]) * invd[None, :]
    return 0.5 * (C0n + C0n.T), invd


def gevp_rank(C0, rcond=GEVP_RCOND):
    """Determine number of kept eigenmodes of normalised C(t0) once on full sample."""
    C0n, _ = _corr_norm(C0)
    w = np.linalg.eigvalsh(C0n)
    wmax = w[-1]
    if wmax <= 0:
        raise ValueError("C(t0) has no positive eigenvalue")
    return max(1, int(np.sum(w > rcond * wmax)))


def gevp_project(C, t0=GEVP_T0, td=GEVP_TD, rcond=GEVP_RCOND, rank=None, nstates=1):
    """Scale-invariant fixed-eigenvector GEVP with SVD truncation on C(t0).

    Normalises C(t0) to unit diagonal before SVD truncation so heavily smeared
    operators (whose variance is 10^4-10^5x smaller than unsmeared loops) are
    not dropped, solves C(td) v = lam C(t0) v ONCE inside the truncated subspace,
    then projects c_a(t) = v_a^T C(t) v_a for t = 1..TM.
    """
    C0 = C[t0]
    C0n, invd = _corr_norm(C0)
    w, V = np.linalg.eigh(C0n)
    if rank is None:
        rank = gevp_rank(C0, rcond)
    # Keep top `rank` modes (fixed across jackknife resamples to prevent jumps)
    w_k = w[-rank:]
    V_k = V[:, -rank:]
    pos = w_k > 0
    if not np.any(pos):
        raise ValueError("C(t0) truncated subspace is not positive")
    w_k, V_k = w_k[pos], V_k[:, pos]
    W = (invd[:, None] * V_k) / np.sqrt(w_k)               # (Nop, r)
    A = W.T @ C[td] @ W
    A = 0.5 * (A + A.T)
    evals, U = np.linalg.eigh(A)
    order = np.argsort(evals)[::-1]                        # largest -> ground state
    V_opt = W @ U[:, order]                                # v_a^T C(t0) v_a = 1
    TM = len(C) - 1
    out = []
    for a in range(nstates):
        if a < V_opt.shape[1]:
            v = V_opt[:, a]
            out.append(np.array([float(v @ C[t] @ v) for t in range(1, TM + 1)]))
        else:
            out.append(np.full(TM, np.nan))
    return out


def lams(M, S, nn, NT, two=False, K=None, t0=GEVP_T0, td=GEVP_TD,
         rcond=GEVP_RCOND, rank=None):
    """Projected GEVP ground-state (and optionally 1st excited) correlator for t=1..TM."""
    C = build_C(M, S, nn, NT, K=K)
    proj = gevp_project(C, t0=t0, td=td, rcond=rcond, rank=rank,
                        nstates=(2 if two else 1))
    return (proj[0], proj[1]) if two else proj[0]


def meff_cosh(lam, NT):
    """Exact periodic cosh effective mass solving cosh(m*(T/2-t))/cosh(m*(T/2-t-1)) = r."""
    T2 = NT / 2.0
    out = []
    for i in range(len(lam) - 1):
        t = i + 1
        c1, c2 = lam[i], lam[i + 1]
        if not (np.isfinite(c1) and np.isfinite(c2)) or c1 <= 0 or c2 <= 0:
            out.append(np.nan)
            continue
        r = c1 / c2
        if r <= 1.0 or t >= T2:
            out.append(np.nan)
            continue
        dt1, dt2 = T2 - t, T2 - (t + 1)
        lo, hi = 0.0, 5.0
        def ratio(m):
            # Numerically stable ratio: exp(m)*(1+exp(-2*m*dt1))/(1+exp(-2*m*dt2))
            return np.exp(m) * (1.0 + np.exp(-2.0 * m * dt1)) / (1.0 + np.exp(-2.0 * m * dt2))
        while ratio(hi) < r and hi < 20.0:
            hi *= 2.0
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            if ratio(mid) < r:
                lo = mid
            else:
                hi = mid
        out.append(0.5 * (lo + hi))
    return np.array(out)


def _phi(m, tt, T2):
    """Normalised periodic cosh basis: cosh(m*(T/2 - t)) / cosh(m*T/2), O(1) at t=0."""
    # Numerically stable for arbitrary m*T2 (no overflow)
    return (np.exp(-m * tt) + np.exp(-m * (2.0 * T2 - tt))) / (1.0 + np.exp(-2.0 * m * T2))


def _solve(tt, T2, yy, Cinv, ms):
    Fm = np.column_stack([_phi(m, tt, T2) for m in ms])
    FtSi = Fm.T @ Cinv
    try:
        c = np.linalg.solve(FtSi @ Fm, FtSi @ yy)
    except np.linalg.LinAlgError:
        return np.inf, None
    if np.any(c <= 0):
        return np.inf, None
    r = yy - Fm @ c
    return float(r @ Cinv @ r), c


def fit1(tt, T2, yy, Cinv, lo=0.05, hi=2.00, step=0.01):
    """Single-state normalised cosh fit with coarse bracket + continuous Brent refinement."""
    ms = np.arange(lo, hi + 0.5 * step, step)
    best_v, best_i = np.inf, -1
    for i, m in enumerate(ms):
        v, _ = _solve(tt, T2, yy, Cinv, (float(m),))
        if v < best_v:
            best_v, best_i = v, i
    if best_i < 0:
        return np.inf, np.nan, None
    a = float(ms[max(0, best_i - 2)])
    b = float(ms[min(len(ms) - 1, best_i + 2)])
    res = minimize_scalar(lambda m: _solve(tt, T2, yy, Cinv, (float(m),))[0],
                          bounds=(a, b), method='bounded', options={'xatol': 1e-7})
    v, c = _solve(tt, T2, yy, Cinv, (float(res.x),))
    return v, float(res.x), c


def fit2(tt, T2, yy, Cinv, m1=None, lo=0.10, hi=1.10):
    """Two-state normalised cosh fit with positive amplitudes."""
    if m1 is None:
        best = (np.inf, np.nan, np.nan, None)
        for a in np.arange(lo, 0.90, 0.005):
            for b in np.arange(a + 0.08, 2.20, 0.015):
                v, c = _solve(tt, T2, yy, Cinv, (a, b))
                if v < best[0]:
                    best = (v, float(a), float(b), c)
        return best
    best = (np.inf, np.nan, m1, None)
    for a in np.arange(lo, hi, 0.002):
        v, c = _solve(tt, T2, yy, Cinv, (a, m1))
        if v < best[0]:
            best = (v, float(a), float(m1), c)
    return best


def fit_weights(Y):
    """Build inverse covariance with Hartlap correction, or diagonal fallback."""
    nb, p = Y.shape
    Cov = (nb - 1.0) / nb * (Y - Y.mean(axis=0)).T @ (Y - Y.mean(axis=0))
    if nb - 1 > p + 4:
        try:
            # Hartlap factor corrects Wishart inverse bias: E[Cov^{-1}] = (n/(n-p-1)) Sigma^{-1}
            hf = (nb - p - 2.0) / (nb - 1.0)
            Cinv = hf * np.linalg.inv(Cov)
            return Cinv, True, hf
        except np.linalg.LinAlgError:
            pass
    diag = np.diag(Cov)
    if np.any(diag <= 0):
        return None, False, 1.0
    return np.diag(1.0 / diag), False, 1.0


def jk_error(vals, nb):
    """Jackknife standard error; returns nan if any replicate failed."""
    if len(vals) != nb or np.any(~np.isfinite(vals)):
        return np.nan
    arr = np.asarray(vals, dtype=float)
    return float(np.sqrt((nb - 1.0) / nb * np.sum((arr - arr.mean()) ** 2)))


def choose_nb(n, default=NB):
    return min(default, max(20, n // 50))


def analyse(files, L, tag, tmin=TMIN, tmax=None, mode='all',
            t0=GEVP_T0, td=GEVP_TD, rcond=GEVP_RCOND):
    x, NT, plsum, LS, ntot = load_set(files, mode)
    n = x.shape[0]
    nb = choose_nb(n)
    if n < 5 * nb:
        print("  %-4s too few configs (%d)" % (tag, n))
        return None
    NTMAX = NT // 2
    tmax = min(tmax or TMAX, NTMAX - 1)
    bs = n // nb
    n = bs * nb                 # truncate cleanly to exact blocks
    x = x[:n]
    Pb = [pieces(x[i * bs:(i + 1) * bs]) for i in range(nb)]
    del x

    Mtot = sum(p[0] for p in Pb)
    Stot = [sum(Pb[k][1][t] for k in range(nb)) for t in range(NTMAX + 1)]
    SAtot = sum(p[2] for p in Pb)
    SAtot2 = sum(p[3] for p in Pb)
    mbar_a = SAtot / n
    K = (SAtot2 / n - np.outer(mbar_a, mbar_a)) if STATIC else None

    # Determine GEVP truncated rank once on full sample
    C_full = build_C(Mtot, Stot, n, NT, K=K)
    rank = gevp_rank(C_full[t0], rcond=rcond)
    lam, lam1 = lams(Mtot, Stot, n, NT, two=True, K=K, t0=t0, td=td,
                     rcond=rcond, rank=rank)

    def kj(k):
        Sa = SAtot - Pb[k][2]
        Sb = SAtot2 - Pb[k][3]
        mm = Sa / (n - bs)
        return Sb / (n - bs) - np.outer(mm, mm)

    lam_jk = np.array([
        lams(Mtot - Pb[k][0],
             [Stot[t] - Pb[k][1][t] for t in range(NTMAX + 1)],
             n - bs, NT, K=(kj(k) if STATIC else None),
             t0=t0, td=td, rcond=rcond, rank=rank)
        for k in range(nb)
    ])

    rows = np.arange(tmin, tmax + 1)
    y = lam[tmin - 1:tmax]
    Y = lam_jk[:, tmin - 1:tmax]
    Cinv, is_corr, hf = fit_weights(Y)
    if Cinv is None:
        print('  %-4s singular covariance' % tag)
        return None

    T2 = NT / 2.0
    tt = rows.astype(float)

    # 1-state fit
    c1, m1s, a1s = fit1(tt, T2, y, Cinv)
    r1 = []
    for k in range(nb):
        vk, mk, _ = fit1(tt, T2, Y[k], Cinv, step=0.004)
        if np.isfinite(vk):
            r1.append(mk)
    em1s = jk_error(r1, nb)

    # 2-state fit (only meaningful when len(rows) >= 5)
    c2, m0, m1, _ = fit2(tt, T2, y, Cinv) if len(rows) >= 5 else (np.nan, np.nan, np.nan, None)
    r2 = []
    if len(rows) >= 5:
        for k in range(nb):
            vk, ak, _, _ = fit2(tt, T2, Y[k], Cinv)
            if np.isfinite(vk):
                r2.append(ak)
    em0 = jk_error(r2, nb)

    # Exact cosh effective mass + jackknife errors
    meff = meff_cosh(lam, NT)
    Mj = np.array([meff_cosh(lam_jk[k], NT) for k in range(nb)])
    Ej = np.array([jk_error(Mj[:, i], nb) for i in range(len(meff))])
    nshow = min(9, len(meff))

    # Correct 4D ditorelon prediction: 2 * (sigma*L - pi/(3*L))
    m_dit = 2.0 * (SIG_A2 * L - np.pi / (3.0 * L))
    wtag = ('corr*%.2f' % hf) if is_corr else 'diag-wt'
    print('  L=%-3d %-9s n=%-7d NB=%d plaq=%.6f Ls=%-3d basis=%s(rank=%d/%d) [%s]'
          % (L, tag, n, nb, plsum / ntot, LS, mode, rank, C_full[0].shape[0], wtag))
    print('        t      ' + ' '.join('%6d' % (i + 1) for i in range(nshow)))
    print('        m_eff  ' + ' '.join('%6.3f' % v for v in meff[:nshow]))
    print('        err    ' + ' '.join('%6.3f' % v for v in Ej[:nshow]))
    dof1 = max(len(rows) - 2, 1)
    print('        1-state (%d..%d) m=%.4f+-%.4f (%.2f+-%.2f sqrt(s))  chi2/dof=%.2f  fail=%d/%d'
          % (tmin, tmax, m1s, em1s, m1s / SQT, em1s / SQT, c1 / dof1, nb - len(r1), nb))
    if len(rows) >= 5:
        dof2 = max(len(rows) - 4, 1)
        print('        2-state (%d..%d) m0=%.4f+-%.4f (%.2f+-%.2f sqrt(s)) m1=%.3f chi2/dof=%.2f fail=%d/%d'
              % (tmin, tmax, m0, em0, m0 / SQT, em0 / SQT, m1, c2 / dof2, nb - len(r2), nb))
    print('        4D ditorelon 2*(sigma*L - pi/(3L)) = %.4f (%.2f sqrt(s))'
          % (m_dit, m_dit / SQT))
    return dict(L=L, tag=tag, n=n, m1s=m1s, em1s=em1s, m0=m0, em0=em0, m1=m1,
                m_dit=m_dit, chi1=c1 / dof1, lam=lam, lam1=lam1, lam_jk=lam_jk, NT=NT)


SETS = [
    (12, 'runs22+23', sorted(glob.glob('runs22/*.bin')) + sorted(glob.glob('runs23/*.bin'))),
    (16, 'runs20', sorted(glob.glob('runs20/*.bin'))),
    (24, 'runs25', sorted(glob.glob('runs25/*.bin'))),
    (32, 'runs26', sorted(glob.glob('runs26/*.bin'))),
]


if __name__ == '__main__':
    maxL = int(sys.argv[1]) if len(sys.argv) > 1 else 32
    modes = (sys.argv[2].split(',') if len(sys.argv) > 2 else ['all', 'fine2'])
    for mode in modes:
        out = []
        print('\n######## basis=%s (t0=%d, td=%d, rcond=%.0e) ############'
              % (mode, GEVP_T0, GEVP_TD, GEVP_RCOND))
        print('beta=2.6, sqrt(sigma)a=%.5f; ditorelon = 2*(sigma*L - pi/(3L))' % SQT)
        for L, tag, files in SETS:
            if L > maxL or not files:
                continue
            print('\n-- %s' % tag)
            res = analyse(files, L, tag, mode=mode)
            if res:
                out.append(res)
        if len(out) < 2:
            continue
        print('\n=== volume ladder (basis=%s, 1-state) ===' % mode)
        print('  L   sqrt(s)L   m(L)         m/sqrt(s)    ditorelon')
        for r in out:
            print('  %-3d %8.2f   %.4f+-%.4f  %5.2f+-%.2f   %.3f'
                  % (r['L'], SQT * r['L'], r['m1s'], r['em1s'], r['m1s'] / SQT,
                     r['em1s'] / SQT, r['m_dit']))
        os.makedirs('out', exist_ok=True)
        d = dict(L=np.array([r['L'] for r in out], float),
                 m1s=np.array([r['m1s'] for r in out]),
                 em1s=np.array([r['em1s'] for r in out]))
        for r in out:
            d['lam_%d' % r['L']] = r['lam']
            d['lam1_%d' % r['L']] = r['lam1']
            d['lamjk_%d' % r['L']] = r['lam_jk']
        np.savez('out/volume_ladder_%s.npz' % mode, **d)
        print('  saved out/volume_ladder_%s.npz' % mode)
