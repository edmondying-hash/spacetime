#!/usr/bin/env python3
"""analyze_3d_v6.py -- Full 0++ (A1++) & 2++ (E++, T2++) glueball + string tension analysis.

Reads su2_spectrum_v6 (MAGIC3, NCH=15 per smearing level, NOPS=15*NLEV) binary files:
  ch 0..2  : A1++ (0++ scalar, 1x1, 2x2, 4x4)            -- 1 pol, VEV subtracted
  ch 3..5  : E1++ (2++ tensor pol 1, 1x1, 2x2, 4x4)      -- 2 pols averaged, zero VEV
  ch 6..8  : E2++ (2++ tensor pol 2, 1x1, 2x2, 4x4)
  ch 9..11 : T2++ (2++ tensor scale=1 chair, xy, xz, yz) -- 3 pols averaged, zero VEV
  ch 12..14: T2++ (2++ tensor scale=2 chair, xy, xz, yz)

Usage:
  python3 analyze_3d_v6.py                      # analyze full 5-beta ladder in runs_3d_v6/
  python3 analyze_3d_v6.py --smoke /tmp/file.bin 2.4 16
"""
import glob
import os
import struct
import sys
import numpy as np
from scipy.optimize import minimize_scalar
import volume_ladder as V

NCH_V6 = 15

# Literature a*sqrt(sigma) values (Teper 1998 / Lucini-Teper-Wenger / Athenodorou-Teper 2021)
SQT_LIT = {
    2.3: 0.36870,
    2.4: 0.26730,
    2.5: 0.18600,
    2.6: 0.13283,
    2.7: 0.09750,
}

# Continuum SU(2) benchmarks (Athenodorou & Teper, JHEP 12 (2021) 082, arXiv:2106.00364, Table 23 & 34)
BENCH_0PP = (3.781, 0.023)
BENCH_2PP = (5.349, 0.020)  # E++ = 5.343(30), T2++ = 5.353(23)
BENCH_RAT = (BENCH_2PP[0] / BENCH_0PP[0],
             (BENCH_2PP[0] / BENCH_0PP[0]) * np.hypot(BENCH_2PP[1] / BENCH_2PP[0],
                                                      BENCH_0PP[1] / BENCH_0PP[0]))

# (beta, L, tag, pattern, pot_lsm_idx, T_win, R_win, win_0pp, win_2pp, td_0pp, td_2pp)
# Uniform pre-chosen physical start-time rule for both 0++ and 2++:
#   t_min = ceil(0.35 / (a * sqrt(sigma)))  =>  t_min = 1, 2, 2, 3, 4 (t_min*sqrt(sigma) = 0.37..0.53)
RUNGS = [
    (2.3, 16, 'b2.3_L16', 'runs_3d_v6/b2.3_L16/*.bin', -1, (4, 6),  (3, 6),   (1, 4), (1, 3), 1, 1),
    (2.4, 20, 'b2.4_L20', 'runs_3d_v6/b2.4_L20/*.bin',  0, (4, 6),  (4, 7),   (2, 5), (2, 4), 2, 1),
    (2.5, 24, 'b2.5_L24', 'runs_3d_v6/b2.5_L24/*.bin', -1, (5, 8),  (4, 8),   (2, 7), (2, 5), 2, 1),
    (2.6, 32, 'b2.6_L32', 'runs_3d_v6/b2.6_L32/*.bin', -1, (8, 11), (5, 10),  (3, 8), (3, 7), 2, 2),
    (2.7, 40, 'b2.7_L40', 'runs_3d_v6/b2.7_L40/*.bin', -1, (9, 13), (6, 13),  (4, 10), (4, 8), 2, 2),
]


def load_v6_files(files):
    """Load plaquette, ops[N, NT, NOPS], Wilson W[N, NLS, NW, NW], and metadata."""
    plaqs, ops_list, ws_list = [], [], []
    meta = None
    for fn in files:
        with open(fn, 'rb') as f:
            hdr = f.read(32)
            if len(hdr) < 32:
                continue
            magic, ncfg, NT, NOPS, LS, LT, NW, NLS = struct.unpack('8i', hdr)
            assert magic == 0x53553233, f"Unexpected magic {hex(magic)} in {fn}"
            beta = struct.unpack('d', f.read(8))[0]
            nft = struct.unpack('i', f.read(4))[0]
            f.read(8 * nft)
            ls = struct.unpack('4i', f.read(16))[:NLS]
            rec = 1 + NT * NOPS + NW * NW * NLS + nft
            buf = f.read()
        buf = buf[: len(buf) // 8 * 8]
        raw = np.frombuffer(buf, dtype=np.float64)
        n_complete = raw.size // rec
        if n_complete == 0:
            continue
        raw = raw[: n_complete * rec].reshape(n_complete, rec)
        plaqs.append(raw[:, 0])
        ops_list.append(raw[:, 1: 1 + NT * NOPS].reshape(n_complete, NT, NOPS))
        w_start = 1 + NT * NOPS
        ws_list.append(raw[:, w_start: w_start + NW * NW * NLS].reshape(n_complete, NLS, NW, NW))
        if meta is None:
            meta = dict(NT=NT, NOPS=NOPS, LS=LS, LT=LT, NW=NW, NLS=NLS, beta=beta, lsmear=ls)
    if not ops_list:
        return None
    return dict(
        plaq=np.concatenate(plaqs, axis=0),
        ops=np.concatenate(ops_list, axis=0),
        W=np.concatenate(ws_list, axis=0),
        **meta,
    )


def build_correlators_polarized(ops, pol_indices, subtract_vev=False, nb=None):
    """Build jackknife correlator matrices C_mean[Tmax, K, K] and C_jk[nb, Tmax, K, K].

    pol_indices: list of index lists, one per polarization (e.g. [E1_idx, E2_idx]).
                 Correlators are averaged over polarizations (exact O_h symmetry).
    subtract_vev: True for A1++ (0++), False for E++ and T2++ (zero VEV by symmetry).
    """
    N, NT, _ = ops.shape
    if nb is None:
        nb = V.choose_nb(N)
    bs = N // nb
    n = bs * nb
    Tmax = NT // 2 + 1
    K = len(pol_indices[0])
    npol = len(pol_indices)

    C_blocks = np.zeros((nb, Tmax, K, K), dtype=np.float64)
    mean_blocks = np.zeros((nb, npol, K), dtype=np.float64) if subtract_vev else None

    for p, idx in enumerate(pol_indices):
        X = ops[:n, :, :][:, :, idx]  # (n, NT, K)
        # Per-config time-averaged correlator via rfft along time axis
        F = np.fft.rfft(X, axis=1)  # (n, NT//2+1, K)
        # For each config: C_raw(t, i, j) = irfft(conj(F_i) * F_j) / NT
        # Average over block BEFORE irfft to save work!
        Fb = F.reshape(nb, bs, F.shape[1], K)
        # S[b, f, i, j] = mean_cfg Re/Im(conj(F_i) * F_j)
        S = np.einsum('bsfi,bsfj->bfij', np.conj(Fb), Fb, optimize=True) / bs
        C_full = np.fft.irfft(S, n=NT, axis=1) / NT  # (nb, NT, K, K)
        # Symmetrize (i, j) and fold t <-> NT - t
        C_sym = 0.5 * (C_full + np.swapaxes(C_full, -1, -2))
        C_fold = np.empty((nb, Tmax, K, K), dtype=np.float64)
        C_fold[:, 0] = C_sym[:, 0]
        if NT % 2 == 0:
            C_fold[:, 1:Tmax - 1] = 0.5 * (C_sym[:, 1:Tmax - 1] + C_sym[:, NT - 1:Tmax - 1:-1])
            C_fold[:, Tmax - 1] = C_sym[:, Tmax - 1]
        else:
            C_fold[:, 1:Tmax] = 0.5 * (C_sym[:, 1:Tmax] + C_sym[:, NT - 1:Tmax - 1:-1])
        C_blocks += C_fold / npol
        if subtract_vev:
            mean_blocks[:, p, :] = X.reshape(nb, bs, NT, K).mean(axis=(1, 2))

    # Build jackknife resamples
    C_sum = C_blocks.sum(axis=0)
    C_jk = (C_sum[None] - C_blocks) / (nb - 1)
    C_mean = C_sum / nb

    if subtract_vev:
        m_sum = mean_blocks.sum(axis=0)  # (npol, K)
        m_mean = m_sum / nb
        m_jk = (m_sum[None] - mean_blocks) / (nb - 1)  # (nb, npol, K)
        for p in range(npol):
            C_mean -= np.outer(m_mean[p], m_mean[p])[None, :, :] / npol
            C_jk -= np.einsum('bi,bj->bij', m_jk[:, p], m_jk[:, p])[:, None, :, :] / npol

    # Diagnostic: check zero-VEV hypothesis for non-vacuum channels
    vev_zmax = 0.0
    if not subtract_vev:
        for idx in pol_indices:
            Xb = ops[:n, :, :][:, :, idx].reshape(nb, bs, NT, K).mean(axis=(1, 2))
            mu = Xb.mean(axis=0)
            se = Xb.std(axis=0, ddof=1) / np.sqrt(nb)
            z = np.abs(mu) / np.maximum(se, 1e-30)
            vev_zmax = max(vev_zmax, float(np.max(z)))

    return C_mean, C_jk, nb, n, vev_zmax


def scale_invariant_gevp(C_mean, C_jk, t0=0, td=1, rcond=1e-5):
    """Fixed-eigenvector scale-invariant correlation-matrix GEVP."""
    C0 = 0.5 * (C_mean[t0] + C_mean[t0].T)
    Cd = 0.5 * (C_mean[td] + C_mean[td].T)
    diag = np.diag(C0)
    if np.any(diag <= 0):
        # Drop any non-positive diagonal operators
        keep = diag > 0
        C_mean = C_mean[:, keep][:, :, keep]
        C_jk = C_jk[:, :, keep][:, :, :, keep]
        C0 = 0.5 * (C_mean[t0] + C_mean[t0].T)
        Cd = 0.5 * (C_mean[td] + C_mean[td].T)
        diag = np.diag(C0)
    inv_sd = 1.0 / np.sqrt(diag)
    R0 = C0 * np.outer(inv_sd, inv_sd)
    Rd = Cd * np.outer(inv_sd, inv_sd)

    evals, evecs = np.linalg.eigh(R0)
    keep = evals > rcond * evals[-1]
    nkeep = int(np.sum(keep))
    W = evecs[:, keep] / np.sqrt(evals[keep])[None, :]
    M = W.T @ Rd @ W
    M = 0.5 * (M + M.T)
    gevals, gevecs = np.linalg.eigh(M)
    # Ground state = largest generalized eigenvalue
    u = W @ gevecs[:, -1]
    v = inv_sd * u  # eigenvector in original operator basis

    # Project full correlator and jackknife correlators
    lam = np.einsum('i,tij,j->t', v, C_mean, v)
    lam_jk = np.einsum('i,btij,j->bt', v, C_jk, v)
    # Normalize to lam[0] = 1 (or lam[t0] = 1)
    scale = lam[t0] if lam[t0] > 0 else 1.0
    lam = lam / scale
    lam_jk = lam_jk / lam_jk[:, t0:t0 + 1]
    return lam, lam_jk, nkeep, len(diag)


def fit_cosh_continuous(lam, lam_jk, NT, tmin, tmax):
    """Correlated single-cosh fit with continuous Brent minimization."""
    nb = lam_jk.shape[0]
    ts = np.arange(tmin, tmax + 1, dtype=float)
    y = lam[tmin:tmax + 1]
    Y = lam_jk[:, tmin:tmax + 1]
    if np.any(y <= 0) or np.any(Y <= 0):
        return np.nan, np.nan, np.full(nb, np.nan), np.nan, False

    Cinv, is_corr, _ = V.fit_weights(Y)
    if Cinv is None:
        return np.nan, np.nan, np.full(nb, np.nan), np.nan, False

    def solve_one(yv):
        def chi2_of_m(m):
            f = np.cosh(m * (ts - 0.5 * NT))
            f /= f[0]
            # Optimal linear amplitude A = (f^T Cinv y) / (f^T Cinv f)
            denom = float(f @ Cinv @ f)
            if denom <= 0:
                return 1e30
            A = float(f @ Cinv @ yv) / denom
            r = yv - A * f
            return float(r @ Cinv @ r)

        # Coarse grid scan to bracket the global minimum cleanly
        grid = np.linspace(0.05, 3.0, 120)
        vals = [chi2_of_m(m) for m in grid]
        idx = int(np.argmin(vals))
        lo = grid[max(idx - 2, 0)]
        hi = grid[min(idx + 2, len(grid) - 1)]
        res = minimize_scalar(chi2_of_m, bounds=(lo, hi), method='bounded',
                              options={'xatol': 1e-7})
        return float(res.x), float(res.fun)

    m0, chi2 = solve_one(y)
    m_jk = np.array([solve_one(Y[k])[0] for k in range(nb)])
    em = V.jk_error(m_jk, nb)
    dof = max(len(ts) - 2, 1)
    return m0, em, m_jk, chi2 / dof, is_corr


def extract_sigma(W_all, lsmear, lsm_idx, T_win, R_win, nb=None):
    """Extract V(R) and sigma*a^2 via correlated single-exp + fixed-Luscher Cornell fit."""
    N, NLS, NW, _ = W_all.shape
    if nb is None:
        nb = V.choose_nb(N)
    bs = N // nb
    n = bs * nb
    if n < 5 * nb:
        return None
    W = W_all[:n, lsm_idx]
    Wb = W.reshape(nb, bs, NW, NW).mean(axis=1)
    Wm = Wb.mean(axis=0)
    Wjk = (Wb.sum(axis=0)[None] - Wb) / (nb - 1)

    T1, T2 = T_win
    R1, R2 = R_win
    ts = np.arange(T1, T2 + 1, dtype=float)
    X = np.column_stack([np.ones_like(ts), -ts])

    VR_all = np.full(NW, np.nan)
    VR_err_all = np.full(NW, np.nan)
    VR_jk_all = np.full((nb, NW), np.nan)
    for R in range(1, NW + 1):
        w_slice = Wm[R - 1, T1 - 1:T2]
        w_jk_slice = Wjk[:, R - 1, T1 - 1:T2]
        if np.any(w_slice <= 0) or np.any(w_jk_slice <= 0):
            continue
        y = np.log(w_slice)
        Y = np.log(w_jk_slice)
        Cinv, _, _ = V.fit_weights(Y)
        if Cinv is None:
            continue
        P = np.linalg.inv(X.T @ Cinv @ X) @ (X.T @ Cinv)
        VR_all[R - 1] = (P @ y)[1]
        vjk = (P @ Y.T)[1]
        VR_jk_all[:, R - 1] = vjk
        VR_err_all[R - 1] = V.jk_error(vjk, nb)

    sl = slice(R1 - 1, R2)
    if np.any(~np.isfinite(VR_all[sl])):
        return None
    Rs = np.arange(R1, R2 + 1, dtype=float)
    VR = VR_all[sl]
    VR_jk = VR_jk_all[:, sl]
    y_c = VR + (np.pi / 12.0) / Rs
    Y_c = VR_jk + (np.pi / 12.0) / Rs[None, :]
    Cinv, is_corr, _ = V.fit_weights(Y_c)
    if Cinv is None:
        return None
    X2 = np.column_stack([np.ones_like(Rs), Rs])
    P2 = np.linalg.inv(X2.T @ Cinv @ X2) @ (X2.T @ Cinv)
    p = P2 @ y_c
    p_jk = (P2 @ Y_c.T).T
    v0 = float(p[0])
    sig = float(p[1])
    sig_jk = p_jk[:, 1]
    esig = V.jk_error(sig_jk, nb)
    sqt = np.sqrt(max(sig, 0.0))
    sqt_jk = np.sqrt(np.maximum(sig_jk, 1e-12))
    esqt = V.jk_error(sqt_jk, nb)
    chi2 = float((y_c - X2 @ p) @ Cinv @ (y_c - X2 @ p)) / max(len(Rs) - 2, 1)
    return dict(v0=v0, sig=sig, esig=esig, sig_jk=sig_jk,
                sqt=sqt, esqt=esqt, sqt_jk=sqt_jk,
                chi2=chi2, lsmear=lsmear[lsm_idx], n=n, nb=nb, is_corr=is_corr,
                VR=VR_all, VR_err=VR_err_all, R_win=R_win, T_win=T_win)


def analyse_channel(ops, NT, pol_indices, subtract_vev, t0, td, win, rcond=1e-5, nb=None):
    C_mean, C_jk, nb, n, zmax = build_correlators_polarized(
        ops, pol_indices, subtract_vev=subtract_vev, nb=nb)
    lam, lam_jk, nkeep, ntot = scale_invariant_gevp(C_mean, C_jk, t0=t0, td=td, rcond=rcond)
    meff = V.meff_cosh(lam, NT)
    Mj = np.array([V.meff_cosh(lam_jk[k], NT) for k in range(nb)])
    meff_err = np.array([V.jk_error(Mj[:, i], nb) for i in range(len(meff))])
    m, em, m_jk, chi2, is_corr = fit_cosh_continuous(lam, lam_jk, NT, win[0], win[1])
    return dict(m=m, em=em, m_jk=m_jk, chi2=chi2, is_corr=is_corr,
                lam=lam, lam_jk=lam_jk, meff=meff, meff_err=meff_err,
                nkeep=nkeep, ntot=ntot, nb=nb, n=n, vev_zmax=zmax,
                t0=t0, td=td, win=win, NT=NT)


def analyse_dataset(data, tag, pot_lsm_idx, T_win, R_win, win_0pp, win_2pp, td_0pp=2, td_2pp=1):
    ops = data['ops']
    NT = data['NT']
    NOPS = data['NOPS']
    assert NOPS % NCH_V6 == 0, f"Expected NOPS multiple of {NCH_V6}, got {NOPS}"
    nlev = NOPS // NCH_V6
    N = ops.shape[0]
    nb = V.choose_nb(N)

    # Channel operator index lists (per polarization)
    idx_A1 = [[lev * NCH_V6 + s for lev in range(nlev) for s in (0, 1, 2)]]
    idx_E = [
        [lev * NCH_V6 + s for lev in range(nlev) for s in (3, 4, 5)],
        [lev * NCH_V6 + s for lev in range(nlev) for s in (6, 7, 8)],
    ]
    idx_T2 = [
        [lev * NCH_V6 + s for lev in range(nlev) for s in (9, 12)],
        [lev * NCH_V6 + s for lev in range(nlev) for s in (10, 13)],
        [lev * NCH_V6 + s for lev in range(nlev) for s in (11, 14)],
    ]

    r_A1 = analyse_channel(ops, NT, idx_A1, True,  0, td_0pp, win_0pp, nb=nb)
    r_E  = analyse_channel(ops, NT, idx_E,  False, 0, td_2pp, win_2pp, nb=nb)
    r_T2 = analyse_channel(ops, NT, idx_T2, False, 0, td_2pp, win_2pp, nb=nb)
    pot  = extract_sigma(data['W'], data['lsmear'], pot_lsm_idx, T_win, R_win, nb=nb)

    # Jackknife-correlated combinations & ratios (same nb blocks!)
    # Combined 2++ = inverse-variance weighted average of E++ and T2++ inside jackknife
    wE = 1.0 / (r_E['em'] ** 2) if np.isfinite(r_E['em']) and r_E['em'] > 0 else 0.0
    wT = 1.0 / (r_T2['em'] ** 2) if np.isfinite(r_T2['em']) and r_T2['em'] > 0 else 0.0
    if wE + wT > 0:
        m2 = (wE * r_E['m'] + wT * r_T2['m']) / (wE + wT)
        m2_jk = (wE * r_E['m_jk'] + wT * r_T2['m_jk']) / (wE + wT)
        em2 = V.jk_error(m2_jk, nb)
    else:
        m2, em2, m2_jk = np.nan, np.nan, np.full(nb, np.nan)

    # Rotational symmetry ratio T2 / E (should -> 1 as a -> 0)
    if np.isfinite(r_E['m']) and np.isfinite(r_T2['m']):
        rot = r_T2['m'] / r_E['m']
        rot_jk = r_T2['m_jk'] / r_E['m_jk']
        erot = V.jk_error(rot_jk, nb)
    else:
        rot, erot, rot_jk = np.nan, np.nan, np.full(nb, np.nan)

    # Mass ratio m_2++ / m_0++ (scale-independent!)
    if np.isfinite(m2) and np.isfinite(r_A1['m']):
        r20 = m2 / r_A1['m']
        r20_jk = m2_jk / r_A1['m_jk']
        er20 = V.jk_error(r20_jk, nb)
    else:
        r20, er20, r20_jk = np.nan, np.nan, np.full(nb, np.nan)

    # Print summary
    plaq_m = float(data['plaq'].mean())
    plaq_e = float(data['plaq'].std(ddof=1) / np.sqrt(N))
    print(f"-- {tag} (beta={data['beta']:.2f}, {data['LS']}^3x{NT}, N={N}, nb={nb}, plaq={plaq_m:.6f}+-{plaq_e:.6f}) --")
    for name, r in [('0++ A1++', r_A1), ('2++ E++ ', r_E), ('2++ T2++', r_T2)]:
        me_str = ' '.join(
            f"t={t}:{r['meff'][t]:.3f}({int(round(r['meff_err'][t]*1000)) if np.isfinite(r['meff_err'][t]) else 0})"
            for t in range(min(7, len(r['meff']))) if np.isfinite(r['meff'][t]) and r['meff_err'][t] < 0.5
        )
        z_str = f"  max|vev|/se={r['vev_zmax']:.1f}" if name != '0++ A1++' else ''
        print(f"  {name}: a*m = {r['m']:.4f}+-{r['em']:.4f}  fit={r['win'][0]}..{r['win'][1]} "
              f"(td={r['td']}, keep={r['nkeep']}/{r['ntot']}, chi2={r['chi2']:.2f}){z_str}")
        print(f"            meff: {me_str}")
    print(f"  2++ comb: a*m = {m2:.4f}+-{em2:.4f}  |  m_T2/m_E = {rot:.3f}+-{erot:.3f}  |  m_2++/m_0++ = {r20:.3f}+-{er20:.3f}")
    if pot is not None:
        sq = pot['sqt']
        r0_s = r_A1['m'] / sq
        er0_s = V.jk_error(r_A1['m_jk'] / pot['sqt_jk'], nb)
        rE_s = r_E['m'] / sq
        erE_s = V.jk_error(r_E['m_jk'] / pot['sqt_jk'], nb)
        rT_s = r_T2['m'] / sq
        erT_s = V.jk_error(r_T2['m_jk'] / pot['sqt_jk'], nb)
        r2_s = m2 / sq
        er2_s = V.jk_error(m2_jk / pot['sqt_jk'], nb)
        sq_lit = SQT_LIT.get(round(data['beta'], 2), np.nan)
        print(f"  potential (lsm={pot['lsmear']}, T={T_win[0]}..{T_win[1]}, R={R_win[0]}..{R_win[1]}): "
              f"sig*a^2 = {pot['sig']:.5f}+-{pot['esig']:.5f} (a*sqrt(s)={sq:.4f}+-{pot['esqt']:.4f}, lit={sq_lit:.4f}, chi2={pot['chi2']:.2f})")
        print(f"  m/sqrt(s): 0++ = {r0_s:.3f}+-{er0_s:.3f}  |  E++ = {rE_s:.3f}+-{erE_s:.3f}  |  "
              f"T2++ = {rT_s:.3f}+-{erT_s:.3f}  |  2++ = {r2_s:.3f}+-{er2_s:.3f}")
    print()

    return dict(
        beta=data['beta'], L=data['LS'], NT=NT, N=N, nb=nb, tag=tag,
        A1=r_A1, E=r_E, T2=r_T2, pot=pot,
        m2=m2, em2=em2, m2_jk=m2_jk,
        rot=rot, erot=erot, r20=r20, er20=er20,
    )


def linear_extrap(a2, y, e):
    W = np.diag(1.0 / e ** 2)
    A = np.column_stack([np.ones_like(a2), a2])
    cov = np.linalg.inv(A.T @ W @ A)
    c = cov @ A.T @ W @ y
    dof = max(len(y) - 2, 1)
    chi2 = float((y - A @ c) @ W @ (y - A @ c)) / dof
    return c, cov, chi2


def make_plot(results, outpath='out/su2_v6_continuum_summary.png'):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    colors = {2.3: '#d62728', 2.4: '#ff7f0e', 2.5: '#2ca02c', 2.6: '#1f77b4', 2.7: '#9467bd'}
    markers = {2.3: 's', 2.4: '^', 2.5: 'D', 2.6: 'o', 2.7: 'P'}

    fig, axes = plt.subplots(2, 2, figsize=(14.5, 10.5), dpi=160)

    # (a) Effective mass plateaus: 0++ (solid) and 2++ E++ (dashed)
    ax = axes[0, 0]
    for res in results:
        b = round(res['beta'], 1)
        sq = res['pot']['sqt'] if res['pot'] is not None else SQT_LIT[b]
        for ch_key, ls, alpha in [('A1', '-', 1.0), ('E', '--', 0.85)]:
            r = res[ch_key]
            ts = np.arange(1, len(r['meff']) + 1)
            mask = np.isfinite(r['meff']) & np.isfinite(r['meff_err']) & (r['meff_err'] / sq < 0.9) & (ts * sq <= 1.25)
            lbl = rf'$\beta={b:.1f}$' if ch_key == 'A1' else None
            ax.errorbar(ts[mask] * sq, r['meff'][mask] / sq, yerr=r['meff_err'][mask] / sq,
                        fmt=markers[b] + ls, color=colors[b], lw=1.2, ms=5, capsize=2.5, alpha=alpha, label=lbl)
    ax.plot([], [], 'k-', lw=1.3, label=r'solid: $0^{++}$ ($A_1^{++}$)')
    ax.plot([], [], 'k--', lw=1.3, label=r'dashed: $2^{++}$ ($E^{++}$)')
    ax.axhspan(BENCH_0PP[0] - BENCH_0PP[1], BENCH_0PP[0] + BENCH_0PP[1], color='gray', alpha=0.22)
    ax.axhline(BENCH_0PP[0], color='gray', ls=':', lw=1.2, label=r'A&T 2021 $0^{++}$ / $2^{++}$')
    ax.axhspan(BENCH_2PP[0] - BENCH_2PP[1], BENCH_2PP[0] + BENCH_2PP[1], color='gray', alpha=0.22)
    ax.axhline(BENCH_2PP[0], color='gray', ls=':', lw=1.2)
    ax.set_xlabel(r'Euclidean time $t\sqrt{\sigma}$', fontsize=11)
    ax.set_ylabel(r'$m_{\mathrm{eff}}(t) / \sqrt{\sigma}$', fontsize=11)
    ax.set_title(r'(a) $0^{++}$ (solid) & $2^{++}\,E^{++}$ (dashed) Effective Mass Plateaus', fontsize=12)
    ax.set_xlim(0.05, 1.25)
    ax.set_ylim(2.7, 6.8)
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8.0, ncol=2, loc='upper right')

    # (b) Static potential scaling collapse
    ax = axes[0, 1]
    r_grid = np.linspace(0.5, 2.35, 200)
    ax.plot(r_grid, r_grid - (np.pi / 12.0) / r_grid, 'k--', lw=1.4, label=r'Cornell: $r - \pi/(12r)$')
    for res in results:
        if res['pot'] is None:
            continue
        b = round(res['beta'], 1)
        pot = res['pot']
        sq = pot['sqt']
        Rs = np.arange(1, len(pot['VR']) + 1, dtype=float)
        R1, R2 = pot['R_win']
        mask = np.isfinite(pot['VR']) & np.isfinite(pot['VR_err']) & (Rs >= R1 - 1) & (Rs <= R2)
        ax.errorbar(Rs[mask] * sq, (pot['VR'][mask] - pot['v0']) / sq, yerr=pot['VR_err'][mask] / sq,
                    fmt=markers[b], color=colors[b], ms=5.5, capsize=3,
                    label=rf'$\beta={b:.1f}$ ($\sigma a^2={pot["sig"]:.4f}$)')
    ax.set_xlabel(r'Separation $R\sqrt{\sigma}$', fontsize=11)
    ax.set_ylabel(r'$(V(R) - V_0) / \sqrt{\sigma}$', fontsize=11)
    ax.set_title(r'(b) Static Potential Scaling Collapse', fontsize=12)
    ax.set_xlim(0.45, 2.35)
    ax.set_ylim(-0.05, 2.25)
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8.5, loc='upper left')

    # (c) Continuum extrapolation: 0++ and 2++ (E++ & T2++) vs sigma*a^2
    ax = axes[1, 0]
    pts = [r for r in results if r['pot'] is not None]
    if len(pts) >= 2:
        a2 = np.array([r['pot']['sig'] for r in pts])
        xs = np.linspace(0.0, float(np.max(a2)) * 1.12, 200)

        # 0++
        y0 = np.array([r['A1']['m'] / r['pot']['sqt'] for r in pts])
        e0 = np.array([V.jk_error(r['A1']['m_jk'] / r['pot']['sqt_jk'], r['nb']) for r in pts])
        c0, cov0, chi0 = linear_extrap(a2, y0, e0)
        ys0 = c0[0] + c0[1] * xs
        es0 = np.sqrt(cov0[0, 0] + 2 * cov0[0, 1] * xs + cov0[1, 1] * xs ** 2)
        ax.fill_between(xs, ys0 - es0, ys0 + es0, color='#1f77b4', alpha=0.16)
        ax.plot(xs, ys0, '-', color='#1f77b4', lw=1.8)
        ax.errorbar(a2, y0, yerr=e0, fmt='o', color='#1f77b4', ms=6.5, capsize=3.5,
                    label=rf'$0^{{++}}$ ($A_1^{{++}}$): cont. ${c0[0]:.3f}\pm{np.sqrt(cov0[0,0]):.3f}$ ($\chi^2={chi0:.2f}$)')
        ax.errorbar([0.0], [c0[0]], yerr=[np.sqrt(cov0[0, 0])], fmt='*', color='#1f77b4', ms=12, capsize=4, zorder=6)

        # 2++ E++ and T2++ + combined fit
        yE = np.array([r['E']['m'] / r['pot']['sqt'] for r in pts])
        eE = np.array([V.jk_error(r['E']['m_jk'] / r['pot']['sqt_jk'], r['nb']) for r in pts])
        yT = np.array([r['T2']['m'] / r['pot']['sqt'] for r in pts])
        eT = np.array([V.jk_error(r['T2']['m_jk'] / r['pot']['sqt_jk'], r['nb']) for r in pts])
        y2 = np.array([r['m2'] / r['pot']['sqt'] for r in pts])
        e2 = np.array([V.jk_error(r['m2_jk'] / r['pot']['sqt_jk'], r['nb']) for r in pts])
        c2, cov2, chi2_2 = linear_extrap(a2, y2, e2)
        ys2 = c2[0] + c2[1] * xs
        es2 = np.sqrt(cov2[0, 0] + 2 * cov2[0, 1] * xs + cov2[1, 1] * xs ** 2)
        ax.fill_between(xs, ys2 - es2, ys2 + es2, color='#d62728', alpha=0.16)
        ax.plot(xs, ys2, '-', color='#d62728', lw=1.8)
        ax.errorbar(a2 - 0.001, yE, yerr=eE, fmt='s', color='#d62728', ms=6, capsize=3, label=r'$2^{++}$ ($E^{++}$)')
        ax.errorbar(a2 + 0.001, yT, yerr=eT, fmt='^', color='#ff7f0e', ms=6, capsize=3, label=r'$2^{++}$ ($T_2^{++}$)')
        ax.errorbar([0.0], [c2[0]], yerr=[np.sqrt(cov2[0, 0])], fmt='*', color='#d62728', ms=12, capsize=4, zorder=6,
                    label=rf'$2^{{++}}$ comb: cont. ${c2[0]:.3f}\pm{np.sqrt(cov2[0,0]):.3f}$ ($\chi^2={chi2_2:.2f}$)')

        ax.errorbar([0.0025], [BENCH_0PP[0]], yerr=[BENCH_0PP[1]], fmt='o', color='black', ms=6, capsize=3.5, zorder=7)
        ax.errorbar([0.0025], [BENCH_2PP[0]], yerr=[BENCH_2PP[1]], fmt='o', color='black', ms=6, capsize=3.5, zorder=7,
                    label=r'A&T (2021): $3.781(23)$, $5.349(20)$')
    ax.set_xlabel(r'Lattice spacing squared $\sigma a^2$', fontsize=11)
    ax.set_ylabel(r'$m_G / \sqrt{\sigma}$', fontsize=11)
    ax.set_title(r'(c) Continuum Extrapolation: $0^{++}$ and $2^{++}$ Glueballs', fontsize=12)
    ax.set_xlim(-0.008, 0.155)
    ax.set_ylim(2.9, 6.2)
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8.2, loc='lower right')

    # (d) Scale-independent ratios: m_2++/m_0++ and m_T2++/m_E++
    ax = axes[1, 1]
    if len(pts) >= 2:
        a2 = np.array([r['pot']['sig'] for r in pts])
        xs = np.linspace(0.0, float(np.max(a2)) * 1.12, 200)

        # m_2++ / m_0++
        yr = np.array([r['r20'] for r in pts])
        er = np.array([r['er20'] for r in pts])
        cr, covr, chir = linear_extrap(a2, yr, er)
        ysr = cr[0] + cr[1] * xs
        esr = np.sqrt(covr[0, 0] + 2 * covr[0, 1] * xs + covr[1, 1] * xs ** 2)
        ax.fill_between(xs, ysr - esr, ysr + esr, color='#2ca02c', alpha=0.16)
        ax.plot(xs, ysr, '-', color='#2ca02c', lw=1.8)
        ax.errorbar(a2, yr, yerr=er, fmt='D', color='#2ca02c', ms=6.5, capsize=3.5,
                    label=rf'$m_{{2^{{++}}}}/m_{{0^{{++}}}}$: cont. ${cr[0]:.3f}\pm{np.sqrt(covr[0,0]):.3f}$ ($\chi^2={chir:.2f}$)')
        ax.errorbar([0.0], [cr[0]], yerr=[np.sqrt(covr[0, 0])], fmt='*', color='#2ca02c', ms=12, capsize=4, zorder=6)
        ax.errorbar([0.0025], [BENCH_RAT[0]], yerr=[BENCH_RAT[1]], fmt='o', color='black', ms=6, capsize=3.5, zorder=7,
                    label=rf'A&T (2021): ${BENCH_RAT[0]:.3f}\pm{BENCH_RAT[1]:.3f}$')

        # m_T2++ / m_E++ (rotational symmetry restoration)
        yrot = np.array([r['rot'] for r in pts])
        erot = np.array([r['erot'] for r in pts])
        crot, covrot, chirot = linear_extrap(a2, yrot, erot)
        ysrot = crot[0] + crot[1] * xs
        esrot = np.sqrt(covrot[0, 0] + 2 * covrot[0, 1] * xs + covrot[1, 1] * xs ** 2)
        ax.fill_between(xs, ysrot - esrot, ysrot + esrot, color='#9467bd', alpha=0.16)
        ax.plot(xs, ysrot, '-', color='#9467bd', lw=1.8)
        ax.errorbar(a2, yrot, yerr=erot, fmt='o', color='#9467bd', ms=6.5, capsize=3.5,
                    label=rf'$m_{{T_2^{{++}}}}/m_{{E^{{++}}}}$: cont. ${crot[0]:.3f}\pm{np.sqrt(covrot[0,0]):.3f}$ ($\chi^2={chirot:.2f}$)')
        ax.errorbar([0.0], [crot[0]], yerr=[np.sqrt(covrot[0, 0])], fmt='*', color='#9467bd', ms=12, capsize=4, zorder=6)
        ax.axhline(1.0, color='gray', ls=':', lw=1.2, label=r'$SO(3)$ limit ($1.000$)')

    ax.set_xlabel(r'Lattice spacing squared $\sigma a^2$', fontsize=11)
    ax.set_ylabel(r'Dimensionless Mass Ratio', fontsize=11)
    ax.set_title(r'(d) Scale-Independent Ratios & Rotational Symmetry Test', fontsize=12)
    ax.set_xlim(-0.008, 0.155)
    ax.set_ylim(0.75, 1.85)
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8.2, loc='center right')

    tot_cfgs = sum(r['N'] for r in results)
    fig.suptitle(rf'4D $SU(2)$ Pure Gauge Theory: $0^{{++}}$ & $2^{{++}}$ ($E^{{++}}, T_2^{{++}}$) Continuum Limit ({tot_cfgs:,} configurations)',
                 fontsize=13.5, y=0.995)
    plt.tight_layout()
    os.makedirs(os.path.dirname(outpath), exist_ok=True)
    plt.savefig(outpath, bbox_inches='tight')
    plt.close(fig)
    print(f"\nSaved summary plot -> {os.path.abspath(outpath)}")


def main():
    if len(sys.argv) >= 2 and sys.argv[1] == '--smoke':
        fn = sys.argv[2]
        beta = float(sys.argv[3]) if len(sys.argv) > 3 else 2.4
        data = load_v6_files([fn])
        analyse_dataset(data, f"smoke_b{beta}", 0, (4, 6), (3, 6), (1, 4), (1, 3), td_0pp=1, td_2pp=1)
        return

    print("=== 3D-smeared SU(2) v6 Spectrum Analysis (0++ A1++, 2++ E++ & T2++, sigma*a^2) ===\n")
    results = []
    for beta, L, tag, pat, lsm_idx, T_win, R_win, w0, w2, td0, td2 in RUNGS:
        files = sorted(glob.glob(pat))
        if not files:
            print(f"  {tag:10s}: (no data yet)")
            continue
        data = load_v6_files(files)
        if data is None or data['ops'].shape[0] < 200:
            n_cur = 0 if data is None else data['ops'].shape[0]
            print(f"  {tag:10s}: {n_cur} configs so far (waiting for >=200)")
            continue
        res = analyse_dataset(data, tag, lsm_idx, T_win, R_win, w0, w2, td_0pp=td0, td_2pp=td2)
        results.append(res)

    pts = [r for r in results if r['pot'] is not None]
    if len(pts) >= 2:
        print("=== Continuum Extrapolations (O(a^2) linear fit in own sigma*a^2) ===")
        a2 = np.array([r['pot']['sig'] for r in pts])

        for label, vals, errs, bench in [
            ('m_0++(A1++) / sqrt(sigma)',
             [r['A1']['m'] / r['pot']['sqt'] for r in pts],
             [V.jk_error(r['A1']['m_jk'] / r['pot']['sqt_jk'], r['nb']) for r in pts],
             f"{BENCH_0PP[0]:.3f} +- {BENCH_0PP[1]:.3f} (A&T 2021)"),
            ('m_2++(E++)  / sqrt(sigma)',
             [r['E']['m'] / r['pot']['sqt'] for r in pts],
             [V.jk_error(r['E']['m_jk'] / r['pot']['sqt_jk'], r['nb']) for r in pts],
             f"{BENCH_2PP[0]:.3f} +- {BENCH_2PP[1]:.3f} (A&T 2021)"),
            ('m_2++(T2++) / sqrt(sigma)',
             [r['T2']['m'] / r['pot']['sqt'] for r in pts],
             [V.jk_error(r['T2']['m_jk'] / r['pot']['sqt_jk'], r['nb']) for r in pts],
             f"{BENCH_2PP[0]:.3f} +- {BENCH_2PP[1]:.3f} (A&T 2021)"),
            ('m_2++(comb) / sqrt(sigma)',
             [r['m2'] / r['pot']['sqt'] for r in pts],
             [V.jk_error(r['m2_jk'] / r['pot']['sqt_jk'], r['nb']) for r in pts],
             f"{BENCH_2PP[0]:.3f} +- {BENCH_2PP[1]:.3f} (A&T 2021)"),
            ('m_2++ / m_0++ (scale-free)',
             [r['r20'] for r in pts],
             [r['er20'] for r in pts],
             f"{BENCH_RAT[0]:.3f} +- {BENCH_RAT[1]:.3f} (A&T 2021)"),
            ('m_T2++ / m_E++ (SO(3) test)',
             [r['rot'] for r in pts],
             [r['erot'] for r in pts],
             "1.000 (exact SO(3))"),
        ]:
            y = np.array(vals)
            e = np.array(errs)
            mask = np.isfinite(y) & np.isfinite(e) & (e > 0)
            if np.sum(mask) < 2:
                continue
            c, cov, chi2 = linear_extrap(a2[mask], y[mask], e[mask])
            s4 = ""
            if np.sum(mask) >= 4:
                c4, cov4, chi4 = linear_extrap(a2[mask][1:], y[mask][1:], e[mask][1:])
                s4 = f"  | 4-pt(b>=2.4): {c4[0]:.3f}+-{np.sqrt(cov4[0,0]):.3f} (chi2={chi4:.2f})"
            print(f"  {label:28s}: {c[0]:.3f} +- {np.sqrt(cov[0,0]):.3f}  "
                  f"(slope={c[1]:+.2f}+-{np.sqrt(cov[1,1]):.2f}, chi2/dof={chi2:.2f}){s4}  | bench: {bench}")

        make_plot(results)


if __name__ == '__main__':
    main()
