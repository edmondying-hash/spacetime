#!/usr/bin/env python3
"""analyze_3d_ladder.py -- full analysis & continuum extrapolation for runs_3d/.

Reads all available chunks in runs_3d/b{2.3,2.4,2.5,2.6}_L* and computes:
  1. Static potential V_eff(R, T) and self-consistent string tension sigma*a^2
     (correlated Cornell fit with fixed Luscher c=pi/12) at converged (T, R) windows.
  2. Scale-invariant fixed-eigenvector GEVP 0++ glueball mass (mode='all' or 'fine2')
     with physically matched fit windows t_min*sqrt(sigma) ~ 0.37..0.53 and continuous
     Brent minimization inside jackknife resamples.
  3. Dimensionless ratio m_0++ / sqrt(sigma) (using both self-extracted and literature
     sigma*a^2) and O(a^2) linear continuum extrapolation to a -> 0.
  4. Saves a 3-panel summary figure to out/su2_3d_continuum_summary.png.
"""
import glob
import os
import struct
import sys
import numpy as np
import volume_ladder as V

SQT_LIT = {
    2.3: 0.36870,
    2.4: 0.26730,
    2.5: 0.18600,
    2.6: 0.13283,
}

# (beta, L, tag, pattern, pot_lsm_idx, T_win_pot, R_win_pot, glue_win)
RUNGS = [
    (2.3, 16, 'b2.3_L16', 'runs_3d/b2.3_L16/*.bin', -1, (4, 6),  (3, 6),  (1, 4)),
    (2.4, 20, 'b2.4_L20', 'runs_3d/b2.4_L20/*.bin',  0, (4, 6),  (4, 7),  (2, 5)),
    (2.5, 24, 'b2.5_L24', 'runs_3d/b2.5_L24/*.bin', -1, (5, 8),  (4, 8),  (2, 7)),
    (2.6, 32, 'b2.6_L32', 'runs_3d/b2.6_L32/*.bin', -1, (8, 11), (5, 10), (3, 8)),
]


def load_wilson(files):
    Ws = []
    lsmear = None
    NW = NLS = None
    for fn in files:
        with open(fn, 'rb') as f:
            magic, ncfg, NT, NOPS, LS, LT, NW, NLS = struct.unpack('8i', f.read(32))
            assert magic == 0x53553233, hex(magic)
            f.read(8)
            nft = struct.unpack('i', f.read(4))[0]
            f.read(8 * nft)
            ls = struct.unpack('4i', f.read(16))
            lsmear = ls[:NLS]
            rec = 1 + NT * NOPS + NW * NW * NLS + nft
            buf = f.read()
        buf = buf[: len(buf) // 8 * 8]
        raw = np.frombuffer(buf, dtype=np.float64)
        raw = raw[: raw.size // rec * rec].reshape(-1, rec)
        if raw.shape[0] == 0:
            continue
        w = raw[:, 1 + NT * NOPS: 1 + NT * NOPS + NW * NW * NLS].reshape(-1, NLS, NW, NW)
        Ws.append(w)
    if not Ws:
        return None, None
    return np.concatenate(Ws, axis=0), lsmear


def extract_sigma(W_all, lsmear, lsm_idx, T_win, R_win):
    """Extract V(R) and sigma*a^2 via correlated single-exp + fixed-Luscher Cornell fit."""
    N, NLS, NW, _ = W_all.shape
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
    for R in range(1, min(12, NW) + 1):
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
    esig = V.jk_error(p_jk[:, 1], nb)
    chi2 = float((y_c - X2 @ p) @ Cinv @ (y_c - X2 @ p)) / max(len(Rs) - 2, 1)
    return dict(v0=v0, sig=sig, esig=esig, sqt=np.sqrt(max(sig, 0.0)),
                esqt=(0.5 * esig / np.sqrt(sig) if sig > 0 else np.nan),
                chi2=chi2, lsmear=lsmear[lsm_idx], n=n, is_corr=is_corr,
                VR=VR_all, VR_err=VR_err_all, R_win=R_win, T_win=T_win)


def linear_extrap(a2, y, e):
    W = np.diag(1.0 / e ** 2)
    A = np.column_stack([np.ones_like(a2), a2])
    cov = np.linalg.inv(A.T @ W @ A)
    c = cov @ A.T @ W @ y
    dof = max(len(y) - 2, 1)
    chi2 = float((y - A @ c) @ W @ (y - A @ c)) / dof
    return c, cov, chi2


def make_plot(summary, outpath='out/su2_3d_continuum_summary.png'):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    colors = {2.3: '#d62728', 2.4: '#ff7f0e', 2.5: '#2ca02c', 2.6: '#1f77b4'}
    markers = {2.3: 's', 2.4: '^', 2.5: 'D', 2.6: 'o'}

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8), dpi=160)

    # Panel 1: m_eff(t) / sqrt(sigma) vs t * sqrt(sigma)
    ax = axes[0]
    for beta, L, res, pot, sq_lit, gwin in summary:
        sq = pot['sqt'] if pot is not None else sq_lit
        lam = res['lam']
        lam_jk = res['lam_jk']
        NT = res['NT']
        nb = lam_jk.shape[0]
        meff = V.meff_cosh(lam, NT)
        Mj = np.array([V.meff_cosh(lam_jk[k], NT) for k in range(nb)])
        Ej = np.array([V.jk_error(Mj[:, i], nb) for i in range(len(meff))])
        ts = np.arange(1, len(meff) + 1)
        mask = np.isfinite(meff) & np.isfinite(Ej) & (Ej / sq < 0.7) & (ts * sq <= 1.25)
        ax.errorbar(ts[mask] * sq, meff[mask] / sq, yerr=Ej[mask] / sq,
                    fmt=markers[beta] + '-', color=colors[beta], lw=1.2, ms=5.5, capsize=3,
                    label=rf'$\beta={beta:.1f}$ ($L={L}$)')
        # Shade fit plateau band
        r_m = res['m1s'] / sq
        er_m = res['em1s'] / sq
        ax.hlines(r_m, gwin[0] * sq, min(gwin[1] * sq, 1.15), colors=colors[beta],
                  linestyles='--', alpha=0.55, lw=1.3)
    ax.axhspan(3.781 - 0.023, 3.781 + 0.023, color='gray', alpha=0.25, label='A&T 2021 cont.')
    ax.axhline(3.781, color='gray', ls=':', lw=1.2)
    ax.set_xlabel(r'Euclidean time $t\sqrt{\sigma}$', fontsize=11)
    ax.set_ylabel(r'$m_{\mathrm{eff}}(t) / \sqrt{\sigma}$', fontsize=11)
    ax.set_title(r'(a) $0^{++}$ Effective Mass Plateaus', fontsize=12)
    ax.set_xlim(0.05, 1.25)
    ax.set_ylim(2.7, 4.3)
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8.5, loc='lower left')

    # Panel 2: Universal static potential collapse (V(R) - V0) / sqrt(sigma) vs R * sqrt(sigma)
    ax = axes[1]
    r_grid = np.linspace(0.55, 2.3, 200)
    ax.plot(r_grid, r_grid - (np.pi / 12.0) / r_grid, 'k--', lw=1.4,
            label=r'Cornell: $r - \pi/(12r)$')
    for beta, L, res, pot, sq_lit, gwin in summary:
        if pot is None:
            continue
        sq = pot['sqt']
        Rs = np.arange(1, len(pot['VR']) + 1, dtype=float)
        VR, Ve = pot['VR'], pot['VR_err']
        R1, R2 = pot['R_win']
        mask = np.isfinite(VR) & np.isfinite(Ve) & (Rs >= R1 - 1) & (Rs <= R2)
        ax.errorbar(Rs[mask] * sq, (VR[mask] - pot['v0']) / sq, yerr=Ve[mask] / sq,
                    fmt=markers[beta], color=colors[beta], ms=5.5, capsize=3,
                    label=rf'$\beta={beta:.1f}$ ($\sigma a^2={pot["sig"]:.4f}$)')
    ax.set_xlabel(r'Separation $R\sqrt{\sigma}$', fontsize=11)
    ax.set_ylabel(r'$(V(R) - V_0) / \sqrt{\sigma}$', fontsize=11)
    ax.set_title(r'(b) Static Potential Scaling Collapse', fontsize=12)
    ax.set_xlim(0.45, 2.35)
    ax.set_ylim(-0.05, 2.25)
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8.5, loc='upper left')

    # Panel 3: Continuum extrapolation m_0++ / sqrt(sigma) vs sigma * a^2
    ax = axes[2]
    a2 = np.array([s[3]['sig'] for s in summary])
    y = np.array([s[2]['m1s'] / s[3]['sqt'] for s in summary])
    e = np.array([(s[2]['m1s'] / s[3]['sqt']) * np.hypot(s[2]['em1s'] / s[2]['m1s'], s[3]['esqt'] / s[3]['sqt'])
                  for s in summary])
    c, cov, chi2 = linear_extrap(a2, y, e)
    xs = np.linspace(0.0, 0.155, 200)
    ys = c[0] + c[1] * xs
    es = np.sqrt(cov[0, 0] + 2.0 * cov[0, 1] * xs + cov[1, 1] * xs ** 2)
    ax.fill_between(xs, ys - es, ys + es, color='#1f77b4', alpha=0.18)
    ax.plot(xs, ys, '-', color='#1f77b4', lw=1.8,
            label=rf'Linear $O(a^2)$ fit ($\chi^2/\mathrm{{dof}}={chi2:.2f}$)')
    for s, xi, yi, ei in zip(summary, a2, y, e):
        beta = s[0]
        ax.errorbar([xi], [yi], yerr=[ei], fmt=markers[beta], color=colors[beta],
                    ms=7, capsize=4, zorder=5)
        ax.annotate(rf'$\beta={beta:.1f}$', (xi, yi), textcoords='offset points',
                    xytext=(4, 7), fontsize=8.5, color=colors[beta])
    ax.errorbar([0.0], [c[0]], yerr=[np.sqrt(cov[0, 0])], fmt='*', color='#1f77b4',
                ms=12, capsize=4, zorder=6,
                label=rf'This study: ${c[0]:.3f} \pm {np.sqrt(cov[0,0]):.3f}$')
    ax.errorbar([0.002], [3.781], yerr=[0.023], fmt='o', color='black',
                ms=6.5, capsize=4, zorder=6,
                label=r'A&T (2021): $3.781 \pm 0.023$')
    ax.set_xlabel(r'Lattice spacing squared $\sigma a^2$', fontsize=11)
    ax.set_ylabel(r'$m_{0^{++}} / \sqrt{\sigma}$', fontsize=11)
    ax.set_title(r'(c) Continuum Extrapolation ($a \to 0$)', fontsize=12)
    ax.set_xlim(-0.008, 0.155)
    ax.set_ylim(3.05, 4.10)
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8.5, loc='lower left')

    fig.suptitle(r'4D SU(2) Pure Gauge Theory: 3D-Smeared $0^{++}$ Glueball & Continuum Limit (40,000 CUDA configs)',
                 fontsize=13, y=1.01)
    plt.tight_layout()
    os.makedirs(os.path.dirname(outpath), exist_ok=True)
    plt.savefig(outpath, bbox_inches='tight')
    plt.close(fig)
    print(f"\nSaved summary plot -> {os.path.abspath(outpath)}")


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else 'all'
    print(f"=== 3D-smeared SU(2) Production Ladder Analysis (mode={mode}, t0={V.GEVP_T0}, td={V.GEVP_TD}, rcond={V.GEVP_RCOND:.0e}) ===\n")
    summary = []
    for beta, L, tag, pat, lsm_idx, T_win, R_win, gwin in RUNGS:
        files = sorted(glob.glob(pat))
        if not files:
            print(f"  {tag:10s}: (no data yet)")
            continue
        W_all, lsmear = load_wilson(files)
        if W_all is None or len(W_all) < 200:
            n_cur = 0 if W_all is None else len(W_all)
            print(f"  {tag:10s}: {n_cur} configs so far (waiting for >=200)")
            continue

        sq_lit = SQT_LIT[beta]
        V.SIG_A2 = sq_lit ** 2
        V.SQT = sq_lit
        tmin, tmax = gwin
        print(f"-- {tag} (beta={beta}, {len(files)} files, {len(W_all)} cfgs, lsmear={lsmear}) --")
        res = V.analyse(files, L, tag, tmin=tmin, tmax=tmax, mode=mode)
        pot = extract_sigma(W_all, lsmear, lsm_idx, T_win, R_win)
        if pot is not None:
            print(f"        potential (lsmear={pot['lsmear']}, T={T_win[0]}..{T_win[1]}, R={R_win[0]}..{R_win[1]}): "
                  f"sig*a^2 = {pot['sig']:.5f}+-{pot['esig']:.5f} "
                  f"(a*sqrt(s)={pot['sqt']:.4f}+-{pot['esqt']:.4f}, lit={sq_lit:.4f}, chi2/dof={pot['chi2']:.2f})")
            if res is not None and np.isfinite(res['em1s']):
                r_own = res['m1s'] / pot['sqt']
                er_own = r_own * np.hypot(res['em1s'] / res['m1s'], pot['esqt'] / pot['sqt'])
                print(f"        m_0++/sqrt(sigma) [own sig] = {r_own:.3f}+-{er_own:.3f}  "
                      f"[lit sig] = {res['m1s']/sq_lit:.3f}+-{res['em1s']/sq_lit:.3f}")
                summary.append((beta, L, res, pot, sq_lit, gwin))
        elif res is not None and np.isfinite(res['em1s']):
            summary.append((beta, L, res, None, sq_lit, gwin))
        print()

    if len(summary) >= 2:
        print("=== Continuum Extrapolation: m_0++/sqrt(sigma) = c0 + c1 * (sigma*a^2) ===")
        for label, use_own in [('own sigma*a^2', True), ('lit sigma*a^2', False)]:
            pts = [s for s in summary if (not use_own or s[3] is not None)]
            if len(pts) < 2:
                continue
            a2 = np.array([s[3]['sig'] if use_own else s[4] ** 2 for s in pts])
            y = np.array([s[2]['m1s'] / (s[3]['sqt'] if use_own else s[4]) for s in pts])
            e = np.array([
                (s[2]['m1s'] / s[3]['sqt']) * np.hypot(s[2]['em1s'] / s[2]['m1s'], s[3]['esqt'] / s[3]['sqt'])
                if use_own else s[2]['em1s'] / s[4]
                for s in pts
            ])
            c, cov, chi2 = linear_extrap(a2, y, e)
            print(f"  [{label}] continuum m_0++/sqrt(sigma) = {c[0]:.3f} +- {np.sqrt(cov[0,0]):.3f}  "
                  f"slope = {c[1]:.2f} +- {np.sqrt(cov[1,1]):.2f}  chi2/dof = {chi2:.2f}")
        print("  SU(2) 0++ continuum benchmark: 3.781 +- 0.023 (Athenodorou & Teper 2021)")
        if mode == 'all' and all(s[3] is not None for s in summary):
            make_plot(summary)


if __name__ == '__main__':
    main()
