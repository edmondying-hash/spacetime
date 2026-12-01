#!/usr/bin/env python3
"""analyze_su3.py -- 4D SU(3) pure-gauge 0++ (A1++), 2++ (E++, T2++) & Torelon analysis.

Reads su3_spectrum_v2 (MAGIC3, NCH=21 per level, NLEV=8 -> NOPS=168) binary files:
  Levels 0..3 : stride d=1 (0, 1, 2, 3 * nsmear 3D APE steps)
  Levels 4..5 : stride d=2 (3D Teper block 1, then +2 stride-2 APE steps)
  Level  6    : stride d=4 (3D Teper block 2)
  Level  7    : stride d=8 if Ls>=24 (3D Teper block 3), else stride d=4 (+2 APE steps)

Channels per level (NCH = 21):
  ch  0.. 2 : A1++ (1x1 sq, 2x2 sq, sym 1x2 rect)   -- 1 pol, VEV subtracted
  ch  3.. 5 : E1++ (1x1 sq, 2x2 sq, sym 1x2 rect)   -- 2 pols averaged, zero VEV
  ch  6.. 8 : E2++ (1x1 sq, 2x2 sq, sym 1x2 rect)
  ch  9..11 : T2++ (l=1 chair xy, xz, yz)           -- 3 pols averaged, zero VEV
  ch 12..14 : T2++ (l=2 chair xy, xz, yz)
  ch 15..20 : Spatial torelon Re/Im P_x, P_y, P_z   -- 3 axes (6 real streams), zero VEV
              -> exact Nambu-Goto inversion: sigma*a^2 = (pi/3 + sqrt((pi/3)^2 + (a*E_f*Ls)^2)) / Ls^2

Usage:
  python3 analyze_su3.py                        # analyze full SU(3) v2 ladder in runs_su3_v2/
  python3 analyze_su3.py --smoke /tmp/file.bin 5.85
"""
import glob
import os
import sys
import numpy as np
import analyze_3d_v6 as A
import volume_ladder as V

NCH_SU3 = 21

# Log-linearly interpolated a*sqrt(sigma) values from Athenodorou & Teper (2021, Table 2)
# (A&T simulated at beta = 5.6924, 5.80, 5.8941, 5.99, 6.0625, 6.235, 6.338, 6.50)
SQT_LIT = {
    5.70: 0.3934,
    5.85: 0.2859,
    6.00: 0.2162,
    6.20: 0.1582,
    6.35: 0.1272,
}

# Continuum SU(3) benchmarks (Athenodorou & Teper, JHEP 12 (2021) 082, arXiv:2106.00364, Tables 24 & 34)
BENCH_0PP = (3.405, 0.021)
BENCH_E   = (4.904, 0.020)
BENCH_T2  = (4.884, 0.019)
BENCH_2PP = (4.894, 0.022)
BENCH_RAT = (BENCH_2PP[0] / BENCH_0PP[0],
             (BENCH_2PP[0] / BENCH_0PP[0]) * np.hypot(BENCH_2PP[1] / BENCH_2PP[0],
                                                      BENCH_0PP[1] / BENCH_0PP[0]))

# Uniform pre-chosen physical start-time rule for BOTH 0++ and 2++:
#   t_min = ceil(0.35 / (a*sqrt(sigma))) => t_min = 1, 2, 2, 3, 3 across beta = 5.70..6.35
# (beta, L, tag, pattern, pot_lsm_idx, T_win, R_win, win_0pp, win_2pp, win_tor, td_0pp, td_2pp, is_fv)
RUNGS = [
    (5.70, 16, 'b5.70_L16', 'runs_su3_v2/b5.70_L16/*.bin', -1, (4, 6),  (3, 6),   (1, 4), (1, 3), (1, 3), 1, 1, False),
    (5.85, 16, 'b5.85_L16', 'runs_su3_v2/b5.85_L16/*.bin', -1, (4, 6),  (3, 6),   (2, 5), (2, 4), (2, 5), 2, 1, False),
    (6.00, 16, 'b6.00_L16', 'runs_su3_v2/b6.00_L16/*.bin', -1, (5, 8),  (4, 8),   (2, 6), (2, 5), (2, 6), 2, 1, True),
    (6.00, 20, 'b6.00_L20', 'runs_su3_v2/b6.00_L20/*.bin', -1, (5, 8),  (4, 8),   (2, 6), (2, 5), (2, 6), 2, 1, False),
    (6.20, 28, 'b6.20_L28', 'runs_su3_v2/b6.20_L28/*.bin',  0, (6, 9),  (4, 9),   (3, 8), (3, 7), (3, 8), 2, 2, False),
    (6.35, 32, 'b6.35_L32', 'runs_su3_v2/b6.35_L32/*.bin',  0, (7, 10), (5, 10),  (3, 9), (3, 7), (3, 9), 2, 2, False),
]


def nambu_goto_sigma(Ef, Ls):
    """Exact Nambu-Goto inversion of fundamental torelon energy E_f(L) to sigma*a^2.
    E_f(L) = sigma*L * sqrt(1 - 2*pi / (3*sigma*L^2))
      => sigma*a^2 = (pi/3 + sqrt((pi/3)^2 + (a*E_f*L)^2)) / L^2."""
    c = np.pi / 3.0
    return (c + np.sqrt(c * c + (Ef * Ls) ** 2)) / (Ls * Ls)


def analyse_su3_dataset(data, tag, pot_lsm_idx, T_win, R_win, win_0pp, win_2pp, win_tor,
                        td_0pp=2, td_2pp=1, is_fv=False):
    ops = data['ops']
    NT = data['NT']
    LS = data['LS']
    NOPS = data['NOPS']
    assert NOPS % NCH_SU3 == 0, f"Expected NOPS multiple of {NCH_SU3}, got {NOPS}"
    nlev = NOPS // NCH_SU3
    N = ops.shape[0]
    nb = 100 if N >= 4000 else V.choose_nb(N)

    # Channel operator index lists (per polarization) for su3_spectrum_v2
    idx_A1 = [[lv * NCH_SU3 + s for lv in range(nlev) for s in (0, 1, 2)]]
    idx_E = [
        [lv * NCH_SU3 + s for lv in range(nlev) for s in (3, 4, 5)],
        [lv * NCH_SU3 + s for lv in range(nlev) for s in (6, 7, 8)],
    ]
    idx_T2 = [
        [lv * NCH_SU3 + s for lv in range(nlev) for s in (9, 12)],
        [lv * NCH_SU3 + s for lv in range(nlev) for s in (10, 13)],
        [lv * NCH_SU3 + s for lv in range(nlev) for s in (11, 14)],
    ]
    # Torelon: 6 real streams (Re/Im P_x, P_y, P_z); skip any level whose stride does not divide LS
    valid_tor_lvs = [lv for lv in range(nlev) if np.std(ops[:, :, lv * NCH_SU3 + 15]) > 1e-12]
    idx_Tor = [[lv * NCH_SU3 + ch for lv in valid_tor_lvs] for ch in (15, 16, 17, 18, 19, 20)]

    r_A1 = A.analyse_channel(ops, NT, idx_A1, True,  0, td_0pp, win_0pp, nb=nb)
    r_E  = A.analyse_channel(ops, NT, idx_E,  False, 0, td_2pp, win_2pp, nb=nb)
    r_T2 = A.analyse_channel(ops, NT, idx_T2, False, 0, td_2pp, win_2pp, nb=nb)
    r_Tor = A.analyse_channel(ops, NT, idx_Tor, False, 0, td_0pp, win_tor, nb=nb) if valid_tor_lvs else None

    # Primary string tension: variational 3D-blocked torelon + exact Nambu-Goto (matches A&T 2021)
    tor_scale = None
    if r_Tor is not None and np.isfinite(r_Tor['m']):
        sig_t = float(nambu_goto_sigma(r_Tor['m'], LS))
        sig_t_jk = nambu_goto_sigma(r_Tor['m_jk'], LS)
        esig_t = V.jk_error(sig_t_jk, nb)
        sq_t = np.sqrt(max(sig_t, 0.0))
        sq_t_jk = np.sqrt(np.maximum(sig_t_jk, 1e-12))
        esq_t = V.jk_error(sq_t_jk, nb)
        tor_scale = dict(Ef=r_Tor['m'], eEf=r_Tor['em'], sig=sig_t, esig=esig_t, sig_jk=sig_t_jk,
                         sqt=sq_t, esqt=esq_t, sqt_jk=sq_t_jk, chi2=r_Tor['chi2'],
                         win=win_tor, nlev=len(valid_tor_lvs))

    # Secondary independent string tension: 3D-smeared Wilson-loop static potential V(R)
    pot = A.extract_sigma(data['W'], data['lsmear'], pot_lsm_idx, T_win, R_win, nb=nb)

    # Use torelon scale as primary when converged, fall back to Wilson-loop potential
    scale = tor_scale if tor_scale is not None else pot

    wE = 1.0 / (r_E['em'] ** 2) if np.isfinite(r_E['em']) and r_E['em'] > 0 else 0.0
    wT = 1.0 / (r_T2['em'] ** 2) if np.isfinite(r_T2['em']) and r_T2['em'] > 0 else 0.0
    if wE + wT > 0:
        m2 = (wE * r_E['m'] + wT * r_T2['m']) / (wE + wT)
        m2_jk = (wE * r_E['m_jk'] + wT * r_T2['m_jk']) / (wE + wT)
        em2 = V.jk_error(m2_jk, nb)
    else:
        m2, em2, m2_jk = np.nan, np.nan, np.full(nb, np.nan)

    if np.isfinite(r_E['m']) and np.isfinite(r_T2['m']):
        rot = r_T2['m'] / r_E['m']
        rot_jk = r_T2['m_jk'] / r_E['m_jk']
        erot = V.jk_error(rot_jk, nb)
    else:
        rot, erot = np.nan, np.nan

    if np.isfinite(m2) and np.isfinite(r_A1['m']):
        r20 = m2 / r_A1['m']
        r20_jk = m2_jk / r_A1['m_jk']
        er20 = V.jk_error(r20_jk, nb)
    else:
        r20, er20 = np.nan, np.nan

    plaq_m = float(data['plaq'].mean())
    plaq_e = float(data['plaq'].std(ddof=1) / np.sqrt(N))
    fv_tag = " [FV CHECK]" if is_fv else ""
    print(f"-- {tag}{fv_tag} (SU(3) beta={data['beta']:.2f}, {LS}^3x{NT}, N={N}, nb={nb}, plaq={plaq_m:.6f}+-{plaq_e:.6f}) --")
    for name, r in [('0++ A1++', r_A1), ('2++ E++ ', r_E), ('2++ T2++', r_T2), ('Torelon ', r_Tor)]:
        if r is None:
            continue
        me_str = ' '.join(
            f"t={t}:{r['meff'][t]:.3f}({int(round(r['meff_err'][t]*1000)) if np.isfinite(r['meff_err'][t]) else 0})"
            for t in range(min(7, len(r['meff']))) if np.isfinite(r['meff'][t]) and r['meff_err'][t] < 0.5
        )
        z_str = f"  max|vev|/se={r['vev_zmax']:.1f}" if name != '0++ A1++' else ''
        print(f"  {name}: a*m = {r['m']:.4f}+-{r['em']:.4f}  fit={r['win'][0]}..{r['win'][1]} "
              f"(td={r['td']}, keep={r['nkeep']}/{r['ntot']}, chi2={r['chi2']:.2f}){z_str}")
        print(f"            meff: {me_str}")
    print(f"  2++ comb: a*m = {m2:.4f}+-{em2:.4f}  |  m_T2/m_E = {rot:.3f}+-{erot:.3f}  |  m_2++/m_0++ = {r20:.3f}+-{er20:.3f}")
    sq_lit = SQT_LIT.get(round(data['beta'], 2), np.nan)
    if tor_scale is not None:
        print(f"  torelon  ({tor_scale['nlev']}lv, fit={win_tor[0]}..{win_tor[1]}): "
              f"sig*a^2 = {tor_scale['sig']:.5f}+-{tor_scale['esig']:.5f} "
              f"(a*sqrt(s)={tor_scale['sqt']:.4f}+-{tor_scale['esqt']:.4f}, lit={sq_lit:.4f}, L*sq={LS*tor_scale['sqt']:.2f})")
    if pot is not None:
        print(f"  wilson   (lsm={pot['lsmear']}, T={T_win[0]}..{T_win[1]}, R={R_win[0]}..{R_win[1]}): "
              f"sig*a^2 = {pot['sig']:.5f}+-{pot['esig']:.5f} "
              f"(a*sqrt(s)={pot['sqt']:.4f}+-{pot['esqt']:.4f}, chi2={pot['chi2']:.2f})")
    if scale is not None:
        sq = scale['sqt']
        r0_s = r_A1['m'] / sq
        er0_s = V.jk_error(r_A1['m_jk'] / scale['sqt_jk'], nb)
        rE_s = r_E['m'] / sq
        erE_s = V.jk_error(r_E['m_jk'] / scale['sqt_jk'], nb)
        rT_s = r_T2['m'] / sq
        erT_s = V.jk_error(r_T2['m_jk'] / scale['sqt_jk'], nb)
        r2_s = m2 / sq
        er2_s = V.jk_error(m2_jk / scale['sqt_jk'], nb)
        sname = "tor" if scale is tor_scale else "wilson"
        print(f"  m/sqrt(s) [{sname}]: 0++ = {r0_s:.3f}+-{er0_s:.3f}  |  E++ = {rE_s:.3f}+-{erE_s:.3f}  |  "
              f"T2++ = {rT_s:.3f}+-{erT_s:.3f}  |  2++ = {r2_s:.3f}+-{er2_s:.3f}")
    print()

    return dict(
        beta=data['beta'], L=LS, NT=NT, N=N, nb=nb, tag=tag, is_fv=is_fv,
        A1=r_A1, E=r_E, T2=r_T2, Tor=r_Tor, tor_scale=tor_scale, pot=pot, scale=scale,
        m2=m2, em2=em2, m2_jk=m2_jk,
        rot=rot, erot=erot, r20=r20, er20=er20,
    )


def fit_linear_xerr(x, y, x_jk_list, y_jk_list, nbs):
    """Iterated linear WLS y = c0 + c1*x with exact x-error and shared-jackknife cov(x, y)."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    vx = np.array([((nb - 1.0) / nb) * np.sum((xj - xj.mean()) ** 2)
                   for xj, nb in zip(x_jk_list, nbs)])
    vy = np.array([((nb - 1.0) / nb) * np.sum((yj - yj.mean()) ** 2)
                   for yj, nb in zip(y_jk_list, nbs)])
    cxy = np.array([((nb - 1.0) / nb) * np.sum((xj - xj.mean()) * (yj - yj.mean()))
                    for xj, yj, nb in zip(x_jk_list, y_jk_list, nbs)])
    c1 = 0.0
    for _ in range(12):
        veff = np.maximum(vy + c1 * c1 * vx - 2.0 * c1 * cxy, 1e-18)
        c, cov, chi2 = A.linear_extrap(x, y, np.sqrt(veff))
        c1 = float(c[1])
    return c, cov, chi2


def joint_E_T2_extrap(pts_2pp):
    """Joint correlated linear fit to E++ and T2++ with common continuum intercept c0
    and separate O(a^2) slopes c1_E, c1_T2, including exact per-beta E-T2 and x-y jackknife covariance."""
    n = len(pts_2pp)
    x = np.array([r['scale']['sig'] for r in pts_2pp])
    yE = np.array([r['E']['m'] / r['scale']['sqt'] for r in pts_2pp])
    yT = np.array([r['T2']['m'] / r['scale']['sqt'] for r in pts_2pp])
    y_all = np.concatenate([yE, yT])

    X = np.zeros((2 * n, 3))
    X[:n, 0] = 1.0
    X[:n, 1] = x
    X[n:, 0] = 1.0
    X[n:, 2] = x

    c1E, c1T = 0.0, 0.0
    for _ in range(12):
        C = np.zeros((2 * n, 2 * n))
        for i, r in enumerate(pts_2pp):
            nb = r['nb']
            fac = (nb - 1.0) / nb
            xj = r['scale']['sig_jk'] - r['scale']['sig_jk'].mean()
            ej = (r['E']['m_jk'] / r['scale']['sqt_jk'])
            ej = ej - ej.mean() - c1E * xj
            tj = (r['T2']['m_jk'] / r['scale']['sqt_jk'])
            tj = tj - tj.mean() - c1T * xj
            C[i, i] = fac * np.sum(ej * ej)
            C[n + i, n + i] = fac * np.sum(tj * tj)
            cov_et = fac * np.sum(ej * tj)
            C[i, n + i] = cov_et
            C[n + i, i] = cov_et
        Cinv = np.linalg.inv(C)
        cov_p = np.linalg.inv(X.T @ Cinv @ X)
        p = cov_p @ (X.T @ Cinv @ y_all)
        c1E, c1T = float(p[1]), float(p[2])
    resid = y_all - X @ p
    dof = 2 * n - 3
    chi2_dof = float((resid @ Cinv @ resid) / dof) if dof > 0 else float('nan')
    return p, cov_p, chi2_dof, dof


def make_plot(results, outpath='out/su3_v2_continuum_summary.png'):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    colors  = {5.70: '#d62728', 5.85: '#ff7f0e', 6.00: '#2ca02c', 6.20: '#1f77b4', 6.35: '#9467bd'}
    markers = {5.70: 's', 5.85: '^', 6.00: 'D', 6.20: 'o', 6.35: 'P'}
    pts = [r for r in results if (not r['is_fv']) and r['scale'] is not None]

    fig, axes = plt.subplots(2, 2, figsize=(14.5, 10.5), dpi=160)

    # (a) Effective mass plateaus
    ax = axes[0, 0]
    for res in pts:
        b = round(res['beta'], 2)
        sq = res['scale']['sqt']
        col = colors.get(b, '#333333')
        mk = markers.get(b, 'o')
        for ch_key, ls, alpha in [('A1', '-', 1.0), ('E', '--', 0.85)]:
            r = res[ch_key]
            ts = np.arange(1, len(r['meff']) + 1)
            mask = np.isfinite(r['meff']) & np.isfinite(r['meff_err']) & (r['meff_err'] / sq < 0.9) & (ts * sq <= 1.25)
            lbl = rf'$\beta={b:.2f}$' if ch_key == 'A1' else None
            ax.errorbar(ts[mask] * sq, r['meff'][mask] / sq, yerr=r['meff_err'][mask] / sq,
                        fmt=mk + ls, color=col, lw=1.2, ms=5, capsize=2.5, alpha=alpha, label=lbl)
    ax.plot([], [], 'k-', lw=1.3, label=r'solid: $0^{++}$ ($A_1^{++}$)')
    ax.plot([], [], 'k--', lw=1.3, label=r'dashed: $2^{++}$ ($E^{++}$)')
    ax.axhspan(BENCH_0PP[0] - BENCH_0PP[1], BENCH_0PP[0] + BENCH_0PP[1], color='gray', alpha=0.22)
    ax.axhline(BENCH_0PP[0], color='gray', ls=':', lw=1.2, label=r'A&T 2021 $0^{++}$ / $2^{++}$')
    ax.axhspan(BENCH_2PP[0] - BENCH_2PP[1], BENCH_2PP[0] + BENCH_2PP[1], color='gray', alpha=0.22)
    ax.axhline(BENCH_2PP[0], color='gray', ls=':', lw=1.2)
    ax.set_xlabel(r'Euclidean time $t\sqrt{\sigma}$', fontsize=11)
    ax.set_ylabel(r'$m_{\mathrm{eff}}(t) / \sqrt{\sigma}$', fontsize=11)
    ax.set_title(r'(a) $SU(3)$ $0^{++}$ (solid) & $2^{++}\,E^{++}$ (dashed) Plateaus', fontsize=12)
    ax.set_xlim(0.05, 1.25)
    ax.set_ylim(2.4, 6.0)
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8.5, ncol=2, loc='upper right')

    # (b) Static potential scaling collapse
    ax = axes[0, 1]
    r_grid = np.linspace(0.5, 2.35, 200)
    ax.plot(r_grid, r_grid - (np.pi / 12.0) / r_grid, 'k--', lw=1.4, label=r'Cornell: $r - \pi/(12r)$')
    for res in pts:
        if res['pot'] is None:
            continue
        b = round(res['beta'], 2)
        pot = res['pot']
        sq = pot['sqt']
        Rs = np.arange(1, len(pot['VR']) + 1, dtype=float)
        R1, R2 = pot['R_win']
        mask = np.isfinite(pot['VR']) & np.isfinite(pot['VR_err']) & (Rs >= R1 - 1) & (Rs <= R2)
        ax.errorbar(Rs[mask] * sq, (pot['VR'][mask] - pot['v0']) / sq, yerr=pot['VR_err'][mask] / sq,
                    fmt=markers.get(b, 'o'), color=colors.get(b, '#333333'), ms=5.5, capsize=3,
                    label=rf'$\beta={b:.2f}$ ($\sigma_W a^2={pot["sig"]:.4f}$)')
    ax.set_xlabel(r'Separation $R\sqrt{\sigma_W}$', fontsize=11)
    ax.set_ylabel(r'$(V(R) - V_0) / \sqrt{\sigma_W}$', fontsize=11)
    ax.set_title(r'(b) $SU(3)$ Static Potential Scaling Collapse', fontsize=12)
    ax.set_xlim(0.45, 2.35)
    ax.set_ylim(-0.05, 2.25)
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8.5, loc='upper left')

    # (c) Continuum extrapolation
    ax = axes[1, 0]
    if len(pts) >= 2:
        a2 = np.array([r['scale']['sig'] for r in pts])
        ea2 = np.array([V.jk_error(r['scale']['sig_jk'], r['nb']) for r in pts])
        xs = np.linspace(0.0, float(np.max(a2)) * 1.12, 200)

        y0 = np.array([r['A1']['m'] / r['scale']['sqt'] for r in pts])
        e0 = np.array([V.jk_error(r['A1']['m_jk'] / r['scale']['sqt_jk'], r['nb']) for r in pts])
        c0, cov0, chi0 = fit_linear_xerr(
            a2, y0, [r['scale']['sig_jk'] for r in pts],
            [r['A1']['m_jk'] / r['scale']['sqt_jk'] for r in pts], [r['nb'] for r in pts])
        ys0 = c0[0] + c0[1] * xs
        es0 = np.sqrt(cov0[0, 0] + 2 * cov0[0, 1] * xs + cov0[1, 1] * xs ** 2)
        ax.fill_between(xs, ys0 - es0, ys0 + es0, color='#1f77b4', alpha=0.16)
        ax.plot(xs, ys0, '-', color='#1f77b4', lw=1.8)
        ax.errorbar(a2, y0, xerr=ea2, yerr=e0, fmt='o', color='#1f77b4', ms=6.5, capsize=3.0,
                    label=rf'$0^{{++}}$ ($A_1^{{++}}$): cont. ${c0[0]:.3f}\pm{np.sqrt(cov0[0,0]):.3f}$ ($\chi^2={chi0:.2f}$)')
        ax.errorbar([0.0], [c0[0]], yerr=[np.sqrt(cov0[0, 0])], fmt='*', color='#1f77b4', ms=12, capsize=4, zorder=6)

        pts_2pp = [r for r in pts if r['beta'] >= 5.84 and np.isfinite(r['m2'])]
        a2_2 = np.array([r['scale']['sig'] for r in pts_2pp])
        ea2_2 = np.array([V.jk_error(r['scale']['sig_jk'], r['nb']) for r in pts_2pp])
        yE = np.array([r['E']['m'] / r['scale']['sqt'] for r in pts_2pp])
        eE = np.array([V.jk_error(r['E']['m_jk'] / r['scale']['sqt_jk'], r['nb']) for r in pts_2pp])
        yT = np.array([r['T2']['m'] / r['scale']['sqt'] for r in pts_2pp])
        eT = np.array([V.jk_error(r['T2']['m_jk'] / r['scale']['sqt_jk'], r['nb']) for r in pts_2pp])
        xs2 = np.linspace(0.0, float(np.max(a2_2)) * 1.15, 160)
        ax.errorbar(a2_2 - 0.0012, yE, xerr=ea2_2, yerr=eE, fmt='s', color='#d62728', ms=5.8, capsize=2.8,
                    label=r'$2^{++}$ ($E^{++}$, $\beta \geq 5.85$)')
        ax.errorbar(a2_2 + 0.0012, yT, xerr=ea2_2, yerr=eT, fmt='^', color='#ff7f0e', ms=5.8, capsize=2.8,
                    label=r'$2^{++}$ ($T_2^{++}$, $\beta \geq 5.85$)')
        # Show beta=5.70 T2++ as open triangle (excluded from uniform 4-pt 2++ fit)
        pts_570 = [r for r in pts if r['beta'] < 5.84 and np.isfinite(r['T2']['m'])]
        if pts_570:
            r57 = pts_570[0]
            ax.errorbar([r57['scale']['sig']], [r57['T2']['m'] / r57['scale']['sqt']],
                        xerr=[V.jk_error(r57['scale']['sig_jk'], r57['nb'])],
                        yerr=[V.jk_error(r57['T2']['m_jk'] / r57['scale']['sqt_jk'], r57['nb'])],
                        fmt='^', mfc='none', color='#ff7f0e', ms=6.2, capsize=2.8, alpha=0.85,
                        label=r'$T_2^{++}$ at $\beta=5.70$ (not fitted)')
        if len(pts_2pp) >= 2:
            pj, covj, chij, _ = joint_E_T2_extrap(pts_2pp)
            sf = np.sqrt(max(1.0, chij))
            err_j = np.sqrt(covj[0, 0]) * sf
            ysE = pj[0] + pj[1] * xs2
            ysT = pj[0] + pj[2] * xs2
            esE = np.sqrt(covj[0, 0] + 2 * covj[0, 1] * xs2 + covj[1, 1] * xs2 ** 2) * sf
            ax.fill_between(xs2, ysE - esE, ysE + esE, color='#d62728', alpha=0.14)
            ax.plot(xs2, ysE, '-', color='#d62728', lw=1.7)
            ax.plot(xs2, ysT, '--', color='#ff7f0e', lw=1.5)
            ax.errorbar([0.0], [pj[0]], yerr=[err_j], fmt='*', color='#d62728', ms=12, capsize=4, zorder=6,
                        label=rf'$2^{{++}}$ joint: ${pj[0]:.3f}\pm{err_j:.3f}$ ($\chi^2={chij:.2f}$)')

        ax.errorbar([0.0025], [BENCH_0PP[0]], yerr=[BENCH_0PP[1]], fmt='o', color='black', ms=6, capsize=3.5, zorder=7)
        ax.errorbar([0.0025], [BENCH_2PP[0]], yerr=[BENCH_2PP[1]], fmt='o', color='black', ms=6, capsize=3.5, zorder=7,
                    label=r'A&T (2021): $3.405(21)$, $4.894(22)$')
    ax.set_xlabel(r'Lattice spacing squared $\sigma a^2$', fontsize=11)
    ax.set_ylabel(r'$m_G / \sqrt{\sigma}$', fontsize=11)
    ax.set_title(r'(c) $SU(3)$ Continuum Extrapolation: $0^{++}$ and $2^{++}$', fontsize=12)
    ax.set_xlim(-0.008, 0.175)
    ax.set_ylim(2.25, 5.65)
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=7.8, loc='center right', bbox_to_anchor=(0.99, 0.43))

    # (d) Ratios (uniform beta >= 5.85)
    ax = axes[1, 1]
    if len(pts) >= 2:
        pts_2pp = [r for r in pts if r['beta'] >= 5.84 and np.isfinite(r['r20']) and np.isfinite(r['rot'])]
        a2_2 = np.array([r['scale']['sig'] for r in pts_2pp])
        ea2_2 = np.array([V.jk_error(r['scale']['sig_jk'], r['nb']) for r in pts_2pp])
        xs = np.linspace(0.0, float(np.max(a2_2)) * 1.15, 200)

        if len(pts_2pp) >= 2:
            yr = np.array([r['r20'] for r in pts_2pp])
            er = np.array([r['er20'] for r in pts_2pp])
            cr, covr, chir = fit_linear_xerr(
                a2_2, yr, [r['scale']['sig_jk'] for r in pts_2pp],
                [r['m2_jk'] / r['A1']['m_jk'] for r in pts_2pp], [r['nb'] for r in pts_2pp])
            ysr = cr[0] + cr[1] * xs
            esr = np.sqrt(covr[0, 0] + 2 * covr[0, 1] * xs + covr[1, 1] * xs ** 2)
            ax.fill_between(xs, ysr - esr, ysr + esr, color='#2ca02c', alpha=0.16)
            ax.plot(xs, ysr, '-', color='#2ca02c', lw=1.8)
            ax.errorbar(a2_2, yr, xerr=ea2_2, yerr=er, fmt='D', color='#2ca02c', ms=6.2, capsize=3.2,
                        label=rf'$m_{{2^{{++}}}}/m_{{0^{{++}}}}$: cont. ${cr[0]:.3f}\pm{np.sqrt(covr[0,0]):.3f}$ ($\chi^2={chir:.2f}$)')
            ax.errorbar([0.0], [cr[0]], yerr=[np.sqrt(covr[0, 0])], fmt='*', color='#2ca02c', ms=12, capsize=4, zorder=6)
        ax.errorbar([0.0025], [BENCH_RAT[0]], yerr=[BENCH_RAT[1]], fmt='o', color='black', ms=6, capsize=3.5, zorder=7,
                    label=rf'A&T (2021, derived): ${BENCH_RAT[0]:.3f}\pm{BENCH_RAT[1]:.3f}$')

        if len(pts_2pp) >= 2:
            yrot = np.array([r['rot'] for r in pts_2pp])
            erot = np.array([r['erot'] for r in pts_2pp])
            crot, covrot, chirot = fit_linear_xerr(
                a2_2, yrot, [r['scale']['sig_jk'] for r in pts_2pp],
                [r['T2']['m_jk'] / r['E']['m_jk'] for r in pts_2pp], [r['nb'] for r in pts_2pp])
            ysrot = crot[0] + crot[1] * xs
            esrot = np.sqrt(covrot[0, 0] + 2 * covrot[0, 1] * xs + covrot[1, 1] * xs ** 2)
            ax.fill_between(xs, ysrot - esrot, ysrot + esrot, color='#9467bd', alpha=0.16)
            ax.plot(xs, ysrot, '-', color='#9467bd', lw=1.8)
            ax.errorbar(a2_2, yrot, xerr=ea2_2, yerr=erot, fmt='o', color='#9467bd', ms=6.2, capsize=3.2,
                        label=rf'$m_{{T_2^{{++}}}}/m_{{E^{{++}}}}$: cont. ${crot[0]:.3f}\pm{np.sqrt(covrot[0,0]):.3f}$ ($\chi^2={chirot:.2f}$)')
            ax.errorbar([0.0], [crot[0]], yerr=[np.sqrt(covrot[0, 0])], fmt='*', color='#9467bd', ms=12, capsize=4, zorder=6)
        ax.axhline(1.0, color='gray', ls=':', lw=1.2, label=r'$SO(3)$ limit ($1.000$)')
    ax.set_xlabel(r'Lattice spacing squared $\sigma a^2$', fontsize=11)
    ax.set_ylabel(r'Dimensionless Mass Ratio', fontsize=11)
    ax.set_title(r'(d) $SU(3)$ Scale-Free Ratios & Rotational Symmetry Test', fontsize=12)
    ax.set_xlim(-0.008, 0.105)
    ax.set_ylim(0.82, 1.90)
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8.2, loc='center right')

    tot_cfgs = sum(r['N'] for r in pts)
    fig.suptitle(rf'4D $SU(3)$ Pure Gauge Theory: $0^{{++}}$ & $2^{{++}}$ Continuum Limit ({tot_cfgs:,} configurations)',
                 fontsize=13.5, y=0.995)
    plt.tight_layout()
    os.makedirs(os.path.dirname(outpath), exist_ok=True)
    plt.savefig(outpath, bbox_inches='tight')
    plt.close(fig)
    print(f"\nSaved summary plot -> {os.path.abspath(outpath)}")


def main():
    if len(sys.argv) >= 2 and sys.argv[1] == '--smoke':
        fn = sys.argv[2]
        beta = float(sys.argv[3]) if len(sys.argv) > 3 else 5.85
        data = A.load_v6_files([fn])
        analyse_su3_dataset(data, f"smoke_su3_v2_b{beta}", -1, (4, 6), (3, 6),
                            (2, 5), (2, 4), (2, 5), td_0pp=2, td_2pp=1)
        return

    print("=== 4D SU(3) Pure-Gauge v2 Analysis (Teper-Blocked 0++ & 2++ + Variational Torelon) ===\n")
    results = []
    for beta, L, tag, pat, lsm_idx, T_win, R_win, w0, w2, wtor, td0, td2, is_fv in RUNGS:
        files = sorted(glob.glob(pat))
        if not files:
            print(f"  {tag:10s}: (no data yet)")
            continue
        data = A.load_v6_files(files)
        if data is None or data['ops'].shape[0] < 200:
            n_cur = 0 if data is None else data['ops'].shape[0]
            print(f"  {tag:10s}: {n_cur} configs so far (waiting for >=200)")
            continue
        res = analyse_su3_dataset(data, tag, lsm_idx, T_win, R_win, w0, w2, wtor,
                                  td_0pp=td0, td_2pp=td2, is_fv=is_fv)
        results.append(res)

    pts = [r for r in results if (not r['is_fv']) and r['scale'] is not None]
    pts_2pp = [r for r in pts if r['beta'] >= 5.84 and np.isfinite(r['m2'])]
    if len(pts) >= 2:
        print("=== SU(3) Continuum Extrapolations (O(a^2) linear fit with x-error & x-y covariance) ===")
        for label, sub, val_fn, jk_fn, bench in [
            ('m_0++(A1++) / sqrt(sigma) [5pt]', pts,
             lambda r: r['A1']['m'] / r['scale']['sqt'],
             lambda r: r['A1']['m_jk'] / r['scale']['sqt_jk'],
             f"{BENCH_0PP[0]:.3f} +- {BENCH_0PP[1]:.3f} (A&T 2021)"),
            ('m_2++(E++)  / sqrt(sigma) [4pt]', pts_2pp,
             lambda r: r['E']['m'] / r['scale']['sqt'],
             lambda r: r['E']['m_jk'] / r['scale']['sqt_jk'],
             f"{BENCH_E[0]:.3f} +- {BENCH_E[1]:.3f} (A&T 2021)"),
            ('m_2++(T2++) / sqrt(sigma) [4pt]', pts_2pp,
             lambda r: r['T2']['m'] / r['scale']['sqt'],
             lambda r: r['T2']['m_jk'] / r['scale']['sqt_jk'],
             f"{BENCH_T2[0]:.3f} +- {BENCH_T2[1]:.3f} (A&T 2021)"),
            ('m_2++(comb) / sqrt(sigma) [4pt]', pts_2pp,
             lambda r: r['m2'] / r['scale']['sqt'],
             lambda r: r['m2_jk'] / r['scale']['sqt_jk'],
             f"{BENCH_2PP[0]:.3f} +- {BENCH_2PP[1]:.3f} (A&T 2021)"),
            ('m_2++ / m_0++ (scale-free)[4pt]', pts_2pp,
             lambda r: r['r20'],
             lambda r: r['m2_jk'] / r['A1']['m_jk'],
             f"{BENCH_RAT[0]:.3f} +- {BENCH_RAT[1]:.3f} (A&T 2021, derived)"),
            ('m_T2++ / m_E++ (SO(3))    [4pt]', pts_2pp,
             lambda r: r['rot'],
             lambda r: r['T2']['m_jk'] / r['E']['m_jk'],
             "1.000 (SO(3) limit)"),
        ]:
            if len(sub) < 2:
                continue
            x = np.array([r['scale']['sig'] for r in sub])
            y = np.array([val_fn(r) for r in sub])
            c, cov, chi2 = fit_linear_xerr(
                x, y, [r['scale']['sig_jk'] for r in sub], [jk_fn(r) for r in sub], [r['nb'] for r in sub])
            err = np.sqrt(cov[0, 0])
            pdg = f" (PDG +- {err * np.sqrt(chi2):.3f})" if chi2 > 1.0 else ""
            s3 = ""
            if len(sub) >= 4:
                c3, cov3, chi3 = fit_linear_xerr(
                    x[1:], y[1:], [r['scale']['sig_jk'] for r in sub[1:]],
                    [jk_fn(r) for r in sub[1:]], [r['nb'] for r in sub[1:]])
                s3 = f" | drop-1: {c3[0]:.3f}+-{np.sqrt(cov3[0,0]):.3f} (chi2={chi3:.2f})"
            print(f"  {label:33s}: {c[0]:.3f} +- {err:.3f}{pdg} "
                  f"(sl={c[1]:+.2f}+-{np.sqrt(cov[1,1]):.2f}, chi2={chi2:.2f}){s3} | {bench}")

        if len(pts_2pp) >= 2:
            pj, covj, chij, dofj = joint_E_T2_extrap(pts_2pp)
            ej = np.sqrt(covj[0, 0])
            ej_pdg = ej * np.sqrt(max(1.0, chij))
            s3j = ""
            if len(pts_2pp) >= 4:
                pj3, covj3, chij3, _ = joint_E_T2_extrap(pts_2pp[1:])
                ej3 = np.sqrt(covj3[0, 0])
                ej3_pdg = ej3 * np.sqrt(max(1.0, chij3))
                s3j = f" | 3pt: {pj3[0]:.3f}+-{ej3:.3f} (PDG +-{ej3_pdg:.3f}, chi2={chij3:.2f})"
            print(f"  {'m_2++(joint E+T2)/sqrt(s) [4pt]':33s}: {pj[0]:.3f} +- {ej:.3f} (PDG +- {ej_pdg:.3f}) "
                  f"(slE={pj[1]:+.2f}+-{np.sqrt(covj[1,1]):.2f}, slT={pj[2]:+.2f}+-{np.sqrt(covj[2,2]):.2f}, "
                  f"chi2/dof={chij:.2f}, dof={dofj}){s3j} | {BENCH_2PP[0]:.3f} +- {BENCH_2PP[1]:.3f} (A&T 2021)")

        # Quadratic O(a^4) sensitivity check for 0++ (5-pt)
        if len(pts) >= 4:
            x5 = np.array([r['scale']['sig'] for r in pts])
            y5 = np.array([r['A1']['m'] / r['scale']['sqt'] for r in pts])
            e5 = np.array([V.jk_error(r['A1']['m_jk'] / r['scale']['sqt_jk'], r['nb']) for r in pts])
            X = np.column_stack([np.ones_like(x5), x5, x5 ** 2])
            W = np.diag(1.0 / (e5 ** 2))
            covq = np.linalg.inv(X.T @ W @ X)
            cq = covq @ (X.T @ W @ y5)
            chiq = float(np.sum(((y5 - X @ cq) / e5) ** 2) / (len(x5) - 3))
            print(f"  {'m_0++ O(a^4) quadratic [5pt]':33s}: {cq[0]:.3f} +- {np.sqrt(covq[0,0]):.3f} (chi2/dof={chiq:.2f})")

        make_plot(results)

        if '--diagnostics' in sys.argv:
            run_diagnostics(pts)


def _extract_levels(data, lmax, w0, w2, td0, td2, nb=100):
    """Extract A1++, E++, T2++ using only spatial levels 0..lmax-1."""
    ops, NT = data['ops'], data['NT']
    nlev = min(lmax, data['NOPS'] // NCH_SU3)
    idx_A1 = [[lv * NCH_SU3 + ch for lv in range(nlev) for ch in (0, 1, 2)]]
    idx_E  = [[lv * NCH_SU3 + ch for lv in range(nlev) for ch in (3, 4, 5)],
              [lv * NCH_SU3 + ch for lv in range(nlev) for ch in (6, 7, 8)]]
    idx_T2 = [[lv * NCH_SU3 + ch for lv in range(nlev) for ch in (9, 12)],
              [lv * NCH_SU3 + ch for lv in range(nlev) for ch in (10, 13)],
              [lv * NCH_SU3 + ch for lv in range(nlev) for ch in (11, 14)]]
    rA1 = A.analyse_channel(ops, NT, idx_A1, True,  0, td0, w0, nb=nb)
    rE  = A.analyse_channel(ops, NT, idx_E,  False, 0, td2, w2, nb=nb)
    rT2 = A.analyse_channel(ops, NT, idx_T2, False, 0, td2, w2, nb=nb)
    if np.isfinite(rE['em']) and np.isfinite(rT2['em']) and rE['em'] > 0 and rT2['em'] > 0:
        wE, wT = 1.0 / (rE['em'] ** 2), 1.0 / (rT2['em'] ** 2)
        m2 = (wE * rE['m'] + wT * rT2['m']) / (wE + wT)
        m2_jk = (wE * rE['m_jk'] + wT * rT2['m_jk']) / (wE + wT)
    else:
        m2, m2_jk = np.nan, np.full(nb, np.nan)
    return rA1, rE, rT2, m2, m2_jk


def _corr_diff_intercept(sub_u, sub_b, val_fn, jk_fn):
    """Exact same-data correlated difference c0_u - c0_b between two linear fits on shared ensembles."""
    x = np.array([r['scale']['sig'] for r in sub_u])
    yu = np.array([val_fn(r) for r in sub_u])
    yb = np.array([val_fn(r) for r in sub_b])
    cu, covu, chiu = fit_linear_xerr(
        x, yu, [r['scale']['sig_jk'] for r in sub_u], [jk_fn(r) for r in sub_u], [r['nb'] for r in sub_u])
    cb, covb, chib = fit_linear_xerr(
        x, yb, [r['scale']['sig_jk'] for r in sub_b], [jk_fn(r) for r in sub_b], [r['nb'] for r in sub_b])

    def _weights(sub, c1):
        vs = []
        for r in sub:
            nb = r['nb']
            xj = r['scale']['sig_jk'] - r['scale']['sig_jk'].mean()
            rj = jk_fn(r)
            rj = rj - rj.mean() - c1 * xj
            vs.append(((nb - 1.0) / nb) * np.sum(rj * rj))
        X = np.column_stack([np.ones_like(x), x])
        W = np.diag(1.0 / np.array(vs))
        return (np.linalg.inv(X.T @ W @ X) @ X.T @ W)[0]

    wu, wb = _weights(sub_u, cu[1]), _weights(sub_b, cb[1])
    sfu, sfb = np.sqrt(max(1.0, chiu)), np.sqrt(max(1.0, chib))
    var_raw, var_pdg = 0.0, 0.0
    for i, (ru, rb) in enumerate(zip(sub_u, sub_b)):
        nb = ru['nb']
        fac = (nb - 1.0) / nb
        xj = ru['scale']['sig_jk'] - ru['scale']['sig_jk'].mean()
        rju = jk_fn(ru)
        rju = rju - rju.mean() - cu[1] * xj
        rjb = jk_fn(rb)
        rjb = rjb - rjb.mean() - cb[1] * xj
        vu, vb, cuv = fac * np.sum(rju * rju), fac * np.sum(rjb * rjb), fac * np.sum(rju * rjb)
        var_raw += wu[i] ** 2 * vu + wb[i] ** 2 * vb - 2.0 * wu[i] * wb[i] * cuv
        var_pdg += wu[i] ** 2 * (sfu ** 2 * vu) + wb[i] ** 2 * (sfb ** 2 * vb) - 2.0 * wu[i] * wb[i] * (sfu * sfb * cuv)
    return cu[0] - cb[0], np.sqrt(var_raw), np.sqrt(var_pdg), cu[0], np.sqrt(covu[0, 0]), chiu


def _split_half_cv(data, lmax, w0, w2, td0, td2):
    """Out-of-sample split-half GEVP cross-validation: determine eigenvector on half A, project onto half B."""
    ops, NT = data['ops'], data['NT']
    N = ops.shape[0]
    nlev = min(lmax, data['NOPS'] // NCH_SU3)
    idx_A1 = [[lv * NCH_SU3 + ch for lv in range(nlev) for ch in (0, 1, 2)]]
    idx_E  = [[lv * NCH_SU3 + ch for lv in range(nlev) for ch in (3, 4, 5)],
              [lv * NCH_SU3 + ch for lv in range(nlev) for ch in (6, 7, 8)]]
    idx_T2 = [[lv * NCH_SU3 + ch for lv in range(nlev) for ch in (9, 12)],
              [lv * NCH_SU3 + ch for lv in range(nlev) for ch in (10, 13)],
              [lv * NCH_SU3 + ch for lv in range(nlev) for ch in (11, 14)]]
    mid = N // 2
    out = {}
    for name, pols_idx, sub_vev, td, win in [
        ('A1', idx_A1, True, td0, w0), ('E', idx_E, False, td2, w2), ('T2', idx_T2, False, td2, w2),
    ]:
        ms, es = [], []
        for (s_tr, e_tr), (s_te, e_te) in [((0, mid), (mid, N)), ((mid, N), (0, mid))]:
            C_tr, _, _, _, _ = A.build_correlators_polarized(ops[s_tr:e_tr], pols_idx, subtract_vev=sub_vev, nb=50)
            C0 = 0.5 * (C_tr[0] + C_tr[0].T)
            Cd = 0.5 * (C_tr[td] + C_tr[td].T)
            diag = np.diag(C0)
            inv_sd = np.where(diag > 0, 1.0 / np.sqrt(np.maximum(diag, 1e-30)), 0.0)
            R0 = 0.5 * ((C0 * inv_sd[:, None]) * inv_sd[None, :] + ((C0 * inv_sd[:, None]) * inv_sd[None, :]).T)
            Rd = 0.5 * ((Cd * inv_sd[:, None]) * inv_sd[None, :] + ((Cd * inv_sd[:, None]) * inv_sd[None, :]).T)
            evals, evecs = np.linalg.eigh(R0)
            keep = evals > 1e-5 * np.max(evals)
            W = evecs[:, keep] / np.sqrt(evals[keep])[None, :]
            M = 0.5 * (W.T @ Rd @ W + (W.T @ Rd @ W).T)
            _, vecs = np.linalg.eigh(M)
            v = (W @ vecs[:, -1]) * inv_sd
            C_te, C_te_jk, _, _, _ = A.build_correlators_polarized(ops[s_te:e_te], pols_idx, subtract_vev=sub_vev, nb=50)
            lam = np.einsum('i,tij,j->t', v, C_te, v)
            lam_jk = np.einsum('i,btij,j->bt', v, C_te_jk, v)
            m, em, _, _, _ = A.fit_cosh_continuous(lam, lam_jk, NT, win[0], win[1])
            ms.append(m)
            es.append(em)
        w = 1.0 / (np.array(es) ** 2)
        out[name] = (float(np.sum(w * ms) / np.sum(w)), float(1.0 / np.sqrt(np.sum(w))))
    return out


def run_diagnostics(pts_blk):
    """Reproduce all paper ablations and cross-checks:
    (1) Unblocked APE (lv 0..3) vs Teper-blocked (lv 0..7) + correlated jackknife difference,
    (2) Uniform d<=4 (lv 0..6) Level-7 check + beta=6.35 split-half CV and td=1 check,
    (3) Both Wilson-loop smearing depths at every beta,
    (4) Shorter start-time t_min*sqrt(sigma)>=0.25 sensitivity check in 2++."""
    print("\n================ REPRODUCIBLE PAPER DIAGNOSTICS ================")
    primary_rungs = [r for r in RUNGS if not r[-1]]
    pts_unblk, pts_d4, pts_025 = [], [], []
    w2_025_map = {5.70: (1, 2), 5.85: (1, 4), 6.00: (2, 5), 6.20: (2, 6), 6.35: (2, 6)}

    print("\n--- (1) Both Wilson-loop smearing depths vs torelon & interpolated A&T (2021) ---")
    for rung, rb in zip(primary_rungs, pts_blk):
        beta, L, tag, pat, lsm_idx, T_win, R_win, w0, w2, wtor, td0, td2, _ = rung
        data = A.load_v6_files(sorted(glob.glob(pat)))
        at = SQT_LIT[round(beta, 2)]
        sq_t = rb['scale']['sqt']
        for idx in range(len(data['lsmear'])):
            pot = A.extract_sigma(data['W'], data['lsmear'], idx, T_win, R_win, nb=100)
            used = " [USED]" if (idx == lsm_idx or (lsm_idx == -1 and idx == len(data['lsmear']) - 1)) else ""
            print(f"  b={beta:.2f} n_sm={int(data['lsmear'][idx]):2d}: a*sqrt(sW)={pot['sqt']:.4f}({pot['esqt']*1e4:.0f}) "
                  f"| vs AT={(pot['sqt']/at-1)*100:+.2f}% | vs tor={(pot['sqt']/sq_t-1)*100:+.2f}% | chi2={pot['chi2']:.2f}{used}")

        rA1u, rEu, rT2u, m2u, m2u_jk = _extract_levels(data, 4, w0, w2, td0, td2)
        pts_unblk.append({'beta': beta, 'nb': 100, 'scale': rb['scale'], 'A1': rA1u, 'E': rEu, 'T2': rT2u, 'm2': m2u, 'm2_jk': m2u_jk})

        rA1d, rEd, rT2d, m2d, m2d_jk = _extract_levels(data, 7, w0, w2, td0, td2)
        pts_d4.append({'beta': beta, 'nb': 100, 'scale': rb['scale'], 'A1': rA1d, 'E': rEd, 'T2': rT2d, 'm2': m2d, 'm2_jk': m2d_jk})

        _, rE25, rT25, m25, m25_jk = _extract_levels(data, 8, w0, w2_025_map[round(beta, 2)], td0, td2)
        pts_025.append({'beta': beta, 'nb': 100, 'scale': rb['scale'], 'A1': rb['A1'], 'E': rE25, 'T2': rT25, 'm2': m25, 'm2_jk': m25_jk})

        if abs(beta - 6.35) < 0.01:
            print("\n--- (2) beta=6.35 Level-7 (d=8) check: td=1 vs td=2 & split-half cross-validation ---")
            for lmax, lbl in [(7, 'lv 0..6 (d<=4)'), (8, 'lv 0..7 (d<=8)')]:
                for td_chk in (1, 2):
                    rA1c, rEc, rT2c, _, _ = _extract_levels(data, lmax, w0, w2, td0, td_chk)
                    cv = _split_half_cv(data, lmax, w0, w2, td0, td_chk)
                    print(f"  {lbl:14s} td2={td_chk} | Full: E={rEc['m']:.4f}({rEc['em']*1e4:.0f}) T2={rT2c['m']:.4f}({rT2c['em']*1e4:.0f}) "
                          f"| Split-CV: E={cv['E'][0]:.4f}({cv['E'][1]*1e4:.0f}) T2={cv['T2'][0]:.4f}({cv['T2'][1]*1e4:.0f})")

    print("\n--- (3) Same-data blocking ablation (Unblocked lv 0..3 vs Teper-blocked lv 0..7) ---")
    for ru, rb in zip(pts_unblk, pts_blk):
        sq = rb['scale']['sqt']
        sq_jk = rb['scale']['sqt_jk']
        y0u, e0u = ru['A1']['m'] / sq, V.jk_error(ru['A1']['m_jk'] / sq_jk, 100)
        y0b, e0b = rb['A1']['m'] / sq, V.jk_error(rb['A1']['m_jk'] / sq_jk, 100)
        y2u = ru['m2'] / sq if np.isfinite(ru['m2']) else np.nan
        e2u = V.jk_error(ru['m2_jk'] / sq_jk, 100) if np.isfinite(ru['m2']) else np.nan
        y2b = rb['m2'] / sq if np.isfinite(rb['m2']) else np.nan
        e2b = V.jk_error(rb['m2_jk'] / sq_jk, 100) if np.isfinite(rb['m2']) else np.nan
        print(f"  b={ru['beta']:.2f}: 0++ unblk={y0u:.3f}({e0u*1e3:.0f}) blk={y0b:.3f}({e0b*1e3:.0f}) "
              f"| 2++ unblk={y2u:.3f}({e2u*1e3:.0f}) blk={y2b:.3f}({e2b*1e3:.0f})")
    d0, ed0, ed0p, c0u, e0u, chi0u = _corr_diff_intercept(
        pts_unblk, pts_blk, lambda r: r['A1']['m'] / r['scale']['sqt'], lambda r: r['A1']['m_jk'] / r['scale']['sqt_jk'])
    d2, ed2, ed2p, c2u, e2u, chi2u = _corr_diff_intercept(
        pts_unblk[1:], pts_blk[1:], lambda r: r['m2'] / r['scale']['sqt'], lambda r: r['m2_jk'] / r['scale']['sqt_jk'])
    pju, covju, chiju, _ = joint_E_T2_extrap(pts_unblk[1:])
    print(f"  Cont 0++ unblk: {c0u:.3f}+-{e0u:.3f} (chi2={chi0u:.2f}) | same-data diff={d0:+.3f}+-{ed0:.3f} (PDG +-{ed0p:.3f}, {d0/ed0p:+.1f}s)")
    print(f"  Cont 2++ unblk comb: {c2u:.3f}+-{e2u:.3f} (chi2={chi2u:.2f}) | joint: {pju[0]:.3f}+-{np.sqrt(covju[0,0]):.3f} (chi2={chiju:.2f}) "
          f"| same-data diff={d2:+.3f}+-{ed2:.3f} (PDG +-{ed2p:.3f}, {d2/ed2p:+.1f}s)")

    p_d4, cov_d4, chi_d4, _ = joint_E_T2_extrap(pts_d4[1:])
    e_d4 = np.sqrt(cov_d4[0, 0])
    print(f"\n--- (4) Uniform d<=4 (lv 0..6) joint E+T2 continuum fit (beta>=5.85) ---")
    print(f"  joint E+T2 (d<=4): {p_d4[0]:.3f} +- {e_d4:.3f} (PDG +- {e_d4*np.sqrt(max(1.0, chi_d4)):.3f}, chi2/dof={chi_d4:.2f})")

    print(f"\n--- (5) Shorter start-time t_min*sqrt(sigma)>=0.25 sensitivity check (2++) ---")
    x5 = np.array([r['scale']['sig'] for r in pts_025])
    for name, fn, jfn in [
        ('E++  (5pt)', lambda r: r['E']['m'] / r['scale']['sqt'], lambda r: r['E']['m_jk'] / r['scale']['sqt_jk']),
        ('T2++ (5pt)', lambda r: r['T2']['m'] / r['scale']['sqt'], lambda r: r['T2']['m_jk'] / r['scale']['sqt_jk']),
        ('comb (5pt)', lambda r: r['m2'] / r['scale']['sqt'], lambda r: r['m2_jk'] / r['scale']['sqt_jk']),
        ('2++/0++   ', lambda r: r['m2'] / r['A1']['m'], lambda r: r['m2_jk'] / r['A1']['m_jk']),
        ('T2++/E++  ', lambda r: r['T2']['m'] / r['E']['m'], lambda r: r['T2']['m_jk'] / r['E']['m_jk']),
    ]:
        c, cov, chi2 = fit_linear_xerr(x5, [fn(r) for r in pts_025], [r['scale']['sig_jk'] for r in pts_025], [jfn(r) for r in pts_025], [100] * 5)
        print(f"  {name}: {c[0]:.3f} +- {np.sqrt(cov[0,0]):.3f} (chi2/dof={chi2:.2f})")


if __name__ == '__main__':
    main()
