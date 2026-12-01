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

# Literature a*sqrt(sigma) values for 4D SU(3) Wilson action (Athenodorou & Teper 2021, Table 2)
SQT_LIT = {
    5.70: 0.3880,
    5.85: 0.2830,
    6.00: 0.2190,
    6.20: 0.1610,
    6.35: 0.1290,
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
                    label=rf'$\beta={b:.2f}$ ($\sigma a^2={res["scale"]["sig"]:.4f}$)')
    ax.set_xlabel(r'Separation $R\sqrt{\sigma}$', fontsize=11)
    ax.set_ylabel(r'$(V(R) - V_0) / \sqrt{\sigma}$', fontsize=11)
    ax.set_title(r'(b) $SU(3)$ Static Potential Scaling Collapse', fontsize=12)
    ax.set_xlim(0.45, 2.35)
    ax.set_ylim(-0.05, 2.25)
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8.5, loc='upper left')

    # (c) Continuum extrapolation
    ax = axes[1, 0]
    if len(pts) >= 2:
        a2 = np.array([r['scale']['sig'] for r in pts])
        xs = np.linspace(0.0, float(np.max(a2)) * 1.12, 200)

        y0 = np.array([r['A1']['m'] / r['scale']['sqt'] for r in pts])
        e0 = np.array([V.jk_error(r['A1']['m_jk'] / r['scale']['sqt_jk'], r['nb']) for r in pts])
        c0, cov0, chi0 = A.linear_extrap(a2, y0, e0)
        ys0 = c0[0] + c0[1] * xs
        es0 = np.sqrt(cov0[0, 0] + 2 * cov0[0, 1] * xs + cov0[1, 1] * xs ** 2)
        ax.fill_between(xs, ys0 - es0, ys0 + es0, color='#1f77b4', alpha=0.16)
        ax.plot(xs, ys0, '-', color='#1f77b4', lw=1.8)
        ax.errorbar(a2, y0, yerr=e0, fmt='o', color='#1f77b4', ms=6.5, capsize=3.5,
                    label=rf'$0^{{++}}$ ($A_1^{{++}}$): cont. ${c0[0]:.3f}\pm{np.sqrt(cov0[0,0]):.3f}$ ($\chi^2={chi0:.2f}$)')
        ax.errorbar([0.0], [c0[0]], yerr=[np.sqrt(cov0[0, 0])], fmt='*', color='#1f77b4', ms=12, capsize=4, zorder=6)

        yE = np.array([r['E']['m'] / r['scale']['sqt'] for r in pts])
        eE = np.array([V.jk_error(r['E']['m_jk'] / r['scale']['sqt_jk'], r['nb']) for r in pts])
        yT = np.array([r['T2']['m'] / r['scale']['sqt'] for r in pts])
        eT = np.array([V.jk_error(r['T2']['m_jk'] / r['scale']['sqt_jk'], r['nb']) for r in pts])
        y2 = np.array([r['m2'] / r['scale']['sqt'] for r in pts])
        e2 = np.array([V.jk_error(r['m2_jk'] / r['scale']['sqt_jk'], r['nb']) for r in pts])
        mE = np.isfinite(yE) & np.isfinite(eE) & (eE > 0)
        mT = np.isfinite(yT) & np.isfinite(eT) & (eT > 0)
        m2 = np.isfinite(y2) & np.isfinite(e2) & (e2 > 0)
        ax.errorbar(a2[mE] - 0.001, yE[mE], yerr=eE[mE], fmt='s', color='#d62728', ms=6, capsize=3, label=r'$2^{++}$ ($E^{++}$)')
        ax.errorbar(a2[mT] + 0.001, yT[mT], yerr=eT[mT], fmt='^', color='#ff7f0e', ms=6, capsize=3, label=r'$2^{++}$ ($T_2^{++}$)')
        if np.sum(m2) >= 2:
            c2, cov2, chi2_2 = A.linear_extrap(a2[m2], y2[m2], e2[m2])
            ys2 = c2[0] + c2[1] * xs
            es2 = np.sqrt(cov2[0, 0] + 2 * cov2[0, 1] * xs + cov2[1, 1] * xs ** 2)
            ax.fill_between(xs, ys2 - es2, ys2 + es2, color='#d62728', alpha=0.16)
            ax.plot(xs, ys2, '-', color='#d62728', lw=1.8)
            ax.errorbar([0.0], [c2[0]], yerr=[np.sqrt(cov2[0, 0])], fmt='*', color='#d62728', ms=12, capsize=4, zorder=6,
                        label=rf'$2^{{++}}$ comb: cont. ${c2[0]:.3f}\pm{np.sqrt(cov2[0,0]):.3f}$ ($\chi^2={chi2_2:.2f}$)')

        ax.errorbar([0.0025], [BENCH_0PP[0]], yerr=[BENCH_0PP[1]], fmt='o', color='black', ms=6, capsize=3.5, zorder=7)
        ax.errorbar([0.0025], [BENCH_2PP[0]], yerr=[BENCH_2PP[1]], fmt='o', color='black', ms=6, capsize=3.5, zorder=7,
                    label=r'A&T (2021): $3.405(21)$, $4.894(22)$')
    ax.set_xlabel(r'Lattice spacing squared $\sigma a^2$', fontsize=11)
    ax.set_ylabel(r'$m_G / \sqrt{\sigma}$', fontsize=11)
    ax.set_title(r'(c) $SU(3)$ Continuum Extrapolation: $0^{++}$ and $2^{++}$', fontsize=12)
    ax.set_xlim(-0.008, 0.165)
    ax.set_ylim(2.4, 5.6)
    ax.grid(True, alpha=0.25)
    ax.legend(fontsize=8.2, loc='lower right')

    # (d) Ratios
    ax = axes[1, 1]
    if len(pts) >= 2:
        a2 = np.array([r['scale']['sig'] for r in pts])
        xs = np.linspace(0.0, float(np.max(a2)) * 1.12, 200)

        yr = np.array([r['r20'] for r in pts])
        er = np.array([r['er20'] for r in pts])
        mr = np.isfinite(yr) & np.isfinite(er) & (er > 0)
        if np.sum(mr) >= 2:
            cr, covr, chir = A.linear_extrap(a2[mr], yr[mr], er[mr])
            ysr = cr[0] + cr[1] * xs
            esr = np.sqrt(covr[0, 0] + 2 * covr[0, 1] * xs + covr[1, 1] * xs ** 2)
            ax.fill_between(xs, ysr - esr, ysr + esr, color='#2ca02c', alpha=0.16)
            ax.plot(xs, ysr, '-', color='#2ca02c', lw=1.8)
            ax.errorbar(a2[mr], yr[mr], yerr=er[mr], fmt='D', color='#2ca02c', ms=6.5, capsize=3.5,
                        label=rf'$m_{{2^{{++}}}}/m_{{0^{{++}}}}$: cont. ${cr[0]:.3f}\pm{np.sqrt(covr[0,0]):.3f}$ ($\chi^2={chir:.2f}$)')
            ax.errorbar([0.0], [cr[0]], yerr=[np.sqrt(covr[0, 0])], fmt='*', color='#2ca02c', ms=12, capsize=4, zorder=6)
        ax.errorbar([0.0025], [BENCH_RAT[0]], yerr=[BENCH_RAT[1]], fmt='o', color='black', ms=6, capsize=3.5, zorder=7,
                    label=rf'A&T (2021): ${BENCH_RAT[0]:.3f}\pm{BENCH_RAT[1]:.3f}$')

        yrot = np.array([r['rot'] for r in pts])
        erot = np.array([r['erot'] for r in pts])
        mrot = np.isfinite(yrot) & np.isfinite(erot) & (erot > 0)
        if np.sum(mrot) >= 2:
            crot, covrot, chirot = A.linear_extrap(a2[mrot], yrot[mrot], erot[mrot])
            ysrot = crot[0] + crot[1] * xs
            esrot = np.sqrt(covrot[0, 0] + 2 * covrot[0, 1] * xs + covrot[1, 1] * xs ** 2)
            ax.fill_between(xs, ysrot - esrot, ysrot + esrot, color='#9467bd', alpha=0.16)
            ax.plot(xs, ysrot, '-', color='#9467bd', lw=1.8)
            ax.errorbar(a2[mrot], yrot[mrot], yerr=erot[mrot], fmt='o', color='#9467bd', ms=6.5, capsize=3.5,
                        label=rf'$m_{{T_2^{{++}}}}/m_{{E^{{++}}}}$: cont. ${crot[0]:.3f}\pm{np.sqrt(covrot[0,0]):.3f}$ ($\chi^2={chirot:.2f}$)')
            ax.errorbar([0.0], [crot[0]], yerr=[np.sqrt(covrot[0, 0])], fmt='*', color='#9467bd', ms=12, capsize=4, zorder=6)
        ax.axhline(1.0, color='gray', ls=':', lw=1.2, label=r'$SO(3)$ limit ($1.000$)')
    ax.set_xlabel(r'Lattice spacing squared $\sigma a^2$', fontsize=11)
    ax.set_ylabel(r'Dimensionless Mass Ratio', fontsize=11)
    ax.set_title(r'(d) $SU(3)$ Scale-Free Ratios & Rotational Symmetry Test', fontsize=12)
    ax.set_xlim(-0.008, 0.165)
    ax.set_ylim(0.82, 1.95)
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
    if len(pts) >= 2:
        print("=== SU(3) Continuum Extrapolations (O(a^2) linear fit in torelon sigma*a^2) ===")
        a2 = np.array([r['scale']['sig'] for r in pts])
        for label, vals, errs, bench in [
            ('m_0++(A1++) / sqrt(sigma)',
             [r['A1']['m'] / r['scale']['sqt'] for r in pts],
             [V.jk_error(r['A1']['m_jk'] / r['scale']['sqt_jk'], r['nb']) for r in pts],
             f"{BENCH_0PP[0]:.3f} +- {BENCH_0PP[1]:.3f} (A&T 2021)"),
            ('m_2++(E++)  / sqrt(sigma)',
             [r['E']['m'] / r['scale']['sqt'] for r in pts],
             [V.jk_error(r['E']['m_jk'] / r['scale']['sqt_jk'], r['nb']) for r in pts],
             f"{BENCH_E[0]:.3f} +- {BENCH_E[1]:.3f} (A&T 2021)"),
            ('m_2++(T2++) / sqrt(sigma)',
             [r['T2']['m'] / r['scale']['sqt'] for r in pts],
             [V.jk_error(r['T2']['m_jk'] / r['scale']['sqt_jk'], r['nb']) for r in pts],
             f"{BENCH_T2[0]:.3f} +- {BENCH_T2[1]:.3f} (A&T 2021)"),
            ('m_2++(comb) / sqrt(sigma)',
             [r['m2'] / r['scale']['sqt'] for r in pts],
             [V.jk_error(r['m2_jk'] / r['scale']['sqt_jk'], r['nb']) for r in pts],
             f"{BENCH_2PP[0]:.3f} +- {BENCH_2PP[1]:.3f} (A&T 2021)"),
            ('m_2++ / m_0++ (scale-free)',
             [r['r20'] for r in pts],
             [r['er20'] for r in pts],
             f"{BENCH_RAT[0]:.3f} +- {BENCH_RAT[1]:.3f} (A&T 2021)"),
            ('m_T2++ / m_E++ (SO(3) test)',
             [r['rot'] for r in pts],
             [r['erot'] for r in pts],
             "1.000 (SO(3) limit)"),
        ]:
            y = np.array(vals)
            e = np.array(errs)
            mask = np.isfinite(y) & np.isfinite(e) & (e > 0)
            if np.sum(mask) < 2:
                continue
            c, cov, chi2 = A.linear_extrap(a2[mask], y[mask], e[mask])
            s4 = ""
            if np.sum(mask) >= 4:
                c4, cov4, chi4 = A.linear_extrap(a2[mask][1:], y[mask][1:], e[mask][1:])
                s4 = f"  | 4-pt: {c4[0]:.3f}+-{np.sqrt(cov4[0,0]):.3f} (chi2={chi4:.2f})"
            print(f"  {label:28s}: {c[0]:.3f} +- {np.sqrt(cov[0,0]):.3f}  "
                  f"(slope={c[1]:+.2f}+-{np.sqrt(cov[1,1]):.2f}, chi2/dof={chi2:.2f}){s4}  | bench: {bench}")

        make_plot(results)


if __name__ == '__main__':
    main()
