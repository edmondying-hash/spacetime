---
title: "Continuum Limit of the $0^{++}$ and $2^{++}$ Glueball Spectrum in 4D $SU(2)$ Pure Gauge Theory on a Single Workstation GPU"
author: "Edmond Ying"
date: "November 2026"
geometry: margin=0.75in
fontsize: 10pt
header-includes:
  - \usepackage{amsmath,amssymb}
  - \usepackage{graphicx}
---

## Abstract

We compute the continuum limit of the lightest scalar ($J^{PC} = 0^{++}$) and tensor ($J^{PC} = 2^{++}$) glueball masses, together with the confining string tension $\sigma$, in four-dimensional pure $SU(2)$ Yang-Mills theory using a custom CUDA Monte Carlo and variational spectroscopy code on a single NVIDIA GB10 workstation GPU. Simulations span five large-volume lattice spacings from $\beta = 2.3$ ($16^3 \times 32$, $a\sqrt{\sigma} = 0.368$) down to $\beta = 2.7$ ($40^3 \times 64$, $a\sqrt{\sigma} = 0.099$) — a $3.7\times$ span in lattice spacing $a$ ($14\times$ in $\sigma a^2$) — with spatial extent $L\sqrt{\sigma}$ ranging from $5.88$ down to $3.96$, keeping the two-torelon threshold $2 m_T / \sqrt{\sigma} \ge 7.39$ well above the $2^{++}$ state. Using strictly 3D spatial APE smearing, a 90-operator variational basis spanning the $A_1^{++}$, $E^{++}$ (2 polarizations), and $T_2^{++}$ (3 polarizations from 6-link spatial chair loops) irreducible representations of the cubic group $O_h$, and a scale-invariant correlation-matrix GEVP, we generate $46{,}000$ gauge configurations in 4 hours 34 minutes (complemented by an independent $40{,}000$-configuration scalar dataset for $86{,}000$ total configurations in the $0^{++}$ channel).

In the $O(a^2) \to 0$ continuum limit, the scalar glueball extrapolates to $m_{0^{++}}/\sqrt{\sigma} = 3.775 \pm 0.047$ ($\chi^2/\text{dof} = 0.56$; $3.808 \pm 0.037$ across the combined $86{,}000$-configuration scalar dataset), in $0.11\sigma$ agreement with the Athenodorou & Teper (2021) benchmark of $3.781 \pm 0.023$, while excluding the coarsest coupling ($\beta = 2.3$) gives $3.827 \pm 0.072$ ($0.6\sigma$). Using a uniform, pre-selected physical start time $t_{\min}\sqrt{\sigma} \ge 0.35$ across all five couplings, the ratio of spin-2 cubic irreps extrapolates to $m_{T_2^{++}}/m_{E^{++}} = 1.022 \pm 0.026$ on the 5-point fit ($\chi^2/\text{dof} = 2.17$), but shifts to $1.092 \pm 0.040$ ($2.3\sigma$ from unity) if $\beta = 2.3$ is excluded (whereas shorter start times $t_{\min}\sqrt{\sigma} \ge 0.27$ give $1.006 \pm 0.015$, $\chi^2/\text{dof} = 0.42$); thus the uniform-window data do not cleanly establish continuum $E^{++}$–$T_2^{++}$ degeneracy. The combined tensor mass extrapolates to $m_{2^{++}}/\sqrt{\sigma} = 5.650 \pm 0.073$ ($\chi^2/\text{dof} = 0.79$) and $m_{2^{++}}/m_{0^{++}} = 1.486 \pm 0.029$, remaining in $4.0\sigma$ ($+5.6\%$) tension above the Athenodorou & Teper (2021) benchmark of $5.349 \pm 0.020$ (with shorter start times $t_{\min}\sqrt{\sigma} \ge 0.27$ yielding $5.678 \pm 0.047$, $6.4\sigma$ high). This unresolved $2^{++}$ excess points to residual excited-state contamination from our compact, local-APE-smeared operator basis and motivates recursive spatial blocking in future work. Separately, our single-smearing Wilson-loop string tension at $\beta = 2.7$ lies $3.6\%$ ($4.1\sigma$) above published torelon determinations, an offset that acts in the opposite direction on $m/\sqrt{\sigma}$ and therefore cannot account for the high $2^{++}$ mass.


## 1. Introduction

Four-dimensional pure $SU(N)$ Yang-Mills theory is the simplest non-Abelian gauge theory exhibiting asymptotic freedom, and is widely expected—with extensive numerical support from lattice simulations, though not yet rigorously proven mathematically—to exhibit color confinement and a non-perturbative mass gap. In the absence of quarks, the physical spectrum consists of color-singlet bound states of gluons (glueballs) classified by spin, parity, and charge conjugation $J^{PC}$. Because $SU(2)$ representations are pseudoreal, all $SU(2)$ glueballs carry $C = +1$, and the two lightest states are the scalar $0^{++}$ and the tensor $2^{++}$.

Extracting reliable continuum glueball masses from lattice Monte Carlo simulations requires controlling four coupled systematics simultaneously:

1. **Transfer-matrix positivity:** Smearing operators to improve ground-state overlap must act strictly within individual spatial time slices (3D spatial smearing). Earlier test runs with 4D isotropic smearing mixed adjacent time slices, violating positivity, biasing $\sigma a^2$ strongly upward, and producing non-monotonic effective-mass plateaus.
2. **Finite-volume torelon contamination:** On a periodic spatial torus of extent $L$, pairs of flux tubes winding around the box form zero-winding "ditorelon" states with energy $2 m_T(L) \approx 2(\sigma L - \pi/(3L))$. Boxes must satisfy $L\sqrt{\sigma} \gtrsim 4$ so that $2 m_T > m_{2^{++}}$.
3. **Variational conditioning across scales:** As $a \to 0$, heavily smeared and unsmeared operators differ in variance by $10^5$ or more. Naive unnormalized GEVP truncation drops heavily smeared ground-state operators; normalizing $C(t_0)$ to a correlation matrix eliminates this conditioning failure.
4. **Statistical reach at fine lattice spacing:** Glueball correlators suffer an exponential signal-to-noise decay $\sim e^{-m_G t}$, requiring $O(10^4)$ independent configurations on large lattices ($32^3\times 48$ and $40^3\times 64$).

By implementing the Monte Carlo generator and 3D-smeared operator measurements in CUDA with mixed FP32-link / FP64-reduction arithmetic, we achieve a $25\text{--}58\times$ speedup over a 20-core CPU (increasing with lattice volume; $\sim 50\times$ weighted across the campaign), compressing roughly 9–10 days of continuous CPU execution into 4 hours 34 minutes on one NVIDIA GB10 workstation GPU.


## 2. Lattice Formulation and GPU Implementation

### 2.1 Action and Monte Carlo Updates

We simulate 4D pure $SU(2)$ gauge theory on periodic $L_s^3 \times L_t$ hypercubic lattices using the standard Wilson plaquette action [1],
$$S_W[U] = \beta \sum_{x} \sum_{\mu < \nu} \left(1 - \frac{1}{2}\,\mathrm{Re}\,\mathrm{Tr}\,P_{\mu\nu}(x)\right), \qquad \beta = \frac{4}{g_0^2},$$
where each link $U_\mu(x) \in SU(2)$ is stored as a unit quaternion $q = (q_0, q_1, q_2, q_3)$ with $\sum_{a=0}^3 q_a^2 = 1$ (16 bytes in FP32, 32 bytes in FP64) in a coalesced Structure-of-Arrays layout indexed by direction and site.

Each Monte Carlo update sweep consists of one even/odd checkerboard Kennedy–Pendleton heatbath sweep [2] followed by $n_{\text{over}}$ microcanonical Creutz overrelaxation sweeps ($n_{\text{over}} = 3$ for $\beta \le 2.6$, $n_{\text{over}} = 4$ for $\beta = 2.7$). Because all staples of a given link belong to opposite-parity sites, up to $L_s^3 L_t / 2$ links (over $2.0\times 10^6$ links on $40^3\times 64$) are updated in parallel per kernel launch. Random numbers are generated statelessly per site and sweep using counter-based Philox-4x32-10, eliminating RNG state arrays and ensuring reproducibility across independent streams.

### 2.2 Strictly 3D Spatial APE Smearing

All glueball operators and spatial Wilson-loop connectors are built from links subjected exclusively to **3D spatial APE smearing** [3]:
$$U_i^{(n+1)}(x) = \mathcal{P}_{SU(2)}\!\left[ U_i^{(n)}(x) + \alpha \sum_{\substack{j \in \{x,y,z\} \\ j \neq i}} S_{ij}^{\text{3D}}(x) \right], \qquad \alpha = 0.6,$$
where $S_{ij}^{\text{3D}}$ denotes the sum of the two spatial staples (forward and backward) in plane $(i,j)$ within the same time slice $t = x_3$ (4 staples total per spatial link), and $\mathcal{P}_{SU(2)}$ projects the $2\times 2$ sum back onto $SU(2)$ by unit-quaternion normalization. In the normalized $(1-\alpha_{\text{APE}})\,U + \frac{\alpha_{\text{APE}}}{4}\sum S$ convention, $\alpha = 0.6$ corresponds to $\alpha_{\text{APE}} = 4\alpha/(1+4\alpha) \approx 0.706$. Temporal links $U_3(x)$ are never smeared and never enter any spatial staple. This preserves transfer-matrix positivity, ensuring monotonic decay from above in the infinite-statistics expectation values of $m_{\text{eff}}(t)$ and $V_{\text{eff}}(R, T)$.

### 2.3 Mixed Precision, Wilson Loops, and Verification

In the mixed-precision GPU implementation, gauge links are stored in FP32 and explicitly renormalized to unit length after every update and smearing step, while the Kennedy–Pendleton accept/reject sampling, plaquette sums, operator time-slice sums, and Wilson-loop traces are accumulated in FP64 via warp-shuffle and shared-memory reductions. Spatial-temporal Wilson loops $W(R, T)$ up to $R, T \le 16$ are evaluated in $O(T_{\max})$ operations by marching a temporal Wilson-line buffer one step in $T$ and accumulating all $R = 1\dots 16$ spatial paths at each step.

Both double-precision (FP64) and mixed-precision (FP32-link / FP64-reduction) builds compile cleanly with zero register spills on NVIDIA Blackwell and pass an automated symmetry and locality verification suite checking exact parity $P = +1$ across all 15 channels, spatial reflection $x \to -x$, axis exchange $x \leftrightarrow y$ (including the exact $2\times 2$ $E^+$ rotation matrix), non-vanishing $E^{++}/T_2^{++}$ signal, and exact 3D smearing locality:

| Verification check | Pure FP64 | Mixed (FP32 links / FP64 sums) | Status |
| :--- | :---: | :---: | :---: |
| Parity $P = +1$ (all 15 channels) | `max|diff| = 2.22e-16` | `max|diff| = 3.98e-08` | PASS |
| Reflection $x \to -x$ ($A_1 / E / T_2$) | `max|diff| = 1.11e-16` | `max|diff| = 2.29e-08` | PASS |
| Axis swap $x \leftrightarrow y$ ($A_1 / E / T_2$) | `max|diff| = 2.22e-16` | `max|diff| = 1.03e-08` | PASS |
| 3D smearing locality ($t \neq 0$ & $\mu = 3$) | `0.0e+00` | `0.0e+00` | PASS |


## 3. Glueball Operator Basis and Variational Analysis

### 3.1 Cubic Irreps $A_1^{++}$, $E^{++}$, and $T_2^{++}$

On a cubic spatial lattice, the continuum rotation group $SO(3)$ breaks to the 48-element octahedral group $O_h$. The continuum $J = 0$ scalar maps to the 1-dimensional irrep $A_1$, while the five polarizations of a continuum $J = 2$ tensor split into the 2-dimensional irrep $E$ and the 3-dimensional irrep $T_2$:
$$J = 0 \;\to\; A_1 \; (1), \qquad J = 2 \;\to\; E \; (2) \;\oplus\; T_2 \; (3).$$
Testing whether $m_{T_2^{++}}/m_{E^{++}} \to 1$ as $a \to 0$ provides a non-trivial consistency check of continuum rotational symmetry restoration.

At each of $N_{\text{lev}} = 6$ 3D APE smearing levels (spaced by $\Delta n_{\text{sm}}$ steps, giving $0, 1, 2, 3, 4, 5 \times \Delta n_{\text{sm}}$ total smearing iterations), we measure 15 spatial zero-momentum time-slice operators ($90$ operators total per time slice):

- **$A_1^{++}$ ($0^{++}$ scalar, 3 operators per level):** From square spatial Wilson loops $P_{ij}^{(s)}(x)$ of side $s \in \{1, 2, 4\}$,
  $$\mathcal{O}_{A_1}^{(s)}(t) = \frac{1}{V_s} \sum_{\mathbf{x}} \frac{P_{xy}^{(s)} + P_{xz}^{(s)} + P_{yz}^{(s)}}{3}.$$
- **$E^{++}$ ($2^{++}$ tensor, 2 polarizations $\times$ 3 sizes):** From the same square loops $s \in \{1, 2, 4\}$,
  $$\mathcal{O}_{E_1}^{(s)}(t) = \frac{1}{V_s} \sum_{\mathbf{x}} \frac{P_{xy}^{(s)} - P_{xz}^{(s)}}{\sqrt{2}}, \qquad \mathcal{O}_{E_2}^{(s)}(t) = \frac{1}{V_s} \sum_{\mathbf{x}} \frac{P_{xy}^{(s)} + P_{xz}^{(s)} - 2 P_{yz}^{(s)}}{\sqrt{6}}.$$
- **$T_2^{++}$ ($2^{++}$ tensor, 3 polarizations $\times$ 2 sizes):** Planar rectangles vanish identically in $T_2^{++}$, so we construct 6-link non-planar spatial "chair" loops $h(s_y, s_z; \ell)$ walking $(+\ell\hat{x},\, s_y\ell\hat{y},\, s_z\ell\hat{z},\, -\ell\hat{x},\, -s_y\ell\hat{y},\, -s_z\ell\hat{z})$ for $s_y, s_z \in \{+1, -1\}$ at scales $\ell \in \{1, 2\}$. Writing $(h_0, h_1, h_2, h_3) = (h(+,+), h(+,-), h(-,+), h(-,-))$, the three orthogonal $T_2^{++}$ components are
  $$T_{2,xy}^{(\ell)} = -\frac{h_0 + h_1 - h_2 - h_3}{4}, \qquad T_{2,xz}^{(\ell)} = \frac{h_0 - h_1 + h_2 - h_3}{4}, \qquad T_{2,yz}^{(\ell)} = -\frac{h_0 - h_1 - h_2 + h_3}{4}.$$
  This 4-loop basis was verified numerically against all 48 elements of $O_h$ to $2.78 \times 10^{-17}$.

### 3.2 Correlators, Scale-Invariant GEVP, and Uniform Fit Windows

For $A_1^{++}$ (vacuum quantum numbers), we subtract the vacuum expectation value inside each jackknife resample: $C_{ij}^{(k)}(t) = \langle \mathcal{O}_i(t)\mathcal{O}_j(0)\rangle^{(k)} - \langle \mathcal{O}_i\rangle^{(k)}\langle \mathcal{O}_j\rangle^{(k)}$. For $E^{++}$ and $T_2^{++}$, cubic symmetry enforces $\langle \mathcal{O}\rangle = 0$ identically; we therefore omit VEV subtraction (eliminating $1/N$ bias and reducing variance) and average the correlator matrices over the 2 polarizations of $E^{++}$ ($18\times 18$ GEVP) and 3 polarizations of $T_2^{++}$ ($12\times 12$ GEVP). Auditing the empirical means across all 360 non-vacuum operators (72 per coupling, strongly correlated across smearing levels and loop sizes within each polarization) yields a median $|\langle\mathcal{O}\rangle|/\text{SE} = 0.85$, with a tail maximum of $4.0$ at $\beta = 2.3$ (and $\le 2.5$ for $\beta \ge 2.5$); explicitly subtracting the empirical VEV changes every $E^{++}$ and $T_2^{++}$ mass by at most $0.01\sigma$.

Because operator variances span $>10^5$ across smearing levels at fine $\beta$, we solve a **scale-invariant correlation-matrix GEVP** [4]:
$$D_i = C_{ii}(t_0)^{-1/2}, \qquad R(t) = D\, C(t)\, D, \qquad R(t_d)\,u = \lambda\, R(t_0)\,u,$$
truncating eigenvalues of $R(t_0)$ below $\epsilon = 10^{-5}$ relative to $\lambda_{\max}(R(t_0))$, with $t_0 = 0$ and $t_d = 1$ at coarse couplings scaling to $t_d = 2$ at fine couplings. The ground-state eigenvector $v = D u$ extracted from the full ensemble is held fixed and projected onto each jackknife block correlator $C^{(k)}(t)$ to prevent mode-swapping instabilities. We use a uniform $N_b = 100$ jackknife blocks at every coupling (100 configurations per block for $\beta \le 2.6$ and 60 at $\beta = 2.7$, well above $50\,\tau_{\text{int}}$) so that both correlated-fit covariance matrices and cross-channel error combinations are insensitive to small-$N_b$ sampling fluctuations. Ground-state masses $a m_G$ are extracted via correlated single-cosh fits $A\cosh(m(t - L_t/2))$ using continuous bounded Brent minimization (tolerance $10^{-7}$) inside every jackknife resample.

To avoid post-hoc window selection across couplings, we enforce a **uniform, pre-selected physical start time** $t_{\min}\sqrt{\sigma} \ge 0.35$ — i.e., $t_{\min} = \lceil 0.35 / (a\sqrt{\sigma}) \rceil$, giving $t_{\min} = 1, 2, 2, 3, 4$ ($t_{\min}\sqrt{\sigma} = 0.37\text{--}0.53$) across $\beta = 2.3, 2.4, 2.5, 2.6, 2.7$ — in both the $0^{++}$ and $2^{++}$ channels.

The static quark-antiquark potential $V(R)$ is extracted from heavily 3D-smeared Wilson loops $W(R, T)$ via correlated exponential fits over converged $[T_1, T_2]$ windows, followed by a correlated Cornell fit with fixed bosonic-string Lüscher coefficient $c = \pi/12$:
$$V(R) = V_0 + \sigma R - \frac{\pi}{12 R}.$$
All dimensionless ratios $m_G/\sqrt{\sigma}$, $m_{T_2^{++}}/m_{E^{++}}$, and $m_{2^{++}}/m_{0^{++}}$ are computed directly inside the shared $N_b = 100$ jackknife blocks so cross-observable gauge fluctuations cancel properly.


## 4. Production Ensembles and Computational Performance

Table 1 summarizes the five large-volume ensembles generated for this study, together with wall-clock timings on a single NVIDIA GB10 GPU and integrated autocorrelation times $\tau_{\text{int}}$ (white noise $= 0.50$). Each 1,000-configuration stream starts from an independent hot start with 1,000 thermalization sweeps and $n_{\text{skip}} = 10$ sweeps between measurements. In the table, $\Delta n_{\text{sm}}$ is the number of 3D APE steps between consecutive glueball smearing levels (giving $0, 1, \dots, 5\,\Delta n_{\text{sm}}$ total steps), and $n_{\text{sm}}^{(W)}$ lists the two 3D APE smearing depths at which spatial-temporal Wilson loops $W(R, T)$ are measured for the static potential.

| $\beta$ | $L_s^3 \times L_t$ | $n_{\text{over}}$ | $\Delta n_{\text{sm}}$ | $n_{\text{sm}}^{(W)}$ | $N_{\text{cfg}}$ | $L\sqrt{\sigma}$ | $2m_T/\sqrt{\sigma}$ | Wall Time | s/cfg | $\tau_{\text{int}}(P)$ | $\tau_{\text{int}}(A_1)$ | $\tau_{\text{int}}(E_1)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 2.3 | $16^3\times 32$ | 3 | 2 | 6, 12 | 10,000 | 5.88 | 11.41 | 10.9 min | 0.066 | 0.54 | 0.54 | 0.53 |
| 2.4 | $20^3\times 40$ | 3 | 3 | 12, 24 | 10,000 | 5.32 | 10.25 | 12.9 min | 0.077 | 0.53 | 0.55 | 0.51 |
| 2.5 | $24^3\times 48$ | 3 | 5 | 16, 32 | 10,000 | 4.48 | 8.50 | 30.3 min | 0.182 | 0.52 | 0.66 | 0.53 |
| 2.6 | $32^3\times 48$ | 3 | 7 | 20, 40 | 10,000 | 4.28 | 8.07 | 75.8 min | 0.455 | 0.54 | 0.96 | 0.55 |
| 2.7 | $40^3\times 64$ | 4 | 10 | 30, 60 | 6,000 | 3.96 | 7.39 | 144.3 min | 1.443 | 0.54 | 1.14 | 0.62 |

**Total:** 46,000 full $0^{++} + 2^{++}$ configurations completed in **4 hours 34 minutes**. Even at $\beta = 2.7$ on $40^3\times 64$ ($4.10 \times 10^6$ lattice sites, $2.6\times$ larger 4-volume than at $\beta = 2.6$), the heaviest-smeared $A_1^{++}$ autocorrelation is only $\tau_{\text{int}} = 1.14$ measurements — small compared to our 60-configuration jackknife block size ($> 50\,\tau_{\text{int}}$). At the measured $25\text{--}58\times$ speedup over 20 CPU cores ($\sim 50\times$ weighted by runtime across the five volumes), this campaign corresponds to roughly 9–10 days of continuous CPU execution.


## 5. Results

### 5.1 Static Potential and Glueball Spectrum Across $\beta = 2.3 \dots 2.7$

Table 2 reports the self-consistent string tension $\sigma a^2$, lattice glueball masses, dimensionless ratios $m_G/\sqrt{\sigma}$, and the $T_2^{++}/E^{++}$ ratio across all five couplings using the uniform physical start-time rule $t_{\min}\sqrt{\sigma} \ge 0.35$.

| $\beta$ ($L_s^3\times L_t$) | $\langle P \rangle$ | $\sigma a^2$ | $a\sqrt{\sigma}$ | $a m_{0^{++}}$ (win) | $m_{0^{++}}/\sqrt{\sigma}$ | $2^{++}$ win | $m_{E^{++}}/\sqrt{\sigma}$ | $m_{T_2^{++}}/\sqrt{\sigma}$ | $m_{2^{++}}/\sqrt{\sigma}$ | $m_{T_2}/m_E$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 2.3 ($16^3\times 32$) | `0.602254(6)` | `0.13519(130)` | `0.3677(18)` | `1.2303(198)` (1..4) | `3.346(56)` | 1..3 | `5.644(218)` | `5.534(194)` | `5.581(145)` | `0.980(51)` |
| 2.4 ($20^3\times 40$) | `0.630003(4)` | `0.07078(23)` | `0.2660(4)` | `0.9336(248)` (2..5) | `3.509(93)` | 2..4 | `5.687(358)` | `4.965(283)` | `5.245(237)` | `0.873(69)` |
| 2.5 ($24^3\times 48$) | `0.651970(2)` | `0.03481(8)` | `0.1866(2)` | `0.6770(91)` (2..7) | `3.629(48)` | 2..5 | `5.655(121)` | `5.546(111)` | `5.596(88)` | `0.981(26)` |
| 2.6 ($32^3\times 48$) | `0.670009(1)` | `0.01789(16)` | `0.1338(6)` | `0.4988(102)` (3..8) | `3.729(81)` | 3..7 | `5.631(151)` | `5.678(124)` | `5.659(94)` | `1.008(36)` |
| 2.7 ($40^3\times 64$) | `0.685573(1)` | `0.00982(7)` | `0.0991(3)` | `0.3795(85)` (4..10) | `3.831(87)` | 4..8 | `5.403(175)` | `5.933(170)` | `5.670(120)` | `1.098(48)` |

After subtracting the fitted additive constant $V_0$ and rescaling by $\sqrt{\sigma}$ at each coupling, $(V(R) - V_0)/\sqrt{\sigma}$ collapses closely onto the fixed-Lüscher Cornell curve $r - \pi/(12r)$ across all five lattice spacings (Figure 1b). At the finest coupling $\beta = 2.7$, the baseline static potential fit ($n_{\text{sm}}^{(W)} = 60$, $T = 9..13$, $R = 6..13$, $\chi^2/\text{dof} = 0.31$) gives $\sigma a^2 = 0.00982(7)$ ($a\sqrt{\sigma} = 0.09908(35)$). Comparing directly with Athenodorou & Teper [7, Table 1], our average plaquettes agree to six digits ($\langle P\rangle = 0.670009(1)$ vs. $0.6700089(5)$ at $\beta = 2.6$; $0.685573(1)$ vs. $0.6855713(3)$ at $\beta = 2.7$), and at $\beta = 2.6$ our $a\sqrt{\sigma} = 0.13376(60)$ lies $0.7\%$ ($1.4\sigma$) above their torelon value $0.13283(30)$. At $\beta = 2.7$, however, our Wilson-loop $a\sqrt{\sigma} = 0.09908(35)$ sits $1.8\%$ high in $a\sqrt{\sigma}$ ($3.6\%$ in $\sigma a^2$, $4.1\sigma$) relative to their torelon determination $0.09737(23)$; we examine this scale-setting offset in Section 6.

### 5.2 Continuum Extrapolations ($O(a^2) \to 0$)

For pure Wilson-action Yang-Mills theory, leading discretization artifacts scale as $O(a^2) \propto \sigma a^2$. Fitting $y(\sigma a^2) = c_0 + c_1 (\sigma a^2)$ across all five couplings ($\beta \ge 2.3$) yields the continuum extrapolations in Table 3, alongside 4-point sensitivity fits excluding the coarsest coupling ($\beta \ge 2.4$) and benchmarks from Athenodorou & Teper [7, Tables 23 & 34].

| Observable | 5-pt Continuum $c_0$ | Slope $c_1$ | $\chi^2/\text{dof}$ | 4-pt ($\beta \ge 2.4$) | A&T (2021) Benchmark |
| :--- | :---: | :---: | :---: | :---: | :---: |
| $m_{0^{++}}(A_1^{++}) / \sqrt{\sigma}$ (primary, 46k) | **`3.775 ± 0.047`** | `-3.28 ± 0.61` | `0.56` | `3.827 ± 0.072` (`0.39`) | `3.781 ± 0.023` ($0.11\sigma$) |
| $m_{0^{++}}(A_1^{++}) / \sqrt{\sigma}$ (combined, 86k) | **`3.808 ± 0.037`** | `-3.90 ± 0.46` | `1.38` | `3.891 ± 0.056` (`0.21`) | `3.781 ± 0.023` ($0.62\sigma$) |
| $m_{T_2^{++}} / m_{E^{++}}$ ($SO(3)$ test) | **`1.022 ± 0.026`** | `-0.63 ± 0.47` | `2.17` | `1.092 ± 0.040` (`0.58`) | `1.000` ($SO(3)$ limit) |
| $m_{2^{++}}(E^{++}) / \sqrt{\sigma}$ | `5.562 ± 0.110` | `+1.01 ± 2.00` | `0.45` | `5.467 ± 0.168` (`0.40`) | `5.343 ± 0.030` ($+1.9\sigma$) |
| $m_{2^{++}}(T_2^{++}) / \sqrt{\sigma}$ | `5.719 ± 0.098` | `-2.68 ± 1.78` | `2.45` | `6.002 ± 0.147` (`0.31`) | `5.353 ± 0.023` ($+3.6\sigma$) |
| $m_{2^{++}}(\text{comb.}) / \sqrt{\sigma}$ | `5.650 ± 0.073` | `-1.00 ± 1.33` | `0.79` | `5.765 ± 0.111` (`0.23`) | `5.349 ± 0.020` ($+4.0\sigma$) |
| $m_{2^{++}} / m_{0^{++}}$ (scale-free) | `1.486 ± 0.029` | `+1.26 ± 0.48` | `0.54` | `1.507 ± 0.043` (`0.60`) | `1.415 ± 0.010` ($+2.3\sigma$) |

As an independent high-statistics cross-check in the scalar sector, combining an earlier independent 40,000-configuration 3D-smeared scalar-only dataset ($\beta = 2.3\dots 2.6$, 10,000 configurations per coupling) with our 46,000-configuration primary dataset yields 20,000 configurations at each of $\beta = 2.3, 2.4, 2.5, 2.6$ plus 6,000 at $\beta = 2.7$ (86,000 total). That combined scalar set gives $m_{0^{++}}/\sqrt{\sigma} = 3.298(41),\, 3.443(66),\, 3.645(37),\, 3.796(55),\, 3.831(87)$ and a 5-point continuum limit of $3.808 \pm 0.037$ ($\chi^2/\text{dof} = 1.38$, $0.62\sigma$ from Ref. [7]; $3.891 \pm 0.056$ if $\beta = 2.3$ is dropped). Our scalar continuum value also agrees with earlier $SU(2)$ lattice determinations by Teper [5] and Lucini, Teper & Wenger [6].

If shorter fit start times are used in the $2^{++}$ channel ($t_{\min}\sqrt{\sigma} \ge 0.27$, i.e., $t = 1..4$ at $\beta = 2.4$, $2..6$ at $\beta = 2.6$, and $3..7$ at $\beta = 2.7$), the statistical errors tighten considerably—yielding $m_{E^{++}}/\sqrt{\sigma} = 5.653 \pm 0.071$, $m_{T_2^{++}}/\sqrt{\sigma} = 5.703 \pm 0.055$, $m_{2^{++}}/\sqrt{\sigma} = 5.678 \pm 0.047$ ($\chi^2/\text{dof} = 2.13$, $6.4\sigma$ above Ref. [7]), $m_{2^{++}}/m_{0^{++}} = 1.487 \pm 0.025$ ($\chi^2/\text{dof} = 0.20$), and $m_{T_2^{++}}/m_{E^{++}} = 1.006 \pm 0.015$ ($\chi^2/\text{dof} = 0.42$). Enforcing the uniform $t_{\min}\sqrt{\sigma} \ge 0.35$ rule improves the combined $2^{++}$ continuum $\chi^2/\text{dof}$ from $2.13$ to $0.79$, but leaves a statistically significant $+4.0\sigma$ ($+5.6\%$) tension above the benchmark and weakens the $T_2^{++}/E^{++}$ degeneracy test ($1.022 \pm 0.026$ with $\chi^2/\text{dof} = 2.17$ on the 5-point fit, rising to $1.092 \pm 0.040$, $2.3\sigma$ above unity, on the 4-point fit).

![Summary of the 4D $SU(2)$ 3D-smeared 5-$\beta$ production study (46,000 configurations, uniform $t_{\min}\sqrt{\sigma} \ge 0.35$ fits): (a) effective mass plateaus $m_{\text{eff}}(t)/\sqrt{\sigma}$ for $0^{++}$ ($A_1^{++}$, solid) and $2^{++}$ ($E^{++}$, dashed); (b) static potential scaling collapse across all five lattice spacings onto the fixed-Lüscher Cornell curve $r - \pi/(12r)$ after subtracting fitted $V_0$ and rescaling by $\sqrt{\sigma}$; (c) $O(a^2)$ continuum extrapolations for $0^{++}$ and $2^{++}$ ($E^{++}, T_2^{++}$) compared against Athenodorou & Teper [7]; (d) scale-independent mass ratio $m_{2^{++}}/m_{0^{++}}$ and rotational symmetry ratio $m_{T_2^{++}}/m_{E^{++}}$.](out/su2_v6_continuum_summary.png){ width=100% }


\clearpage

## 6. Systematic Uncertainties and Discussion

1. **4D versus 3D smearing:** Preliminary calculations using 4D isotropic smearing yielded $\sigma a^2 = 0.0262$ at $\beta = 2.6$ (nearly $50\%$ above the literature value $\sigma a^2 \approx 0.0176$ [7] and our 3D-smeared result $0.01789(16)$) and a poor linear continuum fit ($\chi^2/\text{dof} = 2.5$). Switching to strictly 3D spatial APE smearing eliminated this bias, restored monotonic $m_{\text{eff}}(t)$ decay from above in expectation, lowered the scalar continuum $\chi^2/\text{dof}$ from $2.5$ to $0.56$, and brought the continuum $0^{++}$ mass into agreement with literature benchmarks ($3.775(47)$ vs. $3.781(23)$ [7]).

2. **Unresolved $2^{++}$ excess, $T_2^{++}/E^{++}$ sensitivity, and compact operator basis:** Under the uniform $t_{\min}\sqrt{\sigma} \ge 0.35$ rule, the continuum tensor mass $m_{2^{++}}/\sqrt{\sigma} = 5.650(73)$ remains $4.0\sigma$ ($+5.6\%$) above Athenodorou & Teper's $5.349(20)$ [7] (and $5.678(47)$, or $6.4\sigma$ high, at $t_{\min}\sqrt{\sigma} \ge 0.27$). Pushing to uniform $t_{\min}\sqrt{\sigma} \ge 0.35$ across all five couplings does **not** resolve this discrepancy: at $\beta = 2.7$ ($t = 4..8$), $E^{++}/\sqrt{\sigma}$ drops to $5.403(175)$ while $T_2^{++}/\sqrt{\sigma}$ fluctuates upward to $5.933(170)$ ($m_{T_2}/m_E = 1.098(48)$, a $2.0\sigma$ split), leaving the combined $\beta = 2.7$ point at $5.670(120)$. Together with an opposite-sign fluctuation at $\beta = 2.4$ ($m_{T_2}/m_E = 0.873(69)$), this also degrades the 5-point $m_{T_2^{++}}/m_{E^{++}}$ fit ($\chi^2/\text{dof} = 2.17$, $c_0 = 1.022(26)$) and shifts the 4-point ($\beta \ge 2.4$) extrapolation to $1.092(40)$ ($2.3\sigma$ above unity), so the uniform-window data do not cleanly demonstrate continuum $SO(3)$ rotational symmetry restoration. The primary systematic is the limited spatial reach of our $2^{++}$ operator basis: loop dimensions are fixed in lattice units ($1\times 1, 2\times 2, 4\times 4$ squares for $E^{++}$ and $1\times 1, 2\times 2$ chairs for $T_2^{++}$) and smeared only with local APE diffusion rather than multi-scale recursive spatial blocking (Teper blocking) across a broader set of loop shapes (e.g., the 27-loop blocked basis of Ref. [7]). Because the $2^{++}$ glueball is physically larger than $0^{++}$, shrinking loop sizes at $\beta = 2.5\text{--}2.7$ leave residual $2^{++*}$ excited-state admixture over the $t\sqrt{\sigma} \approx 0.35\text{--}0.70$ window before the signal vanishes into noise.

3. **Scale-setting offset at $\beta = 2.7$:** Our Wilson-loop Cornell extraction at $\beta = 2.7$ gives $a\sqrt{\sigma} = 0.09908(35)$ ($\sigma a^2 = 0.00982(7)$), $1.8\%$ high in $a\sqrt{\sigma}$ ($3.6\%$ in $\sigma a^2$, $4.1\sigma$) relative to Athenodorou & Teper's variational torelon value $a\sqrt{\sigma} = 0.09737(23)$ [7]. Two effects contribute: residual excited-flux-tube overlap in single-smearing-level Wilson loops (shifting the $\beta = 2.7$ fit to $T = 10..14$, $R = 8..13$ reduces $a\sqrt{\sigma}$ to $0.0975(11)$, consistent with the torelon value, though with larger statistical error) and subleading $1/R^3$ Nambu-Goto corrections absent from the fixed-$c = \pi/12$ Cornell ansatz at $R\sqrt{\sigma} \approx 0.6\text{--}1.3$. Note, however, the sign of this offset: a $1.8\%$ *larger* $a\sqrt{\sigma}$ at $\beta = 2.7$ pulls $m/\sqrt{\sigma}$ *downward* rather than upward. Scale setting alone therefore cannot explain the high $2^{++}$ mass—as confirmed independently by the scale-free ratio $m_{2^{++}}/m_{0^{++}} = 1.486(29)$, which also sits $2.3\sigma$ ($+5.0\%$) above Athenodorou & Teper's $1.415(10)$ [7].

4. **Continuum-fit leverage and finite-volume coverage:** Dropping the coarsest point ($\beta = 2.3$, $\sigma a^2 = 0.135$) moves the primary $0^{++}$ continuum extrapolation from $3.775(47)$ to $3.827(72)$ ($0.6\sigma$ above benchmark; and from $3.808(37)$ to $3.891(56)$, $1.8\sigma$, in the combined 86,000-configuration scalar dataset), showing that the central agreement leans partly on the $\beta = 2.3$ anchor. In addition, while all five ensembles satisfy $L\sqrt{\sigma} \ge 3.96$ (ranging from $5.88$ at $\beta = 2.3$ down to $3.96$ at $\beta = 2.7$), where prior $SU(2)$ finite-volume studies [7, Table 17] find finite-volume shifts within statistical uncertainties, we did not perform a fixed-$\beta$ multi-volume scan in the present study.

5. **Mixed-precision validation:** Storing links in FP32 while performing heatbath sampling and all reductions in FP64 was verified directly against pure FP64 on all symmetry and locality checks (Section 2.3) and on matched $\beta = 2.4$ ensembles, agreeing in plaquette, $\sigma a^2$, and $a m_{0^{++}}$ well within $1\sigma$ statistical error.

**Code and data availability:** The CUDA simulation code, analysis scripts, and ensemble datasets are available from the author upon request.


## 7. References

1. K. G. Wilson, *Confinement of quarks*, Phys. Rev. D **10**, 2445 (1974).
2. A. D. Kennedy and B. J. Pendleton, *Improved heatbath method for Monte Carlo calculations in lattice gauge theories*, Phys. Lett. B **156**, 393 (1985).
3. M. Albanese *et al.* (APE Collaboration), *Glueball masses and string tension in lattice QCD*, Phys. Lett. B **192**, 163 (1987).
4. M. Lüscher and U. Wolff, *How to calculate the elastic scattering matrix in two-dimensional quantum field theories by numerical simulation*, Nucl. Phys. B **339**, 222 (1990).
5. M. J. Teper, *Glueball masses and other physical properties of $SU(N)$ gauge theories in $D = 3 + 1$: a review of lattice results for theorists*, arXiv:hep-th/9812187 (1998).
6. B. Lucini, M. Teper, and U. Wenger, *Glueballs and $k$-strings in $SU(N)$ gauge theories: calculations with improved operators*, JHEP **06** (2004) 012, arXiv:hep-lat/0404008.
7. A. Athenodorou and M. Teper, *$SU(N)$ gauge theories in $3+1$ dimensions: glueball spectrum, string tensions and topology*, JHEP **12** (2021) 082, arXiv:2106.00364.
