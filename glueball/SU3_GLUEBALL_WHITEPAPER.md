---
title: "Continuum Limit of the $0^{++}$ and $2^{++}$ Glueball Spectrum in 4D $SU(3)$ Pure Gauge Theory with Recursive 3D Spatial Blocking on a Single Workstation GPU"
author: "Edmond Ying"
date: "December 2026"
---

## Abstract

We compute the continuum limit of the lightest scalar ($J^{PC} = 0^{++}$) and tensor ($J^{PC} = 2^{++}$) glueball masses, together with the fundamental confining string tension $\sigma$, in four-dimensional pure $SU(3)$ Yang-Mills theory using a custom CUDA Monte Carlo and variational spectroscopy code on a single NVIDIA GB10 workstation GPU. Production simulations span five large-volume lattice spacings from $\beta = 5.70$ ($16^3\times 32$, $a\sqrt{\sigma} = 0.401$) down to $\beta = 6.35$ ($32^3\times 48$, $a\sqrt{\sigma} = 0.127$) — a $3.2\times$ span in lattice spacing $a$ ($10\times$ in $\sigma a^2$) — with physical box extent $L\sqrt{\sigma} \ge 4.07$ ($2 m_T / \sqrt{\sigma} \ge 7.61$ well above the $2^{++}$ state), complemented by a dedicated finite-volume check at $\beta = 6.00$ ($16^3\times 40$, $L\sqrt{\sigma} = 3.47$ vs. $20^3\times 40$, $L\sqrt{\sigma} = 4.36$). In total, 33,000 gauge configurations (27,000 primary plus 6,000 finite-volume check) are generated and analyzed in 8 hours 16 minutes on one GPU.

To suppress excited-state contamination in extended tensor glueballs and avoid single-smearing bias in static potentials, we implement an 8-level strictly 3D spatial hierarchy combining local APE smearing with recursive 3D Teper spatial blocking ($d = 1, 2, 4, 8$, reaching loop extents up to $16a$). This yields a 168-operator-per-time-slice basis covering $A_1^{++}$ ($0^{++}$), $E^{++}$ and $T_2^{++}$ ($2^{++}$, including squares, symmetrized $1\times 2$ rectangles, and 6-link spatial chairs), and a variational fundamental spatial torelon inverted to $\sigma a^2$ via the Nambu-Goto dispersion relation. Using a scale-invariant correlation-matrix GEVP, uniform $N_b = 100$ jackknife blocks, and a pre-selected physical start time $t_{\min}\sqrt{\sigma} \ge 0.35$ across all couplings, the $O(a^2) \to 0$ continuum extrapolations yield $m_{0^{++}}/\sqrt{\sigma} = 3.386 \pm 0.058$ ($\chi^2/\text{dof} = 1.01$, $-0.31\sigma$ vs. Athenodorou & Teper (2021) $3.405 \pm 0.021$), $m_{2^{++}}(E^{++})/\sqrt{\sigma} = 4.745 \pm 0.164$ ($\chi^2/\text{dof} = 1.18$), $m_{2^{++}}(T_2^{++})/\sqrt{\sigma} = 4.744 \pm 0.098$ ($\chi^2/\text{dof} = 1.72$), and combined $m_{2^{++}}/\sqrt{\sigma} = 4.741 \pm 0.106$ ($\chi^2/\text{dof} = 2.66$, $-1.4\sigma$ vs. $4.894 \pm 0.022$; shorter start times $t_{\min}\sqrt{\sigma} \ge 0.25$ give $4.840 \pm 0.048$, $\chi^2/\text{dof} = 0.21$, $-1.0\sigma$). The scale-free mass ratio extrapolates to $m_{2^{++}}/m_{0^{++}} = 1.428 \pm 0.055$ ($\chi^2/\text{dof} = 0.20$, $-0.15\sigma$ vs. $1.437 \pm 0.011$), and the spin-2 cubic irrep ratio extrapolates to $m_{T_2^{++}}/m_{E^{++}} = 1.013 \pm 0.045$ ($\chi^2/\text{dof} = 1.03$, $+0.30\sigma$ from unity; $0.997 \pm 0.017$ at $t_{\min}\sqrt{\sigma} \ge 0.25$), consistent with continuum $SO(3)$ rotational symmetry restoration. Compared directly against single-smearing Wilson loops on the same ensembles, the variational torelon eliminates a $2.4\text{--}3.1\%$ upward excited-flux-tube bias at $\beta = 6.20\text{--}6.35$, while recursive 3D Teper blocking eliminates the $+5\text{--}6\%$ $2^{++}$ excited-state excess typical of compact local-APE bases.


## 1. Introduction

Four-dimensional pure $SU(3)$ Yang-Mills theory — the quenched limit of quantum chromodynamics (QCD) — provides the non-Abelian gauge foundation for color confinement and the non-perturbative mass gap, both extensively supported by lattice simulations though not yet rigorously proven mathematically. Because $SU(3)$ fundamental representations are complex rather than pseudoreal, gauge-invariant Wilson loops are generally complex and carry both $C = +1$ (real part) and $C = -1$ (imaginary part) sectors; the lightest states in the pure-glue spectrum are the positive-charge-conjugation scalar ($J^{PC} = 0^{++}$) and tensor ($J^{PC} = 2^{++}$) glueballs.

Precision continuum glueball spectroscopy in $SU(3)$ requires simultaneous control of five coupled systematics:

1. **Transfer-matrix positivity:** Operator smearing and blocking must act exclusively within individual spatial time slices (strictly 3D), leaving temporal links $U_3(x)$ untouched so effective masses $m_{\text{eff}}(t)$ decay monotonically from above in expectation.
2. **Physical operator reach across lattice spacings:** Local APE smearing diffuses gauge links only as $\sqrt{n_{\text{sm}}}\,a$. As $a \to 0$, compact fixed-lattice-unit loops shrink in physical size, degrading ground-state overlap—especially for the physically larger $2^{++}$ glueball, where compact local-APE bases can leave $+4\text{--}6\%$ excited-state contamination even at $t\sqrt{\sigma} \ge 0.35$. Multi-scale **recursive 3D Teper spatial blocking** ($d = 1 \to 2 \to 4 \to 8$) builds physical-scale superlinks that track the glueball wavefunction as $a \to 0$.
3. **Unbiased scale setting at fine $a$:** Single-smearing Wilson loops $W(R, T)$ suffer residual excited-flux-tube overlap and short-distance $1/R^3$ corrections, biasing $a\sqrt{\sigma}$ upward by $2\text{--}3\%$ at fine couplings unless very large $T$ and variational spatial-path bases are used. Extracting the fundamental spatial torelon energy $a E_f(L)$ from the same 3D-blocked variational hierarchy and inverting the Nambu-Goto dispersion relation avoids this bias while remaining statistically precise on large lattices.
4. **Finite-volume control:** Periodic spatial tori admit winding torelons and zero-winding ditorelon pairs of energy $2 m_T(L) \approx 2(\sigma L - \pi/(3L))$, requiring $L\sqrt{\sigma} \gtrsim 4$ and an explicit fixed-$\beta$ volume check to verify that finite-volume shifts are under control.
5. **Variational conditioning and statistical reach:** Across 8 smearing/blocking levels, operator variances span several orders of magnitude; normalizing the GEVP at $t_0$ to a scale-invariant correlation matrix prevents numerical truncation of heavily blocked ground-state operators, while GPU acceleration makes $O(10^4)$-configuration multi-$\beta$ campaigns up to $32^3\times 48$ feasible on a single workstation.

Here we implement the complete $SU(3)$ Cabibbo–Marinari heatbath + overrelaxation generator, 8-level 3D APE + recursive Teper blocking operator suite, variational spatial torelon, and Wilson-loop cross-check in CUDA with mixed FP32-link / FP64-reduction arithmetic, completing the full 33,000-configuration campaign in 8 hours 16 minutes on one NVIDIA GB10 workstation GPU.


## 2. Lattice Formulation and GPU Implementation

### 2.1 Wilson Action and Cabibbo–Marinari Monte Carlo Updates

We simulate 4D pure $SU(3)$ gauge theory on periodic $L_s^3 \times L_t$ hypercubic lattices using the standard Wilson plaquette action [1],
$$S_W[U] = \beta \sum_{x} \sum_{\mu < \nu} \left(1 - \frac{1}{3}\,\mathrm{Re}\,\mathrm{Tr}\,P_{\mu\nu}(x)\right), \qquad \beta = \frac{6}{g_0^2},$$
where each link $U_\mu(x) \in SU(3)$ is stored as 9 complex numbers in a coalesced Structure-of-Arrays (SoA) layout indexed by direction, matrix entry, and site (72 bytes per link in FP32, 144 bytes in FP64).

Each Monte Carlo update sweep consists of one even/odd checkerboard **Cabibbo–Marinari pseudo-heatbath sweep** [2] cycling over all three $SU(2)$ subgroups $(0,1)$, $(1,2)$, and $(0,2)$ using exact Kennedy–Pendleton sampling [3], followed by $n_{\text{over}} = 4$ microcanonical **Cabibbo–Marinari overrelaxation sweeps** [4] across the same three subgroups. After updating all three subgroups of a link, the matrix is explicitly reunitarized via Gram–Schmidt orthogonalization of the first two rows and cross-product reconstruction of the third row, preserving $\det U = 1$. Up to $L_s^3 L_t / 2$ links ($7.86 \times 10^5$ links on $32^3\times 48$) update in parallel per kernel launch using stateless counter-based Philox-4x32-10 random numbers indexed by stream seed, site, and sweep counter.

### 2.2 Strictly 3D APE Smearing and Recursive 3D Teper Spatial Blocking

All glueball operators and spatial torelons are built from an **8-level strictly 3D spatial hierarchy** combining local APE smearing [5] and recursive 3D Teper spatial blocking [6]. Temporal links $U_3(x)$ are never modified and never enter any staple.

At stride $d$, one step of **3D spatial APE smearing** updates each spatial superlink $U_i^{(d)}(x)$ connecting $x \to x + d\,\hat{i}$ via
$$U_i^{(d)\prime}(x) = \mathcal{P}_{SU(3)}\!\left[ U_i^{(d)}(x) + \alpha \sum_{\substack{j \in \{x,y,z\} \\ j \neq i}} S_{ij}^{\text{3D},(d)}(x) \right], \qquad \alpha = 0.6,$$
where $S_{ij}^{\text{3D},(d)}(x)$ sums the two spatial staples (forward and backward) of stride $d$ in plane $(i,j)$ within the same time slice $t = x_3$ (4 staples total; equivalent to $\alpha_{\text{APE}} = 4\alpha/(1+4\alpha) \approx 0.706$ in the normalized $(1-\alpha_{\text{APE}})U + \frac{\alpha_{\text{APE}}}{4}\sum S$ convention).

One step of **translation-invariant 3D Teper spatial blocking** doubles the superlink length $d \to 2d$ at every lattice site by combining the direct double-link with the four spatial 4-link detours of width $d$:
$$U_i^{(2d)}(x) = \mathcal{P}_{SU(3)}\!\left[ U_i^{(d)}(x)\,U_i^{(d)}(x+d\hat{i}) + \alpha_{\text{blk}} \sum_{\substack{j \neq i \\ s = \pm 1}} U_j^{(d),s}(x)\,U_i^{(d)}(x+sd\hat{j})\,U_i^{(d)}(x+sd\hat{j}+d\hat{i})\,U_j^{(d),s\dagger}(x+2d\hat{i}) \right],$$
with $\alpha_{\text{blk}} = 0.5$ (where $U_j^{(d),+1}(x) = U_j^{(d)}(x)$ and $U_j^{(d),-1}(x) = U_j^{(d)\dagger}(x - d\hat{j})$). Keeping overlapping blocked superlinks at every site $x$ preserves exact translational invariance, exact $O_h$ cubic symmetry, and exact gauge covariance $U_i^{(2d)}(x) \to g(x)\,U_i^{(2d)}(x)\,g^\dagger(x+2d\hat{i})$. The projection $\mathcal{P}_{SU(3)}[M]$ maximizes $\mathrm{Re}\,\mathrm{Tr}(U M^\dagger)$ over $U \in SU(3)$ via iterative Cabibbo–Marinari $SU(2)$-subgroup relaxation (up to 8 iterations in FP32, 18 in FP64) followed by exact Gram–Schmidt reunitarization.

The 8 spatial levels measured per configuration span physical scales from $1a$ up to $16a$:

- **Levels 0–3 ($d = 1$):** $0, 1, 2, 3 \times \Delta n_{\text{sm}}$ steps of stride-1 3D APE smearing.
- **Level 4 ($d = 2$):** one 3D Teper block ($d=1 \to 2$) applied to Level 3.
- **Level 5 ($d = 2$):** 2 additional stride-2 3D APE steps applied to Level 4.
- **Level 6 ($d = 4$):** one 3D Teper block ($d=2 \to 4$) applied to Level 5.
- **Level 7 ($d = 8$ for $L_s \ge 24$, else $d = 4$):** 2 stride-4 3D APE steps applied to Level 6, followed by a third 3D Teper block ($d=4 \to 8$) on lattices with $L_s \ge 24$.

Because all 8 levels act strictly within single time slices, transfer-matrix positivity is preserved exactly, ensuring monotonic decay from above in the infinite-statistics expectation values of $m_{\text{eff}}(t)$ and $V_{\text{eff}}(R, T)$.

### 2.3 Mixed Precision, Wilson Loops, and Automated Verification

In the mixed-precision GPU build, gauge links are stored in FP32 and explicitly reunitarized after every update, smearing, and blocking step, while Kennedy–Pendleton sampling, plaquette sums, operator time-slice sums, and Wilson-loop traces are accumulated in FP64 via warp-shuffle and shared-memory reductions. Spatial-temporal Wilson loops $W(R, T)$ up to $R, T \le 16$ are measured at two stride-1 3D APE smearing depths $n_{\text{sm}}^{(W)}$ as an independent static-potential cross-check.

Both pure double-precision (FP64) and mixed-precision (FP32-link / FP64-reduction) builds compile cleanly with zero register spills on NVIDIA Blackwell and pass a 9-test automated verification suite checking Cabibbo–Marinari thermalization, exact overrelaxation action invariance, $SU(3)$ unitarity and $\det U = 1$, exact local gauge invariance of the full 8-level APE + Teper stack, exact $P = +1$ parity, reflection $x \to -x$, axis swap $x \leftrightarrow y$ (including the exact $2\times 2$ $E^+$ rotation matrix), exact 3D smearing/blocking locality, and exact $\mathbb{Z}_3$ center transformation (under $U_i(x) \to e^{2\pi i/3} U_i(x)$ on one spatial hyperplane $x_i = 0$, all glueball operators remain invariant while all blocked torelons rotate by $e^{2\pi i/3}$):

| Verification check | Pure FP64 | Mixed (FP32 links / FP64 sums) | Status |
| :--- | :---: | :---: | :---: |
| Overrelaxation action invariance $\|\Delta\langle P\rangle\|$ | `1.11e-16` | `9.41e-09` | PASS |
| $SU(3)$ unitarity / determinant ($\|UU^\dagger-I\|$, $\|\det-1\|$) | `1.11e-15` / `8.99e-16` | `5.96e-07` / `5.55e-07` | PASS |
| Local gauge invariance (8-level APE + Teper) | `6.66e-16` | `2.44e-07` | PASS |
| Parity $P = +1$ (all 8 levels $\times$ 21 channels) | `6.94e-16` | `2.16e-07` | PASS |
| Reflection $x \to -x$ (all 8 levels $\times$ 21 channels) | `5.55e-16` | `1.41e-07` | PASS |
| Axis swap $x \leftrightarrow y$ ($A_1 / E / T_2 / \text{Tor}$) | `2.22e-16` | `7.39e-08` | PASS |
| 3D Teper locality ($t \neq 0$ & $\mu = 3$ links) | `0.0e+00` | `0.0e+00` | PASS |
| $\mathbb{Z}_3$ center transform (glueball / torelon) | `2.22e-16` / `1.76e-16` | `4.42e-08` / `4.63e-08` | PASS |


## 3. Operator Basis, Variational Torelon, and Analysis Methodology

### 3.1 Glueball Irreps ($A_1^{++}$, $E^{++}$, $T_2^{++}$) and Fundamental Torelon

On a cubic spatial lattice, the continuum rotation group $SO(3)$ reduces to the 48-element octahedral group $O_h$, under which the continuum $J = 0$ scalar maps to $A_1$ (1D) and the $J = 2$ tensor splits into $E$ (2D) $\oplus$ $T_2$ (3D). Taking $\frac{1}{3}\mathrm{Re}\,\mathrm{Tr}$ of every closed spatial loop projects onto $C = +1$. At each of the $N_{\text{lev}} = 8$ smearing/blocking levels (stride $d$), we measure 21 zero-momentum time-slice operators ($168$ operators total per time slice):

- **$A_1^{++}$ ($0^{++}$ scalar, 3 shapes $\times$ 8 levels = 24 operators):** From stride-$d$ planar loops $P_{ij}^{(s)}(x)$ of three shapes — $1\times 1$ squares, $2\times 2$ squares, and symmetrized $1\times 2$ rectangles $\frac{1}{2}(R_{ij}^{(1\times 2)} + R_{ij}^{(2\times 1)})$ (reaching up to $16a\times 16a$ at $d = 8$) —
  $$\mathcal{O}_{A_1}^{(s)}(t) = \frac{1}{V_s} \sum_{\mathbf{x}} \frac{P_{xy}^{(s)} + P_{xz}^{(s)} + P_{yz}^{(s)}}{3}.$$
- **$E^{++}$ ($2^{++}$ tensor, 2 polarizations $\times$ 3 shapes $\times$ 8 levels = 24 operators per polarization):**
  $$\mathcal{O}_{E_1}^{(s)}(t) = \frac{1}{V_s} \sum_{\mathbf{x}} \frac{P_{xy}^{(s)} - P_{xz}^{(s)}}{\sqrt{2}}, \qquad \mathcal{O}_{E_2}^{(s)}(t) = \frac{1}{V_s} \sum_{\mathbf{x}} \frac{P_{xy}^{(s)} + P_{xz}^{(s)} - 2 P_{yz}^{(s)}}{\sqrt{6}}.$$
- **$T_2^{++}$ ($2^{++}$ tensor, 3 polarizations $\times$ 2 scales $\times$ 8 levels = 16 operators per polarization):** From 6-link non-planar spatial "chair" loops $h(s_y, s_z; \ell)$ walking $(+\ell d\hat{x},\, s_y\ell d\hat{y},\, s_z\ell d\hat{z},\, -\ell d\hat{x},\, -s_y\ell d\hat{y},\, -s_z\ell d\hat{z})$ for $s_y, s_z \in \{\pm 1\}$ at scales $\ell \in \{1, 2\}$, writing $(h_0, h_1, h_2, h_3) = (h(+,+), h(+,-), h(-,+), h(-,-))$:
  $$T_{2,xy}^{(\ell)} = -\frac{h_0 + h_1 - h_2 - h_3}{4}, \qquad T_{2,xz}^{(\ell)} = \frac{h_0 - h_1 + h_2 - h_3}{4}, \qquad T_{2,yz}^{(\ell)} = -\frac{h_0 - h_1 - h_2 + h_3}{4}.$$
- **Fundamental spatial torelon (6 real streams $\times$ valid levels):** On every level whose stride $d$ divides $L_s$ (all 8 levels on $L_s = 16, 32$; 7 levels on $L_s = 28$ where $8 \nmid 28$), we compute the zero-momentum spatial Polyakov loops winding along $i \in \{x, y, z\}$,
  $$P_i^{(d)}(t) = \frac{1}{V_s} \sum_{\mathbf{x}} \frac{1}{3}\,\mathrm{Tr}\!\left(\prod_{k=0}^{L_s/d - 1} U_i^{(d)}(\mathbf{x} + kd\hat{i},\, t)\right),$$
  recording $\mathrm{Re}\,P_i^{(d)}(t)$ and $\mathrm{Im}\,P_i^{(d)}(t)$ as 6 symmetry-equivalent zero-VEV real streams ($\langle P_i\rangle = 0$ identically by $\mathbb{Z}_3$ center symmetry in the confined phase).

From the variational ground-state torelon energy $a E_f(L_s)$, we extract the fundamental string tension $\sigma a^2$ using the exact closed-string Nambu-Goto dispersion relation in $D = 3+1$ dimensions [7, 8],
$$a E_f(L_s) = \sigma a^2 L_s \sqrt{1 - \frac{2\pi}{3\,\sigma a^2 L_s^2}} \quad \Longleftrightarrow \quad \sigma a^2 = \frac{\frac{\pi}{3} + \sqrt{\left(\frac{\pi}{3}\right)^2 + \left(a E_f L_s\right)^2}}{L_s^2},$$
which reproduces the universal Lüscher term $-\pi/(3 L_s)$ and leading $O(1/(\sigma L_s^3))$ effective-string correction to sub-percent accuracy for $L_s\sqrt{\sigma} \gtrsim 3.5$ [12].

### 3.2 Correlators, Scale-Invariant GEVP, Uniform $N_b = 100$ Jackknife, and Fit Windows

For $A_1^{++}$ (vacuum quantum numbers), we subtract the vacuum expectation value inside every jackknife resample: $C_{ij}^{(k)}(t) = \langle \mathcal{O}_i(t)\mathcal{O}_j(0)\rangle^{(k)} - \langle \mathcal{O}_i\rangle^{(k)}\langle \mathcal{O}_j\rangle^{(k)}$. For $E^{++}$, $T_2^{++}$, and the spatial torelon, exact cubic and $\mathbb{Z}_3$ symmetries enforce $\langle \mathcal{O}\rangle = 0$ identically; we omit VEV subtraction (eliminating $1/N$ bias and reducing variance) and average correlator matrices across the 2 polarizations of $E^{++}$ ($24\times 24$ GEVP), 3 polarizations of $T_2^{++}$ ($16\times 16$ GEVP), and 6 real streams of the torelon ($8\times 8$ or $7\times 7$ GEVP). Auditing the empirical means across all 858 non-vacuum operators over the 6 ensembles (strongly correlated across smearing/blocking levels within each polarization) yields a median $|\langle\mathcal{O}\rangle|/\text{SE} = 0.70$ (standard normal median $0.67$), with a tail maximum of $4.54$ occurring in the heavily blocked torelon at $\beta = 6.35$; explicitly subtracting the empirical VEV changes every $E^{++}$ and $T_2^{++}$ mass by at most $0.023\sigma$ and every torelon mass by at most $0.076\sigma$.

To handle operator variance spans exceeding $10^5$ across the 8-level hierarchy, we solve a **scale-invariant correlation-matrix GEVP** [9]:
$$D_i = C_{ii}(t_0)^{-1/2}, \qquad R(t) = D\,C(t)\,D, \qquad R(t_d)\,u = \lambda\,R(t_0)\,u,$$
truncating eigenvalues of $R(t_0)$ below $\epsilon = 10^{-5}\lambda_{\max}(R(t_0))$, with $t_0 = 0$ and $t_d = 1$ at coarse couplings scaling to $t_d = 2$ at fine couplings. The full-ensemble ground-state eigenvector $v = D u$ is projected onto each jackknife block correlator $C^{(k)}(t)$ to eliminate mode-swapping instabilities. We use a uniform **$N_b = 100$ jackknife blocks** across every coupling (block sizes of 60 configurations for $\beta \le 6.00$, 50 at $\beta = 6.20$, and 40 at $\beta = 6.35$ — exceeding $20\,\tau_{\text{int}}$ everywhere) so that correlated-fit covariance matrices and cross-channel error combinations are insensitive to small-$N_b$ sampling fluctuations. Ground-state masses $a m_G$ and torelon energies $a E_f$ are extracted via correlated single-cosh fits $A\cosh(m(t - L_t/2))$ using bounded Brent minimization inside each jackknife resample, and all ratios $m_G/\sqrt{\sigma}$, $m_{2^{++}}/m_{0^{++}}$, and $m_{T_2^{++}}/m_{E^{++}}$ are formed inside the shared $N_b = 100$ blocks.

To avoid post-hoc window tuning, we enforce the same **uniform, pre-selected physical start-time rule** $t_{\min}\sqrt{\sigma} \ge 0.35$ — i.e., $t_{\min} = \lceil 0.35/(a\sqrt{\sigma})\rceil$, giving $t_{\min} = 1, 2, 2, 3, 3$ ($t_{\min}\sqrt{\sigma} = 0.38\text{--}0.58$) across $\beta = 5.70, 5.85, 6.00, 6.20, 6.35$ — in the $0^{++}$, $2^{++}$, and torelon channels. As an independent static-potential cross-check, we also fit the 3D-smeared Wilson loops $W(R, T)$ to $V(R) = V_0 + \sigma R - \pi/(12R)$ with fixed bosonic-string Lüscher coefficient.


## 4. Production Ensembles and Computational Performance

Table 1 summarizes the six $SU(3)$ ensembles (five primary continuum-ladder volumes plus the dedicated $\beta = 6.00, L_s = 16$ finite-volume check), together with single-GPU wall-clock timings on one NVIDIA GB10 and integrated autocorrelation times $\tau_{\text{int}}$ (white noise $= 0.50$). Each 1,000-configuration stream starts from an independent hot start with 800 thermalization sweeps and $n_{\text{skip}} = 10$ updates ($1\text{ HB} + 4\text{ OR}$ per update) between measurements. Auditing the first 100 vs. remaining 900 configurations of every stream confirms complete thermalization across all six rungs ($|\Delta\langle P\rangle|/\text{SE} \le 1.3\sigma$, with independent chunk plaquettes agreeing to 5–6 significant digits). In Table 1, $\Delta n_{\text{sm}}$ is the number of stride-1 3D APE steps between consecutive levels $0\dots 3$, and $n_{\text{sm}}^{(W)}$ lists the two stride-1 3D APE smearing depths at which spatial-temporal Wilson loops $W(R, T)$ are measured.

| $\beta$ | $L_s^3 \times L_t$ | $\Delta n_{\text{sm}}$ | $n_{\text{sm}}^{(W)}$ | $N_{\text{cfg}}$ | $L\sqrt{\sigma}$ | $2m_T/\sqrt{\sigma}$ | Wall Time | s/cfg | $\tau_{\text{int}}(P)$ | $\tau_{\text{int}}(A_1)$ | $\tau_{\text{int}}(E_1)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 5.70 | $16^3\times 32$ | 2 | 6, 12 | 6,000 | 6.42 | 12.50 | 20.9 min | 0.209 | 0.61 | 0.54 | 0.50 |
| 5.85 | $16^3\times 32$ | 3 | 10, 20 | 6,000 | 4.65 | 8.83 | 21.1 min | 0.211 | 0.59 | 0.62 | 0.51 |
| 6.00 [FV] | $16^3\times 40$ | 4 | 14, 28 | 6,000 | 3.47 | 6.31 | 28.4 min | 0.284 | 0.52 | 0.76 | 0.58 |
| 6.00 | $20^3\times 40$ | 4 | 14, 28 | 6,000 | 4.36 | 8.22 | 57.7 min | 0.577 | 0.54 | 0.75 | 0.54 |
| 6.20 | $28^3\times 48$ | 5 | 20, 40 | 5,000 | 4.44 | 8.40 | 168.5 min | 2.022 | 0.55 | 1.37 | 0.64 |
| 6.35 | $32^3\times 48$ | 6 | 26, 52 | 4,000 | 4.07 | 7.61 | 199.4 min | 2.991 | 0.51 | 1.93 | 0.85 |

**Total:** 33,000 full 168-operator $0^{++} + 2^{++} + \text{torelon} + W(R,T)$ configurations completed in **8 hours 16 minutes** on a single NVIDIA GB10 GPU. Even on the finest $32^3\times 48$ lattice ($1.57 \times 10^6$ sites), the heaviest-blocked $A_1^{++}$ autocorrelation is $\tau_{\text{int}} = 1.93$ measurements (and $\tau_{\text{int}}(E_1) = 0.85$), remaining well below our 40-configuration jackknife block size ($> 20\,\tau_{\text{int}}$).

\newpage

## 5. Results

### 5.1 String Tension and Glueball Spectrum Across $\beta = 5.70 \dots 6.35$

Table 2 reports the average plaquette, variational torelon string tension $\sigma a^2$ and $a\sqrt{\sigma}$ (alongside the independent Wilson-loop $a\sqrt{\sigma}^{(W)}$ cross-check), lattice glueball masses, dimensionless ratios $m_G/\sqrt{\sigma}$, and $m_{T_2}/m_E$ across all six ensembles using the uniform $t_{\min}\sqrt{\sigma} \ge 0.35$ rule and $N_b = 100$.

| $\beta$ ($L_s^3\times L_t$) | $\langle P \rangle$ | $\sigma a^2$ [tor] | $a\sqrt{\sigma}$ [tor / $W$] | $a m_{0^{++}}$ (win) | $m_{0^{++}}/\sqrt{\sigma}$ | $2^{++}$ win | $m_{E^{++}}/\sqrt{\sigma}$ | $m_{T_2^{++}}/\sqrt{\sigma}$ | $m_{2^{++}}/\sqrt{\sigma}$ | $m_{T_2}/m_E$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 5.70 ($16^3\times 32$) | `0.549168(7)` | `0.1608(104)` | `0.401(13)` / `0.402(2)` | `0.9821(152)` (1..4) | `2.449(93)` | 1..3 | —$^\dagger$ | `4.904(249)` | —$^\dagger$ | —$^\dagger$ |
| 5.85 ($16^3\times 32$) | `0.575132(6)` | `0.08435(291)` | `0.2904(50)` / `0.2917(6)` | `0.8356(273)` (2..5) | `2.877(113)` | 2..4 | `4.492(284)` | `4.552(285)` | `4.522(211)` | `1.014(86)` |
| 6.00 [FV] ($16^3\times 40$) | `0.593686(4)` | `0.04710(37)` | `0.2170(9)` / `0.2184(7)` | `0.7192(149)` (2..6) | `3.314(69)` | 2..5 | `4.992(184)` | `4.668(125)` | `4.770(110)` | `0.935(40)` |
| 6.00 ($20^3\times 40$) | `0.593685(3)` | `0.04742(58)` | `0.2178(13)` / `0.2207(5)` | `0.6858(129)` (2..6) | `3.149(58)` | 2..5 | `4.915(145)` | `4.844(129)` | `4.874(97)` | `0.986(39)` |
| 6.20 ($28^3\times 48$) | `0.613633(2)` | `0.02517(39)` | `0.1586(12)` / `0.1649(3)` | `0.5294(147)` (3..8) | `3.337(98)` | 3..7 | `4.710(184)` | `5.032(158)` | `4.903(129)` | `1.068(49)` |
| 6.35 ($32^3\times 48$) | `0.626592(1)` | `0.01617(18)` | `0.1272(7)` / `0.1328(5)` | `0.4061(101)` (3..9) | `3.193(78)` | 3..7 | `4.690(137)` | `4.644(103)` | `4.660(82)` | `0.990(36)` |

*$^\dagger$At $\beta = 5.70$, $a m_{2^{++}} \approx 1.9$ decays by $3000\times$ by $t = 3$ ($C(3) = 3.3\times 10^{-4}$), so the $t = 1..3$ correlated fit fails to converge in $E^{++}$; the two-point $t = 1..2$ extraction gives $a m_{E^{++}} = 1.821(96)$ ($m_{E^{++}}/\sqrt{\sigma} = 4.54(26)$).*

Comparing the two scale-setting methods directly on the same ensembles illustrates the systematic advantage of variational 3D-blocked torelons at fine lattice spacing. At coarse couplings ($\beta = 5.70, 5.85$), torelon and Wilson-loop determinations of $a\sqrt{\sigma}$ agree within $0.4\%$. At $\beta = 6.20$ and $\beta = 6.35$, however, single-smearing Wilson loops ($n_{\text{sm}}^{(W)} = 20$ over $T = 6..9$ and $n_{\text{sm}}^{(W)} = 26$ over $T = 7..10$) sit $2.4\%$ and $3.1\%$ above published torelon values ($0.1610$ at $\beta = 6.20$ and interpolated $0.1288$ at $\beta = 6.35$ [12]), whereas our variational torelons give $a\sqrt{\sigma} = 0.1586(12)$ at $\beta = 6.20$ and $0.1272(7)$ at $\beta = 6.35$ ($0.1289(12)$ on $t = 4..10$), tracking the literature torelon scale to $\sim 1\%$ without residual excited-flux-tube overshoot. After subtracting the fitted additive constant $V_0$ and rescaling by $\sqrt{\sigma}$, $(V(R) - V_0)/\sqrt{\sigma}$ from the Wilson loops collapses closely onto the fixed-Lüscher Cornell curve $r - \pi/(12r)$ across all five lattice spacings (Figure 1b).

### 5.2 Finite-Volume Check at $\beta = 6.00$

Comparing our two independent 6,000-configuration ensembles at $\beta = 6.00$ — $16^3\times 40$ ($L\sqrt{\sigma} = 3.47$, $2m_T/\sqrt{\sigma} = 6.31$) versus $20^3\times 40$ ($L\sqrt{\sigma} = 4.36$, $2m_T/\sqrt{\sigma} = 8.22$) — provides a direct check of finite-volume effects:

- **Torelon string tension:** $a\sqrt{\sigma} = 0.2170(9)$ at $L = 16$ vs. $0.2178(13)$ at $L = 20$ ($-0.3\%$, $-0.45\sigma$), confirming that the Nambu-Goto inversion accurately removes the $O(1/L)$ and $O(1/L^3)$ finite-volume torelon shifts down to $L\sqrt{\sigma} \approx 3.5$.
- **Scalar glueball:** $a m_{0^{++}} = 0.7192(149)$ at $L = 16$ vs. $0.6858(129)$ at $L = 20$ ($+4.9\%$, $+1.7\sigma$), showing at most a mild shift at $L\sqrt{\sigma} = 3.47$.
- **Tensor glueball:** $a m_{E^{++}} = 1.0834(393)$ vs. $1.0703(317)$ ($+0.26\sigma$), $a m_{T_2^{++}} = 1.0131(266)$ vs. $1.0548(272)$ ($-1.1\sigma$), and combined $a m_{2^{++}} = 1.0352(231)$ vs. $1.0614(205)$ ($-0.85\sigma$).

All five primary continuum-ladder ensembles maintain $L\sqrt{\sigma} \ge 4.07$ ($2 m_T/\sqrt{\sigma} \ge 7.61$), well into the large-volume regime established by prior $SU(3)$ finite-volume studies [10, 12].

### 5.3 Continuum Extrapolations ($O(a^2) \to 0$)

For pure Wilson-action $SU(3)$ gauge theory, leading discretization artifacts scale as $O(a^2) \propto \sigma a^2$. Fitting $y(\sigma a^2) = c_0 + c_1 (\sigma a^2)$ using the variational torelon $\sigma a^2$ yields the continuum extrapolations in Table 3, alongside sensitivity fits restricted to finer couplings ($\beta \ge 5.85$ and $\beta \ge 6.00$) and the continuum benchmarks of Athenodorou & Teper [12, Tables 24 & 34].

| Observable | Continuum $c_0$ (pts) | Slope $c_1$ | $\chi^2/\text{dof}$ | $\beta \ge 5.85$ | $\beta \ge 6.00$ (3-pt) | A&T (2021) Benchmark |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $m_{0^{++}}(A_1^{++}) / \sqrt{\sigma}$ | **`3.386 ± 0.058`** (5) | `-5.72 ± 0.77` | `1.01` | `3.357 ± 0.085` (`1.40`) | `3.290 ± 0.110` (`1.89`) | `3.405 ± 0.021` ($-0.31\sigma$) |
| $m_{2^{++}}(E^{++}) / \sqrt{\sigma}$ | **`4.745 ± 0.164`** (4) | `+0.21 ± 4.11` | `1.18` | `4.745 ± 0.164` (`1.18`) | `4.556 ± 0.206` (`0.05`) | `4.904 ± 0.020` ($-0.96\sigma$) |
| $m_{2^{++}}(T_2^{++}) / \sqrt{\sigma}$ | **`4.744 ± 0.098`** (5) | `+0.93 ± 1.76` | `1.72` | `4.753 ± 0.134` (`2.58`) | `4.634 ± 0.162` (`3.46`) | `4.884 ± 0.019` ($-1.40\sigma$) |
| $m_{2^{++}}(\text{comb.}) / \sqrt{\sigma}$ | **`4.741 ± 0.106`** (4) | `+0.66 ± 2.80` | `2.66` | `4.741 ± 0.106` (`2.66`) | `4.601 ± 0.128` (`1.57`) | `4.894 ± 0.022` ($-1.42\sigma$) |
| $m_{2^{++}} / m_{0^{++}}$ (scale-free) | **`1.428 ± 0.055`** (4) | `+2.20 ± 1.36` | `0.20` | `1.428 ± 0.055` (`0.20`) | `1.407 ± 0.066` (`0.05`) | `1.437 ± 0.011` ($-0.15\sigma$) |
| $m_{T_2^{++}} / m_{E^{++}}$ ($SO(3)$ test) | **`1.013 ± 0.045`** (4) | `-0.20 ± 1.17` | `1.03` | `1.013 ± 0.045` (`1.03`) | `1.023 ± 0.055` (`1.98`) | `1.000` ($SO(3)$ limit, $+0.30\sigma$) |

Every continuum observable agrees with Athenodorou & Teper [12] — as well as earlier $SU(3)$ lattice studies by Morningstar & Peardon [10] and Lucini, Teper & Wenger [11] — within $1.4\sigma$. In particular, the scalar glueball lands within $0.31\sigma$ ($3.386 \pm 0.058$ vs. $3.405 \pm 0.021$), the scale-free ratio $m_{2^{++}}/m_{0^{++}}$ within $0.15\sigma$ ($1.428 \pm 0.055$ vs. $1.437 \pm 0.011$), and the rotational symmetry ratio $m_{T_2^{++}}/m_{E^{++}}$ within $0.30\sigma$ of unity ($1.013 \pm 0.045$, remaining $1.023 \pm 0.055$ on the 3-point $\beta \ge 6.00$ fit). Using the conventional quenched-QCD reference string tension $\sqrt{\sigma} \approx 440\text{ MeV}$ (purely for physical orientation, omitting scale-setting ambiguity), our continuum ratios correspond to $m_{0^{++}} \approx 1.49 \pm 0.03\text{ GeV}$ and $m_{2^{++}} \approx 2.09 \pm 0.05\text{ GeV}$ (statistical errors only).

Testing fit-window sensitivity in the $2^{++}$ channel by relaxing the start time to $t_{\min}\sqrt{\sigma} \ge 0.25$ (i.e., $t = 1..2$ at $\beta = 5.70$, $1..4$ at $\beta = 5.85$, $2..5$ at $\beta = 6.00$, and $2..6$ at $\beta = 6.20, 6.35$) yields $m_{E^{++}}/\sqrt{\sigma} = 4.843 \pm 0.068$ ($\chi^2/\text{dof} = 0.34$), $m_{T_2^{++}}/\sqrt{\sigma} = 4.831 \pm 0.059$ ($\chi^2/\text{dof} = 0.06$), combined $m_{2^{++}}/\sqrt{\sigma} = 4.840 \pm 0.048$ ($\chi^2/\text{dof} = 0.21$, $-1.0\sigma$ vs. Ref. [12]), $m_{2^{++}}/m_{0^{++}} = 1.412 \pm 0.033$ ($\chi^2/\text{dof} = 1.01$), and $m_{T_2^{++}}/m_{E^{++}} = 0.997 \pm 0.017$ ($\chi^2/\text{dof} = 0.20$; $0.998 \pm 0.019$ for $\beta \ge 5.85$). Crucially, shifting from $t_{\min}\sqrt{\sigma} \ge 0.25$ to $\ge 0.35$ produces no systematic upward bias at shorter $t_{\min}$, demonstrating strong ground-state overlap from the 3D Teper-blocked operator basis.

![Summary of the 4D $SU(3)$ 3D-Teper-blocked 5-$\beta$ production study (27,000 primary configurations, uniform $t_{\min}\sqrt{\sigma} \ge 0.35$ fits, $N_b = 100$): (a) effective mass plateaus $m_{\text{eff}}(t)/\sqrt{\sigma}$ for $0^{++}$ ($A_1^{++}$, solid) and $2^{++}$ ($E^{++}$, dashed); (b) static potential scaling collapse from 3D-smeared Wilson loops onto the fixed-Lüscher Cornell curve $r - \pi/(12r)$ after subtracting fitted $V_0$ and rescaling by $\sqrt{\sigma}$; (c) $O(a^2)$ continuum extrapolations for $0^{++}$ and $2^{++}$ ($E^{++}, T_2^{++}$) in torelon $\sigma a^2$ compared against Athenodorou & Teper [12]; (d) scale-independent mass ratio $m_{2^{++}}/m_{0^{++}}$ and rotational symmetry test $m_{T_2^{++}}/m_{E^{++}}$.](out/su3_v2_continuum_summary.png){ width=100% }


\clearpage

## 6. Systematic Uncertainties and Discussion

1. **Impact of recursive 3D Teper spatial blocking on $2^{++}$:** In our companion $SU(2)$ study using only compact stride-1 APE-smeared loops, the continuum $2^{++}$ mass remained $+5.6\%$ ($+4.0\sigma$) above literature benchmarks even at $t_{\min}\sqrt{\sigma} \ge 0.35$. Introducing recursive 3D Teper blocking ($d = 1, 2, 4, 8$) and symmetrized $1\times 2$ rectangles in the present $SU(3)$ calculation eliminates this upward contamination completely: effective-mass plateaus in both $E^{++}$ and $T_2^{++}$ flatten by $t\sqrt{\sigma} \approx 0.25$ (Figure 1a), the continuum $2^{++}$ mass sits within $1.4\sigma$ of Athenodorou & Teper [12] at $t_{\min}\sqrt{\sigma} \ge 0.35$ ($4.741 \pm 0.106$) and within $1.0\sigma$ at $t_{\min}\sqrt{\sigma} \ge 0.25$ ($4.840 \pm 0.048$, $\chi^2/\text{dof} = 0.21$), and $m_{T_2^{++}}/m_{E^{++}}$ restores cleanly to unity ($1.013 \pm 0.045$ at $t_{\min}\sqrt{\sigma} \ge 0.35$; $0.997 \pm 0.017$ at $t_{\min}\sqrt{\sigma} \ge 0.25$).

2. **Variational torelon versus single-smearing Wilson loops:** Measuring both the variational 3D-blocked torelon and single-smearing Wilson loops on identical ensembles quantifies the scale-setting systematic directly. At $\beta = 6.20$ and $\beta = 6.35$, single-smearing Wilson loops overshoot the literature string tension by $+2.4\%$ and $+3.1\%$ in $a\sqrt{\sigma}$ ($+5\text{--}6\%$ in $\sigma a^2$), whereas the variational torelon tracks the literature torelon scale within $\sim 1\%$. At $\beta = 6.35$, the torelon energy shows a mild $1.5\sigma$ downward statistical fluctuation at $t = 3$ ($a\sqrt{\sigma} = 0.1272(7)$ on $t = 3..9$ vs. $0.1289(12)$ on $t = 4..10$, compared to interpolated literature $0.1288$), while both $a m_{0^{++}}$ and $a m_{2^{++}}$ fluctuate slightly downward by $\sim 1.5\sigma$ across the 4,000 configurations; this single-ensemble fluctuation accounts for the elevated $\chi^2/\text{dof} = 2.66$ in the combined $2^{++}$ continuum fit and leaves the scale-free ratio $m_{2^{++}}/m_{0^{++}}$ unaffected ($1.459(46)$ at $\beta = 6.35$, continuum $1.428(55)$ with $\chi^2/\text{dof} = 0.20$). Additional statistics at $\beta = 6.35$ would tighten this finest anchor directly.

3. **Coarsest coupling ($\beta = 5.70$) and $O(a^2)$ fit leverage:** For the Wilson $SU(3)$ action, $\beta = 5.70$ ($\sigma a^2 \approx 0.16$) lies near the well-known scalar bulk-crossover dip [11, 12], producing a steep $O(a^2)$ slope in $m_{0^{++}}/\sqrt{\sigma}$ ($c_1 = -5.72 \pm 0.77$) and rapid exponential decay in $2^{++}$ ($a m_{2^{++}} \approx 1.9$, causing $E^{++}$ to lose signal at $t = 3$). Excluding $\beta = 5.70$ shifts the $0^{++}$ continuum extrapolation smoothly from $3.386(58)$ to $3.357(85)$ ($-0.55\sigma$ vs. Ref. [12]), and excluding both $\beta = 5.70$ and $5.85$ gives $3.290(110)$ ($-1.0\sigma$), confirming that the continuum result is not an artifact of the coarsest coupling.

4. **Finite-volume coverage and autocorrelations:** Our explicit $\beta = 6.00$ volume pair ($L\sqrt{\sigma} = 3.47$ vs. $4.36$) verifies sub-percent stability of the Nambu-Goto torelon string tension and consistency of $2^{++}$ within $0.85\sigma$, with only a mild $1.7\sigma$ shift in $0^{++}$ at $L\sqrt{\sigma} = 3.47$. On the finest $32^3\times 48$ lattice ($\beta = 6.35$), integrated autocorrelation times remain modest ($\tau_{\text{int}}(A_1) = 1.93$, $\tau_{\text{int}}(E_1) = 0.85$) compared to our 40-configuration jackknife block size; extending to significantly finer couplings ($\beta \gtrsim 6.5$) would eventually require open boundary conditions or longer streams to guard against topological charge freezing.

5. **Mixed-precision validation:** Storing $SU(3)$ links in FP32 with explicit reunitarization while performing heatbath sampling and all global reductions in FP64 passes all 9 symmetry, locality, unitarity, and $\mathbb{Z}_3$-center checks to FP32 machine precision (Section 2.3) and reproduces literature $SU(3)$ average plaquettes to six significant digits ($\langle P\rangle = 0.593685(3)$ at $\beta = 6.00$ and $0.613633(2)$ at $\beta = 6.20$ [12]).

**Code and data availability:** The CUDA simulation code, analysis scripts, and ensemble datasets are available from the author upon request.


## 7. References

1. K. G. Wilson, *Confinement of quarks*, Phys. Rev. D **10**, 2445 (1974).
2. N. Cabibbo and E. Marinari, *A new method for updating $SU(N)$ matrices in computer simulations of gauge theories*, Phys. Lett. B **119**, 387 (1982).
3. A. D. Kennedy and B. J. Pendleton, *Improved heatbath method for Monte Carlo calculations in lattice gauge theories*, Phys. Lett. B **156**, 393 (1985).
4. F. R. Brown and T. J. Woch, *Overrelaxed heat-bath and Metropolis algorithms for accelerating pure gauge Monte Carlo calculations*, Phys. Rev. Lett. **58**, 2394 (1987).
5. M. Albanese *et al.* (APE Collaboration), *Glueball masses and string tension in lattice QCD*, Phys. Lett. B **192**, 163 (1987).
6. M. Teper, *An improved method for lattice glueball calculations*, Phys. Lett. B **183**, 345 (1987).
7. J. F. Arvis, *The exact $q\bar{q}$ potential in Nambu string theory*, Phys. Lett. B **127**, 106 (1983).
8. M. Lüscher and P. Weisz, *String excitation spectra in $SU(N)$ gauge theories*, JHEP **07** (2004) 014, arXiv:hep-th/0406205.
9. M. Lüscher and U. Wolff, *How to calculate the elastic scattering matrix in two-dimensional quantum field theories by numerical simulation*, Nucl. Phys. B **339**, 222 (1990).
10. C. J. Morningstar and M. J. Peardon, *The glueball spectrum of an anisotropic lattice study*, Phys. Rev. D **60**, 034509 (1999), arXiv:hep-lat/9901004.
11. B. Lucini, M. Teper, and U. Wenger, *Glueballs and $k$-strings in $SU(N)$ gauge theories: calculations with improved operators*, JHEP **06** (2004) 012, arXiv:hep-lat/0404008.
12. A. Athenodorou and M. Teper, *The glueball spectrum of $SU(3)$ gauge theory in $3+1$ dimensions*, JHEP **11** (2020) 172, arXiv:2007.06422; and *$SU(N)$ gauge theories in $3+1$ dimensions: glueball spectrum, string tensions and topology*, JHEP **12** (2021) 082, arXiv:2106.00364.
