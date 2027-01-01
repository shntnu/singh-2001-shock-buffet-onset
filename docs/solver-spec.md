# Solver Specification & Phase 1–2 Plan — Singh (2001) Reproduction

**Target paper:** J. P. Singh (2001), *"Estimation of shock-induced buffet onset"*, *Acta Mechanica* **151**(3–4), 245–253 ([`paper/singh-2001-shock-buffet-onset.pdf`](../paper/singh-2001-shock-buffet-onset.pdf)).  
**Target metrics:** [`docs/repro-targets.md`](repro-targets.md).

This document records the Phase 0 literature lock-in from Singh (1995) [11], Singh (1996) [12], Singh (1999) [13], Jameson (1985), Martinelli, Jameson & Grasso (1986), Martinelli & Jameson (1988) (journal/conference formulation of Martinelli 1987 [9]), Swanson & Turkel (1987), Radespiel, Rossow & Swanson (1990), Swanson & Radespiel (1991), Thomas & Salas (1986), and Edwards (1993) [3], resolves the unspecified numerical details, and defines the Phase 1–2 implementation and validation plan.

> **Implementation & Phase 1–4 Resolution Note:** All subsystems specified below are implemented in [`grids/`](../grids/) and [`src/`](../src/). Five operational details resolved during Phases 1–4 are documented in the phase reports and exposed as runtime flags in [`src/config.hpp`](../src/config.hpp):
> 1. **2D Martinelli-scaled IRS threshold (`cfl_star = 2.5` default vs. 1D `4.0`):** Calibrated via 2D Fourier/multigrid eigenvalue analysis in [`docs/phase1-verification.md`](phase1-verification.md) §3.1 (`CFL = 5.0`, `CFL/CFL* = 2.0`, `coarse_eps0 = 0.20`).
> 2. **Wake-cut & dual-time $\eta$-face parabolic timestep bound:** Added in [`docs/phase2-validation.md`](phase2-validation.md) §2.2 (and extended across interior $\eta$-faces when `dual_time_dt > 0` in [`src/smoother.cpp`](../src/smoother.cpp)) so parabolic $\Delta\tau_{i,j}$ bounds face-averaged $\mu_t$ across Degani-Schiff cutoffs and the wake cut without altering spatial residuals or Phase 1–3 steady trajectories.
> 3. **Phase 3–4 buffet-onset protocol (`bl_cwk = 0.25`, coarse-only relative limiter `--mg_rel_guard_fine false`, and `--bl_peak_interp` toggle):** Documented in [`docs/phase3-buffet-reproduction.md`](phase3-buffet-reproduction.md) §2 (`C_wk = 1.0` suppresses shock buffet in both pseudo-time and physical URANS; scoping `mg_max_rel_change` strictly to coarse/prolongation updates leaves fine-grid RK5 updates 100% unclipped while unconditionally counting hard thermodynamic failures toward divergence detection).
> 4. **NAL/DLR convective-only coarse FAS & Baldwin-Lomax lag/relaxation diagnostics (`WP3`):** `--mg_coarse_viscous false` (retaining parabolic coarse $\Delta\tau_{2h}$ scaling), `--bl_update_every K`, `--bl_relax omega`, and `--bl_freeze_after_wu` preserve exact steady fixed points while enabling 4-level W-cycle stability and $\mu_t$-damping mechanism audits ([`docs/phase3-buffet-reproduction.md`](phase3-buffet-reproduction.md) §2.4).
> 5. **BDF2 point-implicit physical dual-time URANS (`WP4.2`, Jameson 1991 / Melson–Sanetrik–Atkins 1993):** `--dual_time_dt` ($\Delta t^{\ast} = \Delta t\,U_\infty/c$), `--physical_steps`, `--inner_cycles`, and `--inner_res_tol` solve $\mathbf{R}(\mathbf{W}^{n+1}) + \frac{\Omega}{\Delta t^{\ast}}(c_{\text{bdf}}\mathbf{W}^{n+1} + \mathbf S_{\text{bdf}}) = \mathbf{0}$ (BDF1 startup $c_{\text{bdf}}=1$, BDF2 $c_{\text{bdf}}=3/2$) with exact FAS coarse-grid telescoping, stage-2-bounded dual-time IRS scaling, volume-weighted $L_2(\Omega)$ dual-residual monitoring, and backward-compatible `SGHBDF02` restart trailers.
> 6. **Post-Phase-4 Archival Supplement & Crosswalk ([`paper/supplement/`](../paper/supplement/README.md), `WP5`):** Subsequent recovery of J. P. Singh's original NAL Fortran 77 solver (`cod1.f`) and `321×65` NACA 0012 mesh (`c7.inp`, `256` airfoil + `64` wake cells, sharp TE, $\Delta y_w \approx 10^{-5}c, R_{\text{far}} \approx 15c$) is cataloged in [`recovered-details.md`](../paper/supplement/recovered-details.md) and [`repo-crosswalk.csv`](../paper/supplement/repo-crosswalk.csv) and ablated in [`docs/phase3-buffet-reproduction.md`](phase3-buffet-reproduction.md) §4.3 without altering the clean-room C++20 implementation in [`src/`](../src/).

---

## 0. Provenance Summary: Verified vs. Standard vs. Sensitivity Knobs

Singh's solver was developed in the Flosolver Unit (CTFD Division, NAL Bangalore) under the **NAL–DLR (Göttingen) collaboration** (Singh 1995, p. 904), directly following Jameson et al. (1981, 1984, 1985), Martinelli (1986, 1987, 1988), Swanson & Turkel (1987), Kroll & Jain (1987), Radespiel et al. (1990), and Swanson & Radespiel (1991).

| Subsystem | Directly Verified in Singh [11, 13, 2001] | Verified from Martinelli / Swanson / Radespiel / Thomas & Salas Primary Papers | Phase 2 Sensitivity Knob |
| :--- | :--- | :--- | :--- |
| **Governing equations** | Full 2D compressible RANS, cell-centered FV; Sutherland's law; Stokes' hypothesis; $+Q_v$ sign convention (Singh 1995 §5.1/5.4, 1999 §2/5) | $Pr = 0.72$, $Pr_t = 0.90$, $\gamma = 1.4$, $T_\infty = 288.15\text{ K}$ ($S/T_\infty = 0.3831$); auxiliary dual-cell trapezoidal Green-Gauss viscous gradients with simple 4-cell vertex averaging (Martinelli et al. 1986 §3a; Swanson & Radespiel 1991 Fig. 1a & Eqs. 2a–b) | Thin-layer vs. full NS check (diagnostic only; default full NS) |
| **Nondimensionalization & "Local Pressure"** | $\rho_\infty = 1$, $T_\infty = 1$, $\lvert U_\infty \rvert = 1 \Rightarrow p^{\ast} = p/(\rho_\infty U_\infty^2)$, $p_\infty^{\ast} = 1/(\gamma M_\infty^2)$ (Singh 1999 §9; verified against all 8 plots in Singh 2001) | $C_p = 2(p^{\ast} - 1/(\gamma M_\infty^2))$ | None (locked down) |
| **Grid ($321 \times 65$ C-grid)** | 320 $\xi$-cells (128 wake + 192 airfoil = 64 + 96 + 96 + 64), 64 $\eta$-cells; $R_{\text{far}} \in [12, 18]c$; $y_1 \in [10^{-6}, 10^{-5}]c$ (Singh 1995 §5.8, 1999 §10 citing Singh 1996 [12]) | Exact $320\times 64$ cell / 193 airfoil-node C-grid confirmed by Martinelli & Jameson (1988 §7A: $y_1 = 4\times 10^{-6}c$, $R_{\text{far}} = 20c$) and Radespiel et al. (1990 p. 1470: $321\times 65$, $y_1 = 10^{-5}c$); closed sharp TE ($a_4 = -0.1036$) | $y_1 \in \{10^{-6}, 5\times 10^{-6}, 10^{-5}\}c$; $R_{\text{far}} \in \{12, 15, 18\}c$; TE closure ($-0.1036$ vs. NASA TMR scaled); streamwise clustering |
| **JST dissipation & Martinelli scaling** | $k^{(2)} = 0.5$, $k^{(4)} = 1/32$ fixed across all $M_\infty$; $\Lambda_\xi = \phi_\xi \lambda_\xi$, $\phi_\xi = 1 + (\lambda_\eta/\lambda_\xi)^\sigma$ with $\sigma = 0.5$; 2-point pressure sensor $\max(\nu_i, \nu_{i+1})$ (Singh 1995 §5.3, 1999 §§4, 10) | Strictly dissipative boundary stencils **(A1)** (far-field) and **(B1)** (solid wall, plus **(B3)** option), wake-cut continuation, and Eq. (15) cell-centered 4th-diff form (Swanson & Turkel 1987 §§III–IV); 4-point pressure sensor & $\sigma = 2/3$ variant (Martinelli & Jameson 1988; Swanson & Radespiel 1991); $\rho H$ energy dissipation (Jameson 1985) | Wall stencil (`B1` vs. `B3`); 4th-diff form (Eq. 7 vs. Eq. 15); 2-pt vs. 4-pt sensor; $\sigma \in \{0.5, 2/3\}$; $\rho H$ vs. $\rho E$; $k^{(4)} \in \{1/64, 1/32\}$ |
| **5-stage hybrid RK & local $\Delta t$** | $\alpha = (1/4, 1/6, 3/8, 1/2, 1)$; viscous fluxes stage 1 only; JST stages 1, 3, 5 with $\beta = 0.56, \gamma = 0.44$ (Singh 1995 §5.4, 1999 §5, 2001 §2) | Exact stability limits $\mathrm{CFL}^{\ast} = 4.0$ (imaginary), $\approx 9.0$ (real) (Martinelli & Jameson 1988 Fig. 5.1; Radespiel et al. 1990 p. 1468; Swanson & Radespiel 1991 Eqs. 24–26); convective + viscous local $\Delta t$ ($C_v = 4$) | None for steady state; CFL $\in [3.5, 6.5]$ for Phase 3 |
| **Variable-coefficient IRS** | ${}(1 - \epsilon_\xi \delta_{\xi\xi})(1 - \epsilon_\eta \delta_{\eta\eta}) \bar{R} = R$, exact Martinelli formula; $\mathrm{CFL}/\mathrm{CFL}^{\ast} \in [0.8, 1.6]$, $\mathrm{CFL} \in [3.5, 6.5]$ (max $7.5$) (Singh 1995 §5.5, 1999 §6) | Smooths the **scaled RK stage increment** $R^{(m)} = \alpha_m \frac{\Delta t}{\Omega}(Q - D)$ (Swanson & Radespiel 1991 Eqs. 27–29; Radespiel et al. 1990 Eqs. 17–18); $\mathrm{CFL}^{\ast} = 4.0$; Thomas tridiagonal solver | None for steady state |
| **Boundary conditions** | Adiabatic no-slip wall, $p_0 = p_1, \rho_0 = \rho_1, u_0 = -u_1, v_0 = -v_1$; far-field 1D normal Riemann invariants per Kroll & Jain (1987); **no vortex correction mentioned** (Singh 1995 §5.6, 1999 §7) | Seamless wake-cut ghost-cell copy; exact **Thomas & Salas (1986 Eqs. 16a–c)** compressible point-vortex BC, proven (Fig. 3) to shift supercritical NACA 0012 $C_L$ by **~7% at $R_{\text{far}} = 15c$** when omitted | **High priority:** far-field point-vortex BC `off` (literal Singh) vs. `on` |
| **Multigrid & Work Units** | 3–4 level FAS V/W-cycle; volume-weighted state restriction; residual summation; bilinear prolongation smoothed by IRS; $\mu_t$ fine-grid-only averaged to coarse grids; 20–50 cycles steady, 200 cycles $\leftrightarrow$ 2000 WU (Singh 1995 §5.7, 1999 §8, 2001 §4) | Fixed W-cycle + FMG startup; prolongation smoothed by factored IRS with **constant $\epsilon_\xi = \epsilon_\eta = 0.2$** (Swanson & Radespiel 1991 p. 700; Radespiel et al. 1990 Eq. 43); 2 coarse-grid steps give 31–40 cycle steady convergence on $321\times 65$ (Radespiel et al. 1990 Table 1); fixed 2nd-diff coarse dissipation option | Cycle type (V vs. W), coarse sweeps (1 vs. 2), coarse dissipation mode (verify steady invariance in Phase 2; monitor Phase 3 onset sensitivity) |
| **Baldwin-Lomax model** | Supported forced transition $x_{\text{tr}}$ on earlier cases; noted Klebanoff intermittency parameter tuning for skin friction (Singh 1995 Table 2, 1999 §10.1); no trip stated in Singh (2001) | Standard BL (1978) constants ($\kappa=0.4, A^+=26, K=0.0168, C_{cp}=1.6, C_{\text{kleb}}=0.3, C_{wk}=0.25$); **Swanson & Radespiel (1991 pp. 700–701) two fixes:** (1) $\tau_w \to \tau_{\max}$ in Van Driest $y^+$, (2) $C_{wk} = 0.25 \to 1.0$ to prevent transonic shock motion; Degani-Schiff first-peak $F_{\max}$ search; wake $D=1$ | **High priority:** `bl_tau_mode` (`tau_max` vs. `tau_wall`), **$C_{wk}$ (`0.25` vs. `1.0`)**, transition (`fully_turbulent`, `bl_natural`, `forced`), $C_{\text{kleb}}$, Degani-Schiff vs. global $F_{\max}$, wake centerline treatment |

*(Note: At Phase 0 lock-in, all Martinelli/Swanson/Radespiel/Thomas-Salas/Edwards discretization details were verified directly from the primary AIAA papers while Singh 1996 [12] remained unretrieved; see [`paper/supplement/recovered-details.md`](../paper/supplement/recovered-details.md) for the exact NAL archive parameters subsequently recovered after Phase 4.)*

---

## 1. $321 \times 65$ Algebraic C-Grid & NACA 0012 Geometry

### 1.1 Exact Topology & Multigrid Divisibility
Verified directly from Singh (1995, §5.8, p. 902), who reports using a **$321 \times 65$ C-grid with 128 points in the wake**, and confirmed identically by **Martinelli & Jameson (1988, §7A, p. 5)** ($320 \times 64$ cells with **193 points on the airfoil** = 192 airfoil cells + 128 wake cells) and **Radespiel et al. (1990, p. 1470)** ($321 \times 65$ C-grid):

- **Nodes:** $N_i = 321$ ($\xi$-nodes $i = 0, \dots, 320$), $N_j = 65$ ($\eta$-nodes $j = 0, \dots, 64$).
- **Cells:** $N_\xi = 320$ ($\xi$-cells $i = 0, \dots, 319$), $N_\eta = 64$ ($\eta$-cells $j = 0, \dots, 63$).
- **Segment partition along $\xi$ (counter-clockwise from lower wake outflow $\to$ lower surface $\to$ LE $\to$ upper surface $\to$ upper wake outflow):**
  - Lower wake cut: **64 cells**, $i \in [0, 63]$ (nodes $0 \dots 64$, with node $64$ at the trailing edge).
  - Lower airfoil surface (TE $\to$ LE): **96 cells**, $i \in [64, 159]$ (nodes $64 \dots 160$, with node $160$ at the leading edge).
  - Upper airfoil surface (LE $\to$ TE): **96 cells**, $i \in [160, 255]$ (nodes $160 \dots 256$, with node $256$ at the trailing edge).
  - Upper wake cut: **64 cells**, $i \in [256, 319]$ (nodes $256 \dots 320$).
- **Wake-cut pairing:** For every wake index $i \in [0, 63]$, node ${}(i, 0)$ coincides geometrically with node ${}(320 - i, 0)$, and lower-wake cell ${}(i, 0)$ shares its $j=0$ face with upper-wake cell ${}(319 - i, 0)$.
- **Exact 4-level multigrid alignment:** Because $64 = 2 \times 32$, $96 = 3 \times 32$, and $N_\eta = 64 = 2 \times 32$, every segment cell count is divisible by $2^5 = 32$. Coarsening by 2 in each direction preserves exact LE, TE, and wake-cut boundaries across all 4 levels:

| Level | Nodes | Cells ($N_\xi \times N_\eta$) | Wake (each side) | Airfoil (each side) |
| :---: | :---: | :---: | :---: | :---: |
| 0 (Fine) | $321 \times 65$ | $320 \times 64$ | 64 | 96 |
| 1 | $161 \times 33$ | $160 \times 32$ | 32 | 48 |
| 2 | $81 \times 17$ | $80 \times 16$ | 16 | 24 |
| 3 (Coarsest) | $41 \times 9$ | $40 \times 8$ | 8 | 12 |

### 1.2 NACA 0012 Airfoil Geometry & Trailing-Edge Closure
A single-block C-grid with matched wake-cut cells requires a **closed sharp trailing edge** ($y(1) = 0$). Two standard CFD definitions exist and differ subtly in maximum thickness and TE boat-tail angle:

1. **Modified $x^4$ closed TE (default baseline):**

$$
y(x) = \pm 0.6 \left( 0.2969\sqrt{x} - 0.1260 x - 0.3516 x^2 + 0.2843 x^3 - 0.1036 x^4 \right), \qquad x \in [0, 1]
$$

   Gives $y(1) = 0$ exactly, $\mathop{(t/c)}\nolimits_{\max} = 0.120014$ at $x/c = 0.2995$. This was the standard 1980s–1990s C-grid definition in Jameson/Martinelli/DLR codes.
2. **NASA TMR scaled closed TE (Phase 2 sensitivity test):**
   Evaluate the original $-0.1015$ polynomial on $x' = s_0 x$ with $s_0 = 1.008930411365$ and divide $y$ by $s_0$. Gives $y(1) = 0$ exactly, $\mathop{(t/c)}\nolimits_{\max} = 0.118972$ at $x/c = 0.2972$.

### 1.3 Grid Criteria (Singh 1995, 1996, 1999; Martinelli & Jameson 1988) & Quantitative Spacing Checks
Singh (1995, §5.8, p. 902) and Singh (1999, §10, p. 128, citing Singh 1996 [12]) specify:
- **Far-field extent:** $R_{\text{far}} \in [12, 18]c$ (default **$R_{\text{far}} = 15c$**; downstream wake exit at $x_{\max} = 15c$, semicircular upstream outer boundary centered at ${}(1, 0)$ or ${}(0.5, 0)$ of radius $15c$). For comparison, Martinelli & Jameson (1988, §7A, p. 5) used $R_{\text{far}} = 20c$ on their $320 \times 64$ NACA 0012 C-grid.
- **First wall-normal grid line:** $y_1 \in [10^{-6}, 10^{-5}]c$ (Singh 1995 quotes $\approx 10^{-5}c$ for $Re \sim 3\text{–}6\times 10^6$; Singh 1999 quotes $10^{-5}\text{–}10^{-6}c$ across Reynolds numbers). This agrees directly with Martinelli & Jameson (1988, §7A: $y_1 = 4\times 10^{-6}c$ giving $y^+ < 5$ at $Re = 9\times 10^6$) and Radespiel et al. (1990, p. 1470) / Swanson & Radespiel (1991, Table 1: $y_1 = 1\times 10^{-5}c$, normal stretching factor $\mathrm{SF} = 1.25$ on $N_\eta = 64$).

For NACA 0012 at $Re = 10^7$ (turbulent flat-plate estimate $C_f \approx 0.058 Re_x^{-0.2}$, $\delta/c \approx 0.37 (x/c) Re_x^{-0.2} \approx 0.0085$ at $x/c = 0.5$):

| $y_1 / c$ | $y_1^+$ (wall node, $x=0.5$) | $y_1^+$ (cell center, $x=0.5$) | Geometric ratio $r$ ($R_{\text{far}}=15c$, $N_\eta=64$) | Cells in $y \le 0.015c$ | Outer $\Delta y_{\text{far}}/c$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $1\times 10^{-6}$ | 0.36 | 0.18 | 1.2682 | 34 | 3.17 |
| $2\times 10^{-6}$ | 0.73 | 0.36 | 1.2535 | 33 | 3.03 |
| **$5\times 10^{-6}$ (default)** | **1.82** | **0.91** | **1.2341** | **31** | **2.85** |
| $1\times 10^{-5}$ | 3.64 | 1.82 | 1.2196 | 29 | 2.70 |

**Choice:** Default **$y_1 = 5\times 10^{-6}c$** (nearly identical to Martinelli & Jameson 1988's $4\times 10^{-6}c$) places the first cell center at $y^+ \approx 0.9\text{–}1.1$ across the chord with ~31 cells across the boundary layer and a smooth geometric stretching factor $r \approx 1.234$ (matching Swanson & Radespiel 1991 Table 1's $\mathrm{SF} = 1.25$ and Thomas & Salas 1986 p. 1077's recommended range $1.1\text{–}1.3$). Phase 2 will test $y_1 \in \{10^{-6}, 5\times 10^{-6}, 10^{-5}\}c$ and $R_{\text{far}} \in \{12, 15, 18\}c$.

### 1.4 Streamwise Clustering & Probe-Coordinate Consistency
Singh (2001) plots local pressure histories at three exact 3-digit stations on the upper surface: **`x = 0.524`**, **`x = 0.63`**, and **`x = 0.748`**. Checking standard 96-cell algebraic surface distributions shows that smooth LE/TE-clustered distributions naturally place cell centers/nodes right on these coordinates:
- Pure cosine $x(s) = \frac{1}{2}(1 - \cos(\pi s))$: upper cell centers at $i_{\text{up}}=49, 56, 63$ give $x/c = 0.5245, 0.6373, 0.7429$ (nodes give $0.5164, 0.6294, 0.7500$).
- Blended cosine/linear ($0.6\text{ cos} + 0.4\text{ lin}$) or symmetric Vinokur $\tanh$ ($\beta \approx 2.0\text{–}2.5$): clusters points smoothly at both LE ($\Delta s_{\text{LE}} \approx 0.001c$) and TE ($\Delta s_{\text{TE}} \approx 0.002c$) while keeping mid-chord shock-region resolution tight ($\Delta x \approx 0.011\text{–}0.014c$, ~8–10 cells per $0.1c$ across $x/c \in [0.4, 0.8]$).
- **Algebraic grid generation algorithm (Phase 1):**
  1. **Airfoil surface ($\xi$):** Symmetric Vinokur two-sided hyperbolic-tangent stretching with $\Delta s_{\text{LE}} = 1.5\times 10^{-3}c$, $\Delta s_{\text{TE}} = 2.0\times 10^{-3}c$ (exact cosine and cosine-blend also available as CLI options for sensitivity checks). Upper and lower surfaces are strictly mirror-symmetric ($y_{\text{lo}}(x) = -y_{\text{up}}(x){}$) to guarantee machine-precision $\alpha = 0^\circ$ symmetry.
  2. **Wake cut ($\xi$):** 64 cells stretching geometrically from $\Delta x_{\text{TE}}$ at $x=1$ to $x_{\max} = R_{\text{far}}$ along $y=0$ (symmetric at $\alpha=0^\circ$, with option to cant slightly or keep horizontal $y=0$).
  3. **Outer C-boundary ($j = 64$):** Semicircle of radius $R_{\text{far}}$ centered at ${}(1, 0)$ for $x \le 1$, joined with horizontal top/bottom boundaries $y = \pm R_{\text{far}}$ for $x \in [1, 1 + R_{\text{far}}]$ (or $x \in [1, R_{\text{far}}]$), matching $\xi$-arc-length smoothly with the inner boundary.
  4. **Interior mesh (algebraic orthogonal-near-wall TFI):** Blend normal extrusion from the airfoil/wake surface using Hermite cubic blending $h(\eta)$ in the normal parameter $\eta \in [0, 1]$ so the boundary-layer grid lines ($j \lesssim 35$) remain nearly orthogonal to the airfoil surface while smoothly transitioning to the outer C-boundary without any grid folding at the sharp TE (exact Hermite/TFI algebraic C-grid with positivity guarantee).

---

## 2. "Local Pressure" Normalization & "Work Units"

### 2.1 Proof of "Local Pressure" Normalization (Solved)
Singh (1999, §9, p. 127) explicitly specifies the solver's freestream nondimensionalization:

$$
\rho_\infty^{\ast} = 1, \qquad T_\infty^{\ast} = 1, \qquad |U_\infty^{\ast}| = 1
$$

with pressure computed from the ideal-gas relation, yielding:

$$
p_\infty^{\ast} = \frac{1}{\gamma M_\infty^2}, \qquad p^{\ast} = \frac{p}{\rho_\infty U_\infty^2}, \qquad C_p = \frac{p - p_\infty}{\frac{1}{2}\rho_\infty U_\infty^2} = 2\left(p^{\ast} - \frac{1}{\gamma M_\infty^2}\right)
$$

Testing all three candidate pressure normalizations against **all 9 local-pressure plots** across Singh (2001, Figs. 3–7, including Fig. 6d recovered from the author preprint `singh2001-preprint.pdf` p. 252) proves unequivocally that Singh plotted the solver's internal nondimensional pressure **$p^{\ast} = p / (\rho_\infty U_\infty^2)$**:

| Figure | $M_\infty$ | $\alpha$ | $x/c$ | Plotted $p_{\text{loc}}$ | $p_\infty^{\ast}$ | $p_{\text{sonic}}^{\ast}$ | **Hyp A: $p^{\ast} = p/(\rho_\infty U_\infty^2)$** $\Rightarrow C_p$ | $p/p_\infty$ (A) | $M_{\text{isen}}$ (A) | Hyp B ($p/p_\infty$) $\Rightarrow C_p$ | Hyp C ($p/(\gamma p_\infty){}$) $\Rightarrow C_p$ | Physical Interpretation under Hyp A |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **Fig. 3b** | 0.725 | $5.0^\circ$ | 0.524 | 1.1525 | 1.3589 | 1.0186 | **$-0.413$** | 0.848 | 0.890 | $+0.415$ | $+1.667$ | Subsonic post-shock ($x_s < 0.524$) |
| **Fig. 3d** | 0.725 | $5.4^\circ$ | 0.630 | 1.2590 | 1.3589 | 1.0186 | **$-0.200$** | 0.927 | 0.805 | $+0.704$ (unphys.) | $+2.073$ ($>C_{p,0}$) | Subsonic aft pressure recovery |
| **Fig. 4b** | 0.775 | $2.5^\circ$ | 0.524 | 0.6950 | 1.1892 | 0.9345 | **$-0.989$** | 0.584 | 1.237 | $-0.725$ | $-0.064$ | Supersonic pre-shock ($x_s > 0.524$) |
| **Fig. 6b** | 0.775 | $2.9^\circ$ | 0.524 | 0.6015 | 1.1892 | 0.9345 | **$-1.175$** | 0.506 | 1.344 | $-0.948$ | $-0.375$ | Supersonic just upstream of shock |
| **Fig. 6d** | 0.775 | $3.5^\circ$ | 0.630 | 1.0305 | 1.1892 | 0.9345 | **$-0.317$** | 0.867 | 0.914 | $+0.073$ | $+1.053$ | Subsonic post-shock ($x_s < 0.630$; preprint) |
| **Fig. 5b** | 0.800 | $1.4^\circ$ | 0.748 | 1.1000 | 1.1161 | 0.8988 | **$-0.032$** | 0.986 | 0.815 | $+0.223$ | $+1.205$ | Subsonic aft recovery ($x_s < 0.748$) |
| **Fig. 7b** | 0.800 | $1.6^\circ$ | 0.630 | 0.9850 | 1.1161 | 0.8988 | **$-0.262$** | 0.883 | 0.919 | $-0.034$ | $+0.846$ | *"Just after the foot of the shock"* ($x_s \approx 0.57\text{–}0.61$) |
| **Fig. 7d** | 0.800 | $2.0^\circ$ | 0.630 | 1.0965 | 1.1161 | 0.8988 | **$-0.039$** | 0.983 | 0.818 | $+0.215$ | $+1.194$ | Deeper post-shock recovery as shock moves forward |
| **Fig. 7e** | 0.800 | $3.0^\circ$ | 0.630 | 1.1575 | 1.1161 | 0.8988 | **$+0.083$** | 1.037 | 0.763 | $+0.352$ | $+1.385$ | Stronger separation, further upstream shock |

**Why Hypotheses B and C are ruled out:** Under $p/p_\infty$ (Hyp B), Fig. 3d at $x/c = 0.63$ on the upper surface would have $C_p = +0.704$ (impossible on NACA 0012 at $x=0.63$), and under $p/(\rho_\infty a_\infty^2)$ (Hyp C), it would exceed stagnation pressure ($C_p = +2.073 > C_{p,0} = 1.138$). Under Hyp A, every single station—including Fig. 7b's explicit label *"Just after the foot of the shock"* ($p^{\ast} = 0.985$ just above $p_{\text{sonic}}^{\ast} = 0.8988$, $M \approx 0.92$) and preprint-recovered Fig. 6d ($p^{\ast} = 1.0305$, $C_p = -0.317$, $M \approx 0.91$)—is physically exact.

**Important Phase 2 shock-position constraints extracted from the table:**
- At ${}(M=0.775, \alpha=2.5^\circ)$, the shock must sit **downstream of $x/c = 0.524$** so that $p^{\ast}(0.524) \approx 0.695$ ($C_p \approx -0.989$, $M_{\text{loc}} \approx 1.24$); by $\alpha = 3.5^\circ$ (Fig. 6d), it sits **upstream of $x/c = 0.63$** ($p^{\ast}(0.63) \approx 1.0305$, $C_p \approx -0.317$).
- At ${}(M=0.800, \alpha=1.4^\circ)$, the shock must sit **upstream of $x/c = 0.748$** so that $p^{\ast}(0.748) \approx 1.100$ ($C_p \approx -0.032$).
- At ${}(M=0.800, \alpha=1.6^\circ)$, the shock foot sits **just upstream of $x/c = 0.63$** ($x_s/c \approx 0.57\text{–}0.61$).
- At ${}(M=0.725, \alpha=5.0^\circ)$, the shock sits **upstream of $x/c = 0.524$** ($p^{\ast}(0.524) \approx 1.1525$, $C_p \approx -0.413$).

### 2.2 Definition of "Work Units" & Multigrid Cycle Reconciliation
- **Single-grid definition (verified in Singh 1995 & Singh 1999 §§10.4–10.5):** On a single grid, **1 Work Unit (WU) = 1 explicit 5-stage Runge-Kutta time step on the finest grid** (e.g., Singh 1999 Figs. 21 & 27 plot 1000 and 1500 time steps as 1000 and 1500 WU).
- **Standard Jameson–Martinelli multigrid work-unit formula:**

$$
\Delta\mathrm{WU}_{\text{cycle}} = \sum_{\ell = 0}^{L-1} n_{\text{sweeps},\ell}\, 4^{-\ell}
$$

  For 1 pre-sweep and 0 post-sweeps (sawtooth) or 1 post-sweep:
  - 4-level V(1,0): $1.328$ WU/cycle; V(1,1): $2.641$ WU/cycle.
  - 4-level W(1,0): $1.875$ WU/cycle; W(1,1): $3.625$ WU/cycle.
- **Reconciling Singh (2001, p. 248)'s ratio (~10 WU / MG cycle):**
  Singh (2001, p. 248) states that steady computations complete in **20–50 multigrid cycles** (and Fig. 1 settles in ~300 WU), while onset runs continue up to **200 multigrid cycles** (and Figs. 1–3 terminate at **2000 WU**; Figs. 4, 5, 6c–d, 7 at 1500 WU; Fig. 6a–b at ~1200 WU). This implies **~10 WU per multigrid cycle**, whereas Singh (1999, p. 127) states *"a single R-K sweep at all levels"*. Two concrete mechanisms explain the factor of ~10:
  1. **Multi-sweep V-cycle schedule:** Singh (1999, Fig. 18) labels a multigrid curve `MULTIGRID 4/16/32 V-CYCLE`. If a 3-level cycle executes ${}(4, 16, 32)$ sweeps on levels ${}(h, 2h, 4h)$, its exact Jameson cost is $4(1) + 16(1/4) + 32(1/16) = \mathbf{10.00\text{ WU/cycle}}$.
  2. **Stage-counted WU on a W-cycle:** If the multigrid counter increments by 1 per fine-grid RK *stage* (5 per step), a 4-level W(1,0) cycle costs $5 \times 1.875 = 9.375 \approx 10$ stage-WU/cycle (and a 3-level V(1,1) costs $5 \times 2.5625 \approx 12.8$).
- **Implementation policy:** Our solver will compute and log **all three** counters at every cycle: (i) `cycle`, (ii) exact Jameson fine-step `wu` ($\sum n_{\text{sweeps},\ell} 4^{-\ell}$), and (iii) fine-stage `wu_stage` ($5 \times \mathrm{wu}$). Steady Phase 2 solutions are invariant to the cycle schedule; in Phase 3, we will test standard 4-level W(1,0)/V(1,1) vs. multi-sweep V-cycles to check whether buffet onset angle $\alpha_{\text{onset}}$ is insensitive to the cycle schedule (as required by Singh's premise) and which schedule best matches the ~150–200 WU pseudo-time oscillation period in Figs. 2–7.

---

## 3. Governing Equations & Spatial Discretization

### 3.1 Nondimensional Full 2D Compressible RANS Equations
**Verified full Navier-Stokes (NOT thin-layer):** Both Singh (1995, §§5.1, 5.4) and Singh (1999, §§2, 5) state explicitly that *"the viscous fluxes, considered in full, are computed only at the first stage."*

Using reference scales $c, \rho_\infty, U_\infty, T_\infty, \mu_\infty$ (all variables below are nondimensional, omitting asterisks):

$$
\frac{d}{dt} \iint_{\Omega_{i,j}} \mathbf{W}\, d\Omega + \oint_{\partial\Omega_{i,j}} \left( \mathbf{F}_c - \mathbf{F}_v \right) \cdot \mathbf{n}\, dS = 0
$$

with state vector and fluxes:

$$
\mathbf{W} = \begin{pmatrix} \rho \\ \rho u \\ \rho v \\ \rho E \end{pmatrix}, \quad
\mathbf{F}_c \cdot \mathbf{n} = \begin{pmatrix} \rho V_n \\ \rho u V_n + p n_x \\ \rho v V_n + p n_y \\ \rho H V_n \end{pmatrix}, \quad
\mathbf{F}_v \cdot \mathbf{n} = \begin{pmatrix} 0 \\ \tau_{xx} n_x + \tau_{xy} n_y \\ \tau_{xy} n_x + \tau_{yy} n_y \\ \Theta_x n_x + \Theta_y n_y \end{pmatrix}
$$

where $V_n = u n_x + v n_y$, and:
- **Equation of state:**

$$
p = (\gamma - 1)\rho \left[ E - \frac{1}{2}(u^2 + v^2) \right], \qquad H = E + \frac{p}{\rho}, \qquad T = \gamma M_\infty^2 \frac{p}{\rho}, \qquad a = \sqrt{\frac{\gamma p}{\rho}}
$$

- **Sutherland's law** ($T_\infty = 288.15\text{ K}$, $S^{\ast} = 110.4 / 288.15 = 0.38313$; verified $<0.6\%$ sensitivity over $T_\infty \in [217, 300]\text{ K}$):

$$
\mu_l(T) = T^{3/2} \frac{1 + S^{\ast}}{T + S^{\ast}}, \qquad \mu_{\text{eff}} = \mu_l + \mu_t
$$

- **Full viscous stresses & heat conduction** (Stokes' hypothesis $\lambda = -\frac{2}{3}\mu$, $Pr = 0.72$, $Pr_t = 0.90$):

$$
\tau_{xx} = \frac{\mu_{\text{eff}}}{Re_\infty} \frac{2}{3}\left(2 u_x - v_y\right), \qquad \tau_{yy} = \frac{\mu_{\text{eff}}}{Re_\infty} \frac{2}{3}\left(2 v_y - u_x\right), \qquad \tau_{xy} = \frac{\mu_{\text{eff}}}{Re_\infty}\left(u_y + v_x\right)
$$

$$
\Theta_x = u \tau_{xx} + v \tau_{xy} - q_x, \qquad \Theta_y = u \tau_{xy} + v \tau_{yy} - q_y
$$

$$
q_x = -\frac{\gamma}{Re_\infty (\gamma - 1)}\left(\frac{\mu_l}{Pr} + \frac{\mu_t}{Pr_t}\right) \frac{\partial (p/\rho)}{\partial x}, \qquad q_y = -\frac{\gamma}{Re_\infty (\gamma - 1)}\left(\frac{\mu_l}{Pr} + \frac{\mu_t}{Pr_t}\right) \frac{\partial (p/\rho)}{\partial y}
$$

  (Writing $q$ in terms of $\nabla(p/\rho) = \nabla T / (\gamma M_\infty^2)$ avoids any $M_\infty^2$ cancellation error and is algebraically exact.)

**Sign convention resolving Singh (2001) Eq. (1) vs. Eq. (2) typo:**  
Let the **integrated** cell flux balances be:

$$
\mathbf{Q}_{c,i,j} = \sum_{\text{4 faces}} \mathbf{F}_c \cdot \vec{S}_f, \qquad \mathbf{Q}_{v,i,j} = -\sum_{\text{4 faces}} \mathbf{F}_v \cdot \vec{S}_f, \qquad \mathbf{D}_{i,j} = \mathbf{d}_{i+1/2,j} - \mathbf{d}_{i-1/2,j} + \mathbf{d}_{i,j+1/2} - \mathbf{d}_{i,j-1/2}
$$

where $\vec S_f = \mathbf n_f \Delta S_f$ points outward from cell ${}(i,j)$. Then the semi-discrete ODE matches Singh (1995) Eq. (31), Singh (1999) Eq. (14), Singh (2001) Eq. (1), and **Singh's own scanned author preprint (`singh2001-preprint.pdf`, p. 2, Eq. 2)** with **$+\mathbf Q_v$**:

$$
\Omega_{i,j} \frac{d\mathbf{W}_{i,j}}{dt} + \underbrace{\left(\mathbf{Q}_c + \mathbf{Q}_v - \mathbf{D}\right)_{i,j}}_{\mathbf{R}_{i,j}} = 0
$$

The minus sign in the published *Acta Mechanica* Eq. (2) is definitively confirmed to be a typesetter typo.

### 3.2 Finite-Volume Metrics, Convective Fluxes & Auxiliary-Cell Viscous Gradients
- **Cell area & outward face vectors:** For cell ${}(i,j)$ with counter-clockwise vertices $A=(i,j)$, $B=(i+1,j)$, $C=(i+1,j+1)$, $D=(i,j+1)$:

$$
\Omega_{i,j} = \frac{1}{2}\left[(x_C - x_A)(y_D - y_B) - (y_C - y_A)(x_D - x_B)\right] > 0
$$

  For a face directed from vertex $P$ to vertex $Q$ with cell ${}(i,j)$ to the left, the outward face vector is $\vec S_{PQ} = (y_Q - y_P,\; -(x_Q - x_P))$. Exact metric identity $\sum_{f=1}^4 \vec S_f = \mathbf{0}$ holds to machine precision, ensuring exact freestream preservation.
- **Central convective face flux:** Arithmetic average of adjacent cell-center flux vectors (Jameson–Schmidt–Turkel 1981; Martinelli & Jameson 1988 Eqs. 3.1–3.2):

$$
(\mathbf{F}_c \cdot \vec{S})_{i+1/2,j} = \frac{1}{2}\left[ \mathbf{F}_c(\mathbf{W}_{i,j}) + \mathbf{F}_c(\mathbf{W}_{i+1,j}) \right] \cdot \vec{S}_{i+1/2,j}
$$

  (and analogously for ${}(i, j+1/2){}$). On the adiabatic no-slip wall face ($j=0$, $i \in [64, 255]$), $V_n = 0$ identically, so the convective flux reduces to the pure pressure force ${}(0,\; p_w S_x,\; p_w S_y,\; 0)^T$ with $p_w = p_{i,0}$ (consistent with zero normal pressure gradient $p_{-1} = p_0$).
- **Full viscous face gradients via Green-Gauss on the auxiliary dual cell** (verified directly in **Martinelli, Jameson & Grasso 1986 §3a, pp. 2–3**, **Martinelli & Jameson 1988 §3, pp. 2–3**, and **Swanson & Radespiel 1991 Fig. 1a & Eqs. 2a–b, p. 698**):
  1. Compute vertex values $\phi_{i,j}^{\text{node}}$ for $\phi \in \{u, v, p/\rho\}$ by **simple arithmetic average** of the 4 surrounding cell centers (enforcing $u^{\text{node}} = v^{\text{node}} = 0$ at airfoil wall nodes and exact wake-cut pairing at wake nodes).
  2. For each interior face ${}(i+1/2, j)$ separating cells $L=(i,j)$ and $R=(i+1,j)$ with endpoints $P=(i+1,j)$ and $Q=(i+1,j+1)$, form the counter-clockwise diamond auxiliary dual cell $\Omega'$ with vertices ${}(v_1, v_2, v_3, v_4) = (L, P, R, Q)$ and apply the trapezoidal rule around $\partial\Omega'$:

$$
(\phi_x)_{i+1/2,j}\,\Omega' = +\frac{1}{2} \sum_{k=1}^{4} (\phi_{v_{k+1}} + \phi_{v_k})(y_{v_{k+1}} - y_{v_k}), \qquad (\phi_y)_{i+1/2,j}\,\Omega' = -\frac{1}{2} \sum_{k=1}^{4} (\phi_{v_{k+1}} + \phi_{v_k})(x_{v_{k+1}} - x_{v_k})
$$

     (with $v_5 \equiv v_1$, and analogously for $\eta$-faces ${}(i, j+1/2){}$). Note: Swanson & Radespiel (1991, p. 698) explicitly warn against computing gradients at cell centers and averaging them to faces, as that decouples odd/even modes and amplifies oscillations on high-aspect-ratio viscous meshes.
  3. On the solid airfoil wall face ${}(i, j=0)$, use the exact half-cell normal gradient from ${}(u_w, v_w) = (0, 0)$ to cell center ${}(i, 0)$, and impose adiabatic $\mathbf q_w \cdot \mathbf{n} = 0$ directly.
  4. Face velocities and viscosities use arithmetic averages: $u_f = \frac{1}{2}(u_L + u_R)$, $\mu_{l,f} = \frac{1}{2}(\mu_{l,L} + \mu_{l,R})$, $\mu_{t,f} = \frac{1}{2}(\mu_{t,L} + \mu_{t,R})$, with $u_w = v_w = 0$ and $\mu_{t,w} = 0$ at the wall.

### 3.3 JST Scalar Artificial Dissipation with Martinelli Spectral-Radius Scaling
Verified directly from Singh (1995, §5.3), Singh (1999, §§4, 10), Swanson & Turkel (1987, §§II–IV), Radespiel et al. (1990, §II), and Swanson & Radespiel (1991, p. 699):
- **Constants (fixed across all $M_\infty$):**

$$
k^{(2)} = \frac{1}{2} = 0.5, \qquad k^{(4)} = \frac{1}{32} = 0.03125, \qquad \sigma = 0.5
$$

  (Singh 1999 p. 124 and Radespiel et al. 1990 p. 1466 use $\sigma = 0.5$; Martinelli & Jameson 1988 p. 5 and Swanson & Radespiel 1991 Eq. 17b use $\sigma = 2/3$ in 2D. Default is Singh's verified $\sigma = 0.5$, with $\sigma = 2/3$ configurable for Phase 2 sensitivity.)
- **Directional convective spectral radii** at cell ${}(i,j)$ using cell-average face vectors $\vec S_\xi = \frac{1}{2}(\vec S_{i+1/2,j} + \vec S_{i-1/2,j})$ and $\vec S_\eta = \frac{1}{2}(\vec S_{i,j+1/2} + \vec S_{i,j-1/2})$:

$$
\lambda_\xi = |\mathbf{u} \cdot \vec{S}_\xi| + a |\vec{S}_\xi|, \qquad \lambda_\eta = |\mathbf{u} \cdot \vec{S}_\eta| + a |\vec{S}_\eta|
$$

- **Martinelli aspect-ratio scaling (Singh 1999, p. 124; Swanson & Turkel 1987 Eq. 17):**

$$
\phi_\xi = 1 + \left(\frac{\lambda_\eta}{\lambda_\xi}\right)^{\sigma}, \qquad \phi_\eta = 1 + \left(\frac{\lambda_\xi}{\lambda_\eta}\right)^{\sigma}, \qquad \Lambda_\xi = \phi_\xi \lambda_\xi, \qquad \Lambda_\eta = \phi_\eta \lambda_\eta
$$

  Face spectral scaling:

$$
\Lambda_{i+1/2,j} = \frac{1}{2}\left(\Lambda_{\xi,i,j} + \Lambda_{\xi,i+1,j}\right), \qquad \Lambda_{i,j+1/2} = \frac{1}{2}\left(\Lambda_{\eta,i,j} + \Lambda_{\eta,i,j+1}\right)
$$

- **Pressure switch** (with safety floor $\delta_p = 10^{-12}$):

$$
\nu^{\xi}_{i,j} = \frac{|p_{i+1,j} - 2p_{i,j} + p_{i-1,j}|}{|p_{i+1,j}| + 2|p_{i,j}| + |p_{i-1,j}| + \delta_p}, \qquad \nu^{\eta}_{i,j} = \frac{|p_{i,j+1} - 2p_{i,j} + p_{i,j-1}|}{|p_{i,j+1}| + 2|p_{i,j}| + |p_{i,j-1}| + \delta_p}
$$

$$
\epsilon^{(2)}_{i+1/2,j} = k^{(2)} \max\!\left(\nu^{\xi}_{i+1,j},\; \nu^{\xi}_{i,j}\right), \qquad \epsilon^{(4)}_{i+1/2,j} = \max\!\left(0,\; k^{(4)} - \epsilon^{(2)}_{i+1/2,j}\right)
$$

  (Default uses Singh 1995/1999 & Swanson & Turkel 1987 Eq. 9's 2-point stencil $\max(\nu_i, \nu_{i+1})$; Swanson & Radespiel 1991 Eq. 20 & Radespiel et al. 1990 Eq. 13's 4-point shock-capturing stencil $\max(\nu_{i-1}, \nu_i, \nu_{i+1}, \nu_{i+2})$ is included as a configurable Phase 2 knob.)
- **Dissipative flux** at face ${}(i+1/2,j)$ (and symmetrically at ${}(i,j+1/2){}$):
  Let $\mathop{\bar{\mathbf D}}\nolimits_{i+1/2} = \mathop{\tilde{\mathbf W}}\nolimits_{i+1} - \mathop{\tilde{\mathbf W}}\nolimits_i$ and $\mathop{\bar{\mathbf E}}\nolimits_i = \mathop{\bar{\mathbf D}}\nolimits_{i+1/2} - \mathop{\bar{\mathbf D}}\nolimits_{i-1/2} = \mathop{\tilde{\mathbf W}}\nolimits_{i+1} - 2\mathop{\tilde{\mathbf W}}\nolimits_i + \mathop{\tilde{\mathbf W}}\nolimits_{i-1}$. Standard face-centered form (Singh 1995/1999; Swanson & Radespiel 1991 Eqs. 14–15):

$$
\mathbf{d}_{i+1/2,j} = \Lambda_{i+1/2,j} \left[ \epsilon^{(2)}_{i+1/2,j}\,\bar{\mathbf{D}}_{i+1/2,j} - \epsilon^{(4)}_{i+1/2,j}\left(\bar{\mathbf{E}}_{i+1,j} - \bar{\mathbf{E}}_{i,j}\right) \right]
$$

  where $\tilde{\mathbf{W}} = (\rho, \rho u, \rho v, \rho H)^T$ (Jameson 1981/1985 total-enthalpy convention, preserving $H = H_\infty$ in inviscid regions; $\tilde{\mathbf{W}} = \mathbf{W}$ with $\rho E$ included as a configurable sensitivity switch). We also support **Swanson & Turkel (1987, Eq. 15, p. 57)**'s strictly dissipative cell-centered 4th-difference form, $\mathop{\mathbf{d}^{(4)}}\nolimits_{i+1/2,j} = -\left(\Lambda_{\xi,i+1,j}\mathop{\epsilon^{(4)}}\nolimits_{i+1,j}\mathop{\bar{\mathbf E}}\nolimits_{i+1,j} - \Lambda_{\xi,i,j}\mathop{\epsilon^{(4)}}\nolimits_{i,j}\mathop{\bar{\mathbf E}}\nolimits_{i,j}\right)$, which eliminates the dispersive cross-term $-\int (\partial\beta^{(4)}/\partial\xi) W_\xi W_{\xi\xi}\, d\xi d\eta$ in Eq. (14) on stretched meshes. (Optional normal boundary-layer Mach scaling $\mathop{\lambda^{\ast}}\nolimits_{i,j+1/2} = f(M_L/M_\infty)\Lambda_{i,j+1/2}$ from Swanson & Turkel 1987 Eq. 18 may be explored only if needed.)
- **Boundary dissipation stencils (CRITICAL — verified from Swanson & Turkel 1987, §IV, pp. 58–59):**
  Let $j = -1$ denote the ghost cell, $j = -1/2$ the physical boundary face, and $j = 0, 1, \dots$ the interior cells (corresponding to Swanson & Turkel's $l = 1$, $l = 3/2$, and $l = 2, 3, \dots$). **Swanson & Turkel (1987, p. 59) prove that zero-curvature extrapolation $\mathop{\bar{\mathbf E}}\nolimits_{\text{bnd}} = \mathop{\bar{\mathbf E}}\nolimits_{\text{adj}}$ — their stencils (A2)/(B2) — produces a zero eigenvalue in the dissipation matrix and can allow undamped modes.** Therefore we **forbid (A2)/(B2)** and implement their provably nonpositive-definite (strictly dissipative) stencils:
  - **Airfoil solid wall ($j = 0$, $i \in [64, 255]$) — Stencil (B1) (default):**
    Set wall surface dissipative flux $\mathbf d_{i,-1/2} = \mathbf{0}$ (zero artificial mass/momentum/energy flux through the solid wall) **and** set the 2nd difference at the first interior cell to zero:

$$
\bar{\mathbf{E}}_{i,0} = \mathbf{0} \quad (\iff \bar{\mathbf{D}}_{i,-1/2} = \bar{\mathbf{D}}_{i,1/2}) \quad \Longrightarrow \quad \mathbf{d}^{(4)}_{i,1/2} = -\Lambda_{i,1/2}\epsilon^{(4)}_{i,1/2}\,\bar{\mathbf{E}}_{i,1}
$$

    By summation by parts, $\mathop{\bar{\mathbf E}}\nolimits_{i,0} = \mathbf{0}$ eliminates the boundary energy term identically, guaranteeing a symmetric nonpositive-definite dissipation operator.
    - **Alternative Stencil (B3) (configurable Phase 2 knob):** Set $\mathbf d_{i,-1/2} = \mathbf{0}$ and $\mathbf d_{i,1/2} = \mathbf{0}$ (zero normal artificial dissipation in the first two wall-adjacent cells inside the viscous sublayer; Swanson & Turkel 1987 p. 58 report wide success in both inviscid and viscous flows).
  - **Wake cut ($j = 0$, $i \in [0, 63]$ and $[256, 319]$):** Populate 2 ghost layers directly by **continuation** from paired wake-cut interior cells ${}(319-i, 0)$ and ${}(319-i, 1)$ (explicitly verified in Swanson & Turkel 1987, p. 59: *"The normal artificial dissipation near the wake line is treated by continuation rather than applying the same procedure used on the airfoil surface"*), ensuring exact flux continuity and symmetry across the wake cut.
  - **Far-field / outflow boundaries ($j = N_\eta - 1$ and $i = 0, N_\xi - 1$) — Stencil (A1):**
    Set the ghost-cell 2nd difference to zero, $\mathop{\bar{\mathbf E}}\nolimits_{\text{ghost}} = \mathbf{0}$ (equivalently $\mathop{\bar{\mathbf D}}\nolimits_{\text{outer}} = \mathop{\bar{\mathbf D}}\nolimits_{\text{bnd}}$, zeroth-order extrapolation of first differences), giving $\mathop{\bar{\mathbf G}}\nolimits_{0} = \mathop{\tilde{\mathbf W}}\nolimits_2 - 4\mathop{\tilde{\mathbf W}}\nolimits_1 + 5\mathop{\tilde{\mathbf W}}\nolimits_0 - 2\mathop{\tilde{\mathbf W}}\nolimits_{-1}$ at the first interior cell (Pulliam / Swanson & Turkel strictly dissipative far-field stencil).

---

## 4. Time Integration, Acceleration, Boundary Conditions & Multigrid

### 4.1 5-Stage Hybrid Runge-Kutta Scheme
Verified verbatim in Singh (1995 §5.4, 1999 §5, 2001 §2), Martinelli & Jameson (1988, §5 & Fig. 5.1), Radespiel et al. (1990, p. 1468), and Swanson & Radespiel (1991, Eqs. 24–26):

$$
\mathbf{W}^{(0)} = \mathbf{W}^n, \qquad \mathbf{R}^{(m)} = \alpha_m \frac{\Delta t_{i,j}}{\Omega_{i,j}} \left[\mathbf{Q}_c(\mathbf{W}^{(m-1)}) + \mathbf{Q}_v(\mathbf{W}^{(0)}) - \mathbf{D}^{(m-1)} + \mathbf{P}_{\text{MG}}\right], \qquad \mathbf{W}^{(m)} = \mathbf{W}^{(0)} - \mathcal{S}\!\left[\mathbf{R}^{(m)}\right]
$$

for $m = 1,\dots,5$, with:

$$
\mathbf{W}^{n+1} = \mathbf{W}^{(5)}, \qquad \alpha = \left(\frac{1}{4},\; \frac{1}{6},\; \frac{3}{8},\; \frac{1}{2},\; 1\right)
$$

- **Exact stability bounds (Martinelli & Jameson 1988 Fig. 5.1; Radespiel et al. 1990 p. 1468):** Unsmoothed hyperbolic (imaginary-axis) stability limit **$\mathrm{CFL}^{\ast} = 4.0$** and parabolic (real-axis) stability limit **$\approx 9.0$**.
- **Viscous fluxes $\mathbf Q_v$:** Evaluated **once at stage 1** ($m=1$, from $\mathbf{W}^{(0)}$) and held frozen through stages 2–5.
- **JST dissipation $\mathbf{D}^{(m-1)}$:** Evaluated at **odd stages 1, 3, 5** and blended with $\beta = 0.56$, $\gamma = 0.44$ (algebraically identical to Swanson & Radespiel 1991 Eq. 26 with $\mathop{\tilde{\gamma}}\nolimits_3 = 0.56, \mathop{\tilde{\gamma}}\nolimits_5 = 0.44$):

$$
\mathbf{D}^{(0)} = \mathbf{D}^{(1)} = \mathbf{D}(\mathbf{W}^{(0)}), \qquad \mathbf{D}^{(2)} = \mathbf{D}^{(3)} = \beta \mathbf{D}(\mathbf{W}^{(2)}) + (1 - \beta)\mathbf{D}^{(0)}, \qquad \mathbf{D}^{(4)} = \gamma \mathbf{D}(\mathbf{W}^{(4)}) + (1 - \gamma)\mathbf{D}^{(2)}
$$

- **$\mathcal{S}[\cdot]$:** Variable-coefficient implicit residual smoothing operator applied to the scaled stage increment $\mathbf{R}^{(m)}$ at every stage (Swanson & Radespiel 1991 Eqs. 27–28).
- **$\mathbf P_{\text{MG}}$:** Multigrid forcing function ($\mathbf{0}$ on the finest grid).

### 4.2 Local Time Stepping (Convective + Viscous Spectral Radii)
Following Martinelli (1987, 1988) and Blazek (§6.1.4):

$$
\lambda_{v,\xi} = \frac{\gamma}{\rho\, Re_\infty}\left(\frac{\mu_l}{Pr} + \frac{\mu_t}{Pr_t}\right) \frac{|\vec{S}_\xi|^2}{\Omega}, \qquad \lambda_{v,\eta} = \frac{\gamma}{\rho\, Re_\infty}\left(\frac{\mu_l}{Pr} + \frac{\mu_t}{Pr_t}\right) \frac{|\vec{S}_\eta|^2}{\Omega}
$$

(*Note:* $\gamma/Pr = 1.944 > 4/3$ and $\gamma/Pr_t = 1.556 > 4/3$, so the thermal diffusivity bound dominates momentum diffusivity everywhere.)

$$
\Delta t_{i,j} = \mathrm{CFL} \cdot \frac{\Omega_{i,j}}{\lambda_\xi + \lambda_\eta + C_v \left(\lambda_{v,\xi} + \lambda_{v,\eta}\right)}, \qquad C_v = 4
$$

Verified quantitatively at $Re = 10^7$: for $y_1 = 5\times 10^{-6}c$, $C_v \lambda_{v,\eta} / \lambda_\eta \approx 0.13$ at the wall and $\approx 1.08$ inside the turbulent log layer ($\mu_t \approx 500$), confirming that including $\lambda_v$ is essential for explicit stability at $\mathrm{CFL} = 4\text{–}6.5$.

### 4.3 Variable-Coefficient Implicit Residual Smoothing (IRS)
Verified directly in Singh (1995 §5.5), Singh (1999 §6), Radespiel et al. (1990 Eqs. 17–18), and Swanson & Radespiel (1991 Eqs. 27–29, p. 700):

$$
\left(1 - \epsilon_\xi \delta_{\xi\xi}\right)\left(1 - \epsilon_\eta \delta_{\eta\eta}\right) \bar{\mathbf{R}}^{(m)} = \mathbf{R}^{(m)}
$$

where **$\mathbf{R}^{(m)} = \alpha_m \frac{\Delta t_{i,j}}{\Omega_{i,j}}\left[\mathbf Q_c(\mathbf{W}^{(m-1)}) + \mathbf Q_v(\mathbf{W}^{(0)}) - \mathbf{D}^{(m-1)} + \mathbf P_{\text{MG}}\right]$** is the **scaled RK stage increment** (smoothing $\mathbf{R}^{(m)}$ rather than unscaled flux sums prevents large outer cells from spilling disproportionate residuals into tiny wall-adjacent cells), $\delta_{\xi\xi} R_{i,j} = R_{i+1,j} - 2R_{i,j} + R_{i-1,j}$, and:

$$
\epsilon_\xi = \max\!\left\{0,\; \frac{1}{4}\left[\left(\frac{\mathrm{CFL}}{\mathrm{CFL}^{\ast}}\,\frac{\lambda_\xi}{\lambda_\xi + \lambda_\eta}\,\phi_\xi\right)^2 - 1\right]\right\}, \qquad \epsilon_\eta = \max\!\left\{0,\; \frac{1}{4}\left[\left(\frac{\mathrm{CFL}}{\mathrm{CFL}^{\ast}}\,\frac{\lambda_\eta}{\lambda_\xi + \lambda_\eta}\,\phi_\eta\right)^2 - 1\right]\right\}
$$

- **Parameters:** Unsmoothed stability limit **$\mathrm{CFL}^{\ast} = 4.0$**; Martinelli & Jameson (1988) and Swanson & Radespiel (1991, p. 700) typically operate at $\mathrm{CFL} = 7.5$ ($\mathrm{CFL}/\mathrm{CFL}^{\ast} \approx 1.875$), while Singh (1995, 1999) uses $\mathrm{CFL}/\mathrm{CFL}^{\ast} \in [0.8, 1.6]$, corresponding to physical **$\mathrm{CFL} \in [3.5, 6.5]$** (default **$\mathrm{CFL} = 5.0$**, max $7.5$).
- **Tridiagonal boundary conditions:** Zero-Neumann ($\delta \bar{R} = 0$ across boundaries) on wall/farfield/outflow, solved directly via the Thomas algorithm in $\xi$ then $\eta$. (Across the wake cut at $j=0$, either standard zero-Neumann on each side or coupled wake-cut tridiagonal; zero-Neumann in $\eta$ on wall and symmetric treatment across the wake cut preserves $\alpha=0^\circ$ symmetry to machine precision.)
- **No enthalpy damping (verified):** Although an informal colleague note (`2026-12-26-copilot-hopf-bifurcation-research-problem.pdf`) mentioned enthalpy damping alongside JST/multigrid, **Radespiel et al. (1990, p. 1467)** explicitly note that enthalpy damping assumes constant total enthalpy (invalid in viscous thermal boundary layers with $Pr = 0.72 \ne 1$) and that **variable-coefficient Martinelli IRS eliminates the need for enthalpy damping**. Neither Singh (1995), Singh (1999), Singh (2001), nor Martinelli & Jameson (1988) use enthalpy damping in Navier-Stokes computations (default `off`; trivial to add later only if explicitly requested for diagnostic comparison).

### 4.4 Boundary Conditions & Far-Field Circulation Analysis
Verified from Singh (1995 §5.6, 1999 §7) and Thomas & Salas (1986, Eqs. 16–20, pp. 1076–1077):
1. **Airfoil surface ($j=0$, $i \in [64, 255]$):** Adiabatic no-slip wall, zero normal pressure gradient via dummy cell (matching Swanson & Radespiel 1991 Eq. 11 for cell-centered schemes):

$$
p_{i,-1} = p_{i,0}, \qquad \rho_{i,-1} = \rho_{i,0}, \qquad u_{i,-1} = -u_{i,0}, \qquad v_{i,-1} = -v_{i,0}
$$

2. **Wake cut ($j=0$, $i \in [0, 63]$ and $[256, 319]$):** Exact interior copy across paired cells:

$$
\mathbf{W}_{i,-1} = \mathbf{W}_{319-i,0}, \qquad \mathbf{W}_{i,-2} = \mathbf{W}_{319-i,1}
$$

3. **Far-field outer boundary ($j = N_\eta - 1$) & downstream wake outflow ($i = 0$, $i = N_\xi - 1$):**
   1D normal Riemann invariants (Kroll & Jain 1987; Thomas & Salas 1986 Eqs. 17–20). With outward unit normal $\mathbf{n}$:

$$
R^+ = V_{n,\text{int}} + \frac{2 a_{\text{int}}}{\gamma - 1}, \qquad R^- = V_{n,\text{ref}} - \frac{2 a_{\text{ref}}}{\gamma - 1}
$$

$$
V_{n,b} = \frac{1}{2}(R^+ + R^-), \qquad a_b = \frac{\gamma - 1}{4}(R^+ - R^-)
$$

   - **Subsonic inflow** ($V_{n,b} < 0$, $|V_{n,b}| < a_b$): tangential velocity $V_{t,b} = V_{t,\text{ref}}$ and entropy $s_b = p_{\text{ref}} / \rho_{\text{ref}}^\gamma$.
   - **Subsonic outflow** ($V_{n,b} \ge 0$, $|V_{n,b}| < a_b$): tangential velocity $V_{t,b} = V_{t,\text{int}}$ and entropy $s_b = p_{\text{int}} / \rho_{\text{int}}^\gamma$.
   - Recover $\rho_b = (a_b^2 / (\gamma s_b))^{1/(\gamma - 1)}$, $p_b = \rho_b a_b^2 / \gamma$, and $\mathbf u_b = V_{n,b}\mathbf{n} + V_{t,b}\mathbf{t}$. (*Note:* Thomas & Salas 1986 p. 1077 also note optionally redefining $a_b$ from constant $H_\infty$, with negligible effect on the computed solution.)
4. **Far-field point-vortex circulation correction — Exact Formulas & Quantitative Proof (key Phase 2 hypothesis for the 7–13% steady $C_L$ gap):**
   - Singh (1995, 1999) places the far-field at **$R_{\text{far}} = 12\text{–}18c$** and describes Kroll & Jain (1987) Riemann invariants **without** mentioning a point-vortex correction.
   - **Exact Thomas & Salas (1986, Eqs. 16a–c, p. 1076) point-vortex reference state** centered at the airfoil quarter-chord ${}(x_c, y_c) = (0.25, 0)$, with radius $r = \sqrt{(x - 0.25)^2 + y^2}$, polar angle $\theta = \mathrm{atan2}(y, x - 0.25)$ (measured CCW from the downstream chord line $+x$), and $\beta = \sqrt{1 - M_\infty^2}$:

$$
F = \frac{C_L}{4\pi}\,\frac{\beta}{r}\left[1 - M_\infty^2 \sin^2(\theta - \alpha)\right]^{-1}
$$

$$
\frac{U_{\text{ref}}}{U_\infty} = \cos\alpha + F\sin\theta, \qquad \frac{V_{\text{ref}}}{U_\infty} = \sin\alpha - F\cos\theta
$$

$$
a_{\text{ref}}^2 = a_\infty^2 + \frac{\gamma - 1}{2}\left(U_\infty^2 - U_{\text{ref}}^2 - V_{\text{ref}}^2\right), \qquad \rho_{\text{ref}} = \rho_\infty\left(\frac{a_{\text{ref}}}{a_\infty}\right)^{2/(\gamma-1)}, \qquad p_{\text{ref}} = \frac{\rho_{\text{ref}} a_{\text{ref}}^2}{\gamma}
$$

   - **Direct quantitative proof from Thomas & Salas (1986, Fig. 3, p. 1077):** On a finite O-mesh without the point-vortex correction, imposing uniform freestream on the outer boundary for supercritical NACA 0012 ($M_\infty = 0.80, \alpha = 1.25^\circ$) **lowers $C_L$ by ~7% at $R_{\text{far}} = 15c$** (~10% at $10c$, ~14% at $6c$, ~4% at $20c$; subcritical $M=0.63, \alpha=2^\circ$ loses ~2–3% at $15c$ and ~6% at $6c$). This matches both the sign and exact magnitude of the 7–13% steady $C_L$ overshoot noted in [`docs/repro-targets.md`](repro-targets.md) §3.2!
   - **Implementation:** Support both `farfield_vortex = false` (default, literal Singh 1995/1999) and `farfield_vortex = true` (exact Thomas & Salas Eqs. 16a–c) and quantify the exact $\Delta C_L$ and $\Delta x_s/c$ in Phase 2.

### 4.5 Full Approximation Storage (FAS) Multigrid
Verified from Singh (1995 §5.7), Singh (1999 §8), Martinelli & Jameson (1988 §5), Radespiel et al. (1990 pp. 1469–1470), and Swanson & Radespiel (1991 p. 700):
- **Hierarchy:** 3 or 4 levels ($320\times 64 \to 160\times 32 \to 80\times 16 \to 40\times 8$); coarse cell ${}(I, J)$ is the exact union of fine cells ${}(2I + p, 2J + q)$ for $p,q \in \{0,1\}$, with $\Omega_{2h} = \sum \Omega_h$.
- **Solution restriction (volume-weighted average):**

$$
\mathbf{W}_{2h}^{(0)} = \frac{1}{\Omega_{2h}} \sum_{p,q \in \{0,1\}} \Omega_{h,(2I+p,2J+q)}\, \mathbf{W}_{h,(2I+p,2J+q)}
$$

- **Residual restriction (exact flux-integral summation):**

$$
\mathbf{R}_{2h}^{\text{restr}} = \sum_{p,q \in \{0,1\}} \mathbf{R}_{h,(2I+p,2J+q)}
$$

  (Critical detail: because $\mathbf R_h$ is stored as the **integrated** flux balance $\mathbf Q_c + \mathbf Q_v - \mathbf{D}$ before dividing by $\Omega_h$, direct summation is exact and conservative; internal fine-cell face fluxes cancel identically.)
- **Forcing function:**

$$
\mathbf{P}_{2h} = \mathbf{R}_{2h}^{\text{restr}} - \mathbf{R}_{2h}(\mathbf{W}_{2h}^{(0)})
$$

  During coarse-grid RK smoothing, the total residual is $\mathbf R_{2h}(\mathbf W_{2h}^{(m)}) + \mathbf P_{2h}$, ensuring that when $\mathbf R_h = \mathbf{0}$, $\mathbf W_{2h}^{(0)}$ is an exact fixed point.
- **Turbulence viscosity & coarse viscous fluxes:** Compute $\mu_t$ **only on the finest grid** and transfer to coarse levels by simple averaging of the 4 constituent cells (Singh 1995 p. 902, 1999 p. 126; Martinelli & Jameson 1988 §5). Full viscous fluxes are evaluated on coarse grids using the restricted $\mu_t$ (with Swanson & Turkel 1987 p. 59's convective coarse-grid option also noted if needed).
- **Coarse-grid dissipation:** Configurable between Jameson/Martinelli fixed 2nd-difference dissipation ($\mathbf d_{i+1/2}^{\text{coarse}} = \epsilon_0 \Lambda_{i+1/2}(\mathop{\tilde{\mathbf W}}\nolimits_{i+1} - \mathop{\tilde{\mathbf W}}\nolimits_i)$, $\epsilon_0 \approx 0.05$, faster and smoother on coarse grids) and full JST.
- **Prolongation + constant-coefficient IRS smoothing (verified exact in Swanson & Radespiel 1991 p. 700 & Radespiel et al. 1990 Eq. 43, p. 1469):**
  Compute coarse correction $\Delta \mathbf W_{2h} = \mathbf W_{2h}^{\text{new}} - \mathbf W_{2h}^{(0)}$, prolongate to the fine grid via standard cell-centered 2D bilinear interpolation (weights $9/16, 3/16, 3/16, 1/16$ for interior fine cells; 1D/injection fallback at boundary edges, wrapping cleanly across the wake cut), then **smooth the prolongated correction using the factored implicit operator with constant coefficients $\epsilon_\xi = \epsilon_\eta = 0.2$** before updating $\mathbf W_h \leftarrow \mathbf W_h + \Delta \mathbf W_h^{\text{smooth}}$ (followed by optional post-smoothing sweep).
- **Cycle & coarse-sweep schedule:**
  - Martinelli & Jameson (1988 p. 5), Radespiel et al. (1990 p. 1469), and Swanson & Radespiel (1991 p. 700) all use a **fixed W-cycle** with **Full Multigrid (FMG)** startup.
  - **Coarse-grid robustness (Radespiel et al. 1990 Table 1, pp. 1469–1470):** Performing **2 RK time steps on coarse meshes** stabilizes separated transonic flows and converges a $321\times 65$ RAE 2822 mesh ($k^{(2)} = 1/2, k^{(4)} = 1/32$) to 0.1% $C_L$ in **31 cycles** (engineering accuracy in **40 cycles** — directly explaining Singh 2001 p. 248's statement *"all steady state computations are completed in 20–50 multigrid cycles"*!).
  - **Implementation:** Default to 4-level fixed W-cycle (with configurable 1 or 2 coarse sweeps, V-cycle, custom `(4,16,32)` sweep schedules, and FMG startup).

---

## 5. Baldwin-Lomax Algebraic Turbulence Model

### 5.1 Complete Equations in Solver Nondimensional Units
All factors of $Re_\infty$ have been verified dimensionally and numerically against a $Re = 10^7$ Coles wall-wake boundary layer:

- **Vorticity magnitude** (from cell-centered Green-Gauss velocity gradients):

$$
|\omega| = \left| \frac{\partial v}{\partial x} - \frac{\partial u}{\partial y} \right|
$$

- **Wall-normal distance $y$:** Arc length along each constant $i$ grid line from the airfoil wall node ${}(i+\frac{1}{2}, 0)$ to cell center ${}(i, j)$ (for airfoil stations $i \in [64, 255]$).
- **Inner layer** ($y \le y_{\text{crossover}}$):

$$
y^+ = y \sqrt{ Re_\infty \frac{\rho_w |\omega_{\text{ref}}|}{\mu_{l,w}} } \quad \left(\text{equivalently } y^+ = \frac{\sqrt{Re_\infty\,\rho_w\,\tau_{\text{ref}}}}{\mu_{l,w}}\, y\right), \qquad D(y) = 1 - \exp\!\left(-\frac{y^+}{A^+}\right), \qquad \ell = \kappa y D(y)
$$

$$
\mu_{t,\text{inner}} = Re_\infty\, \rho\, \ell^2 |\omega|
$$

  - **Swanson & Radespiel (1991, pp. 700–701) Separation Fix #1 (`bl_tau_mode`):** In the original Baldwin-Lomax (1978) formulation (`tau_wall`), $\tau_{\text{ref}} = \tau_w$ (equivalently $|\omega_w|$ at the wall cell ${}(i,0){}$), which vanishes at separation and reattachment points and artificially zeroes out inner eddy viscosity. Swanson & Radespiel replace $\tau_w$ in $y^+$ with the **maximum local laminar shear stress along the normal line**, $\tau_{\max} = \max_j (\mu_{l,j}|\omega_j|/Re_\infty)$ (`bl_tau_mode = tau_max`, default). Both `tau_max` and `tau_wall` (with a $10^{-12}$ floor) are exposed as configurable Phase 2/3 knobs.
- **Outer layer** ($y > y_{\text{crossover}}$):

$$
F(y) = y |\omega| D(y)
$$

  Let $F_{\max}$ and $y_{\max}$ be the peak of $F(y)$ and its wall distance along the normal line, and $U_{\text{dif}} = \mathop{(\sqrt{u^2 + v^2})}\nolimits_{\max} - \mathop{(\sqrt{u^2 + v^2})}\nolimits_{\min}$ (with $U_{\min} = 0$ on the airfoil surface):

$$
F_{\text{wake}} = \min\!\left(y_{\max} F_{\max},\; C_{wk} y_{\max} \frac{U_{\text{dif}}^2}{F_{\max} + 10^{-12}}\right)
$$

$$
F_{\text{kleb}}(y) = \left[ 1 + 5.5 \left( \frac{C_{\text{kleb}}\, y}{y_{\max}} \right)^6 \right]^{-1}
$$

$$
\mu_{t,\text{outer}} = Re_\infty\, K C_{cp}\, \rho\, F_{\text{wake}}\, F_{\text{kleb}}(y)
$$

- **Switching:** Marching outward from $j = 0$, use $\mu_{t,\text{inner}}$ until the first cell where $\mu_{t,\text{inner}} \ge \mu_{t,\text{outer}}$, and $\mu_{t,\text{outer}}$ for all cells beyond.
- **Constants & Swanson & Radespiel (1991) Fix #2 ($C_{wk}$ — CRITICAL for Phase 2 & Phase 3):**

$$
\kappa = 0.4, \qquad A^+ = 26.0, \qquad K = 0.0168, \qquad C_{cp} = 1.6, \qquad C_{\text{kleb}} = 0.3, \qquad C_{wk} \in \{0.25,\; 1.0\}
$$

  - **Verbatim finding from Swanson & Radespiel (1991, p. 701):** "Second, the constant $C_{WK}$, which is used in the outer-layer eddy viscosity, is changed from 0.25 to 1.0. If this value is too low in the case of transonic flows, convergence may not be possible, due to motion of the shock wave."
  - **Reproduction implication:** Because Singh (2001) uses **steady-solver shock-motion non-convergence as his buffet-onset criterion**, whether a Baldwin-Lomax code uses $C_{wk} = 0.25$ (original Baldwin-Lomax) or $C_{wk} = 1.0$ (NASA/DLR convergence fix) can directly suppress or shift the onset angle $\alpha_{\text{onset}}$! We default to original $C_{wk} = 0.25$ and explicitly test $C_{wk} = 0.25$ vs. $1.0$ in both Phase 2 and Phase 3. (Similarly, Singh 1999 §10.1 p. 129 highlighted tuning $C_{\text{kleb}}$ for skin friction; both $C_{\text{kleb}}$ and $C_{wk}$ are runtime parameters.)
  - **Known SBLI behavior:** Martinelli & Jameson (1988, pp. 6–7), Radespiel et al. (1990, p. 1471), and Swanson & Radespiel (1991, p. 702) all document that algebraic equilibrium Baldwin-Lomax underpredicts separation extent in strong SBLI (e.g., RAE 2822 Case 10), placing the shock somewhat downstream of experiment relative to nonequilibrium models (Johnson-King). This must be borne in mind when comparing computed shock positions against McDevitt & Okuno (1985) vs. Singh (2001).

### 5.2 $F_{\max}$ Search in Shocked & Separated Boundary Layers (Degani-Schiff Safeguard)
In transonic shock-boundary-layer interaction (SWBLI), a naive global maximum of $F(y)$ along the entire $\eta$-line frequently locks onto either (a) spurious vorticity generated across the oblique/normal shock foot far outside the boundary layer, or (b) the detached shear layer above a separation bubble, causing catastrophic overprediction of $y_{\max}$ and $\mu_t$.

We implement two configurable modes:
1. **Degani-Schiff (1986) first-peak search (default):**
   - Limit search to $y \le y_{\text{cut}}$ (e.g., $y_{\text{cut}} = 0.20 c$) and skip the first 1–2 sublayer cells ($j \ge 1$) to avoid discrete wall-stencil noise.
   - Track running peak $F_{\text{peak}}$ moving outward from the wall; once a local peak is passed and $F(y_j) < f_{\text{ds}} F_{\text{peak}}$ (standard $f_{\text{ds}} = 0.9$), stop searching and lock ${}(F_{\max}, y_{\max})$ to that boundary-layer peak (with quadratic 3-point interpolation around the peak cell to eliminate grid-jumping jitter during pseudo-time iterations!).
   - In addition, clamp the search below any shock cell where the streamwise pressure sensor $\nu^\xi > 0.05$ outside the inner $y < 0.02c$ layer, preventing shock-foot vorticity from hijacking $F_{\max}$.
2. **Global maximum within $y \le y_{\text{cut}}$ (`bl_fmax_mode = global`):** Included for Phase 2 sensitivity comparison against Degani-Schiff.

### 5.3 Wake Treatment ($i \in [0, 63]$ and $i \in [256, 319]$)
In the wake behind the sharp trailing edge:
- There is no solid wall, so Van Driest damping is turned off ($D(y) \equiv 1$, $F(y) = y|\omega|$) and only the **outer formulation** $\mu_t = \mu_{t,\text{outer}}$ is applied across the wake.
- **Wake centerline distance:** At each wake station pair ${}(i, 319-i)$, locate the wake minimum-velocity cell (for symmetric/lightly loaded wakes this sits near the wake cut $j=0$; at angle of attack the wake deflects slightly downward/upward) and measure $y$ from that minimum-velocity locus (with `wake_y_mode = grid_cut` vs. `min_vel` selectable), using $U_{\min} = \mathop{(\sqrt{u^2 + v^2})}\nolimits_{\min}$ in $U_{\text{dif}}$.
- **Streamwise smoothing/relaxation across TE (optional knob):** Standard Baldwin-Lomax jumps discontinuously at the TE when switching from wall to wake; optional exponential relaxation $\mu_t^{\text{wake}} = \mu_{t,\text{TE}} + (\mu_{t,\text{eq}} - \mu_{t,\text{TE}})(1 - e^{-(x-1)/\lambda_w})$ (Waskiewicz / Blazek) can be toggled in Phase 2 if wake oscillations appear.

### 5.4 Transition Treatment
McDevitt & Okuno (1985) performed **untripped** high-Reynolds-number tests at $Re = 10^7$ (natural transition very close to the leading edge), and Singh (2001) does not specify a forced trip point (unlike Singh 1995 Table 2, which explicitly reported forced $x_{\text{tr}}$ when used). We implement three modes:
1. **`fully_turbulent` (default):** Turbulence active everywhere on airfoil and wake ($x_{\text{tr}} = 0$).
2. **`bl_natural`:** Original Baldwin-Lomax (1978) built-in criterion: set $\mu_t = 0$ along any station $i$ where $\max_j(\mu_{t,\text{inner/outer}}) / \mu_\infty < C_{\mu tm} = 14$.
3. **`forced`:** Set $\mu_t = 0$ for $x/c < x_{\text{tr}}$ (e.g., $x_{\text{tr}} = 0.03$ or $0.05$) with smooth ramp over 2–3 cells.

---

## 6. Concrete Phase 1–2 Implementation & Verification Plan

### 6.1 Proposed Repository Architecture
All compiled artifacts go into gitignored `build/`; Python tooling and tests run via `uv run ...`.

```text
grids/
├── generate_cgrid.py       # Algebraic 321x65 C-grid generator (Plot3D/binary + diagnostics JSON)
└── inspect_grid.py         # Quality & metric check plots (orthogonality, y1, stretching, LE/TE zoom)

src/
├── CMakeLists.txt          # C++20 (-O3 -march=native -fopenmp -Wall -Wextra) -> build/singh_ns
├── config.hpp / .cpp       # Key-value/JSON run configuration & CLI overrides
├── grid.hpp / .cpp         # Grid loader, 4-level coarsening, metrics, wake-cut pairing
├── state.hpp               # 2D SoA/AoS conservative & primitive arrays with 2 ghost layers
├── flux.hpp / .cpp         # Central convective flux, auxiliary-cell full viscous flux, Sutherland
├── dissipation.hpp / .cpp  # JST + Martinelli scaling, A1/B1/B3 boundary stencils, Eq. 7/15 option
├── turbulence.hpp / .cpp   # Baldwin-Lomax (tau_max/tau_wall, Degani-Schiff, wake, transition, C_kleb/C_wk)
├── boundary.hpp / .cpp     # Adiabatic wall, wake-cut copy, Kroll-Jain Riemann + Thomas-Salas vortex BC
├── smoother.hpp / .cpp     # Local dt, variable-coeff Martinelli IRS (Thomas), 5-stage hybrid RK
├── multigrid.hpp / .cpp    # 3/4-level FAS V/W-cycle, restriction, eps=0.2 IRS-smoothed prolongation, FMG
├── io.hpp / .cpp           # Force integration (CL, CDp, CDv, CM), surface Cp/Cf, probes, binary restart
└── main.cpp                # Single-run and alpha-continuation driver

tests/
├── test_grid.py            # Grid positivity, symmetry, wake-cut identity, 4-level divisibility, y1/Rfar
├── test_solver_basics.py   # Freestream preservation (<1e-13), alpha=0 symmetry (|CL|<1e-10)
├── test_viscous_bl.py      # Inviscid NACA 0012, laminar NACA 0012 (Re=5000 sep@0.811), flat-plate Blasius, BL sanity
└── test_convergence.py     # Steady transonic residual drop (>=5 orders) & SG vs. MG consistency

experiments/
├── phase2_steady/          # Configs & compact CSV summaries for steady baselines + OFAT sensitivity
└── phase3_buffet/          # (Phase 3 only — not touched until Phase 2 passes)
```

### 6.2 Phase 1 — Grid & Solver Verification Gates (All Must Pass Before Phase 2)
1. **Grid Verification (`test_grid.py`):**
   - Strictly positive cell areas $\Omega_{i,j} > 0$ on all 4 multigrid levels.
   - Exact geometric conservation identity $\max |\sum_{f=1}^4 \vec S_f| < 10^{-14}$.
   - Exact wake-cut node identity $\max \|\mathbf{x}(i,0) - \mathbf{x}(320-i,0)\| < 10^{-15}$ for $i \in [0, 64]$.
   - Exact upper/lower airfoil mirror symmetry $\max |y(160-k, j) + y(160+k, j)| < 10^{-15}$ for all $k, j$.
   - Verified $y_1$, stretching ratio $r \le 1.28$, $R_{\text{far}}$, and minimum interior angle near LE/TE.
2. **Freestream Preservation (`test_solver_basics.py`):**
   - Initialize uniform freestream ($M_\infty = 0.725, \alpha = 3.5^\circ$, inviscid wall / farfield-only check and full-domain 1-step interior check): interior convective + viscous + JST residual norm $< 10^{-13}$ (double precision).
3. **Zero-Incidence Symmetry (`test_solver_basics.py`):**
   - Run full turbulent RANS + Baldwin-Lomax + IRS + 4-level multigrid on the $321 \times 65$ NACA 0012 grid at $M_\infty = 0.725, \alpha = 0^\circ, Re = 10^7$: verify $|C_L| < 10^{-10}$ and $\max_x |C_{p,\text{up}}(x) - C_{p,\text{lo}}(x)| < 10^{-10}$. (Catches any subtle asymmetry in auxiliary dual-cell indexing, wake-cut ghost copying, IRS sweep direction, or Baldwin-Lomax $F_{\max}$ search!)
4. **Independent Inviscid & Laminar Solver Verification (`test_viscous_bl.py`):**
   - **Inviscid transonic NACA 0012 ($M_\infty = 0.80, \alpha = 1.25^\circ$, `farfield_vortex = true`):** Verify against Thomas & Salas (1986, Fig. 6: $C_L = 0.358, C_D = 0.0226$) and Swanson & Turkel (1987, Table I, Martinelli scaling Eq. 17: $C_L = 0.3567, C_D = 0.0234$) — also directly verifies our Thomas & Salas point-vortex BC by confirming the ~7% lift drop when `farfield_vortex = false` at $R_{\text{far}} = 15c$!
   - **Laminar NACA 0012 ($M_\infty = 0.50, Re = 5000, \alpha = 0^\circ$, full NS without turbulence model):** Verify against Swanson & Turkel (1987, p. 60, Figs. 5–8): symmetric separation on upper/lower surfaces at **$x/c \approx 0.811$**, symmetric wake recirculation bubble, and zero trailing-edge pressure recovery. (Directly verifies the auxiliary dual-cell viscous discretization and wall boundary condition on the actual NACA 0012 C-grid!)
   - **Turbulent $Re = 10^7$ NACA 0012 diagnostic:** Verify wall $y^+ \approx 1$, smooth $\mu_t/\mu_\infty \sim O(200\text{–}1000)$ inside boundary layer, zero spurious $\mu_t$ in inviscid freestream, and clean skin-friction profile.
5. **Steady Convergence & Single-Grid vs. Multigrid Equivalence (`test_convergence.py`):**
   - On a steady transonic baseline ($M_\infty = 0.725, \alpha = 3.5^\circ, Re = 10^7$), confirm $\ge 5$ orders of magnitude drop in $\log_{10}\\lvert \mathbf R_\rho\\rvert_2$ with 4-level multigrid (reaching engineering accuracy in ~30–60 cycles), and verify converged $C_L$ and $C_p(x)$ match a single-grid reference run to $< 10^{-4}$.

### 6.3 Phase 2 — Steady Pre-Onset Calibration, Independent Cross-Checks & Sensitivity Matrix
Lock down all **5 Singh (2001) steady pre-onset targets** from [`AGENTS.md`](../AGENTS.md) and [`docs/repro-targets.md`](repro-targets.md) **before** running any Phase 3 buffet onset sweeps:

| Case | $M_\infty$ | $\alpha$ | Target $C_L$ (Singh 2001) | Target Local Pressure $p^{\ast}$ (and $C_p$) | Shock Location Constraint |
| :--- | :---: | :---: | :---: | :---: | :--- |
| S1 | 0.725 | $3.5^\circ$ | $\approx 0.543$ | — | Steady, attached/mild SBLI |
| S2 | 0.725 | $4.5^\circ$ | $\approx 0.660$ | — | Steady |
| S3 | 0.725 | $4.7^\circ$ | $\approx 0.680$ | — | Marginally steady (tiny wiggles) |
| S4 | 0.775 | $2.5^\circ$ | $\approx 0.431$ | $p^{\ast}(0.524) \approx 0.695$ ($C_p \approx -0.989$) | $x_s / c > 0.524$ |
| S5 | 0.800 | $1.4^\circ$ | $\approx 0.264$ | $p^{\ast}(0.748) \approx 1.100$ ($C_p \approx -0.032$) | $x_s / c < 0.748$ |

**Independent Turbulent NACA 0012 Literature Cross-Checks (from downloaded primary papers):**
In addition to S1–S5, validate our turbulent RANS + Baldwin-Lomax solver against two independent NACA 0012 benchmarks to isolate implementation accuracy from Singh-specific settings:
1. **Martinelli & Jameson (1988, Table 1, p. 11)** — NACA 0012 at $M_\infty = 0.70, Re = 9\times 10^6, x_{\text{tr}} = 0.05$, Baldwin-Lomax, $320\times 64$ C-grid (with far-field vortex BC):
   - $\alpha = 1.49^\circ$: $C_L = 0.2517, C_{dp} = 0.0022, C_{df} = 0.0059, C_{dt} = 0.0081$ (Harris exp.: $C_L = 0.241, C_d = 0.0079$).
   - $\alpha = 3.00^\circ$: $C_L = 0.4836, C_{dp} = 0.0090, C_{df} = 0.0059, C_{dt} = 0.0150$.
   - $\alpha = 4.00^\circ$: $C_L = 0.6445, C_{dp} = 0.0207, C_{df} = 0.0043, C_{dt} = 0.0256$.
   - $\alpha = 5.00^\circ$: $C_L = 0.7577, C_{dp} = 0.0378, C_{df} = 0.0045, C_{dt} = 0.0423$.
2. **McDevitt & Okuno (1985) `NASA TP-2485` — Full Tabulated $Re \approx 10^7$ Experimental $C_p(x)$ Across All 3 Mach Numbers** (complete tap tables verified from Figs. 16e–f, 17f, 18f, plus free-air $C_n/\alpha$ in Fig. 21 and shock-base locations in Fig. 34; tabulated in [`docs/repro-targets.md`](repro-targets.md)):
   - **Data Set 6 (Fig. 18f):** $M_\infty = 0.726, \alpha = 3.91^\circ, Re = 9.3\times 10^6$ — upper shock at $x_s/c \approx 0.30\text{–}0.35$, peak $C_p = -1.522$ ($x=0.30$), $C_p(0.50) = -0.550$, TE $C_p = +0.181$; free-air $C_n/\alpha \approx 0.162/\text{deg}$.
   - **Data Set 5 (Fig. 17f; also Bartels 1998 Fig. 11 & Edwards 1993 Fig. 4a):** $M_\infty = 0.775, \alpha = 2.05^\circ, Re = 9.9\times 10^6$ — upper shock at $x_s/c \approx 0.45\text{–}0.50$, peak $C_p = -1.182$ ($x=0.45$), $C_p(0.55) = -0.497$, TE $C_p = +0.212$; free-air $C_n/\alpha \approx 0.195/\text{deg}$.
   - **Data Set 4 (Figs. 16e–f):** $M_\infty = 0.805, \alpha = 1.00^\circ, Re = 8.3\times 10^6$ (upper shock $x_s/c \approx 0.50\text{–}0.55$, peak $C_p = -1.056$) and $M_\infty = 0.793, \alpha = 1.00^\circ, Re = 10.3\times 10^6$ (upper shock $x_s/c \approx 0.55\text{–}0.60$, peak $C_p = -1.117$); free-air $C_n/\alpha \approx 0.215/\text{deg}$.
   - *Key Phase 2 diagnostic insight:* Comparing McDevitt & Okuno Fig. 21 free-air $C_n$ to Singh (2001) steady $C_L$ shows a monotonic Mach-dependent offset (**$-4.2\%$ at $M=0.725$, $-11.7\%$ at $M=0.775$, $-12.3\%$ at $M=0.800$**)—matching the exact Mach-amplifying lift loss from omitting a far-field point-vortex BC on a $12\text{–}18c$ mesh (Thomas & Salas 1986 Fig. 3).
   - *Phase 3 Fig. 8 reference:* Bartels (1998, `NASA/TP-1998-206908`, Fig. 23) + McDevitt & Okuno (`TP-2485`, Fig. 25f & Table 4) + Edwards (1993, Table 1) now supply all clean overlay coordinates in [`docs/repro-targets.md`](repro-targets.md). (*Note also Bartels 1998 Fig. 25–26, pp. 28–29:* Bartels' own time-accurate TLNS SA / $k\text{-}\omega$ SST runs damped out on NACA 0012 whereas IBL and Singh's steady Baldwin-Lomax solver exhibited sustained oscillations.)

**Structured OFAT Sensitivity Sweep (recorded in `experiments/phase2_steady/` and documented in `docs/phase2-validation.md`):**
Run around our primary baseline configuration (`R_far=15c`, `y1=5e-6`, `te=mod_x4`, `farfield_vortex=false`, `bl_tau_mode=tau_max`, `bl_transition=fully_turbulent`, `bl_fmax=degani_schiff`, `C_kleb=0.3`, `C_wk=0.25`, `jst_wall=B1`, `jst_4th=face`, `jst_sensor=2pt`, `sigma=0.5`, `jst_energy=rhoH`, `k2=0.5`, `k4=1/32`) on anchors **S1, S4, S5**, varying one factor at a time:
1. **Far-field vortex BC & domain size:** `farfield_vortex = false` vs. `true` at $R_{\text{far}} \in \{12c, 15c, 18c\}$ (directly tests the 4–12% Mach-growing $C_L$ gap between Singh and McDevitt & Okuno Fig. 21, backed by Thomas & Salas 1986 Fig. 3).
2. **NACA 0012 TE closure:** Modified $x^4$ ($-0.1036$) vs. NASA TMR scaled ($s_0 = 1.008930411365$).
3. **Wall-normal spacing & grid refinement:** $y_1 \in \{1\times 10^{-6}, 5\times 10^{-6}, 1\times 10^{-5}\}c$ plus a $641 \times 129$ grid check on S1/S4 to quantify spatial discretization error.
4. **Baldwin-Lomax parameters & Swanson-Radespiel fixes:** `bl_tau_mode` (`tau_max` vs. `tau_wall`); **$C_{wk} \in \{0.25, 1.0\}$**; transition (`fully_turbulent` vs. `bl_natural` vs. `forced x_tr=0.03`); $C_{\text{kleb}} \in \{0.3, 0.35, 0.4\}$; `degani_schiff` vs. `global` $F_{\max}$; wake centerline `grid_cut` vs. `min_vel`.
5. **JST dissipation & boundary stencil details:** Wall stencil (`B1` vs. `B3`); 4th-diff form (Eq. 7 face-centered vs. Swanson & Turkel Eq. 15 cell-centered); pressure sensor (`2pt` vs. `4pt`); aspect-ratio exponent $\sigma \in \{0.5, 2/3\}$; $\rho H$ vs. $\rho E$; $k^{(4)} \in \{1/64, 1/32\}$.
6. **Multigrid invariance:** Verify V-cycle, W-cycle (1 vs. 2 coarse sweeps), and single-grid converge to the identical steady state ($\Delta C_L < 10^{-4}$).

**Phase 2 Exit Gate (before Phase 3):**
- All 5 steady targets S1–S5 converge cleanly without spurious oscillations, and the Martinelli & Jameson (1988) $M=0.70$ NACA 0012 cross-check agrees within $\le 2\%$ on $C_L$.
- Steady $C_L$ within $\le 3\%$ of Singh (2001) across S1–S5, local pressures $p^{\ast}(0.524)$ (S4) and $p^{\ast}(0.748)$ (S5) within $\le 2\%$, and full surface $C_p(x)$ / shock locations cross-checked directly against all three McDevitt & Okuno (1985) `NASA TP-2485` $Re \approx 10^7$ tap tables (Figs. 16e–f, 17f, 18f) and Fig. 34.
- Any remaining discrepancy is attributed quantitatively to specific verified modeling choices in `docs/phase2-validation.md`.

(*Note for Phase 3 — connecting to the Dec 26 email thread notes:* Once Figs. 1–8 are reproduced, our planned Phase 3 sensitivity checks—varying CFL, multigrid cycle vs. single-grid, $k^{(4)}$, and $C_{wk}$ across the onset boundary—will directly test whether the observed transition at $M_\infty = 0.725, \alpha \approx 4.7^\circ\text{–}4.8^\circ$ is invariant to the steady iterative operator [consistent with an underlying physical Hopf bifurcation, H1] or shifts with pseudo-time/multigrid parameters [Neimark-Sacker / physical-numerical interaction, H2/H3].)
