# Recovered Implementation Details (`RD-*`)

This catalog documents every numerical, physical, mesh, and runtime detail recovered from J. P. Singh's original NAL archive (`SRC-NAL-CODE`, `SRC-NAL-EDD`, `SRC-NAL-INP`, `SRC-NAL-MS`) and contrasts it against the published paper (`SRC-PUB`) and our independent C++20 rebuild (`src/`).

Confidence tags: `[C]` directly read from Fortran source or input deck; `[M]` stated in manuscript or correspondence; `[I]` inferred from geometry or executable runs; `[v?]` indicates a detail where the archived Aug–Oct 2001 file may differ from an earlier May 2000 state (resolved where tested under `RUN-*`).

---

## 1. Time Stepping & Precision (`TS`)

### RD-TS-01 — 5-stage Runge–Kutta coefficients and hybrid dissipation blending [C]
- **Source:** `SRC-NAL-CODE` (`cod1.f`, `subroutine ruku5`, L4550–4645)
- **Detail:** Hybrid 5-stage Runge–Kutta scheme with stage coefficients `ark = (1/4, 1/6, 3/8, 1/2, 1)`. Viscous fluxes (`visc2`) are evaluated once per step at stage 1 (`mrk = 1`) and frozen for stages 2–5 on every grid level (`nson(nb) .ne. 0`). Artificial dissipation (`dissj` when `idis = 1`) is evaluated at stages 1, 3, and 5 and blended with `g3 = 0.56`, `g5 = 0.44` (`gam(2,2) = 0.56`, `gam(3,3) = 0.44`, `gam(2,1) = 0.44`, `gam(3,1) = 0.44*0.56`, `gam(3,2) = 0.56*0.56`). Marked `change acc. JPSINGH`: on `nvcycl = 0` or during residual evaluation (`ires = 1`), blending is bypassed.
- **Paper says:** Refers to Singh (1995, 1999) for the 5-stage Runge–Kutta cell-centered finite-volume scheme; omits stage blending weights.
- **Repo today:** `src/config.hpp` L50–51 & `src/smoother.cpp` L247–305 use identical `ark`, `rk_beta = 0.56`, `rk_gamma = 0.44`, viscous evaluation at stage 1, and dissipation at stages 1, 3, 5. **Match.**
- **Implication:** Time-stepping stage structure is already faithfully reproduced in `src/`.

### RD-TS-02 — Local timestep scaling (`h8 = 4`) and 10,000× `Δt` cap [C]
- **Source:** `SRC-NAL-CODE` (`cod1.f`, `subroutine step2`, L5255–5320); `SRC-NAL-INP` (`input`, L20)
- **Detail:** Local timestep is computed as `ddt(i,k) = min(10000*dtt_min, cfl / (q1 + q2))`, where `q1 = (|u·S1 + w·S1z| + |u·S3 + w·S3z| + c(|S1| + |S3|)) / (vol * h8)` with `h8 = 4.0` for `nrk = 5`, and `q2 = ((|S1|^2 + |S3|^2) * qmu / vol^2) / (0.72 * pra * rein / gamma * rho)`. Because the archive input specifies `CFL = 1.20`, dividing the convective spectral radius by `h8 = 4.0` yields an **effective convective CFL of `4 × 1.20 = 4.80`** (matching the ~5 effective CFL of 5-stage RK with IRS). Note that `qmu = mu_l + mu_t` enters `q2` with `hpr = 0.72 * Pr * Re / gamma` (using laminar `Pr = 0.72` rather than `Pr_t = 0.90` for the turbulent part in the `Δt` estimate).
- **Paper says:** States local time stepping is used; does not give the `h8 = 4` convention or `10000*dtt` cap.
- **Repo today:** `src/config.hpp` L45 sets `cfl = 5.0` directly (`src/smoother.cpp` L97 uses `dt = cfl * vol / (lxi + leta + cv_visc * lv_sum)` with `cv_visc = 4.0` and separate `Pr`/`Pr_t`, no `10000*dtt` cap). **Differs slightly** (4.80 vs 5.00 effective CFL; see `RD-IRS-01` for the much larger IRS consequence of `cfl = 1.20`!).
- **Implication:** Explains why the archive input deck lists `CFL = 1.20` while running at effective `CFL = 4.80`.

### RD-TS-03 — Sutherland viscosity constant (`st = 0.395`) [C]
- **Source:** `SRC-NAL-CODE` (`cod1.f`, `reads` L4181, `step2` L5268); `SRC-NAL-INP` (`input`, L16)
- **Detail:** Nondimensional Sutherland law `qmu = T^(3/2) * (1 + st) / (st + T)` with `st = 0.395` in `input` (corresponding to `T_inf ≈ 279.5 K` for `S = 110.4 K`).
- **Paper says:** Not stated.
- **Repo today:** `src/config.hpp` L27 uses `t_inf = 288.15 K` → `S* = 110.4 / 288.15 = 0.383134`. **Minor difference** (~0.3% in `mu_l` at transonic wall temperatures).
- **Implication:** Negligible effect on transonic buffet onset, documented for completeness.

### RD-TS-04 — IEEE 32-bit single-precision (`REAL*4`) arithmetic [C]
- **Source:** `SRC-NAL-CODE` (`cod1.f`, e.g., L10, L1026: `c implicit real*8(a-h,o-z)` commented out throughout)
- **Detail:** All real arrays and solver arithmetic default to Fortran `REAL*4` (single precision, ~7 decimal digits). In all 13 reference runs (`RUN-01`), the L2 density residual stalls near `~8×10⁻⁴` (relative) rather than converging to `10⁻¹⁰`, and pre-onset lift histories retain low-level single-precision/turbulence jitter (`ΔC_L,p-p ≈ 5×10⁻⁵` to `2×10⁻³`).
- **Paper says:** Not stated; Fig. 1 shows visually flat steady lift traces on a `[0.50, 0.70]` scale where `~10⁻³` jitter is sub-pixel.
- **Repo today:** `src/` uses `double` (`REAL*8`) throughout, converging steady residuals to `10⁻⁵`–`10⁻¹⁰`. **Differs.**
- **Implication:** Single-precision truncation is a likely contributor to the `~10⁻⁴` residual floor, though post-onset oscillations at `M=0.725 α=5.4°` (`ΔC_L = 0.008`) and `M=0.800 α=2.0°` (`ΔC_L = 0.0021`, which vanishes when `C_kleb = 0.30` in `RUN-02`) are dynamically real, not pure roundoff.

---

## 2. Artificial Dissipation (`DISS`)

### RD-DISS-01 — JST coefficients (`k2 = 0.5`, `k4 = 1/32`) and Martinelli `σ = 0.67` [C]
- **Source:** `SRC-NAL-CODE` (`cod1.f`, `subroutine dissj`, L1145–1310, specifically L1202, L1208, L1272–1274); `SRC-NAL-INP` (`input`, L20, L22)
- **Detail:** With `idis = 1`, `dissj` hard-codes `zkap2 = 0.5` and `zkap4 = 1./32.` (note: `e22`/`e44` in `input` L18 are used only by the Yoon–Kwak option, and `DIS2`/`DIS4` in L24 are not used by `dissj`). Martinelli directional eigenvalue scaling uses `volm = ewi * (1 + (volm1/ewi)^sigma)` with `sigma = 0.67` from `input` L20 (matching Martinelli & Jameson 1988, `σ = 2/3`).
- **Paper says:** Cites Martinelli & Jameson (1988) and Singh (1995, 1999); does not print numerical values of `k2`, `k4`, or `σ`.
- **Repo today:** `src/config.hpp` L36–38 has `k2 = 0.5`, `k4 = 1/32` (**match**), but default `sigma = 0.5` (**differs** from archive `0.67`).
- **Implication:** Switching `sigma` from `0.5` to `0.67` increases streamwise dissipation in stretched boundary-layer cells.

### RD-DISS-02 — Energy dissipation applied to `ρE` (not `ρH`) [C]
- **Source:** `SRC-NAL-CODE` (`cod1.f`, `subroutine dissj`, L1284–1286)
- **Detail:** Fourth- and second-difference dissipative fluxes for the energy equation operate directly on total energy `re(i,k,lvl)` (`ρE`), not total enthalpy `ρH = ρE + p`.
- **Paper says:** Not stated.
- **Repo today:** `src/config.hpp` L42 defaults to `jst_energy = "rhoH"` (an optional `"rhoE"` mode is already implemented in `src/dissipation.cpp`). **Differs in default.**
- **Implication:** Testable immediately in `src/` via `jst_energy = rhoE`.

### RD-DISS-03 — Zero boundary dissipative fluxes with one-sided wall pressure switch [C]
- **Source:** `SRC-NAL-CODE` (`cod1.f`, `subroutine dissj`, L1235–1255, L1295–1310)
- **Detail:** Dissipative fluxes through all domain boundaries (`k = 1`, `i = 1`, `i = il`, `k = kl`) are explicitly set to `0.0`. The pressure switch at the adjacent interior face uses a standard 2-point second-difference sensor `|p(i+1) - 2p(i) + p(i-1)| / (|p(i+1)| + 2|p(i)| + |p(i-1)|)`, with a 4-point one-sided formula at `i = il` (L1295–1298).
- **Paper says:** Not stated.
- **Repo today:** `src/dissipation.cpp` L111–260 uses `jst_wall = "B1"` (zero wall dissipative flux) and `jst_sensor = "2pt"`. **Match** in core wall behavior.
- **Implication:** Wall dissipation stencil in `src/` aligns well with `cod1.f`.

### RD-DISS-04 — Full JST dissipation used on coarse multigrid levels [C]
- **Source:** `SRC-NAL-CODE` (`cod1.f`, `subroutine ruku5`, L4612–4624)
- **Detail:** `ruku5` calls the identical `dissj` routine on every multigrid level (`lvl = 1..lvmx`); there is no separate fixed-coefficient second-difference coarse-grid dissipation operator.
- **Paper says:** Not stated.
- **Repo today:** `src/config.hpp` L61 defaults to `coarse_dissipation = "fixed_2nd"` (`coarse_eps0 = 0.20`), though `"full_jst"` is implemented. **Differs in default.**
- **Implication:** Directly impacts coarse-grid driving in multigrid; directly testable via `coarse_dissipation = full_jst`.

---

## 3. Implicit Residual Smoothing (`IRS`)

### RD-IRS-01 — Variable-coefficient IRS (`coefsm_old`) uses unscaled `cfl = 1.20` [C]
- **Source:** `SRC-NAL-CODE` (`cod1.f`, `subroutine coefsm_old`, L1024–1095; `subroutine avgres`, L8–160); `SRC-NAL-INP` (`input`, L20, L22)
- **Detail:** With `iavg = 1` and `irs = 0` (last column of `input` L22), `coefsm_old` computes `phix = (1 + (ewk/ewi)^sigma)*ewi`, `phiz = (1 + (ewi/ewk)^sigma)*ewk`, `temp = cfl / (ewi + ewk)`, and `epsx = max(0.25*((temp*phix)^2 - 1), 0)`, `epsy = max(0.25*((temp*phiz)^2 - 1), 0)`. Crucially, `temp` uses the raw input `cfl = 1.20` (NOT `4 * 1.20 / 2.5 ≈ 2.0`), so IRS smoothing weights are much smaller in isotropic cells (`eps = 0`) and only activate (`eps > 0`) in high-aspect-ratio cells where `1.20 * phi / (ewi + ewk) > 1`. `avgres` solves decoupled tridiagonal systems along `i` and `k` (no coupled wake-cut tridiagonal).
- **Paper says:** Mentions implicit residual smoothing per Jameson & Baker / Martinelli & Jameson.
- **Repo today:** `src/smoother.cpp` L68–108 uses `cfl_ratio = cfl / cfl_star = 5.0 / 2.5 = 2.0` (yielding `eps ~ 0.75` everywhere) and couples the C-grid wake cut (`irs_coupled_wake = true`). **Differs substantially.**
- **Implication:** The repo's IRS smooths far more strongly across the entire field than `cod1.f`'s `coefsm_old` at `cfl = 1.20`.

---

## 4. Multigrid (`MG`)

### RD-MG-01 — 3-level V-cycle with asymmetric `32 / 16 / 4` down-sweep schedule [C]
- **Source:** `SRC-NAL-CODE` (`cod1.f`, main program `ns2d_mg`, L3690–3835; `reads` L4224–4225); `SRC-NAL-INP` (`input`, L12, L28, L30)
- **Detail:** Archive `input` sets `LVMX = 3` (levels `1` coarsest to `3` finest), `VW IFMG(1) = 10` (parsed as `ivwcyc = 1` = V-cycle, `ifmg = 0` after initial FMG startup), `ntdown = (32, 16, 4)` (32 RK5 sweeps on coarsest level 1, 16 on intermediate level 2, 4 on finest level 3), and `ntup = (1, 1, 1)` (1 post-sweep on intermediate level 2 during prolongation). Work units accumulate as `4^(lvl - lvmx)` per RK5 sweep: each V-cycle costs `4*1 + (16+1)*0.25 + 32*0.0625 = 4 + 4.25 + 2.0 = 10.25 WU` (verified directly against `fort.79`: cycle 1 = 4.00 WU, cycle 2 = 14.25 WU, cycle 3 = 24.50 WU, …, cycle 400 = 4093.75 WU). Thus Singh's 2000 WU plots span ~195 V-cycles.
- **Paper says:** States 3-level FAS multigrid (with 4-level/W-cycle notation sometimes discussed in earlier NAL papers), reports histories in Work Units up to 1500–2000 WU, and notes steady cases settle in 20–50 cycles (~200–500 WU).
- **Repo today:** `src/config.hpp` L54–60 defaults to 4-level W-cycle `1/1/2/0`; Phase 3 buffet sweeps used 2-level V-cycle (`1.5 WU/cycle`). **Differs markedly.** (Note: `mg_custom_sweeps` already exists in `src/config.hpp` L60!)
- **Implication:** Spending `4` sweeps on the fine grid plus `16+1` and `32` sweeps on coarse grids per V-cycle (`10.25 WU/cycle`) dramatically changes pseudo-time transfer and damping relative to 2L-V `1/1` or 4L-W `1/1/2/0`.

### RD-MG-02 — Volume-weighted restriction (`coarse_old`), bilinear prolongation, 9-point explicit correction smoothing (`smooft`), and state clamping [C]
- **Source:** `SRC-NAL-CODE` (`cod1.f`, `coarse_old` L838–965, `refint` L4295, `rlilin` L4504, `smooft` L4768–4811, main loop L3782–3805); `SRC-NAL-INP` (`input`, L22: `ITEST = 1`)
- **Detail:**
  1. `ITEST = 1` selects `coarse_old`, which performs volume-weighted restriction of conserved variables `(r, ru, rw, re)` **and eddy viscosity `eps`** to the coarse level, and computes the FAS forcing function once before coarse sweeps.
  2. Prolongation computes coarse corrections (`incorr`), interpolates bilinearly (`refint`/`rlilin`), and applies an **explicit 9-point `[1,2,1]⊗[1,2,1]/16` filter** (`smooft`, L4768–4811) rather than implicit tridiagonal IRS.
  3. After adding the correction to the fine grid (`L3782–3798`, marked `introduced acc. JP Singh`), primitive variables are clamped against stagnation ceilings: `T <= T_tot`, `p <= p_tot`, `rho <= rho_tot`.
- **Paper says:** Not detailed.
- **Repo today:** `src/multigrid.cpp` uses implicit constant-coefficient IRS (`mg_prolong_irs_eps = 0.2`) on prolonged corrections rather than explicit 9-point `smooft`, and has no stagnation ceiling clamp. **Differs.**
- **Implication:** Explicit 1-pass `smooft` has compact support (stencil width 3) vs. global tridiagonal smoothing.

---

## 5. Baldwin–Lomax Turbulence Model (`BL`)

### RD-BL-01 — Modified Klebanoff intermittency constant `C_kleb = 0.52` in `cod1.f` vs. `0.30` in `edd.f` [C, v? — RESOLVED by `RUN-02`]
- **Source:** `SRC-NAL-CODE` (`cod1.f`, `subroutine eddys`, L1995 & L2001; also `cod11.f` L2753/2759 and `cod111.f` L2028/2034); `SRC-NAL-EDD` (`edd.f`, L139 & L145); `SRC-NAL-RAE` (`jksrpc/raekleb/`)
- **Detail:** In `cod1.f`, `cod11.f`, and `cod111.f`, the outer Klebanoff intermittency factor is hard-coded as:
  `F_kleb(y) = 1 / (1 + 5.5 * (0.52 * y / y_max)^6)`
  using **`C_kleb = 0.52`** instead of the textbook Baldwin–Lomax (1978) value `0.30` (which remains in the standalone `edd.f` file). Increasing `C_kleb` from `0.30` to `0.52` cuts off the outer eddy viscosity ~1.73× closer to the wall.
- **Paper says:** Cites Baldwin & Lomax (1978) without noting any constant modification.
- **Repo today:** `src/config.hpp` L83 uses standard `bl_ckleb = 0.3`. **Differs.**
- **Implication (CRITICAL — see `RUN-02`):** Executable testing resolves the `[v?]` question decisively: at `M=0.800, α=2.0°`, `C_kleb = 0.30` converges to a **completely steady** flow (`C_L = 0.3686`, `ΔC_L = 2×10⁻⁵`), whereas `C_kleb = 0.52` reproduces Singh's Fig. 7c **oscillation** (`C_L = 0.3645`, `ΔC_L = 0.0021`) AND brings steady pre-onset `C_L` at `M=0.775, α=2.5°` (`0.4319` vs `0.431`) and `M=0.800, α=1.4°` (`0.2644` vs `0.264`) into `< 0.25%` agreement with Singh (2001). Singh ran the 2001 buffet study with `C_kleb = 0.52`.

### RD-BL-02 — Core constants (`κ = 0.41`, `A⁺ = 26`, `K = 0.0168`, `C_cp = 1.6`, `C_wk = 1.00`) and `τ_max` wall-shear substitution [C]
- **Source:** `SRC-NAL-CODE` (`cod1.f`, `subroutine eddys`, L1915–1993)
- **Detail:** `eddys` uses `κ = 0.41` (L1991), `A⁺ = 26.0` (L1928), `K = 0.0168` (L1988), `C_cp = 1.6` (L1988), and **`C_wk = 1.00`** (L1983: `fwake2 = 1.00*zmax*udif*udif/fmax`). On wall stations (`kenn = 0`), `tau_w` in `y⁺` is replaced by `tau_max = max(tau_w, max_k(mu_l * omega))` (L1915–1921) — the Swanson & Radespiel (1991) separation-robustness modification. Optional Granville modification (`granvil`, L2109) is **disabled** (`isep = 0` in `input` L22).
- **Paper says:** Refers to Baldwin–Lomax (1978); omits `C_wk = 1.00`, `κ = 0.41`, and `τ_max`.
- **Repo today:** `src/config.hpp` L76–84 has `bl_tau_mode = "tau_max"`, `bl_aplus = 26.0`, `bl_K = 0.0168`, `bl_ccp = 1.6` (**match**), `bl_kappa = 0.40` (minor diff vs `0.41`), and `bl_cwk = 0.25` in Phase 3 buffet runs (**differs** from `1.00` — note `bl_cwk = 1.0` was over-stabilized in our 4L-W C++ solver without `C_kleb = 0.52`!).
- **Implication:** Explains a huge piece of Issue #1 `[S1]`: Singh did **NOT** use `C_wk = 0.25` — he used `C_wk = 1.00` together with `C_kleb = 0.52`!

### RD-BL-03 — Global `F_max` search cut at `0.5c`, discrete `kmax1`, wake `F_wake2`-only formula, 1-2-1 smoothing, streamwise `0.7/0.3` wake relaxation, `eps <= 3000` cap, and `udif < 0.2` station copy [C]
- **Source:** `SRC-NAL-CODE` (`cod1.f`, `subroutine eddys`, L1940–2042)
- **Detail:** `eddys` contains six concrete implementation features absent from textbook Baldwin–Lomax:
  1. **Search cutoff (`L1948`):** Global maximum of `F(k) = y * ω * D` over `abn1(k) <= 0.5 * (xhk - xvk)` (0.5 chords), taking discrete cell index `kmax1` (no Degani–Schiff first-peak logic, no 3-point quadratic interpolation).
  2. **Wake `F_wake` (`L1981–1987`):** On the airfoil (`kenn = 0`), `udif = umax` and `fwake = min(fwake1, fwake2)`. In the wake (`kenn = 1`, `xi > xhk`), `udif = umax - umin` and **`fwake = fwake2` unconditionally** (never `fwake1`), anchored at the grid wake cut (no velocity-minimum centerline shift).
  3. **Hard eddy-viscosity cap (`L2004–2006`):** `eps(i,k,lvl) = min(eps(i,k,lvl), 3000.)` (`μ_t / μ_ref ≤ 3000`).
  4. **Low-`udif` fallback (`L2007–2016`):** If `udif < 0.2`, the entire normal profile `eps(i, 2:kl)` is copied from the upstream neighbour (`i-1` on upper side, `i+1` on lower side).
  5. **Wake normal 1-2-1 smoothing (`L2019–2029`):** On non-wall (`lbtyp != 300`) lower-boundary segments (wake cut), applies one pass of `[1, 2, 1]/4` normal smoothing to `eps` for `k = 2..6`.
  6. **Wake streamwise marching relaxation (`L2030–2041`):** Sweeping downstream along each wake segment, blends `eps(i,k) = 0.7 * eps(i_upstream, k) + 0.3 * eps(i, k)` for all `k = 2..kl`.
- **Paper says:** Not stated.
- **Repo today:** `src/turbulence.cpp` uses `degani_schiff`, `bl_y_cut = 0.20`, 3-pt quadratic peak fit, `min(F_wake1, F_wake2)` with centerline `min_vel` in the wake, and lacks the `3000` cap, `udif < 0.2` copy, normal 1-2-1 smoothing, and `0.7/0.3` streamwise wake marching. **Differs significantly.**
- **Implication:** Prime candidate set (alongside `C_kleb = 0.52`, `C_wk = 1.00`, and `32/16/4` V-cycles) for why `cod1.f` sustains `~10⁻³` shock-induced oscillations on a rising polar rather than triggering deep `~10⁻¹` shock-stall limit cycles.

### RD-BL-04 — Forced transition at `x/c = 0.03` (upper & lower) and finest-level-only eddy-viscosity updates [C, v?]
- **Source:** `SRC-NAL-CODE` (`cod1.f`, `step2` L5270–5279, `eddys` L1881–1882); `SRC-NAL-INP` (`input`, L26)
- **Detail:** `input` sets `XTRAU = 0.03`, `XTRAL = 0.03` (laminar for `x/c < 0.03`, turbulent downstream; `SRC-NAL-INP-SAX` uses `0.05`). In `step2`, `call eddys` executes only on the finest level (`lvl = lvmx`) for all multigrid cycles `nvcycl >= 1` (and during `nvcycl = 0` initialization); coarse levels receive volume-weighted restricted `eps` from `coarse_old` (`RD-MG-02`).
- **Paper says:** Does not specify transition location (McDevitt & Okuno 1985 tests were tripped near the leading edge / natural high-Re transition).
- **Repo today:** `src/config.hpp` L78 defaults to `bl_transition = "fully_turbulent"` (`bl_x_tr = 0.0`), though `"forced"` transition is implemented; `src/multigrid.cpp` likewise evaluates BL on the finest active level and restricts `mu_t` to coarse levels. **Transition differs; coarse restriction matches.**
- **Implication:** Small laminar nose (`x/c < 0.03`) slightly reduces leading-edge displacement thickness; `[v?]` because `0.03` comes from the archived `M=0.80` validation deck.

---

## 6. Grid (`GRID`)

### RD-GRID-01 — Archived `c7.inp` is a 321×65 NACA 0012 C-grid (`R ≈ 15c`, `Δy_w ≈ 1.0×10⁻⁵`, sharp TE) [C, I]
- **Source:** `SRC-NAL-INP` (`c7.inp`, `rdc7.inp`, `input` L12)
- **Detail:** Despite inheriting the filename `c7.inp` from an earlier 257×41 CAST7 thesis study (`conv/keep_data_here/`), direct coordinate inspection proves `conv/c7.inp` is a **321×65 NACA 0012 C-grid**:
  - Dimensions: `321 × 65` (`i = 33..289` on airfoil = 257 surface nodes = 256 wall panels; 32 wake stations on each side).
  - Symmetry & thickness: symmetric to `4×10⁻⁸`, maximum half-thickness `z_max = 0.060016` (`12.00%` thick), closed sharp trailing edge (`z(32) = z(288) = 0.000000` at `x = 1.000000`).
  - First wall-normal spacing: `Δy_w = 9.96×10⁻⁶` min, `1.24×10⁻⁵` median, `2.00×10⁻⁵` max.
  - Outer boundary extent: `x ∈ [-15.101, +15.000]`, `z ∈ [-15.051, +15.051]` (`R_far ≈ 15c`, corner radius `21.2c`).
- **Paper says:** States `321 × 65` C-grid with `257` points on the airfoil, `10⁻⁵` first normal spacing, and outer boundary at `15` chords.
- **Repo today:** `experiments/phase2_steady/` uses a newly generated `321 × 65` C-grid with `R = 15c` and `Δy_w = 5×10⁻⁶` (modified NACA 0012 closed TE). **Matches topology and `R = 15c`; exact node clustering and `Δy_w` differ slightly.**
- **Implication:** We now possess Singh's **exact computational mesh**, enabling future C++ tests on `c7.inp` itself to isolate grid effects from solver effects!

---

## 7. Boundary Conditions (`BC`)

### RD-BC-01 — Characteristic far-field BC with NO point-vortex circulation correction [C]
- **Source:** `SRC-NAL-CODE` (`cod1.f`, `subroutine farfield`, L2467–2684); `SRC-NAL-INP` (`rdc7.inp`)
- **Detail:** `rdc7.inp` assigns boundary types `500` (farfield) on `i=1`, `i=il`, `k=kl`, `300` (adiabatic no-slip wall) on `k=1, i=33..289`, and `201` (C-grid wake cut) on `k=1, i=2..33` and `289..321`. `farfield` implements 1D normal Riemann/characteristic subsonic inflow–outflow conditions referenced strictly to uniform freestream `(uinf, winf, T=1, p=pinf)` with linear extrapolation (`2*q_2 - q_3`) from interior cells and corner extrapolation. There is **no point-vortex circulation correction** anywhere in `cod1.f`.
- **Paper says:** Not stated (note: in the companion RAE 2822 manuscript `SRC-NAL-RAE`, Singh explicitly distinguishes his own computation from Schwamborn 1991's far-field vortex runs).
- **Repo today:** `src/config.hpp` L33 defaults to `farfield_vortex = false` (literal Singh), matching `cod1.f`. **Match.**
- **Implication:** Confirms the Phase 2 decision (`farfield_vortex = false`) was historically accurate; however, notice that on `R = 15c` without vortex BC, `cod1.f` gets `C_L = 0.5430` (0.00% vs Singh) while `src/` gets `0.5764` (+6.14% vs Singh) — proving the remaining +6–13% lift offset in `src/` comes primarily from turbulence (`C_kleb = 0.52`, `eddys` wake/cap) and/or grid/dissipation details, NOT from far-field vortex BC!

---

## 8. Executable Reference Runs (`RUN`)

### RUN-01 — Unmodified `cod1.f` reproduces all 13 Singh (2001) Figs. 1–7 cases [C, I]
- **Source:** Built with `paper/supplement/nal-code/build.sh` (`gfortran 13.3 -O2 -std=legacy -ffixed-line-length-none -fno-automatic -finit-local-zero -w`), executed via `experiments/nal_reference/run_nal_cases.py --cycles 400 --jobs 4` (cold start, `Re = 10⁷`, archive `c7.inp`, all other parameters verbatim from `SRC-NAL-INP`).
- **Artifacts:** `experiments/nal_reference/summary.csv`, `histories/*.csv`, `surface/*.csv`, and figures [`nal_reference_cl_histories.png`](../../figures/nal_reference_cl_histories.png) & [`nal_reference_onset_and_amplitude.png`](../../figures/nal_reference_onset_and_amplitude.png).
- **Quantitative Results (400 V-cycles = 4093.75 WU; second half = 2000–4094 WU):**

| Case | Fig. | Singh (2001) `C_L` (band) | NAL `cod1.f` `C_L` mean | `C_L` err (%) | NAL `ΔC_L,p-p` (2000–4094 WU) | Singh `ΔC_L,p-p` (approx) | Probe `x/c` | NAL `p*` (upper) | Singh `p*` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| `M0725_a3.50` | Fig. 1 | `0.543` (steady) | `0.54299` | `-0.00%` | `0.00085` | flat on `[0.50,0.70]` | — | — | — |
| `M0725_a4.50` | Fig. 1 | `0.660` (steady) | `0.66242` | `+0.37%` | `0.00136` | flat on `[0.50,0.70]` | — | — | — |
| `M0725_a4.70` | Fig. 1 | `0.680` (steady) | `0.68245` | `+0.36%` | `0.00220` | flat on `[0.50,0.70]` | — | — | — |
| `M0725_a4.80` | Fig. 2 | `0.6922` (`0.691–0.6934`) | `0.69225` | `+0.01%` | `0.00317` | `~0.0025` | — | — | — |
| `M0725_a5.00` | Fig. 3a,b | `0.7096` (`0.709–0.7105`) | `0.70738` | `-0.31%` | `0.00200` | `~0.0018` | `0.524` | `1.1618` | `~1.153` |
| `M0725_a5.40` | Fig. 3c,d | `0.7285` (`0.726–0.731`) | `0.72910` | `+0.08%` | `0.00798` | `~0.0055` | `0.630` | `1.2621` | `~1.259` |
| `M0775_a2.50` | Fig. 4a,b | `0.431` (steady) | `0.43189` | `+0.21%` | `0.00011` | flat | `0.524` | `0.7351`† | `~0.695` |
| `M0775_a2.90` | Fig. 6a,b | `0.4882` (`0.487–0.4895`) | `0.48828` | `+0.02%` | `0.00290` | `~0.0025` | `0.524` | `0.6357`† | `~0.602` |
| `M0775_a3.50` | Fig. 6c,d | `0.5593` (`0.5575–0.561`) | `0.55978` | `+0.09%` | `0.00283` | `~0.0030` | `0.630` | `1.0403` | `~1.030` |
| `M0800_a1.40` | Fig. 5a,b | `0.264` (steady) | `0.26444` | `+0.17%` | `0.00006` | flat | `0.748` | `1.1036` | `~1.101` |
| `M0800_a1.60` | Fig. 7a,b | `0.2987` (`0.298–0.2992`) | `0.29954` | `+0.28%` | `0.00111` | `~0.0011` | `0.630` | `0.9926` | `~0.985` |
| `M0800_a2.00` | Fig. 7c,d | `0.3638` (`0.363–0.3647`) | `0.36452` | `+0.20%` | `0.00210` | `~0.0017` | `0.630`‡ | `0.9378` (`1.0999` at `0.748`) | `~1.0965` |
| `M0800_a3.00` | Fig. 7e | *(pressure plot only)* | `0.47594` | — | `0.00555` | — | `0.630`‡ | `0.8683` (`1.1607` at `0.877`) | `~1.1575` |

*Notes:*
- † At `M=0.775`, `x/c = 0.524` sits directly inside the steep shock ramp (`p* = 0.602` at `0.504` to `0.821` at `0.534` for `α=2.5°`), so `p* = 0.695` occurs at `x/c = 0.517` (a `0.007c` shock offset).
- ‡ In Figs. 7d and 7e, Singh's panel text reads `x = 0.63`, while the plotted values (`~1.0965` at `α=2.0°` and `~1.1575` at `α=3.0°`) match the upper-surface post-shock pressures at `x/c = 0.748` (`1.0999`) and `x/c ≈ 0.877` (`1.1607`), suggesting a panel-annotation typo carried over from Fig. 7b (see `manuscript-vs-published.md`).
- **Implication:** Every single mean `C_L` across all 12 lift-reported cases matches Singh (2001) within **`0.37%`** (most within **`0.01%–0.28%`**), and every post-onset oscillation amplitude matches Singh's **`~10⁻³`** scale and rising polar — completely resolving the baseline reproduction question and explaining the 15–100× amplitude discrepancy (`Issue #1 [S1]`) against our Phase 3 C++ solver (`2L-V, C_wk = 0.25, C_kleb = 0.30`).

### RUN-02 — Sensitivity check resolving `C_kleb = 0.52` (`cod1.f`) vs. `0.30` (`edd.f`) [C, I]
- **Source:** 5-case controlled test in `build/nal_ckleb030/` replacing ONLY `0.52*abn1(k)/zmax` with `0.30*abn1(k)/zmax` in `cod1.f` (250 V-cycles each, same grid and inputs).
- **Detail:**

| Case | Singh (2001) | `cod1.f` (`C_kleb = 0.52`) | Modified (`C_kleb = 0.30`, as in `edd.f`) |
|---|---|---|---|
| `M0725_a4.80` | `C_L ≈ 0.6922, ΔC_L ≈ 0.0025` | `0.69225`, `ΔC_L = 0.00317` | `0.69216`, `ΔC_L = 0.00178` |
| `M0725_a5.00` | `C_L ≈ 0.7096, ΔC_L ≈ 0.0018` | `0.70738`, `ΔC_L = 0.00200` | `0.70979`, `ΔC_L = 0.00198` |
| `M0775_a2.50` | `C_L = 0.431` (steady) | **`0.43189`** (`+0.21%`) | `0.43395` (`+0.68%`) |
| `M0800_a1.40` | `C_L = 0.264` (steady) | **`0.26444`** (`+0.17%`) | `0.26664` (`+1.00%`) |
| `M0800_a2.00` | `C_L ≈ 0.3638, ΔC_L ≈ 0.0017` | **`0.36452`, `ΔC_L = 0.00210` (oscillates)** | **`0.36858`, `ΔC_L = 0.00002` (DEAD STEADY)** |

- **Implication:** Proves that `C_kleb = 0.52` was active when Singh produced the 2001 *Acta Mechanica* figures (not a post-paper edit): reverting to `0.30` kills the `M=0.800, α=2.0°` oscillation completely and shifts steady `C_L` upward away from Singh's values.

### RUN-03 — Pre-onset jitter vs. onset discrimination in `cod1.f` [I]
- **Source:** `experiments/nal_reference/histories/*.csv` (`RUN-01`)
- **Detail:** At `M=0.775` and `M=0.800`, onset produces a clean 20–30× jump in peak-to-peak `C_L` (`0.00011 → 0.00290` from `2.5° → 2.9°` at `M=0.775`; `0.00006 → 0.00111` from `1.4° → 1.6°` at `M=0.800`). At `M=0.725`, cold-started `cod1.f` already exhibits modest `0.00085–0.00220` single-precision/turbulence fluctuations at `3.5°–4.7°` (imperceptible on Fig. 1's `[0.50, 0.70]` scale), rising to `0.00317` at `4.8°` and `0.00798` at `5.4°`. Note that Singh's published Fig. 2 (`α=4.8°`) shows a sharper visual contrast against Fig. 1 (`α=3.5°, 4.5°, 4.7°`) because Fig. 1 spans `ΔC_L = 0.20` while Fig. 2 zooms in to `ΔC_L = 0.006`.
- **Implication:** Confirms that Singh's engineering buffet-onset indicator relies on zoomed-in lift/pressure histories showing sustained `O(10⁻³)` undamped oscillations (and non-converging residuals) rather than large-amplitude `O(10⁻¹)` shock stall.
