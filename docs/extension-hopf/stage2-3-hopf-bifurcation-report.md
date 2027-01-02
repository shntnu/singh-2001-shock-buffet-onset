# Stage 2 Hopf-Bifurcation Investigation at $M_\infty = 0.725$ — Final Report (Issue #2)

> **Extension, not part of the Singh (2001) reproduction.** See the [extension README](README.md). Statements below about "frozen `main`" refer to commit `71572ae`, before this work was merged; the reproduction results there have not been revised.

**Developed on:** `research/hopf-bifurcation` (from `main` @ `71572ae`, merged to `main` in `be87e25`) · **Tracking Issue:** [GitHub Issue #2](https://github.com/shntnu/singh-2001-shock-buffet-onset/issues/2) (closed)  
**Audit & Verification Record:** [`docs/extension-hopf/stage2-3-independent-audit.md`](stage2-3-independent-audit.md) (`CLAUDE-39175c0a` / `CLAUDE-43005f7e`) · **Stage 1 Design Record:** [`docs/extension-hopf/stage1-hopf-architecture-plan.md`](stage1-hopf-architecture-plan.md)

Every numerical table in this document is generated directly by script from the committed CSV and JSON files in `experiments/hopf_extension/`.

---

## 1. Question and Answer

**Question ([Issue #2](https://github.com/shntnu/singh-2001-shock-buffet-onset/issues/2)):** Does the $M_\infty = 0.725, Re_c = 10^7$ `NACA 0012` shock-buffet onset in our `C¹`-regularized 2D compressible RANS + algebraic Baldwin–Lomax discretization ($C_{wk} = 0.25, C_{\text{kleb}} = 0.30$) arise from a physical oscillatory linear instability of the steady operator $\mathbf{F}(\mathbf{W}) = -\Omega^{-1}\mathbf{R}(\mathbf{W})$, how does that spectrum compare against Singh (2001)'s archived `cod1.f` / `c7.inp` discretization ($C_{wk} = 1.00, C_{\text{kleb}} = 0.52$), and does the discretization define a unique critical onset angle $\alpha_c$ suitable for parametric Stage 3 Hopf-envelope mapping?

**Answer (partial positive result):**
1. **Physical oscillatory instability verified at $M_\infty = 0.725$:** On the primary `321 × 65` C-grid with inner-converged dual-time BDF2 propagator iterations (`4L-W × 40`), an unstable low-frequency oscillatory eigenmode exists above onset and matches time-accurate BDF2 URANS started directly from the converged unstable equilibrium at both **`α = 4.80°` (Branch C)** (`λ_P = +0.1521 ± 0.6687i`, `λ_RQ = +0.1607 ± 0.6669i` vs. URANS linear-phase fit `+0.1543 ± 0.6743i`) and **`α = 4.68°` (Branch B)** (`λ_P = +0.0637 ± 0.6938i`, `λ_RQ = +0.0726 ± 0.6946i` vs. URANS linear-phase fit `+0.0601 ± 0.6932i`).
2. **Multiple coexisting steady branches near onset; no single grid-independent $\alpha_c$:** Steady solutions of this Jameson–JST + algebraic Baldwin–Lomax discretization are **not unique** near onset. Stable and unstable equilibria coexist over **`4.62°–4.78°`** on `321 × 65`, branch multiplicity persists across all model-preserving `--smooth_c1_width` values (`w ∈ {1.0, 2.0, 4.0}`) and on the `2×`-refined `641 × 129` C-grid (where onset shifts down by `~0.26°` and coexisting branches `F_B` and `F_C` overlap at `4.46°`). One same-branch sign change is bracketed on `321 × 65` Branch B in **`[4.66°, 4.68°]`**, but because multiple branches coexist and $\sigma(\alpha)$ is non-monotonic near branch folds, `[4.66°, 4.68°]` is a sign change on Branch B—not *the* onset angle of the flow. On both grids, computed onset lies above the `NASA TP-2485` (`Re_c = 10^7`) experimental range of **`4.0°–4.1°`**.
3. **Stage 2.4 and Stage 3 retired:** Issue #2 made multi-Mach and multi-airfoil Stage 3 sweeps conditional on passing every Stage 2 gate with a well-defined onset crossing. Because onset moves by `~0.26°` between `321 × 65` and `641 × 129` and requires per-branch continuation at every operating point, Stage 2.4 (`M_∞ ∈ {0.760, 0.775, 0.800}`) and Stage 3 (`NACA 0012` envelope, `NACA 0009–0015`, circular-arc biconvex, `RAE 2822`) were not carried out to the inner-converged, branch-resolved standard and have been retired (their first-pass files remain in git history at commit `33c6a43`, marked **unconverged, do not cite**).

---

## 2. Method and Acceptance Gate

1. **Canonical & Differentiability Verification (Gate G1):**
   - `--mode canonical_test` ([`canonical_verification.json`](../../experiments/hopf_extension/canonical_verification.json)) verifies SFD unstable-equilibrium convergence (`‖F‖_2 = 4.718e-29 < 10⁻¹⁴`), analytical Hopf eigenvalue recovery (`err = 1.031e-12`), normal-form limit-cycle radius (`err = 1.281e-08`), and the `2 × 2` non-D-stable counterexample (`max Re λ(J) = -0.5 < 0` while `|μ_RK5| = 1.051021 > 1`).
   - With `--smooth_c1 true` (`--smooth_c1_width 1.0`), central-difference matrix-free products $\mathbf{J}_\varepsilon \mathbf{v}$ satisfy a flat plateau across $\varepsilon \in [10^{-8}, 10^{-5}]$ with maximum relative deviation **`5.013e-07`** at `4.70°` and **`9.199e-07`** at `4.80°` (both `< 10⁻⁵`, [`epsilon_invariance_m0725_a470.csv`](../../experiments/hopf_extension/epsilon_invariance_m0725_a470.csv), [`epsilon_invariance_m0725_a480.csv`](../../experiments/hopf_extension/epsilon_invariance_m0725_a480.csv)), while pre-onset (`α ≤ 4.70°`) steady lift agrees with the unmodified `C⁰` operator to within **`0.56%`** (`< 0.6%`, [`smooth_c1_baseflow_audit.csv`](../../experiments/hopf_extension/smooth_c1_baseflow_audit.csv)).
2. **Base-Flow & Inner-Iteration Convergence (`C1`/`C2` lesson from [`docs/extension-hopf/stage2-3-independent-audit.md`](stage2-3-independent-audit.md)):**
   - Every base flow used for stability analysis satisfies the volume-weighted residual gate **`‖F(W*)‖_L2 ≤ 10⁻⁵`** via physical-time BDF2 Selective Frequency Damping (`χ = 0.45, Δ = 8.0`) followed by multigrid-preconditioned Newton–FGMRES polishing.
   - `--mode stability` forms action of the physical-time BDF2 propagator $\mathbf{P}(\tau)$ (`τ = K δt*`) by central differencing two nonlinear dual-time trajectories (`ε = 10⁻⁶`). As established in [`docs/extension-hopf/stage2-3-independent-audit.md`](stage2-3-independent-audit.md) §2 ([`audit_m0725_inner_convergence.csv`](../../experiments/hopf_extension/audit_m0725_inner_convergence.csv)), `10` two-level inner cycles under-converge each physical step and under-predict $(\sigma, \omega)$ by `35–40%`. All `321 × 65` stability runs therefore use `CONVERGED_INNER` (**`4L-W × 40`** inner cycles per step, `δt* = 0.14, K = 6, τ = 0.84`; `30` vs. `60` cycles agree to `0.3%` in `σ` and `0.2%` in `ω`). Where `4L-W` encounters an inner pseudo-time instability on a separated state and falls back to `2L-V × 80`, the row is explicitly flagged with **`fallback_used = 1`**. On `641 × 129`, **`5L-W × 30`** (`δt* = 0.16, K = 5, τ = 0.80`) is verified against **`5L-W × 45`** to `0.27%` in `σ_P` and `1.06%` in `ω_P`.
3. **Mode-Acceptance Gate & Uncertainty Caveat:**
   - An oscillatory Ritz pair is marked **`resolved = 1`** only if *(i)* its propagator Arnoldi residual satisfies **`η_P = ‖P v - μ_P v‖_2 ≤ 5 × 10⁻²`** and *(ii)* the continuous-time exact-Jacobian Rayleigh quotient $\lambda_{\text{RQ}} = \mathbf{v}^H \mathbf{J} \mathbf{v}$ agrees with the mapped propagator eigenvalue $\lambda_P = \tau^{-1} \log \mu_P$ within **`10%`** (`|λ_RQ - λ_P| ≤ 0.10 |λ_P|`). Both `η_P` and the continuous-Jacobian residual **`‖J v - λ_RQ v‖_2`** are reported in every table.
   - States failing the gate carry **`resolved = 0`** and empty eigenvalue columns (never filled with a `-0.25` placeholder).
   - Because the compressible buffet Jacobian $\mathbf{J}$ is strongly non-normal, the first-order ratio $\eta_P / (\tau |\mu_P|)$ provides only a **rough error scale** (not a rigorous eigenvalue bound); modes whose $|\sigma_P|$ is smaller than this scale are treated as neutral / sign-unresolved. Crossings are never interpolated across distinct steady branches or unresolved endpoints.

---

## 3. $M_\infty = 0.725$ Results on `321 × 65`: Coexisting Branches, Eigenvalues, and Equilibrium-Seeded URANS

### 3.1 Per-Branch Steady Continuation & Linear Spectrum (`--lin_bl_mode full`)

Table 3.1 combines [`naca0012_m0725_hopf_curve.csv`](../../experiments/hopf_extension/naca0012_m0725_hopf_curve.csv) (`lin_bl_mode = full`) with the `w = 1.0, α = 4.64°` Branch B point from [`m0725_smoothing_stability.csv`](../../experiments/hopf_extension/m0725_smoothing_stability.csv) (plotted in [`figures/extension-hopf/hopf_fig1_eps_and_sfd.png`](../../figures/extension-hopf/hopf_fig1_eps_and_sfd.png), [`figures/extension-hopf/hopf_fig2_m0725_hopf_crossing.png`](../../figures/extension-hopf/hopf_fig2_m0725_hopf_crossing.png), and [`figures/extension-hopf/hopf_fig9_audit_convergence_and_branches.png`](../../figures/extension-hopf/hopf_fig9_audit_convergence_and_branches.png)):

| Branch | `α` (deg) | `C_L` | `x_s/c` | `‖F(W*)‖_L2` | Inner Schedule | `fallback_used` | `resolved` | `σ_P` | `ω_P` | `η_P` | `σ_RQ` | `ω_RQ` | `‖Jv - λv‖_2` |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `A` | `4.50` | `0.660428` | `0.4435` | `3.2630e-08` | `4L-W x40` | `0` | `0` | — | — | *(est `-0.2482, 0.4852`, `η_P=2.02e-01`)* | — | — | — |
| `A` | `4.60` | `0.668014` | `0.4428` | `7.0180e-10` | `4L-W x40` | `0` | `1` | `-0.057418` | `0.475076` | `2.1967e-02` | `-0.053476` | `0.477072` | `7.7673e-02` |
| `A` | `4.70` | `0.673264` | `0.4413` | `7.9526e-07` | `4L-W x40` | `0` | `1` | `-0.061879` | `0.331244` | `2.1543e-02` | `-0.060002` | `0.335432` | `5.1824e-02` |
| `B` | `4.62` | `0.656825` | `0.4360` | `7.0108e-07` | `4L-W x40` | `0` | `1` | `+0.001433` | `0.574070` | `9.2944e-03` | `+0.007534` | `0.575111` | `7.2235e-02` |
| `B` | `4.64` | `0.657391` | `0.4351` | `1.5161e-06` | `4L-W x40` | `0` | `1` | `-0.066909` | `0.641485` | `2.1554e-02` | `-0.059665` | `0.644698` | `6.6997e-02` |
| `B` | `4.66` | `0.658293` | `0.4347` | `5.3695e-07` | `4L-W x40` | `0` | `1` | `-0.038148` | `0.677506` | `1.3494e-02` | `-0.030190` | `0.680775` | `5.0191e-02` |
| `B` | `4.68` | `0.658972` | `0.4342` | `8.5467e-07` | `4L-W x40` | `0` | `1` | `+0.063677` | `0.693779` | `3.1598e-03` | `+0.072632` | `0.694558` | `4.0071e-02` |
| `B` | `4.70` | `0.659525` | `0.4339` | `3.4994e-06` | `4L-W x40` | `0` | `1` | `+0.093762` | `0.693480` | `2.0706e-03` | `+0.102823` | `0.693455` | `9.5195e-02` |
| `B` | `4.76` | `0.661479` | `0.4331` | `1.4855e-06` | `4L-W x40` | `0` | `0` | — | — | *(est `-0.2239, 0.6244`, `η_P=1.53e-01`)* | — | — | — |
| `C` | `4.73` | `0.647240` | `0.4248` | `3.8438e-06` | `4L-W x40` | `0` | `1` | `+0.148090` | `0.572530` | `1.2543e-03` | `+0.154359` | `0.571152` | `1.0305e-01` |
| `C` | `4.76` | `0.642238` | `0.4224` | `2.6983e-06` | `2L-V x80` | `1` | `0` | — | — | *(inner solver unstable)* | — | — | — |
| `C` | `4.80` | `0.642640` | `0.4217` | `3.5007e-06` | `4L-W x40` | `0` | `1` | `+0.152140` | `0.668697` | `1.1034e-03` | `+0.160742` | `0.666919` | `1.2725e-01` |
| `C` | `4.90` | `0.645850` | `0.4210` | `3.4361e-06` | `4L-W x40` | `0` | `1` | `+0.209858` | `0.499189` | `5.9187e-04` | `+0.214499` | `0.496479` | `3.9828e-02` |

Key findings on `321 × 65`:
- **Steady states are not unique near onset:** Three lift levels (`A`, `B`, `C`), separated by 0.35–0.51 of a mid-chord streamwise grid cell in sonic shock location (`Δx_s/c ≈ 0.0074–0.0107` vs. `Δx_cell = 0.02106`), overlap across **`4.62°–4.78°`**. At `α = 4.70°`, linearly damped Branch A (`C_L = 0.673264, σ_P = -0.061879`) coexists with linearly unstable Branch B (`C_L = 0.659525, σ_P = +0.093762`); at `α = 4.76°`, damped/unresolved Branch B (`C_L = 0.661479`) coexists with Branch C (`C_L = 0.642238`). Every converged, resolved state at `α ≥ 4.80°` is linearly unstable (`σ_P ≥ +0.152`).
- **Same-branch sign change in `[4.66°, 4.68°]` on Branch B:** Along Branch B, `σ_P` changes sign from `-0.038148` (`ω_P = 0.677506`) at `4.66°` to `+0.063677` (`ω_P = 0.693779`) at `4.68°`, and remains positive at `4.70°` (`+0.093762, ω_P = 0.693480`), with backward continuation from `4.68°` recovering the `4.66°` Branch B equilibrium. Because `B` at `4.62°` is neutral within method accuracy (`σ_P = +0.001433, η_P = 9.29e-3`), dips to `-0.066909` at `4.64°`, and coexists with Branch A and Branch C across `4.62°–4.78°`, we report the **bracket `[4.66°, 4.68°]`** rather than a four-digit `α_c`, and note that it is a sign change on Branch B, **not** *the* onset angle of the discretization.
- **2D oscillatory eigenmode structure:** As shown in [`figures/extension-hopf/hopf_fig3_critical_eigenmode_2d.png`](../../figures/extension-hopf/hopf_fig3_critical_eigenmode_2d.png) ([`naca0012_m0725_eigenmode_nearfield.npz`](../../experiments/hopf_extension/naca0012_m0725_eigenmode_nearfield.npz), [`naca0012_m0725_eigenmode_surface_critical.csv`](../../experiments/hopf_extension/naca0012_m0725_eigenmode_surface_critical.csv)), the oscillatory mode on Branch B is strongly one-sided, peaking at the upper-surface shock foot (`x/c ≈ 0.43`) and separated upper shear layer with upper-shock surface pressure amplitude exceeding the lower surface by more than `4×`.

### 3.2 Time-Domain Verification from Converged Equilibria (`4L-W × 40` BDF2 URANS)

Table 3.2 summarizes the equilibrium-seeded inner-converged (`4L-W × 40`) BDF2 URANS runs ([`eq_seeded_urans_m0725.csv`](../../experiments/hopf_extension/eq_seeded_urans_m0725.csv), [`eq_seeded_urans_fit_m0725.json`](../../experiments/hopf_extension/eq_seeded_urans_fit_m0725.json), [`figures/extension-hopf/hopf_fig5_eq_seeded_urans.png`](../../figures/extension-hopf/hopf_fig5_eq_seeded_urans.png)):

| Branch | `α` (deg) | Schedule | `C_L(0)` | `t*_end` | Linear Fit `σ_fit` | Linear Fit `ω_fit` | Eigenvalue `σ_P ± i ω_P` | Tail `ΔC_L` (p-p) | Tail `ω` | Status |
| :---: | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `B` | `4.66` | `4L-W x40 (dt*=0.14)` | `0.658293` | `35.00` | *(no growth by `t*=35`)* | — | `-0.038148 ± 0.677506i` | `7.2150e-07` | — | `damped_equilibrium` |
| `A` | `4.70` | `4L-W x40 (dt*=0.14)` | `0.673264` | `35.00` | *(no growth by `t*=35`)* | — | `-0.061879 ± 0.331244i` | `5.2590e-07` | — | `damped_equilibrium` |
| `B` | `4.68` | `4L-W x40 (dt*=0.14)` | `0.658971` | `119.00` | `+0.060066` | `0.693208` | `+0.063677 ± 0.693779i` | `3.7508e-03` | `0.269034` | `growing_from_eq` |
| `C` | `4.80` | `4L-W x40 (audit eq480, dt*=0.10)` | `0.642635` | `130.00` | `+0.154299` | `0.674346` | `+0.152140 ± 0.668697i` | `4.8259e-01` | `0.283997` | `nonlinear_excursion` |

- **Linear-phase agreement:** Started directly from the converged `4.68°` Branch B and `4.80°` Branch C equilibria with no `α`-step kick, small-amplitude perturbations grow exponentially at `(σ_fit, ω_fit) = (+0.0601, 0.6932)` (`4.68° B`) and `(+0.1543, 0.6743)` (`4.80° C`), matching the corresponding `4L-W × 40` eigenvalues to `0.1–0.8%` in frequency and within the `(σ_P, σ_RQ)` spread in growth rate.
- **Pre-onset / coexisting damped checks:** `4.66°` Branch B and `4.70°` Branch A remain at equilibrium through `t* = 35` (`ΔC_L = 7.22e-7` and `5.26e-7`), confirming in time-accurate URANS that `4.70°` Branch A is stable at an angle above `4.68°` Branch B's instability; these short stationary runs confirm absence of growth and are not used to fit a decay rate.
- **Nonlinear regime & note on `main`'s `WP4.2`:** Once `4.80°` Branch C leaves the linear regime (`t* > 80`), it transitions to large-amplitude, slow-scale lift excursions (`ΔC_L ≈ 0.48`, dominant `ω ≈ 0.28`, >2× lower than the linear eigenfrequency `0.67`) that have not become periodic by `t* = 130`. Consequently, neither supercritical Stuart–Landau scaling nor a converged limit-cycle amplitude/frequency is established. In addition, the `WP4.2` URANS benchmark on frozen `main` (`30` inner cycles/step, median inner drop `10^-0.12`, finite `α`-steps from `4.70°`) used under-converged inner iterations for both its reported amplitudes (`ΔC_L ≈ 0.16`) and its zero-hysteresis conclusion; `main` is not modified here.

---

## 4. Grid (`641 × 129`) and `--smooth_c1_width` Sensitivity at $M_\infty = 0.725$

### 4.1 `--smooth_c1_width ∈ {1.0, 2.0, 4.0, 8.0}` on `321 × 65`

Table 4.1a summarizes the attached-flow model shift at `α = 4.50°` and the **converged-only** (`‖F(W*)‖_L2 ≤ 10⁻⁵` on every compared state) coexistence spans across the `128`-row continuation dataset ([`m0725_smoothing_multiplicity.csv`](../../experiments/hopf_extension/m0725_smoothing_multiplicity.csv), [`m0725_multiplicity_summary.json`](../../experiments/hopf_extension/m0725_multiplicity_summary.json), [`figures/extension-hopf/hopf_fig10_m0725_multiplicity_and_frozen_mode.png`](../../figures/extension-hopf/hopf_fig10_m0725_multiplicity_and_frozen_mode.png) panel a):

| `--smooth_c1_width` | `C_L(4.50°)` | `ΔC_L(4.50°)` vs. `w=1` | `x_s/c(4.50°)` | Converged `max_abc_seed_dCL` | Converged `max_abc_seed_dxs` (`cells`) | Converged `max_sweep_hyst_dCL` | Converged `max_sweep_hyst_dxs` (`cells`) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `1.0` | `0.660428` | `+0.000000` (`+0.00%`) | `0.4435` | `0.019237` | `0.0107` (`0.51`) | `0.013064` | `0.0074` (`0.35`) |
| `2.0` | `0.660013` | `-0.000415` (`-0.06%`) | `0.4433` | `0.016564` | `0.0092` (`0.44`) | `0.011124` | `0.0060` (`0.28`) |
| `4.0` | `0.657839` | `-0.002589` (`-0.39%`) | `0.4426` | `0.012647` | `0.0078` (`0.37`) | `0.010306` | `0.0061` (`0.29`) |
| `8.0` | `0.506420` *(unconverged, `7.47e-5`)* | `-0.154008` (`-23.32%`) | `0.3596` | `0.000000` *(1 conv. state)* | `0.0000` | `0.000000` | `0.0000` |

Table 4.1b lists all `19` `4L-W × 40` stability solves across `w ∈ {1.0, 2.0, 4.0, 8.0}` ([`m0725_smoothing_stability.csv`](../../experiments/hopf_extension/m0725_smoothing_stability.csv), [`figures/extension-hopf/hopf_fig10_m0725_multiplicity_and_frozen_mode.png`](../../figures/extension-hopf/hopf_fig10_m0725_multiplicity_and_frozen_mode.png) panel b):

| `w` | Chain | `α` (deg) | `C_L` | `x_s/c` | `‖F(W*)‖_L2` | `resolved` | `fallback_used` | `σ_P` | `ω_P` | `η_P` | `σ_RQ` | `ω_RQ` | `‖Jv - λv‖_2` |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `1.0` | `sweep_branchB` | `4.62` | `0.656825` | `0.4360` | `7.0108e-07` | `1` | `0` | `+0.001433` | `0.574070` | `9.2944e-03` | `+0.007534` | `0.575111` | `7.2235e-02` |
| `1.0` | `sweep_branchB` | `4.64` | `0.657391` | `0.4351` | `1.5161e-06` | `1` | `0` | `-0.066909` | `0.641485` | `2.1554e-02` | `-0.059665` | `0.644698` | `6.6997e-02` |
| `1.0` | `sweep_branchB` | `4.66` | `0.658293` | `0.4347` | `5.3695e-07` | `1` | `0` | `-0.038148` | `0.677506` | `1.3494e-02` | `-0.030190` | `0.680775` | `5.0191e-02` |
| `1.0` | `sweep_branchB` | `4.68` | `0.658972` | `0.4342` | `8.5467e-07` | `1` | `0` | `+0.063677` | `0.693779` | `3.1598e-03` | `+0.072632` | `0.694558` | `4.0071e-02` |
| `1.0` | `sweep_branchB` | `4.70` | `0.659525` | `0.4339` | `3.4994e-06` | `1` | `0` | `+0.093762` | `0.693480` | `2.0706e-03` | `+0.102823` | `0.693455` | `9.5195e-02` |
| `1.0` | `branchC_480` | `4.80` | `0.642640` | `0.4217` | `3.5007e-06` | `1` | `0` | `+0.152140` | `0.668697` | `1.1034e-03` | `+0.160742` | `0.666919` | `1.2725e-01` |
| `2.0` | `sweep_branchB` | `4.62` | `0.667313` | `0.4415` | `8.9144e-07` | `0` | `0` | — | — | *(est `-0.1649, 0.5268`, `η_P=9.30e-02`)* | — | — | — |
| `2.0` | `sweep_branchB` | `4.64` | `0.657343` | `0.4352` | `1.8529e-06` | `1` | `0` | `-0.026706` | `0.599012` | `1.3263e-02` | `-0.020106` | `0.601276` | `1.1581e-01` |
| `2.0` | `sweep_branchB` | `4.66` | `0.658007` | `0.4346` | `1.8167e-06` | `1` | `0` | `+0.002594` | `0.640713` | `8.3007e-03` | `+0.009965` | `0.642590` | `1.0484e-01` |
| `2.0` | `sweep_branchB` | `4.68` | `0.658444` | `0.4341` | `2.5545e-07` | `1` | `0` | `+0.093505` | `0.651937` | `2.3341e-03` | `+0.101547` | `0.651747` | `7.4016e-02` |
| `2.0` | `sweep_branchB` | `4.70` | `0.658795` | `0.4337` | `9.6099e-08` | `1` | `0` | `+0.107213` | `0.645619` | `1.9395e-03` | `+0.115154` | `0.645041` | `6.9639e-02` |
| `2.0` | `branchC_480` | `4.80` | `0.642291` | `0.4216` | `9.9326e-08` | `1` | `0` | `+0.136989` | `0.629787` | `1.3632e-03` | `+0.144548` | `0.628230` | `6.3736e-02` |
| `4.0` | `sweep_branchB` | `4.62` | `0.656991` | `0.4362` | `7.6841e-07` | `1` | `0` | `+0.007500` | `0.330369` | `8.5068e-03` | `+0.009764` | `0.331787` | `6.6173e-02` |
| `4.0` | `sweep_branchB` | `4.64` | `0.657300` | `0.4352` | `1.9891e-06` | `1` | `0` | `-0.067549` | `0.535782` | `2.4517e-02` | `-0.062507` | `0.539210` | `2.6061e-01` |
| `4.0` | `sweep_branchB` | `4.66` | `0.657736` | `0.4345` | `1.8628e-06` | `1` | `0` | `+0.035375` | `0.579185` | `5.6873e-03` | `+0.041720` | `0.580110` | `8.1188e-02` |
| `4.0` | `sweep_branchB` | `4.68` | `0.658039` | `0.4339` | `1.6804e-06` | `1` | `0` | `+0.082780` | `0.584670` | `2.9722e-03` | `+0.089337` | `0.584435` | `7.2655e-02` |
| `4.0` | `sweep_branchB` | `4.70` | `0.658076` | `0.4332` | `1.8865e-06` | `1` | `0` | `+0.101294` | `0.559547` | `2.4028e-03` | `+0.107317` | `0.558912` | `6.3766e-02` |
| `4.0` | `branchC_480` | `4.80` | `0.642685` | `0.4218` | `2.3000e-06` | `1` | `0` | `+0.131393` | `0.588754` | `1.5170e-03` | `+0.138038` | `0.587292` | `6.5958e-02` |
| `8.0` | `abc_seedB` | `4.68` | `0.497521` | `0.3471` | `1.3317e-06` | `1` | `0` | `+0.052949` | `0.299564` | `5.7567e-03` | `+0.054920` | `0.301260` | `7.9376e-02` |

- **Model-preserving window vs. `w = 8.0` breakdown:** Doubling `--smooth_c1_width` across `w ∈ {1.0, 2.0, 4.0}` shifts attached `C_L(4.50°)` by at most `-0.39%` (`-0.002589`). At `w = 8.0`, the widened inner/outer crossover (`w_cross = 0.24`) and shock-cutoff (`w_shk_nu = 0.064 > 0.05`) sigmoids leak outer eddy viscosity into the viscous sublayer and activate shock damping in shock-free flow, shifting `C_L(4.50°)` by `-23.32%` (`-0.154008`) and preventing `‖F‖_L2 ≤ 10⁻⁵` convergence at `4.50°` and `α ≥ 4.70°`.
- **Persistence of multiplicity & non-monotonic `σ(α)`:** Across `w = 1.0, 2.0, 4.0`, converged same-`α` branch coexistence persists with `max_abc_seed_dCL` = **`0.0192 / 0.0166 / 0.0126`** (and converged-only `0.02°`-sweep hysteresis `max_sweep_hyst_dCL` = `0.0131 / 0.0111 / 0.0103`). Along Branch B, the `4.62° → 4.64° → 4.66°` non-monotonicity in `σ_P(α)` persists even at `w = 4.0` (`+0.007500 → -0.067549 → +0.035375`). On the rough `η_P / (τ |μ_P|)` error scale, Branch B at `4.62°` (`w = 1.0, 4.0`) and at `4.66°` (`w = 2.0`, `σ_P = +0.002594, η_P = 8.30e-3`) is neutral within method uncertainty, so no four-digit crossing angle is quoted for `w = 2.0` either.

### 4.2 `2×`-Refined `641 × 129` C-Grid (`327,680` DOFs) Multiplicity & `5L-W` Stability

All stage-by-stage `641 × 129` BDF2-SFD + `5L-W` Newton–FGMRES reproduction commands and `solver_path` recipes are committed in `task_fine641_branches()` of [`experiments/hopf_extension/run_m0725_multiplicity_study.py`](../../experiments/hopf_extension/run_m0725_multiplicity_study.py). Table 4.2a lists all `20` rows of [`m0725_641x129_multiplicity.csv`](../../experiments/hopf_extension/m0725_641x129_multiplicity.csv) (`6` prolongated `321 × 65` `A/B/C` seeds plus `14` `sweep_up`/`sweep_dn` rows produced by **`11` distinct fine-grid sweep solves** and `3` explicit shared-state reuses noted in the rightmost column):

| Protocol | `α` (deg) | `C_L` | `x_s/c` | `sep_frac` | `‖F(W*)‖_L2` | `converged` | `solver_path` | Same-`α` Conv. `ΔC_L` | Same-`α` Conv. `Δx_s/c` (`fine cells`) | Provenance Note |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- | :---: | :---: | :--- |
| `sweep_up` | `4.30` | `0.663230` | `0.4390` | `0.3259` | `1.2929e-06` | `1` | `pure641_sfd160_dt025_plus_5LW_pc6_jfnk` | `0.000000` | `0.0000` (`0.00`) | turnaround reuse of `sweep_dn` `4.30°` |
| `sweep_dn` | `4.30` | `0.663230` | `0.4390` | `0.3259` | `1.2929e-06` | `1` | `pure641_sfd160_dt025_plus_5LW_pc6_jfnk` | `0.000000` | `0.0000` (`0.00`) | distinct `641×129` solve |
| `sweep_up` | `4.35` | `0.662182` | `0.4354` | `0.4148` | `1.2659e-06` | `1` | `pure641_sfd260_dt025_plus_5LW_pc6_jfnk` | `0.000002` | `0.0000` (`0.00`) | distinct `641×129` solve |
| `sweep_dn` | `4.35` | `0.662181` | `0.4354` | `0.4148` | `1.2598e-06` | `1` | `pure641_sfd280_dt025_plus_5LW_pc6_jfnk` | `0.000002` | `0.0000` (`0.00`) | distinct `641×129` solve |
| `sweep_up` | `4.40` | `0.661549` | `0.4323` | `0.5259` | `1.5037e-06` | `1` | `pure641_sfd260_dt025_plus_5LW_pc6_jfnk` | `0.000001` | `0.0000` (`0.00`) | distinct `641×129` solve |
| `sweep_dn` | `4.40` | `0.661547` | `0.4323` | `0.5259` | `1.1230e-06` | `1` | `sfd_dt025_plus_5LW_pc6_jfnk` | `0.000001` | `0.0000` (`0.00`) | distinct `641×129` solve |
| `sweep_up` | `4.415` | `0.658973` | `0.4300` | `0.5852` | `1.0234e-06` | `1` | `pure641_sfd160_dt025_plus_5LW_pc6_jfnk` | `0.000013` | `0.0000` (`0.00`) | distinct `641×129` solve |
| `sweep_dn` | `4.415` | `0.658985` | `0.4300` | `0.5852` | `1.3756e-06` | `1` | `pure641_sfd200_dt020_plus_5LW_pc6_jfnk` | `0.000013` | `0.0000` (`0.00`) | distinct `641×129` solve |
| `sweep_up` | `4.43` | `0.658978` | `0.4297` | `0.6074` | `1.0863e-06` | `1` | `sfd_fold_jump_to_upper_plus_jfnk` | `0.000000` | `0.0000` (`0.00`) | shared-branch reuse of `sweep_dn` `4.43°` |
| `sweep_dn` | `4.43` | `0.658978` | `0.4297` | `0.6074` | `1.0863e-06` | `1` | `sfd_fold_jump_to_upper_plus_jfnk` | `0.000000` | `0.0000` (`0.00`) | distinct `641×129` solve |
| `sweep_up` | `4.46` | `0.659049` | `0.4294` | `0.6963` | `1.4625e-06` | `1` | `sfd180_dt015_plus_5LW_pc6_jfnk` | `0.007264` | `0.0032` (`0.30`) | distinct `641×129` solve |
| `sweep_dn` | `4.46` | `0.651785` | `0.4262` | `0.7185` | `1.2155e-06` | `1` | `cached_converged_641` | `0.007264` | `0.0032` (`0.30`) | distinct `641×129` solve |
| `seedA` | `4.50` | `0.649521` | `0.4242` | `0.7185` | `1.9198e-06` | `1` | `sfd_plus_newton` | `0.000001` | `0.0000` (`0.00`) | distinct `641×129` solve |
| `sweep_up` | `4.50` | `0.649520` | `0.4242` | `0.7185` | `3.7882e-06` | `1` | `pure641_sfd160_dt025_plus_5LW_pc6_jfnk` | `0.000001` | `0.0000` (`0.00`) | distinct `641×129` solve |
| `sweep_dn` | `4.50` | `0.649521` | `0.4242` | `0.7185` | `1.9198e-06` | `1` | `cached_converged_641` | `0.000001` | `0.0000` (`0.00`) | reuses `seedA` `4.50°` |
| `seedA` | `4.68` | `0.629072` | `0.4098` | `0.7333` | `2.3514e-04` | `0` | `interp_dt006_plus_5LW_pure_jfnk` | `0.000000` | `0.0000` (`0.00`) | distinct `641×129` solve |
| `seedB` | `4.68` | `0.628510` | `0.4096` | `0.7333` | `4.1961e-04` | `0` | `interp_dt006_plus_5LW_pure_jfnk` | `0.000000` | `0.0000` (`0.00`) | distinct `641×129` solve |
| `seedA` | `4.70` | `0.653926` | `0.4212` | `0.7185` | `4.5820e-03` | `0` | `interp_dt008_x25_plus_5LW_pc6_jfnk` | `0.000000` | `0.0000` (`0.00`) | distinct `641×129` solve |
| `seedB` | `4.70` | `0.627896` | `0.4090` | `0.7333` | `2.9357e-03` | `0` | `interp_dt008_x25_plus_5LW_pc6_jfnk` | `0.000000` | `0.0000` (`0.00`) | distinct `641×129` solve |
| `seedC` | `4.70` | `0.613052` | `0.4023` | `0.7333` | `9.5026e-04` | `0` | `interp_dt008_x25_plus_5LW_pc6_jfnk` | `0.000000` | `0.0000` (`0.00`) | distinct `641×129` solve |

Table 4.2b lists all `9` `641 × 129` `5L-W` stability solves ([`m0725_641x129_stability.csv`](../../experiments/hopf_extension/m0725_641x129_stability.csv), [`naca0012_641x129_hopf_bracket.csv`](../../experiments/hopf_extension/naca0012_641x129_hopf_bracket.csv), [`figures/extension-hopf/hopf_fig10_m0725_multiplicity_and_frozen_mode.png`](../../figures/extension-hopf/hopf_fig10_m0725_multiplicity_and_frozen_mode.png) panel c):

| Tag | Chain | Branch | `α` (deg) | `C_L` | `x_s/c` | `‖F(W*)‖_L2` | Inner Schedule | `resolved` | `fallback_used` | `σ_P` | `ω_P` | `η_P` | `σ_RQ` | `ω_RQ` | `‖Jv - λv‖_2` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `inner_check_5LWx30` | `sweep_dn` | `F_C` | `4.50` | `0.649521` | `0.4242` | `1.9198e-06` | `5L-W x30` | `1` | `0` | `+0.129963` | `0.452950` | `1.9661e-02` | `+0.135813` | `0.452351` | `1.0124e-01` |
| `inner_check_5LWx45` | `sweep_dn` | `F_C` | `4.50` | `0.649521` | `0.4242` | `1.9198e-06` | `5L-W x45` | `1` | `0` | `+0.129612` | `0.457761` | `4.5497e-02` | `+0.134177` | `0.454475` | `9.6578e-02` |
| `track` | `sweep_dn` | `F_A` | `4.30` | `0.663230` | `0.4390` | `1.2929e-06` | `5L-W x30` | `0` | `0` | — | — | *(est `-0.2257, 0.4362`, `η_P=2.45e-01`)* | — | — | — |
| `track` | `sweep_dn` | `F_A` | `4.35` | `0.662181` | `0.4354` | `1.2598e-06` | `5L-W x30` | `0` | `0` | — | — | *(est `-0.1336, 0.4871`, `η_P=1.44e-01`)* | — | — | — |
| `track` | `sweep_dn` | `F_A` | `4.40` | `0.661547` | `0.4323` | `1.1230e-06` | `5L-W x30` | `1` | `0` | `-0.019487` | `0.376577` | `4.2780e-02` | `-0.015416` | `0.379542` | `1.3697e-01` |
| `track` | `sweep_dn` | `F_B` | `4.415` | `0.658985` | `0.4300` | `1.3756e-06` | `5L-W x30` | `1` | `0` | `+0.093156` | `0.537166` | `1.8243e-02` | `+0.101407` | `0.536613` | `1.4657e-01` |
| `track` | `sweep_dn` | `F_B` | `4.43` | `0.658978` | `0.4297` | `1.0863e-06` | `5L-W x30` | `1` | `0` | `+0.085940` | `0.556285` | `3.0385e-02` | `+0.094719` | `0.555035` | `1.3713e-01` |
| `track` | `sweep_dn` | `F_C` | `4.46` | `0.651785` | `0.4262` | `1.2155e-06` | `5L-W x30` | `1` | `0` | `+0.223555` | `0.177255` | `8.1951e-03` | `+0.226071` | `0.176780` | `6.2376e-02` |
| `track_up` | `sweep_up` | `F_B` | `4.46` | `0.659049` | `0.4294` | `1.4625e-06` | `5L-W x30` | `1` | `0` | `+0.055902` | `0.508358` | `3.5938e-02` | `+0.063616` | `0.508474` | `1.6835e-01` |

- **Consistent with shock-cell locking:** Halving the mid-chord upper-surface streamwise cell width from `Δx_cell = 0.02106` (`321 × 65`) to `Δx_cell = 0.01054` (`641 × 129`, ratio `0.5002`) does not eliminate branch multiplicity. At `α = 4.46°`, two converged fine-grid equilibria coexist (`F_B` at `C_L = 0.659049, x_s/c = 0.4294` on `sweep_up`, and `F_C` at `C_L = 0.651785, x_s/c = 0.4262` on `sweep_dn`), separated by **`Δx_s/c = 0.0032`** (`0.30` fine cells, `ΔC_L = 0.007264`), compared with converged same-`α` `321 × 65` pairs (`Δx_s/c = 0.0074` = `0.35` coarse cells at `4.70°`; `0.0107` = `0.51` coarse cells at `4.76°`). This cell-scale reduction of inter-branch shock spacing **is consistent with / supports** shock-grid cell locking, although two grids and one same-`α` fine-grid pair do not establish an asymptotic scaling law (the `4.40° → 4.415°` `Δx_s/c = 0.0023` step compares different angles and therefore includes ordinary shock motion with `α`).
- **Fine-grid onset bounds & comparison with `NASA TP-2485`:** At `4.50°` (`F_C`), `5L-W × 30` and `5L-W × 45` agree to `0.27%` in `σ_P` (`+0.129963` vs. `+0.129612`) and `1.06%` in `ω_P` (`0.452950` vs. `0.457761`). At `α = 4.40°`, `σ_P = -0.019487` with `η_P = 4.28e-2`; taking `η_P / (τ |μ_P|) ≈ ±0.05` as a rough uncertainty scale, **the sign of `σ` at `4.40°` is not resolved**, and because `sweep_up` and `sweep_dn` agree at both `4.40°` and `4.415°`, no coexistence or fold between `4.40°` and `4.415°` has been shown. The supported fine-grid statement is therefore: **no unstable mode is resolved at `α ≤ 4.40°`; resolved unstable states exist from `4.415°` (`σ_P = +0.093156, ω_P = 0.537166`)**. Because mesh refinement shifts onset downward by `~0.26°`, prolongated `321 × 65` `A/B/C` seeds at `4.68°–4.70°` lie well inside the `641 × 129` unstable regime and fail to converge to steady equilibria (`converged = 0`). On both grids (`~4.415°` on `641 × 129` and `4.62°–4.78°` on `321 × 65`), computed onset remains above the `NASA TP-2485` experimental onset range of **`4.0°–4.1°`** (`McDevitt & Okuno 1985`, Fig. 25f, `Re_c = 10^7`).

---

## 5. Frozen $\mu_t$ (`--lin_bl_mode frozen`) Perturbation Test

Table 5.1 lists the `5` states tested on `321 × 65` with turbulent eddy viscosity held frozen at the converged base flow (`δμ_t = 0`, [`naca0012_m0725_hopf_curve.csv`](../../experiments/hopf_extension/naca0012_m0725_hopf_curve.csv)):

| Branch | `α` (deg) | `C_L` | `‖F(W*)‖_L2` | Inner Schedule | `fallback_used` | Osc. `resolved` | Real (`ω=0`) `real_resolved` | `real_prop_sigma` | `real_prop_res` | `real_rq_sigma` | `real_rq_res_J` | Unresolved Osc. Candidate (`σ_est, ω_est, η_P`) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `A` | `4.70` | `0.673264` | `7.9526e-07` | `4L-W x40` | `0` | `0` | `1` | `+1.046676` | `1.0594e-08` | `+1.057114` | `8.7780e-02` | `(-0.2947, 0.7850, 2.02e-01)` |
| `B` | `4.66` | `0.658293` | `5.3695e-07` | `4L-W x40` | `0` | `0` | `1` | `+1.029637` | `1.2164e-08` | `+1.042910` | `9.8521e-02` | `(-0.2949, 0.7961, 2.01e-01)` |
| `B` | `4.68` | `0.658972` | `8.5467e-07` | `4L-W x40` | `0` | `0` | `1` | `+1.034317` | `1.1477e-08` | `+1.047377` | `9.8695e-02` | `(-0.2941, 0.7963, 2.00e-01)` |
| `C` | `4.80` | `0.642640` | `3.5007e-06` | `2L-V x80` | `1` | `0` | `1` | `+0.985656` | `2.7988e-08` | `+1.043107` | `1.8379e-01` | `(-0.2586, 0.8158, 1.60e-01)` |
| `C` | `4.90` | `0.645850` | `3.4361e-06` | `2L-V x80` | `1` | `0` | `1` | `+1.003050` | `2.1803e-08` | `+1.060884` | `1.8416e-01` | `(-0.2591, 0.8236, 1.53e-01)` |

- **What `resolved = 0` means for oscillatory modes:** Under `--lin_bl_mode frozen`, no complex-conjugate mode passes the `m = 18` Arnoldi + `10%` RQ gate (`resolved = 0`; unresolved damped candidates appear around `σ_est ≈ -0.26..-0.29, ω_est ≈ 0.79..0.82` with `η_P ≈ 0.15..0.20`). This shows that no unstable oscillatory mode was resolved by `m = 18` when `δμ_t = 0`; it does not prove full-spectrum elimination of oscillatory eigenvalues, and `4.80° C` / `4.90° C` used the `2L-V × 80` fallback (`fallback_used = 1`).
- **Real (`ω = 0`) unstable mode in all five states:** Freezing `μ_t` leaves a tightly converged **real (`ω = 0`) unstable eigenmode** (`real_prop_sigma ∈ [+0.9857, +1.0467]`, `η_P ≤ 2.80e-8`, `real_rq_sigma ∈ [+1.0429, +1.0609]`) in every state tested (`4.66° B`, `4.68° B`, `4.70° A`, `4.80° C`, `4.90° C`).
- **2D spatial localization of the real mode:** Direct inspection of the `4L-W × 40` real eigenvector at `4.68°` Branch B ([`m0725_frozen_real_eigenmode_nearfield.npz`](../../experiments/hopf_extension/m0725_frozen_real_eigenmode_nearfield.npz), [`m0725_multiplicity_summary.json`](../../experiments/hopf_extension/m0725_multiplicity_summary.json), [`figures/extension-hopf/hopf_fig10_m0725_multiplicity_and_frozen_mode.png`](../../figures/extension-hopf/hopf_fig10_m0725_multiplicity_and_frozen_mode.png) panel d) places `peak |û|` at `(x/c, y/c) = (0.404, 0.062)` and `peak |p̂|` at `(0.425, 0.148)`. In unweighted cell sums of `(ρ', u', v', p')²`, **`83.8%`** lies in the upper-shock box `[0.30, 0.60] × (0, 0.25]` and **`39.1%`** lies in the upper separated-shear box `(0.43, 1.05] × (0, 0.15]` (the two boxes overlap on `(0.43, 0.60] × (0, 0.15]`, which accounts for `23.6%`), with `0.13%` in the wake (`x/c > 1.05`) and `0.11%` on the lower side. Weighting `(ρ', u', p')²` by exact finite-volume cell areas $\Omega_{i,j}$ gives **`78.3%`** in the upper-shock box and **`33.6%`** in the separated-shear box (`23.2%` overlap, `0.18%` wake, `0.02%` lower side), confirming monotonic shock-foot / separated-layer concentration when `μ_t` cannot adjust to shock motion.

---

## 6. Archived NAL `c7.inp` Two-Regime Comparison ($M_\infty = 0.725$)

Table 6.1 compares propagator eigenvalues and leading pseudo-time iteration-map multipliers $|\mu(D\mathcal{M})|$ (`--mode dm_multipliers` for `1L-SG`, `2L-V`, and `cod1.f`'s `32/16/4` `3L-V` schedule) on the verbatim archived NAL `c7.inp` `321 × 65` mesh ([`two_regime_c7_hopf_vs_dm.csv`](../../experiments/hopf_extension/two_regime_c7_hopf_vs_dm.csv), [`figures/extension-hopf/hopf_fig4_two_regime_c7.png`](../../figures/extension-hopf/hopf_fig4_two_regime_c7.png)):

| Regime | Branch | `α` (deg) | `C_L` | `‖F(W*)‖_L2` | Inner Schedule | `fallback_used` | `resolved` | `σ_P` | `ω_P` | `η_P` | `σ_RQ` | `‖Jv - λv‖_2` | `\|μ(1L-SG)\|` | `\|μ(2L-V)\|` | `\|μ(3L-V 32/16/4)\|` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `cwk100_ck052_archival` | `C7_B1` | `4.50` | `0.676517` | `7.1798e-07` | `4L-W x40` | `0` | `0` | — | — | *(est `-0.7531, 1.5274`, `1.09e-01`)* | — | — | `0.937697` | `0.979803` | `1.328519` |
| `cwk100_ck052_archival` | `C7_B1` | `4.80` | `0.707016` | `7.7143e-07` | `4L-W x40` | `0` | `0` | — | — | *(est `-0.7735, 1.4664`, `1.43e-01`)* | — | — | `0.935746` | `0.980087` | `1.575457` |
| `cwk100_ck052_archival` | `C7_B1` | `5.00` | `0.727036` | `2.9296e-06` | `2L-V x80` | `1` | `0` | — | — | — | — | — | `0.935221` | `0.980413` | `0.888419` |
| `cwk100_ck052_archival` | `C7_B1` | `5.40` | `0.762476` | `8.7997e-07` | `4L-W x40` | `0` | `0` | — | — | *(est `-0.7075, 1.4127`, `1.25e-01`)* | — | — | `0.933312` | `0.981023` | `0.877815` |
| `cwk025_ck052_physical` | `C7_B1` | `4.45` | `0.656655` | `1.9598e-07` | `4L-W x40` | `0` | `1` | `-0.163000` | `0.252370` | `4.3380e-02` | `-0.162348` | `9.8438e-02` | `0.937491` | `0.977272` | `1.038606` |
| `cwk025_ck052_physical` | `C7_B1` | `4.60` | `0.661951` | `5.4837e-07` | `4L-W x40` | `0` | `1` | `-0.225765` | `0.540974` | `3.6378e-02` | `-0.219783` | `9.0237e-02` | `0.936075` | `0.977744` | `1.023580` |
| `cwk025_ck052_physical` | `C7_B1` | `4.68` | `0.664367` | `4.0689e-07` | `2L-V x80` | `1` | `0` | — | — | — | — | — | `0.935172` | `0.976697` | `1.518063` |
| `cwk025_ck052_physical` | `C7_B1_jump` | `4.80` | `0.659111` | `5.5258e-07` | `4L-W x40` | `0` | `1` | `+0.012229` | `0.632336` | `1.1078e-03` | `+0.019397` | `2.3601e-02` | `0.933673` | `0.977303` | `2.249332` |

- **Archival `cod1.f` closure (`C_wk = 1.00, C_kleb = 0.52`):** No physical mode passed the `m = 18` acceptance gate (`resolved = 0` at `4.50°, 4.80°, 5.00°, 5.40°`, with `fallback_used = 1` at `5.00°`; this does not prove full-spectrum Hurwitz stability). In pseudo-time, `1L-SG` (`|μ| ∈ [0.933312, 0.937697]`) and `2L-V` (`|μ| ∈ [0.979803, 0.981023]`) contract across all four angles, whereas `cod1.f`'s `32/16/4` three-level V-cycle map amplifies strongly at **`4.50°` (`|μ| = 1.328519`)** and **`4.80°` (`|μ| = 1.575457`)** and contracts at **`5.00°` (`0.888419`)** and **`5.40°` (`0.877815`)**. This shows that the clean-room `3L-V` map is linearly unstable at the lower angles (`4.50°–4.80°`) only. **Follow-up qualification (Issue #5, `[M3]`):** this multiplier does not explain `cod1.f`'s `~10⁻³` lift oscillations; see §6.1. (Note: at `4.50°`, `|μ(3L-V)|` increased from `1.2451` in `33c6a43` to `1.328519` here because the `33c6a43` `4.50°` state was unpolished at `‖F‖_L2 = 1.59e-3, C_L = 0.676730`, whereas Newton polishing to `‖F‖_L2 = 7.1798e-7, C_L = 0.676517` shifts the real coarse-grid multiplier to `-1.328519`; at `4.80°`, where both states had `‖F‖_L2 < 10⁻⁶`, all three `|μ|` values match to 4–6 digits.)
- **Physical closure (`C_wk = 0.25, C_kleb = 0.52`) on `c7.inp`:** `4L-W × 40` resolves damped oscillatory modes on `C7_B1` at `4.45°` (`σ_P = -0.163000`) and `4.60°` (`σ_P = -0.225765`), leaves `4.68°` (`C_L = 0.664367`) unresolved (`fallback_used = 1`), and finds a **marginal** positive mode at `4.80°` (`σ_P = +0.012229, σ_RQ = +0.019397`, comparable to the `±0.01` propagator/RQ spread) across a branch jump (`C7_B1_jump`, `C_L = 0.659111`), so no crossing angle is interpolated.

### 6.1 Follow-up (Issue #5, 2027-01-02): what the `|μ(3L-V)|` rows do and do not show

Added after the Issue #2 audit closed; data and scripts in [`experiments/hopf_extension/nal_schedule/`](../../experiments/hopf_extension/nal_schedule/README.md). Each configuration was run once.

- **`[M3]` The clean-room multiplier is real but does not drive lift.** Restarting `singh_ns` at `4.50°` (`--smooth_c1 true --bl_cwk 1.00 --bl_ckleb 0.52`, `c7.inp`) from a `2L-V` state converged to `log10(R/R0) = -6.46` with `--mg_levels 3 --mg_cycle custom --mg_custom_sweeps 4,16,32` gives `res_rho` growth of `1.30` per cycle over cycles `20–40` (Table 6.1: `1.328519`), saturating at `res_rho = 1.19e-1` with `ΔC_L,p-p = 3.4e-6` over cycles `150–300` ([`cleanroom_3lv_restart_m0725_a450.csv`](../../experiments/hopf_extension/nal_schedule/cleanroom_3lv_restart_m0725_a450.csv)). Unmodified `cod1.f` gives `ΔC_L,p-p = 0.00136` at the same angle. The clean-room map is not `cod1.f`'s map (different coarse-grid dissipation, IRS, prolongation smoothing and wall stencil), and Table 6.1 must not be cited as the mechanism of Singh's oscillations.
- **`[M1]`/`[M4]` In unmodified `cod1.f`, the `~10⁻³` oscillations need the multigrid cycle.** With input-deck changes only, a single-grid run (`LVMX = 1`, restarted from the `32/16/4 × 400` end state) settles to last-quarter `ΔC_L,p-p = 0.000046` at `(M_∞, α) = (0.725, 4.80°)`, `0.000036` at `(0.775, 2.90°)` and `0.000026` at `(0.800, 1.60°)` (archived schedule: `0.0032`, `0.0029`, `0.0011`), with mean `C_L` unchanged to within `0.0006`. Intermediate schedules reduce but do not always remove the oscillation.
- **`[M5]` A schedule-independent oscillation appears only at higher incidence.** At `M_∞ = 0.725` the single-grid run sustains `ΔC_L,p-p = 0.0023` at `5.80°` and `0.036` at `6.00°` (still slowly falling); `5.40°` was still decaying after `20000` sweeps, so the boundary inside `5.4°–5.8°` is not determined.
- **`[M2]` No sharp change at `4.7° → 4.8°`** in `cod1.f` with the archived schedule: `ΔC_L,p-p` sits on a `0.002–0.003` plateau over `4.6°–5.2°` (cold start and `INREAD = 1` continuation agree).
- **Not established:** which multigrid ingredient drives the oscillation; physical-time stability of the `cod1.f` steady states (single grid with local time stepping is itself a non-physical iteration).

---

## 7. Lean 4 Formal Companion (`formal/`) — Exact Scope

The Lean 4 project in `formal/` (`lake build` via `make hopf-formal`, zero `sorry`, `admit`, or user `axiom`) machine-checks finite-dimensional algebraic and perturbation implications:
1. **[`JamesonRK5.lean`](../../formal/SinghHopfFormal/JamesonRK5.lean):** Exact imaginary-axis polynomial identity $|p_{\text{RK5}}(iy)|^2 - 1 = y^4(y^2-8)^2(y^2-16)/16384$ (`rk5_imag_axis_factorization`), hyperbolic stability limit $|y| \le 4$ (`rk5_imag_axis_stable_iff`), and strict amplification $|p_{\text{RK5}}(\Delta t\,\lambda)|^2 > 1$ of unstable modes $\sigma > 0$ for $0 < \Delta t \le \text{rk5HopfStepBound}(\sigma, \omega)$ (`rk5_unstable_hopf_amplifies`). The same file gives an explicit $2 \times 2$ Hurwitz matrix (`nonDStableJ`) whose diagonally preconditioned RK5 step amplifies (`non_d_stable_local_dt_counterexample`). *Scope:* `pRK5` is the plain 5-stage polynomial with stage weights `[1/4, 1/6, 3/8, 1/2, 1]`; it idealizes the C++ smoother, which additionally blends stage-1/3/5 JST dissipation, freezes viscous fluxes after stage 1, applies IRS, and runs inside FAS multigrid.
2. **[`SFD.lean`](../../formal/SinghHopfFormal/SFD.lean):** Exact steady-state invariance of the augmented SFD system (`sfd_continuous_equilibrium_iff`, `encapsulated_sfd_fixed_point_iff`), impossibility of stabilizing real $\lambda \ge 0$ modes (`sfd_real_mode_not_stabilizable`), and necessary-and-sufficient complex Routh–Hurwitz stabilization conditions for oscillatory modes (`sfd_roots_hurwitz_iff`).
3. **[`SpectralEnclosure.lean`](../../formal/SinghHopfFormal/SpectralEnclosure.lean):** Backward-error (`backward_error_perturbation`) and Bauer–Fike disk enclosure (`bauer_fike_enclosure`, `certified_propagator_outside_unit_disk`).
4. **[`Certificates.lean`](../../formal/SinghHopfFormal/Certificates.lean):** Instantiates the audit `α = 4.80°` (`m = 36`, `η_P ≤ 7 × 10⁻⁷`) propagator certificate (`audit_m0725_a480_certified_propagator_unstable_81920`, `audit_m0725_a480_sfd_stabilizes`, `m0725_audit_a480_rk5_amplifies`) from [`audit_m0725_certificates.json`](../../experiments/hopf_extension/audit_m0725_certificates.json) and the per-branch `4L-W × 40` rationals (`B 4.66°`, `B 4.68°`, `C 4.90°`) from [`naca0012_m0725_certificates.json`](../../experiments/hopf_extension/naca0012_m0725_certificates.json) (`m0725_branchB_bracket`, `m0725_branchB_crossing_ivt`, `m0725_sfd_stabilizes_B468_and_C490`).
   - **Critical scope boundary:** Every theorem in `Certificates.lean` is a **conditional mathematical implication**. Lean does *not* verify that $\sigma(\alpha)$ is continuous on $[4.66^\circ, 4.68^\circ]$ (backward continuation supports same-branch membership of the endpoints, not continuity of $\sigma$), nor does Lean verify diagonalizability of the `81,920`-DOF propagator $\mathbf{P}$ with $\kappa(\mathbf{X}) \le 10^5$ or equate the fixed-inner-cycle map $\mathbf{P}$ with $\exp(\tau \mathbf{J})$.

---

## 8. What Was Not Established, Literature Verification Status, and Retired Stage 2.4–3 Archive

### 8.1 Not Established in This Study
The following claims are **not** established and must not be cited from this branch:
1. **A grid-independent critical onset angle $\alpha_c$** (onset is a multi-branch band `4.62°–4.78°` on `321 × 65`, shifts to `~4.415°` on `641 × 129`, and lies above `NASA TP-2485`'s `4.0°–4.1°` on both grids).
2. **Supercriticality or subcriticality** of the bifurcation (equilibrium-seeded URANS departs into large-amplitude slow-scale excursions rather than following a local cubic Stuart–Landau normal form).
3. **A converged nonlinear limit-cycle amplitude or frequency** (the `4.80° C` equilibrium-seeded run has not become periodic by `t* = 130`).
4. **Full-spectrum Hurwitz stability of any steady state** (Arnoldi with `m = 11..36` samples only the leading propagator subspace; `resolved = 0` means no mode passed the gate in that subspace).
5. **Anything from Stage 2.4 (`M_∞ ∈ {0.760, 0.775, 0.800}`) or Stage 3** (`NACA 0012` $(M_\infty, \alpha)$ envelope and high-Mach tip, `NACA 0009–0015` thickness scaling, `14%/18%` circular-arc biconvex sweeps, `RAE 2822` crossings). Those first-pass files used under-converged `10`-cycle inner iterations without branch tracking, have been removed from the working tree, and are archived only in git history at commit **`33c6a43` — unconverged, do not cite**. (Multi-airfoil algebraic C-grid generation in [`grids/generate_cgrid.py`](../../grids/generate_cgrid.py) does not depend on eigenvalues and is retained with its metric-positivity and symmetry tests.)
6. **Adjoint eigenmodes or Giannetti–Luchini wavemaker / structural sensitivity** (`--prop_mode resolvent` FGMRES on exact $\mathbf{J}$ stalls with the existing dual-time multigrid preconditioner).

### 8.2 Primary-PDF Literature Verification Status
- **Verified against primary PDFs:** `McDevitt & Okuno (1985, NASA TP-2485)` Fig. 25(f) onset range (`4.0°–4.1°` at `M_∞ = 0.725, Re_c = 10^7`) and Table 4 in-buffet frequencies (`f̄ = 2πfc/U_∞ = 0.55` at `M = 0.72, α = 6°`; solid streamline-contoured walls); `Singh (2001)` and archived `cod1.f` / `c7.inp`; `Crouch, Garbaruk, Magidov & Travin (2009, JFM 628)` `M = 0.76, Re_c = 10^7` SA onset `α_c ≈ 3.02°` (`N_SC = 80`). **Added 2027-01-02 from PDFs now in Drive `references/` (Issue #5):** `Crouch, Garbaruk & Magidov (2007, JCP 224)` `α_c ≈ 3.03°`, `ω_r = 0.28` (`N_SC = 160`, `α_H = 0.2`, `Δx_s/c = 0.0015`) and the statement that omitting the `ν̃` perturbation equation leaves no unstable mode near onset (p. 937, not p. 936); `Crouch et al. (2009)` Figs. 1 and 4 bracketing angles (`4.1°/4.2°` at `M = 0.72`, `3.0°/3.1°` at `0.76`, `1.9°/2.1°` at `0.80`), stability beyond `M ≈ 0.804`, and the `455 × 145` mesh; the frozen-eddy-viscosity result as restated by `Sartor, Mettot & Sipp (2015)` (OAT15A, `M = 0.73`, onset `α = 3.5°`, AUSM+(P)) and `Paladini et al. (2019, JFM 881)`.
- **Unverified against project primary PDFs (marked `unverified`):** Quantitative numbers attributed in [`docs/extension-hopf/stage1-hopf-architecture-plan.md`](stage1-hopf-architecture-plan.md) to `McDevitt, Levy & Deiwert (1976)`, `Cook et al. (1979, AGARD-AR-138)`, and `Åkervik et al. (2006)` were not checked against primary PDFs in the project Drive `references/` folder and remain **unverified**.

---

## 9. Reproduction Commands

```bash
# Build C++20 solver (build/singh_ns) + NAL Fortran 77 reference binary
make build

# Verify Lean 4 formal companion (fetches prebuilt Mathlib cache + lake build)
make hopf-formal

# Regenerate all Stage 2 M=0.725 Hopf, audit, and multiplicity figures offline from tracked CSV/JSON/NPZ files
make hopf-figures

# Run the extension pytest suite (9 Hopf + 6 audit tests)
make hopf-verify

# Re-run the independent M=0.725 inner-convergence, branch-tracking & equilibrium-URANS audit (~3 h)
make campaign-hopf-audit

# Re-run the Stage 2 M=0.725 campaigns and multiplicity/smoothing/641x129 study (multi-hour)
make campaign-hopf-stage2
```
