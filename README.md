# singh-2001-shock-buffet-onset

A from-scratch 2D numerical reproduction and scientific audit of:

> **J. P. Singh (2001)**, *"Estimation of shock-induced buffet onset"*, *Acta Mechanica* **151**(3–4), 245–253, National Aerospace Laboratories, Bangalore.  
> DOI: [10.1007/BF01246921](https://doi.org/10.1007/BF01246921) · Local PDF: [`paper/singh-2001-shock-buffet-onset.pdf`](paper/singh-2001-shock-buffet-onset.pdf) · Archival Supplement: [`paper/supplement/`](paper/supplement/README.md)

---

## Overview & Mission

This repository implements from scratch a C++20 cell-centered finite-volume 2D compressible Reynolds-Averaged Navier-Stokes (RANS) solver (`src/`) and $321 \times 65$ algebraic NACA 0012 C-grid generator (`grids/`) following the NAL–DLR / Jameson–Martinelli formulation cited by Singh (1995, 1996, 1999, 2001), and evaluates Singh's steady-solver pseudo-time buffet-onset criterion across **Figures 1–8** ($Re_c = 10^7$, $M_\infty \in [0.70, 0.80]$) without ad-hoc parameter tuning.

### Bird's-Eye Synthesis: Two Regimes & Quantitative Scorecard

- **Clean-room physical RANS regime (`src/`, $321 \times 65$ C-grid, $C_{wk} = 0.25, C_{\text{kleb}} = 0.30$):** Matches external transonic benchmarks (Thomas & Salas 1986 inviscid, Swanson & Turkel 1987 laminar, Martinelli & Jameson 1988 `CCS-B` within `-0.10%` to `+1.80%` on $C_L$, McDevitt & Okuno 1985 `NASA TP-2485` free-air $C_n$ within `-4.6%` to `+1.8%`, and Singh's steady pressure probes $p^* = p/(\rho_\infty U_\infty^2)$ within `+0.21%` to `+1.60%` on `2L-V` / `+1.63%` on `4L-W`) and reproduces monotonic one-sided shock-buffet onset across $M_\infty \in [0.70, 0.80]$ (**exact $4.8^\circ$ at $0.725$**, $3.1^\circ$ vs. $2.9^\circ$ at $0.775$, $2.2^\circ\text{–}2.3^\circ$ settled at $9000\text{ WU}$ vs. $1.6^\circ$ at $0.800$), while showing that DLR/NAL $C_{wk} = 1.00$ ($C_{\text{kleb}} = 0.30$) suppresses buffet universally and separated $C_{wk} = 0.25$ produces large shock excursions ($\Delta C_L \approx 0.023\text{–}0.570$) with post-onset mean $C_L$ rollover.
- **Verbatim archival NAL Fortran 77 reconciliation ([`paper/supplement/`](paper/supplement/README.md), `cod1.f` on `c7.inp`, $C_{wk} = 1.00, C_{\text{kleb}} = 0.52$, `32/16/4` 3L-V):** Preserves and executes J. P. Singh's original solver and $321 \times 65$ mesh, reproducing all 12 lift-reported Figs. 1–7 cases within `0.00%–0.37%` on $\overline{C_L}$ at Singh's `~10⁻³` rising-polar scale. Controlled C++/`cod1.f` causal ablations (`WP5`) resolve both audit discrepancies: **`[S1]` (post-onset `~10⁻³` rising-polar vs. `~10⁻¹` separated limit-cycle regime split)** comes from `cod1.f`'s coupled archival operator (`C_kleb = 0.52` paired with `C_wk = 1.00`, `32/16/4` 3-level V-cycle with an `~8.4×10⁻⁴` residual floor even in `REAL*8`, unzeroed `k=2` wall-ghost 4th-difference, unscaled `cfl = 1.20` IRS, and custom wake relaxation/cap), while **`[S2]` (`+0.033–0.036` steady pre-onset lift offset vs. Singh)** is closed by `c7.inp` (~35–40%) plus `cod1.f`'s discrete JST dissipation scaling and wall-ghost 4th-difference stencil (not `REAL*4`).
- **Multi-session audit & provenance trail:** Complete work packages, reviews, archival recovery, and session logs are recorded in closed [Issue #1](https://github.com/shntnu/singh-2001-shock-buffet-onset/issues/1) (reproduction audit & `WP1`–`WP5`), merged [PR #3](https://github.com/shntnu/singh-2001-shock-buffet-onset/pull/3) (NAL archival supplement), closed [Issue #2](https://github.com/shntnu/singh-2001-shock-buffet-onset/issues/2) ([fenced Hopf stability extension](#extension-hopf-stability-analysis-issue-2-closed) below), and [Issue #4](https://github.com/shntnu/singh-2001-shock-buffet-onset/issues/4) (standardized multi-session conversation self-log archive).

| Metric / Condition ($Re_c = 10^7$, NACA 0012) | Singh (2001) Paper | Verbatim NAL `cod1.f` (`c7.inp`, $C_{wk}=1.00, C_{\text{kleb}}=0.52$) | Clean-Room C++20 (`src/`, $C_{wk}=0.25, C_{\text{kleb}}=0.30$, `2L-V` / `1L-SG`) | `NASA TP-2485` Experiment ($Re_c \approx 10^7$) |
| :--- | :--- | :--- | :--- | :--- |
| **Steady $C_L$ (`S1`–`S3`, $M_\infty=0.725$)**<br>$\alpha = 3.5^\circ,\; 4.5^\circ,\; 4.7^\circ$ | `0.543`, `0.660`, `0.680` | `0.5430` (`-0.00%`), `0.6624` (`+0.37%`), `0.6825` (`+0.36%`) | `0.5770` (`+6.3%`; `+1.8%` vs. McD), `0.6647` (`+0.71%`), `0.6695` (`-1.55%`) | Fig. 21 free-air $C_n(3.5^\circ) \approx 0.567$ |
| **Steady $C_L$ (`S4` & `S5`)**<br>$(0.775, 2.5^\circ)$ · $(0.800, 1.4^\circ)$ | `0.431` · `0.264` | `0.4319` (`+0.21%`) · `0.2644` (`+0.17%`) | `0.4654` (`+8.0%`; `-4.6%` vs. McD) · `0.2994` (`+13.4%`; `-0.5%` vs. McD) | Fig. 21 free-air $C_n \approx 0.488$ · `0.301` |
| **Steady local** $p^* = p/(\rho_\infty U_\infty^2)$<br>`S4` $x/c=0.524$ · `S5` $x/c=0.748$ | `0.695` · `1.100` | `0.7351` (`0.695` at $0.519c$; $0.517c$ wide chord) · `1.1036` (`+0.33%`) | **`0.7061` (`+1.60%`)** · **`1.1023` (`+0.21%`)** | Consistent with $+0.06c$ BL shock shift |
| **Buffet onset $\alpha_{\text{onset}}(M_\infty)$**<br>$M_\infty = 0.725,\; 0.775,\; 0.800$ | `4.8°`, `2.9°`, `1.6°` | `4.8°`, `2.9°`, `1.6°` | **`4.8°`** (`641×129`: `4.5°`), **`3.1°`**, **`2.3°` (`2L-V`) / `2.2°` (`1L-SG`)** | Fig. 25f: `4.0°–4.1°`, `2.2°–2.4°`, `0.6°–1.2°`<br>*(Bartels Fig. 23 band: `4.13°–4.80°`, `2.3°–4.4°`, `1.15°–3.5°`)* |
| **Post-onset $\Delta C_L$ & polar `[S1]`** | `~0.001–0.005`, rising $\overline{C_L}(\alpha)$ | `0.0011–0.0080`, rising $\overline{C_L}(\alpha)$ | `0.023–0.570`, separated shock buffet with $\overline{C_L}(\alpha)$ rollover | Unsteady shock-separated buffet ($\bar{f} = 0.38\text{–}0.55$) |

### Summary of Reproduction Status (Phases 0–4 + Archival Supplement Complete)

| Phase | Scope | Status & Headline Findings | Report |
| :--- | :--- | :--- | :--- |
| **Phase 0** | Literature & mathematical spec lock-in | Resolved unspecified NAL–DLR / Jameson–Martinelli details (pressure scaling $p^* = p/(\rho_\infty U_\infty^2)$, Eq. 2 $+Q_v$ typo, $321\times 65$ C-grid topology, JST/IRS/FAS rules, preprint-recovered Figs. 6c–d). | [`docs/repro-targets.md`](docs/repro-targets.md)<br>[`docs/solver-spec.md`](docs/solver-spec.md) |
| **Phase 1** | Grid & solver fundamental gates | Positive cell volumes across all 4 MG levels, freestream preservation $< 10^{-14}$, $\alpha = 0^\circ$ turbulent symmetry $\lvert C_L \rvert = 0$, Blasius $C_f$ within $1.88\%$, Thomas–Salas inviscid & Swanson–Turkel $Re=5000$ laminar benchmarks, 5–7 order MG/SG equivalence. | [`docs/phase1-verification.md`](docs/phase1-verification.md) |
| **Phase 2** | Steady pre-onset baselines & 99-run OFAT audit | Martinelli & Jameson (1988) `CCS-B` matched to $+1.80\%, +0.41\%, -0.10\%$ on $C_L$; steady local pressures matched to **`+1.63%`** ($M=0.775, 2.5^\circ, x=0.524$) and **`+0.21%`** ($M=0.800, 1.4^\circ, x=0.748$); uniform $+0.033\text{–}0.036$ ($\sim 0.18^\circ$) lift offset vs. Singh (`[S2]`) attributed via 99-run OFAT matrix + $O(1/R_{\text{far}})$ bound down to $6c$ while matching McDevitt & Okuno free-air $C_n$. | [`docs/phase2-validation.md`](docs/phase2-validation.md) |
| **Phase 3** | Mechanism resolution, Figs. 1–8 & operator invariance | Showed Swanson–Radespiel $C_{wk}=1.0$ suppresses buffet completely across all Mach numbers while original BL $C_{wk}=0.25$ (`2L-V` & `1L-SG`) reproduces monotonic onset across $M_\infty \in [0.70, 0.80]$ (**exact $4.8^\circ$ at $M=0.725$**, $3.1^\circ$ vs. $2.9^\circ$ at $0.775$, $2.2^\circ\text{–}2.3^\circ$ settled at $9000\text{ WU}$ vs. $1.6^\circ$ at $0.800$); audited discrete vs. parabolic BL peak chattering and operator invariance. | [`docs/phase3-buffet-reproduction.md`](docs/phase3-buffet-reproduction.md) |
| **Phase 4** | Review hardening, hysteresis, NAL/DLR mechanism, $641\times 129$ grid, BDF2 URANS & archival ablation | Unclipped fine-grid RK5 updates, clean-checkout plot caches & cycle-locked integer-period windowing (`WP1`); $O(1/R_{\text{far}})$ lift bound, $0.1^\circ$-step pseudo-time upward/downward zero hysteresis at $M=0.725$ ($4.7^\circ \leftrightarrow 4.8^\circ$, `WP2.2`), & $9000\text{ WU}$ $M=0.800$ settling (`WP2.1`); Euler-coarse FAS + BL lag/relaxation resolving $4\text{L-W}$ onset and proving post-onset $\overline{C_L}$ rollover is intrinsic to separated $C_{wk}=0.25$ (`WP3`); $641\times 129$ fine-grid invariance ($C_{L,\text{crit}} = 0.663$, $\alpha_{\text{onset}} = 4.5^\circ$, `WP4.1`) & fixed $\alpha$ BDF2 dual-time URANS confirming $4.7^\circ \to 4.8^\circ$ onset and $\bar{f} \approx 0.28\text{–}0.34$ (`WP4.2`; *see also the inner-iteration convergence caveat under [Extension](#extension-hopf-stability-analysis-issue-2-closed) below*); archival-ingredient ablation in C++ & `cod1.f` (`WP5`) showing `c7.inp` closes ~35–40% of `[S2]`, JST dissipation & wall-ghost 4th-diff dominate the remaining gap (not `REAL*4`), and `C_kleb=0.52` stays damped under `C_wk=1.0` while shifting `C_wk=0.25` buffet `0.2°–0.3°` earlier. | [`docs/phase2-validation.md`](docs/phase2-validation.md)<br>[`docs/phase3-buffet-reproduction.md`](docs/phase3-buffet-reproduction.md)<br>[Issue #1](https://github.com/shntnu/singh-2001-shock-buffet-onset/issues/1) |
| **Supplement** | Original NAL archive, Fortran 77 solver & reference runs | Preserves verbatim NAL `ns2d_mg` (`cod1.f`), archived `321×65` NACA 0012 grid (`c7.inp`), Word manuscripts & 20 high-res figure plates; documents all recovered numerical details (`RD-*` & `repo-crosswalk.csv`), including `C_kleb = 0.52`, `C_wk = 1.00` wake smoothing/cap, and `32/16/4` V-cycles; unmodified `cod1.f` reproduces all 13 Figs. 1–7 cases within `0.37%` on $C_L$ at Singh's `~10⁻³` oscillation scale. | [`paper/supplement/README.md`](paper/supplement/README.md)<br>[`paper/supplement/recovered-details.md`](paper/supplement/recovered-details.md) |

---

## Quickstart (Single-Command Reproducibility)

Requires `cmake`, a C++20 compiler (`g++` with OpenMP), [`uv`](https://docs.astral.sh/uv/), `make`, and optionally `gfortran` (for the archived NAL Fortran 77 solver in `paper/supplement/nal-code/`). In Antigravity remote sessions, [`.agents/environment.json`](.agents/environment.json) automatically syncs `uv`, installs `gfortran`, builds both `build/singh_ns` and `build/nal/nsmg`, and stages the default $321 \times 65$ C-grids on VM boot.

Every workflow runs via a **single `make` command** (run `make help` for all options):

```bash
# 1. Build solver(s) & run all 43 reproduction pytest gates (~1.5-3m on 4 vCPUs)
make verify

# 2. Regenerate all 18 PNG figures from tracked data caches (clean-checkout safe, ~20s)
make figures

# 3. Run any single .cfg case or quick M=0.725 buffet onset ramp (auto-builds & stages 321x65 C-grid)
make run-cfg CFG=experiments/phase2_steady/configs/s1_m0725_a35.cfg
make quick-buffet-m0725   # Warm-started 3.5° -> ... -> 4.7° -> 4.8° onset check (~38s -> build/quick_m0725)

# 4. Standalone CFD validation campaigns
make nal-reference        # All 13 verbatim NAL Fortran 77 Figs. 1-7 reference cases (~3.3m)
make steady-baselines     # Phase 2 Martinelli-Jameson + McDevitt + Singh S1-S5 steady anchors (~6.5m)
make buffet-sweeps        # Primary C++20 multi-Mach buffet-onset sweeps M=0.70..0.80 (~25m)

# 5. Launch or check the interactive Marimo scientific explainer & live CFD workbench
make explainer            # Open notebooks/scientific_explainer.py in Marimo edit/inspect mode (or make explainer-app)
make explainer-check      # Run marimo check --strict + programmatic execution across all cells (~12s)

# 6. List open GitHub issues/work and dump thread <N> (OP header/body + all comments) without top-truncation
gh issue list -R shntnu/singh-2001-shock-buffet-onset --state open
mkdir -p build && { gh issue view <N> -R shntnu/singh-2001-shock-buffet-onset; echo ""; gh issue view <N> -R shntnu/singh-2001-shock-buffet-onset --comments; } > build/issue_<N>.md
```

To re-run the exhaustive multi-hour OFAT / mechanism / ablation CFD campaigns from scratch into `build/`:

```bash
# Single-command Make campaign targets (multi-hour total)
make campaign-phase2      # Full Phase 2 validation + 99-run OFAT sensitivity matrix
make campaign-phase3      # Full Phase 3 118-run mechanism audit + multi-Mach + 56-run operator study
make campaign-phase4      # Full Phase 4 WP2-WP5 audits (R_far, hysteresis, 641x129, BDF2 URANS, ablation)
make reproduce-all        # Execute campaign-phase2/3/4 + nal-reference + figures + verify end-to-end

# Equivalent underlying Python runners invoked by the Makefile targets above
cmake -S src -B build && cmake --build build -j4
uv run python experiments/phase2_steady/run_phase2.py --stage all
uv run python experiments/phase3_buffet/run_mechanism_audit.py
uv run python experiments/phase3_buffet/run_phase3_sweeps.py --stage all
uv run python experiments/phase3_buffet/run_wp2_audits.py --stage all
uv run python experiments/phase3_buffet/run_wp3_mechanism.py --stage all
uv run python experiments/phase3_buffet/run_wp4_urans_and_finegrid.py --stage all
OMP_NUM_THREADS=1 uv run python experiments/phase3_buffet/run_wp5_archival_ablation.py --stage all
paper/supplement/nal-code/build.sh && OMP_NUM_THREADS=1 uv run python experiments/nal_reference/run_nal_cases.py --cycles 400 --jobs 4
```

---

## Reproduced Figures Index (`figures/`)

- **Singh (2001) Figures 1–8:**
  - [`figures/fig1_m0725_preonset_steady.png`](figures/fig1_m0725_preonset_steady.png) — Fig. 1: $M_\infty = 0.725$ pre-onset lift histories ($\alpha = 3.5^\circ, 4.5^\circ, 4.7^\circ$) + magnified pre-onset wiggles at $4.7^\circ$.
  - [`figures/fig2_m0725_buffet_onset.png`](figures/fig2_m0725_buffet_onset.png) — Fig. 2: $M_\infty = 0.725$ exact onset bifurcation at $\alpha = 4.8^\circ$ (`2L-V` & `1L-SG`) alongside discrete $j_{\text{peak}}$ BL cell-switching waveform contrast.
  - [`figures/fig3_m0725_postonset_buffet.png`](figures/fig3_m0725_postonset_buffet.png) — Figs. 3a–d: $M_\infty = 0.725$ post-onset $C_L$ and local pressure $p^*$ at $\alpha = 5.0^\circ$ ($x/c=0.524$) & $5.4^\circ$ ($x/c=0.630$), plus cycle-resolved $-C_p/C_f$ and 2D Mach/sonic/separation contours verifying one-sided shock buffet (no Karman TE vortex street).
  - [`figures/fig4_m0775_preonset_steady.png`](figures/fig4_m0775_preonset_steady.png) — Figs. 4a–b: $M_\infty = 0.775, \alpha = 2.5^\circ$ steady $C_L$ and pre-shock $p^*(0.524)$.
  - [`figures/fig5_m0800_preonset_steady.png`](figures/fig5_m0800_preonset_steady.png) — Figs. 5a–b: $M_\infty = 0.800, \alpha = 1.4^\circ$ steady $C_L$ and post-shock $p^*(0.748)$.
  - [`figures/fig6_m0775_buffet_onset.png`](figures/fig6_m0775_buffet_onset.png) — Figs. 6a–d: $M_\infty = 0.775$ onset ($\alpha = 2.9^\circ$ vs. exact $3.1^\circ$) and preprint-recovered post-onset $\alpha = 3.5^\circ$.
  - [`figures/fig7_m0800_buffet_onset.png`](figures/fig7_m0800_buffet_onset.png) — Figs. 7a–e: $M_\infty = 0.800$ histories at $\alpha = 1.6^\circ, 2.0^\circ, 2.2^\circ, 2.3^\circ, 3.0^\circ$ ($9000\text{ WU}$ settled) and upper shock/TE separation-merger diagnostic.
  - [`figures/fig8_buffet_onset_boundary.png`](figures/fig8_buffet_onset_boundary.png) — Fig. 8: Multi-Mach buffet-onset boundary across $M_\infty \in [0.70, 0.80]$ plotted in **both** $(M_\infty, \alpha_{\text{onset}})$ and $(M_\infty, C_{L,\text{onset}})$ against McDevitt & Okuno (1985, `NASA TP-2485` Fig. 25f $Re_c = 10^7$ onset: $4.0^\circ\text{–}4.1^\circ$ at $M_\infty = 0.725$), Bartels (1998, Fig. 23 shaded experimental band: $4.13^\circ\text{–}4.80^\circ$ at $M_\infty = 0.725$ cited on Singh p. 248, plus IBL $k\text{-}\omega$ curves), Girodroux-Lavigne & Le Balleur (1988/1993), Edwards (1993), and Singh (2001).
- **Validation, Diagnostic & Archival Reference Figures:**
  - [`figures/phase2_martinelli_jameson_1988.png`](figures/phase2_martinelli_jameson_1988.png), [`figures/phase2_mcdevitt_okuno_cp.png`](figures/phase2_mcdevitt_okuno_cp.png), [`figures/phase2_singh_s1_s5_steady.png`](figures/phase2_singh_s1_s5_steady.png), [`figures/phase2_ofat_sensitivity.png`](figures/phase2_ofat_sensitivity.png)
  - [`figures/phase3_pilot_m0725.png`](figures/phase3_pilot_m0725.png), [`figures/phase3_operator_and_mechanism_audit.png`](figures/phase3_operator_and_mechanism_audit.png), [`figures/phase4_wp2_wp4_synthesis.png`](figures/phase4_wp2_wp4_synthesis.png), [`figures/phase4_wp5_archival_ablation.png`](figures/phase4_wp5_archival_ablation.png)
  - [`figures/nal_reference_cl_histories.png`](figures/nal_reference_cl_histories.png), [`figures/nal_reference_onset_and_amplitude.png`](figures/nal_reference_onset_and_amplitude.png) — Original NAL Fortran 77 (`cod1.f`) reference runs vs. Singh (2001) Figs. 1–7 and C++ Phase 3 sweeps.

---

## Extension: Hopf Stability Analysis ([Issue #2](https://github.com/shntnu/singh-2001-shock-buffet-onset/issues/2), closed)

**Everything above this section is the Singh (2001) reproduction. This section is follow-on research that is not in the paper.** It lives in its own folders, and its solver options are off by default, so it does not change any reproduction result. Start at [`docs/extension-hopf/`](docs/extension-hopf/README.md).

- **What was built (default-off, guarded by [`tests/test_extension_isolation.py`](tests/test_extension_isolation.py)):** $C^1$-regularized spatial/Baldwin–Lomax operator (`--smooth_c1`, `--smooth_c1_width`), encapsulated BDF2 Selective Frequency Damping + Newton–FGMRES unstable base-flow polisher (`--sfd_chi`, `--sfd_delta`, `--jfnk_iters`), inner-converged (`4L-W × 40` on `321×65`, `5L-W × 30` on `641×129`) linearized BDF2 propagator Arnoldi eigensolver (`--mode stability`) + discrete iteration-map multiplier analyzer (`--mode dm_multipliers` in `src/stability.cpp`), 7-airfoil parametric algebraic C-grid generator (`grids/generate_cgrid.py`), and a zero-`sorry` **Lean 4 formal companion** ([`formal/`](formal/SinghHopfFormal.lean) — Theorems A/B/C machine-checking idealized Jameson RK5 imaginary-axis stability & a $2\times 2$ non-D-stable local $\Delta\tau$ counterexample, SFD Routh–Hurwitz oscillatory stabilization & real-mode impossibility, and conditional Bauer–Fike / backward-error spectral certificates instantiated in `Certificates.lean`).
- **Audited $M_\infty = 0.725$ findings ([final report](docs/extension-hopf/stage2-3-hopf-bifurcation-report.md), [independent audit](docs/extension-hopf/stage2-3-independent-audit.md)):** *(i)* inner-converged oscillatory eigenvalues match equilibrium-seeded BDF2 URANS linear growth rates and frequencies at $4.68^\circ$ (Branch B) and $4.80^\circ$ (Branch C) on $321\times 65$; *(ii)* coexisting steady branches (`A/B/C`, separated by `0.35–0.51` mid-chord cells in $x_s/c$) overlap across $4.62^\circ\text{–}4.78^\circ$ across model-preserving `--smooth_c1_width` `w ∈ {1, 2, 4}` and persist on $641\times 129$ (`F_B/F_C` separated by `0.30` fine cells at $4.46^\circ$, consistent with shock-grid cell locking), so no single grid-independent $\alpha_c$ is defined (computed onset on both grids sits above `NASA TP-2485` Fig. 25f's $4.0^\circ\text{–}4.1^\circ$); *(iii)* freezing $\mu_t$ perturbations (`--lin_bl_mode frozen`) leaves a resolved real ($\omega = 0$) upper-shock/separated-layer divergence ($\sigma \approx +0.99\text{ to }+1.05$) in all 5 tested states; *(iv)* on archived `c7.inp` ($C_{wk}=1.00, C_{\text{kleb}}=0.52$), `1L-SG` and `2L-V` pseudo-time maps contract ($|\mu| < 1$) across $4.50^\circ\text{–}5.40^\circ$ while `cod1.f`'s `32/16/4` 3-level V-cycle amplifies ($|\mu| = 1.33\text{–}1.58$) at $4.50^\circ\text{–}4.80^\circ$ (and contracts at $5.00^\circ$ and $5.40^\circ$). This clean-room multiplier does not explain `cod1.f`'s lift oscillations (next bullet).
- **Post-audit follow-up ([Issue #5](https://github.com/shntnu/singh-2001-shock-buffet-onset/issues/5), [`experiments/hopf_extension/nal_schedule/`](experiments/hopf_extension/nal_schedule/README.md), independently reviewed in PR #6 by session `AGY-f25ad0bb`, which reran six `cod1.f` rows to all printed digits):** *(a)* the clean-room `3L-V` instability at $4.50^\circ$ grows at `1.30` per cycle as predicted but saturates with $\Delta C_L = 3.4\times 10^{-6}$, about `400×` below `cod1.f`; *(b)* in unmodified `cod1.f`, with input-deck changes only, a single-grid run (`LVMX = 1`) settles to $\Delta C_L \le 5\times 10^{-5}$ at all three published onset conditions ($4.8^\circ$, $2.9^\circ$, $1.6^\circ$ at $M_\infty = 0.725, 0.775, 0.800$) with mean $C_L$ unchanged, so the `~10⁻³` oscillations there need the multigrid cycle; *(c)* a schedule-independent oscillation appears only at higher incidence ($5.8^\circ\text{–}6.0^\circ$ at $M_\infty = 0.725$, boundary not determined); *(d)* with the archived schedule, `cod1.f` shows no sharp amplitude change at $4.7^\circ \to 4.8^\circ$ ($\Delta C_L$ plateau `0.002–0.003` over $4.6^\circ\text{–}5.2^\circ$). Single runs per configuration; physical-time stability of these states is not established.
- **Retired scope & figure numbering:** Stage 2.4 ($M_\infty \neq 0.725$) and Stage 3 (multi-airfoil Hopf envelopes) were retired after audit (`33c6a43`, unconverged, do not cite); `figures/extension-hopf/` therefore contains 7 active figures (`hopf_fig1..5, 9, 10`, with `hopf_fig6..8` retired).
- **Caveat for the reproduction (`WP4.2` vs. `WP2.2`):** The reproduction's fixed $\alpha$ `WP4.2` BDF2 URANS runs used `22–30` `2L-V` inner iterations per physical step (`median_inner_log10_drop = -0.024..-0.274`), so their inner-converged oscillation amplitudes remain unrevised, while `WP2.2`'s zero-hysteresis check used `0.1°` pseudo-time continuation steps on the `C⁰` operator (coarser than the sub-`0.1°` `4.62°–4.78°` steady-branch coexistence band; see [report](docs/extension-hopf/stage2-3-hopf-bifurcation-report.md) §§3.1–3.2).

```bash
make hopf-verify          # Extension tests (the eigenvalue modes need LAPACK; the reproduction does not)
make hopf-figures         # Regenerate the 7 active extension figures (hopf_fig1..5, 9, 10)
make hopf-formal          # Check the zero-sorry Lean 4 proofs in formal/ (needs elan / lake)
```

---

## Canonical Reading Order

1. **Singh (2001) Reproduction & Archival Resolution:** `README.md` $\to$ [`paper/singh-2001-shock-buffet-onset.pdf`](paper/singh-2001-shock-buffet-onset.pdf), [`paper/supplement/README.md`](paper/supplement/README.md) ([`recovered-details.md`](paper/supplement/recovered-details.md)) & [`docs/repro-targets.md`](docs/repro-targets.md) $\to$ [`docs/solver-spec.md`](docs/solver-spec.md) $\to$ [`docs/phase1-verification.md`](docs/phase1-verification.md) $\to$ [`docs/phase2-validation.md`](docs/phase2-validation.md) $\to$ [`docs/phase3-buffet-reproduction.md`](docs/phase3-buffet-reproduction.md) $\to$ open GitHub Issues (`gh issue list -R shntnu/singh-2001-shock-buffet-onset --state open`).
2. **Optional Separate Follow-On Extension (not part of Singh 2001):** [`docs/extension-hopf/README.md`](docs/extension-hopf/README.md) $\to$ [`docs/extension-hopf/stage2-3-hopf-bifurcation-report.md`](docs/extension-hopf/stage2-3-hopf-bifurcation-report.md) & [`docs/extension-hopf/stage2-3-independent-audit.md`](docs/extension-hopf/stage2-3-independent-audit.md).

---

## Repository Layout

```text
.
├── .agents/environment.json    # Cloud VM auto-bootstrap (uv sync, gfortran, solvers & C-grids)
├── AGENTS.md                   # Scientific & verification discipline rules
├── Makefile                    # Single-command build, verify, figures, run-cfg & campaign targets
├── README.md                   # Project overview, synthesis scorecard, quickstart & figure index
├── matplotlibrc                # Pinned DejaVu Sans font for deterministic figure regeneration
├── pyproject.toml              # Python dependencies & pytest configuration (managed via uv)
├── uv.lock                     # Locked Python dependency versions
├── paper/                      # Singh (2001) Acta Mechanica PDF & archival supplement/
│   └── supplement/             # Verbatim NAL Fortran 77 solver, manuscripts, 20 figure plates, RD-* catalog & crosswalk
├── docs/
│   ├── papers-needed.txt       # Retrieved primary literature & archival provenance inventory
│   ├── repro-targets.md        # Equations, figure-by-figure targets & experimental tables
│   ├── solver-spec.md          # Mathematical & numerical solver specification
│   ├── phase1-verification.md  # Grid & solver fundamental verification report
│   ├── phase2-validation.md    # Steady validation, cross-checks & OFAT / R_far report
│   ├── phase3-buffet-reproduction.md # Mechanism resolution, Figs. 1-8, WP2-WP5 & URANS report
│   └── extension-hopf/         # [EXTENSION] Hopf report, independent audit & design record
├── grids/                      # 321x65 & 641x129 algebraic C-grid generator & inspection tools
├── src/                        # From-scratch C++20 2D compressible RANS/URANS + BL + FAS MG solver
├── experiments/
│   ├── nal_reference/          # Original NAL Fortran 77 reference runner & compact CSVs (13 cases)
│   ├── phase2_steady/          # Steady validation, OFAT & compact R_far bound CSVs
│   ├── phase3_buffet/          # Phase 3 & WP2-WP5 runners, .cfg files, plot caches & summary CSVs
│   └── hopf_extension/         # [EXTENSION] Hopf runners & compact CSV/JSON/NPZ data
├── figures/                    # Plotting scripts & 18 verified PNG figures (Figs. 1-8 + synthesis & archival plots)
│   └── extension-hopf/         # [EXTENSION] Hopf plotting scripts & 7 active PNG figures (hopf_fig1..5, 9, 10)
├── formal/                     # [EXTENSION] Zero-sorry Lean 4 formal companion (Theorems A/B/C & certificates)
├── notebooks/                  # Single-file programmatic Marimo scientific explainer & live CFD workbench
└── tests/                      # 43 reproduction tests (Phases 1-4, archival supplement & extension-isolation guard)
    └── extension_hopf/         # [EXTENSION] 15 Hopf tests
```
