# Post-Audit Provisional Status (`research/hopf-bifurcation`)

**Session:** `AGY-6afe9f10` · **Date:** 2026-12-31 · **Tracking Issue:** [GitHub Issue #2](https://github.com/shntnu/singh-2001-shock-buffet-onset/issues/2)

> **PROVISIONAL STATUS:** All post-audit files committed here are **provisional** working artifacts pushed per the 2026-12-31 `16:09Z` coordination plan on Issue #2 while the `M_∞ = 0.725` grid (`641 × 129`) and `--smooth_c1_width ∈ {1.0, 2.0, 4.0, 8.0}` branch-multiplicity study is executed. Stage 2.4 (`multi_mach`), Stage 3 (`naca0012_envelope`, `thickness_series`, `biconvex`, `rae2822`), further edits to [`formal/SinghHopfFormal/Certificates.lean`](../formal/SinghHopfFormal/Certificates.lean), and the final Stage 2–3 report rewrite are **held** until the `M_∞ = 0.725` multiplicity results are posted and reviewed.

## 1. Datasets Regenerated with `CONVERGED_INNER` (`4L-W × 40`, Provisional)

| Dataset | Protocol & Gates | Caveats & Flags (`16:09Z` items 5–9) |
| :--- | :--- | :--- |
| [`naca0012_m0725_hopf_curve.csv`](../experiments/hopf_extension/naca0012_m0725_hopf_curve.csv), [`naca0012_m0725_certificates.json`](../experiments/hopf_extension/naca0012_m0725_certificates.json) | `321×65`, `M_∞ = 0.725, Re_c = 10⁷`, `C_wk = 0.25, C_kleb = 0.30`; `4L-W × 40` (`δt* = 0.14, K = 6, m = 18`); base `‖F‖_L2 ≤ 3.84e-6`; gate `η_P ≤ 5e-2` **and** exact-`J` RQ within `10%`; backward-continuation branch check on `[4.66°, 4.68°]` (`B`). | Rows using the less-converged `2L-V × 80` fallback (`4.76° C` full, `4.80° C` frozen, `4.90° C` frozen) carry `fallback_used = 1`. On `frozen` (`δμ_t = 0`), `resolved = 0` means **no oscillatory mode was resolved by `m = 18`**, while a real (`ω = 0`) unstable mode (`real_prop_sigma ≈ +0.99..+1.05`) is resolved on all 5 states. |
| [`two_regime_c7_hopf_vs_dm.csv`](../experiments/hopf_extension/two_regime_c7_hopf_vs_dm.csv) | Verbatim archived NAL `c7.inp` (`321×65`), `M_∞ = 0.725`; `4L-W × 40` + `1L-SG`, `2L-V`, `3L-V 32/16/4` discrete-map multipliers (`--mode dm_multipliers`). | `5.00°` (archival) and `4.68°` (physical) carry `fallback_used = 1`. Archival `resolved = 0` means no mode passed the `m = 18` gate (does not by itself prove full-spectrum Hurwitz stability). Physical `4.80°` (`σ_P = +0.0122, σ_RQ = +0.0194`) is **marginal** relative to the `±0.01` method accuracy and lies across a branch jump from `4.60°` (`C7_B1_jump`), so no crossing is interpolated. Archival `|μ(3L-V)|` at `4.50°` changed from `1.2451` to `1.3285` because the pre-audit `4.50°` base flow was unpolished (`‖F‖ = 1.59e-3`, `C_L = 0.67673`) whereas the post-audit base flow is Newton-polished (`‖F‖ = 7.18e-7`, `C_L = 0.67652`); at `4.80°` (`‖F‖ < 1e-6` in both), all three `|μ(DM)|` schedules match to 4–6 digits. |
| [`stuart_landau_urans_m0725.csv`](../experiments/hopf_extension/stuart_landau_urans_m0725.csv), [`stuart_landau_fit_m0725.json`](../experiments/hopf_extension/stuart_landau_fit_m0725.json) | Equilibrium-seeded `4L-W × 40` BDF2 URANS (`δt* = 0.14`) at `4.66° B` (`t* = 35`), `4.70° A` (`t* = 35`), and `4.68° B` (`t* = 119`), combined with `audit_m0725_urans_*`'s `4.80° C` (`δt* = 0.10, t* = 130`). | `4.66° B` (`ΔC_L = 7.2e-7`) and `4.70° A` (`ΔC_L = 5.3e-7`) remain damped at equilibrium; `4.68° B` grows exponentially from equilibrium at `σ_fit = +0.0597, ω_fit = 0.6932` (matching `λ(J) = +0.0637 ± 0.6938i` to `0.08%` in `ω`). `stuart_landau_valid = false`. |

## 2. Datasets Held Unchanged (Unconverged First-Pass Settings — Do Not Cite)

Per the `16:09Z` plan on Issue #2, the following files have **not** yet been regenerated with `CONVERGED_INNER` and remain at their pre-audit `33c6a43` values:
- `experiments/hopf_extension/naca0012_multi_mach_anchors.csv`
- `experiments/hopf_extension/naca0012_mach_alpha_scans.csv` & `naca0012_mach_alpha_envelope.csv`
- `experiments/hopf_extension/thickness_series_scans.csv` & `thickness_series_hopf.csv`
- `experiments/hopf_extension/biconvex_hopf_and_hysteresis.csv`
- `experiments/hopf_extension/rae2822_steady_and_hopf.csv`
