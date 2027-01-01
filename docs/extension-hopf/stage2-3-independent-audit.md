# Independent Audit of the Stage 2–3 Hopf Extension (Issue #2)

> **Status note (2027-01-01):** This document is preserved as the historical audit record of commit `33c6a43`. Section 8 ("Open items, in order of leverage") is superseded by the `2027-01-01T02:26Z` closing checklist (`CLAUDE-43005f7e`) on [GitHub Issue #2](https://github.com/shntnu/singh-2001-shock-buffet-onset/issues/2) and the rewritten final report in [`stage2-3-hopf-bifurcation-report.md`](stage2-3-hopf-bifurcation-report.md).

**Session:** `CLAUDE-39175c0a` · **Branch:** `research/hopf-bifurcation` · **Audited commit:** `33c6a43` · **Date:** 2026-12-31
**Audited document:** [`stage2-3-hopf-bifurcation-report.md`](stage2-3-hopf-bifurcation-report.md) · **Tracking issue:** [GitHub Issue #2](https://github.com/shntnu/singh-2001-shock-buffet-onset/issues/2)

This document records an adversarial re-verification of the Stage 2, 2.5 and 3 results: what was re-run, what holds, what does not, and what was changed on the branch. Finding tags (`C1`…, `L1`…) match the comments on Issue #2. Nothing here introduces a tuning constant; every solver flag is one the Stage 2 campaign already used, with iteration counts raised.

Reproduce everything in this document with

```bash
make build
make campaign-hopf-audit      # ~3 h on 2 cores; heavy output in build/audit_runs/
make hopf-figures && make verify
```

## 1. Summary

| Stage 2–3 claim | Status after audit |
| :--- | :--- |
| Linearized BDF2 propagator eigenvalues are eigenvalues of the physical Jacobian `J` | **Not at the committed setting.** The eigen-solver runs a fixed number of inner dual-time cycles per step; at 10 two-level cycles the eigenvalue is 35–40% off. Converged at 40 four-level W-cycles (§2). |
| Isolated transversal Hopf crossing at `α_c = 4.7817°`, `dσ/dα = +9.39 deg⁻¹`, `ω_c = 0.6765` on `321×65` | **Not supported.** The two bracket states (4.76°, 4.80°) lie on different coexisting steady branches. With converged settings, onset on this grid is a band `4.62° ≲ α ≲ 4.78°` in which stable and unstable steady states coexist; one same-branch crossing is resolved at `α_c ≈ 4.667°`, `ω_c ≈ 0.68` (§3). |
| Post-onset growth at `α = 4.80°` (`σ ≈ +0.16…0.17`, `ω ≈ 0.67`) | **Confirmed** three ways: inner-converged propagator `+0.152 ± 0.669i` (`δt* = 0.14`), `+0.159 ± 0.667i` (`δt* = 0.07`), exact-`J` Rayleigh quotient `+0.161 ± 0.667i`, and a time-accurate run from the equilibrium, `+0.154 ± 0.674i` (§2, §4). The tracked row is not reproduced by the committed script (which gives `+0.098 ± 0.416i`). |
| Supercritical Stuart–Landau onset, `α_c,SL = 4.7623°`, "within 0.019°" of the linear value | **Not supported.** The URANS runs are α-steps from the 4.70° state, 2–4 irregular cycles long; the fit's own `ω_c = 0.258` is 2.6× below the linear frequency. A converged run from the equilibrium leaves the linear regime into excursions of `ΔC_L ≈ 0.45` that have not become periodic by `t* = 130` (§4). |
| Frozen-`μ_t` linearization is stable ("stabilization proof") | **Unverified and incomplete as stated.** The tracked frozen rows contain real eigenvalues `σ = +0.28…+1.15` (`ω = 0`) that the report omits; all frozen runs used the unconverged inner setting. Not re-run here. |
| `641×129`: `α_c = 4.4776°`, `ω_c = 0.3175` | **Provisional.** Base residuals `2e-3–4e-3`, `η_P` 5–22%, three-level ×11 inner cycles; the crossing interpolates two different Ritz values. Not re-run. |
| `c7.inp` two-regime result | **Provisional.** Discrete-map multipliers `\|μ(DM)\|` do not depend on the propagator and stand as computed; the physical-`J` rows were computed with the unconverged inner setting and switch mode between angles. Not re-run. |
| NACA 0012 Mach–α envelope, closed tongue at `M_tip ≈ 0.793–0.796`, thickness series, biconvex and RAE 2822 crossings | **Provisional** for every eigenvalue-derived number, for the same reasons; the high-Mach closure additionally conflicts with the experiment and with `main`'s own `M = 0.80` onset (§5, `L3`). |
| Lean companion: zero `sorry`/`admit`/`axiom`, builds | **Confirmed.** One certificate was instantiated on a premise the data contradict and has been removed; scope clarified; certificates on the converged data added (§6). |
| Literature comparisons | Several numbers were wrong or unverifiable; corrected against the primary `TP-2485` PDF (§5). |

## 2. `C1`/`C2` — the eigenvalue depends on the inner-iteration count

`apply_bdf2_propagator` (`src/stability.cpp`) forms `P v` by central differencing two *nonlinear* dual-time BDF2 trajectories, each physical step relaxed by a **fixed** number of multigrid cycles (`--prec_cycles`) with no convergence test. The Stage 1 plan specified an FGMRES-solved resolvent `(I − δt J)^{-K}`; that is not what was built. With too few inner cycles the map is a blend of physical time stepping and pseudo-time relaxation, and its eigenvalues are not `exp(τ λ(J))`.

`M_∞ = 0.725`, `α = 4.80°`, `321×65`, base flow `C_L = 0.64264`, `‖F(W*)‖ = 9.2e-8` ([`audit_m0725_inner_convergence.csv`](../../experiments/hopf_extension/audit_m0725_inner_convergence.csv)):

| Inner iteration per step | `δt*` × K | Krylov m | Propagator `λ` | Arnoldi residual | Exact-`J` Rayleigh quotient | `‖Jv − λv‖` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| 2-level V × 10 (Stage 2 setting) | 0.14 × 6 | 18 | `+0.0980 ± 0.4158i` | 8.2e-3 | `+0.113 ± 0.489i` | 4.2 |
| 2-level V × 10 | 0.14 × 6 | 36 | `+0.0981 ± 0.4159i` | 3.8e-5 | `+0.114 ± 0.488i` | 4.0 |
| 2-level V × 10 | 0.14 × 6 | 60 | `+0.0981 ± 0.4159i` | 4.1e-7 | `+0.114 ± 0.488i` | 4.0 |
| 2-level V × 10 | 0.07 × 12 | 18 | `+0.1323 ± 0.5365i` | 2.9e-3 | `+0.142 ± 0.575i` | 3.6 |
| 2-level V × 30 | 0.14 × 6 | 18 | `+0.1471 ± 0.5950i` | 1.6e-3 | `+0.160 ± 0.620i` | 2.7 |
| 2-level V × 80 | 0.14 × 6 | 18 | `+0.1576 ± 0.6611i` | 1.2e-3 | `+0.170 ± 0.669i` | 1.2 |
| 2-level V × 160 | 0.14 × 6 | 14 | `+0.1552 ± 0.6694i` | 5.3e-3 | `+0.166 ± 0.672i` | 0.57 |
| 4-level W × 30 | 0.14 × 6 | 14 | `+0.1529 ± 0.6673i` | 5.6e-3 | `+0.162 ± 0.666i` | 0.16 |
| 4-level W × 60 | 0.14 × 6 | 14 | `+0.1524 ± 0.6688i` | 5.4e-3 | `+0.161 ± 0.667i` | 0.08 |
| 4-level W × 30 | 0.07 × 12 | 14 | `+0.1594 ± 0.6666i` | 6.1e-3 | `+0.162 ± 0.667i` | 0.11 |
| **4-level W × 40 (now used)** | 0.14 × 6 | 18 | `+0.1521 ± 0.6687i` | 1.1e-3 | `+0.161 ± 0.667i` | 0.13 |
| 4-level W × 40 | 0.14 × 6 | 36 | `+0.1521 ± 0.6687i` | 6.8e-7 | `+0.161 ± 0.667i` | 0.13 |

Reading the table:

- **Krylov convergence is not the issue.** At the original setting the Arnoldi residual falls to 4e-7 on an eigenvalue that is 36% low in `σ` and 38% low in `ω`.
- **Inner convergence is.** 30 vs 60 four-level W-cycles agree to 0.3% in `σ` and 0.2% in `ω`; 160 two-level cycles agree with them to 2%. Four-level W × 40 is adopted (`CONVERGED_INNER` in `run_stage2_hopf_naca0012.py`), about 6× the original cost.
- **The continuous residual is the diagnostic that was being ignored.** `‖Jv − λv‖` drops from 4.2 to 0.08 as the inner iteration converges, and the exact-`J` Rayleigh quotient then agrees with the propagator value. The Stage 2 tables quoted Rayleigh-quotient `σ, ω` next to the *propagator* residual while the continuous residual was O(1–10).
- **Time-step error** of the BDF2 propagator at `δt* = 0.14` is 4% in `σ` and 0.1% in `ω` (Richardson estimate `σ ≈ 0.161`, equal to the Rayleigh quotient).

The tracked `α = 4.80°` row (`+0.160 ± 0.663i` propagator, `+0.172 ± 0.673i` Rayleigh) is close to the converged value but cannot be produced by the committed script, which yields the first row of the table.

An exact-`J` real shift-invert mode (`--prop_mode resolvent`) was added to test the originally specified design. With the existing dual-time multigrid preconditioner its FGMRES solves stall (relative residual 0.95 at shift `s = 1`, 2e-3 after 30 × 20 cycles at `s = 1/0.14`), so it is kept only as a diagnostic that reports its worst linear residual in `certificate.json`; no result here uses it.

## 3. `C3`/`C4` — coexisting steady states; onset is a band on this grid

Continuation was run three ways from independently converged states: the Stage 2 protocol (pseudo-time to 4.70°, physical-time SFD + Newton above), physical-time SFD stepping *down* from 4.73°, and pseudo-time stepping *up* from 4.70°. All converged states have `‖F‖ ≤ 4e-6`, most `≤ 1e-8`. The leading low-frequency mode was then computed on each with the converged inner setting and accepted only if (i) its Arnoldi residual is `≤ 5e-2` and (ii) the exact-`J` Rayleigh quotient on the same vector agrees with the propagator eigenvalue to 10%. States failing the gate are reported as unresolved, never filled with a number ([`audit_m0725_branch_tracking.csv`](../../experiments/hopf_extension/audit_m0725_branch_tracking.csv)).

| Branch | `α` (deg) | Chain | `C_L` | `‖F‖` | `x_s/c` | Propagator `σ` | `ω` | `η_P` | Rayleigh quotient | `‖Jv − λv‖` |
| :---: | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| A | 4.50 | `lower_down` | 0.66043 | 6.2e-9 | 0.4435 | unresolved, damped (est. `−0.25`, `0.49`; `η_P` 0.20) | | | | |
| A | 4.58 | `lower_down` | 0.66681 | 6.2e-9 | 0.4432 | unresolved, damped (est. `−0.23`, `0.50`; `η_P` 0.19) | | | | |
| A | 4.70 | `baseflows` | 0.67326 | 4.2e-6 | 0.4413 | `−0.0620` | 0.3313 | 2.2e-2 | `−0.060 ± 0.336i` | 0.05 |
| A | 4.72 | `upper_up` | 0.67398 | 1.0e-7 | 0.4411 | unresolved, damped (est. `−0.17`, `0.46`; `η_P` 0.10) | | | | |
| B | 4.62 | `lower_down` | 0.65682 | 6.6e-9 | 0.4360 | `+0.0014` | 0.5741 | 9.3e-3 | `+0.008 ± 0.575i` | 0.07 |
| B | 4.66 | `lower_down` | 0.65829 | 6.5e-9 | 0.4347 | `−0.0381` | 0.6775 | 1.3e-2 | `−0.030 ± 0.681i` | 0.05 |
| B | 4.68 | `b_up` | 0.65897 | 9.4e-9 | 0.4342 | `+0.0637` | 0.6937 | 3.2e-3 | `+0.073 ± 0.695i` | 0.04 |
| B | 4.70 | `lower_down` | 0.65952 | 8.7e-9 | 0.4339 | `+0.0937` | 0.6935 | 2.1e-3 | `+0.103 ± 0.694i` | 0.10 |
| B | 4.76 | `upper_up` | 0.66148 | 9.8e-7 | 0.4331 | unresolved, damped (est. `−0.22`, `0.62`; `η_P` 0.15) | | | | |
| B | 4.78 | `upper_up` | 0.66248 | 6.5e-7 | 0.4330 | unresolved, damped (est. `−0.23`, `0.63`; `η_P` 0.15) | | | | |
| C | 4.73 | `baseflows` | 0.64723 | 5.5e-7 | 0.4248 | `+0.1481` | 0.5725 | 1.3e-3 | `+0.154 ± 0.571i` | 0.10 |
| C | 4.76 | `baseflows` | 0.64224 | 1.9e-7 | 0.4224 | unresolved: inner iteration diverges on this state (4-level W × 40 and 2-level V × 80) | | | | |
| C | 4.80 | `baseflows` | 0.64263 | 9.2e-8 | 0.4217 | `+0.1521` | 0.6687 | 1.1e-3 | `+0.161 ± 0.667i` | 0.13 |
| C | 4.90 | `baseflows` | 0.64585 | 1.1e-8 | 0.4210 | `+0.2100` | 0.4991 | 5.9e-4 | `+0.215 ± 0.496i` | 0.04 |

Branch labels are bookkeeping by lift level (the three groups are separated by `ΔC_L ≈ 0.014` and `0.019` and by one streamwise cell, `Δx_s/c ≈ 0.008–0.011`, in sonic-line shock position). Three further states did not converge (`‖F‖ > 1e-5`) and are listed in the CSV only as such.

What this establishes on `321×65` with the `--smooth_c1` operator:

1. **Steady solutions are not unique near onset.** At `α = 4.70°` states A (`C_L = 0.6733`) and B (`0.6595`) both exist to `‖F‖ < 5e-6`; at `4.76°` B (`0.6615`) and C (`0.6422`). The Stage 2 chain itself jumps A → B → C between 4.73°, 4.76° and 4.80°, which is why its `σ(α)` was non-monotonic.
2. **The Stage 2 "crossing" joins two branches.** `σ(4.76°) = −0.203` is the damped B state; `σ(4.80°) = +0.172` is the unstable C state. The secant `dσ/dα = +9.39 deg⁻¹` and the interpolated `α_c = 4.7817°`, `C_{L,c} = 0.6513`, `ω_c = 0.6765` are not properties of any single solution branch.
3. **Stable and unstable steady states coexist for `4.62° ≲ α ≲ 4.78°`.** The lowest-α state with a resolved non-negative growth rate is B at 4.62° (`σ = +0.001 ± 0.007`, i.e. neutral within the method's accuracy); the highest-α state with no unstable Ritz value is B at 4.78°. Every converged, resolved state at `α ≥ 4.80°` is unstable with `σ ≥ +0.15`.
4. **One same-branch, same-mode crossing is resolved:** on branch B, `σ = −0.038 → +0.064 → +0.094` at `4.66° → 4.68° → 4.70°` with `ω = 0.678 → 0.694 → 0.694`, giving `α_c ≈ 4.667°`, `ω_c ≈ 0.68` (`St_c = 0.109`), `C_{L,c} ≈ 0.6585`, local slope `dσ/dα ≈ +5 deg⁻¹` falling to `+1.5 deg⁻¹`. Three points on a 0.04° span support the sign change and its direction; they do not support a slope to two digits.
5. **`σ(α)` and `ω(α)` are not smooth along a lift branch.** B at 4.62° carries a marginal `ω = 0.57` mode while 4.66° carries a damped `ω = 0.68` mode, and the B states at 4.76–4.78° are damped again; on C the frequency goes `0.57, 0.67, 0.50`. The base flow varies smoothly in `C_L` while its Jacobian does not, consistent with the smoothed switches in the wall-normal Baldwin–Lomax ray search being narrower than the α steps. A statement of the form "isolated transversal crossing at `α_c` to 10⁻⁴ deg" is therefore not available for this discretisation. The accuracy of an accepted `σ` is about ±0.01 (difference between propagator and Rayleigh-quotient values).

These results are consistent with the `main`-branch physical URANS bracket `(4.70°, 4.80°)`: an α-step up from the A state lands beyond the end of A (between 4.72° and 4.74°) on states that are unstable.

![Audit: inner-iteration convergence, coexisting branches, per-branch growth rates and time-domain check](../../figures/extension-hopf/hopf_fig9_audit_convergence_and_branches.png)

## 4. `C6` — time-domain check from the equilibrium

A BDF2 run (`δt* = 0.10`, 40 four-level W-cycles per step, median inner residual drop 10^−1.1 per step) was started **from the converged `α = 4.80°` equilibrium with no α step** ([`audit_m0725_urans_fit.json`](../../experiments/hopf_extension/audit_m0725_urans_fit.json), [`audit_m0725_urans_timeseries.csv`](../../experiments/hopf_extension/audit_m0725_urans_timeseries.csv)):

- **Linear phase.** Over `t* ∈ [14.4, 56.9]`, while `|C_L − C_L(0)|` grows from 3e-6 to 1.5e-3, a least-squares fit of `e^{σt}(a cos ωt + b sin ωt) + c` gives **`σ = +0.154`, `ω = 0.674`** (relative RMS misfit 3.8%), against the eigenvalue `+0.152…0.161 ± 0.667…0.669i`. The eigen-solver with converged inner iterations and the time integrator agree to about 1% in `ω` and within the `δt*` spread in `σ`.
- **Nonlinear phase.** After `t* ≈ 80` the response departs strongly from the equilibrium: lift excursions of `0.15, 0.29, 0.13, 0.44` in successive 10-unit windows, minimum `C_L = 0.22`, with a slow time scale of 20–25 chord passages (`ω ≈ 0.28`). It has not become periodic by `t* = 130`, so no limit-cycle amplitude or frequency is claimed.

Consequences for Stage 2 Gate 5 and for the `main`-branch `WP4.2` benchmark:

- The Stuart–Landau fit used runs that restart from the *4.70° state* (`C_L(0) = 0.6732` in all six series), i.e. finite α-steps, over 2–4 irregular cycles. Amplitude jumps from 1.8e-8 at 4.70° to 0.061 at 4.76°, `|ΔC_L/2|²` vs α is convex (`R² = 0.92` on five points), and the fit's extrapolated `ω_c = 0.258` was not compared with the linear `ω_c`. The data do not test supercriticality.
- The low URANS frequency (`0.28–0.34`) is a property of the large-amplitude response, **not** the frequency of the linear instability (`0.5–0.7`); the two differ by more than a factor of two on the same grid. The Stage 2 report compared the URANS value with the fine-grid "`ω_c = 0.3175`" and called it agreement; that fine-grid value is itself an interpolation between unresolved Ritz values.
- Amplitudes depend on inner convergence: 16 cycles/step gave `ΔC_L = 0.072` at 4.80°, `WP4.2`'s 30 cycles (median inner drop 10^−0.12) gave 0.159, and the converged run reaches 0.44 and is still growing. `WP4.2` lives on frozen `main` and is not modified; its amplitudes and its "zero-hysteresis" conclusion should be re-examined with converged inner iterations before they are cited as a physical benchmark.

## 5. Literature check

The project Drive `references/` folder contains eleven PDFs: `TP-2485` (McDevitt & Okuno 1985), Bartels `NASA TP-1998-206908`, Martinelli 1986 and Martinelli & Jameson 1988, Swanson & Turkel 1987, Swanson & Radespiel 1991, Radespiel et al. 1990, Thomas & Salas 1986, Edwards 1993, Kenway 2017, Apetrei 2019. **Crouch et al. (2007, 2009), McDevitt, Levy & Deiwert (1976), Cook et al. `AGARD-AR-138` and Åkervik et al. (2006) are not in the folder**, so numbers attributed to them could not be checked against project copies. Crouch et al. (2009) and the circular-arc frequency convention were checked against public copies; the rest is marked unverified.

| Tag | Statement on the branch | Primary source | Action |
| :--- | :--- | :--- | :--- |
| `L1` | `TP-2485` onset `5.1° (0.70), 4.1–4.8° (0.725), 3.4° (0.75), 2.3–3.1° (0.775), 1.2–2.3° (0.80)`; BL onset "squarely inside" the 0.725 band | Fig. 25(f), `Re_c = 10⁷`: `α_B ≈ 4.0–4.1° (0.725), 3.3–3.6° (0.75), 2.2–2.4° (0.775), 0.6–1.2° (0.80)`, reaching 0° near `M ≈ 0.815`; no data at 0.70; no discernible hysteresis. Same values as `docs/repro-targets.md` on `main`. | Corrected in the Stage 1 plan and in `hopf_fig6`. Computed onset (band 4.62–4.78°) is about **0.6–0.7° above** the experiment at `M = 0.725`. |
| `L2` | `f̄ = 2πfc/U∞ ∈ [0.44, 0.55]`; "slotted tunnel walls" | Table 4: `0.55 (M 0.72, α 6°), 0.47 (0.75, 4°), 0.44 (0.77, 4°), 0.38 (0.80, 4°)`, measured inside the buffet region; solid, streamline-contoured walls. | Corrected; the 0.38 point is now plotted. Linear onset frequencies (0.5–0.7) and in-buffet experimental frequencies are different quantities and are no longer described as agreeing. |
| `L3` | Hopf tongue closes at `M_tip ≈ 0.793–0.796`; stable at `M = 0.80` | Experiment shows buffet at `M = 0.80` from `α ≈ 0.6–1.2°`; `main`'s own pseudo-time sweep oscillates from `α = 2.3°` at `M = 0.80` (`buffet_onset_boundary.csv`). | Claim marked provisional: it rests on scan points with `η_P` 0.05–0.30 at the unconverged inner setting. |
| `L4` | 18% circular arc: `M_c = 0.7563` "matches" McDevitt et al. | Reported reduced frequency 0.49 is defined on the half chord (`2πf(c/2)/U∞`), i.e. `ω ≈ 0.98` in this repo's convention; linear `ω = 0.74` is 25% lower. | Noted; eigenvalue provisional. |
| `L5` | Crouch et al.: `α_c ∈ (4.1°, 4.2°)` at 0.72, `3.03–3.15°` at 0.76, `(1.9°, 2.1°)` at 0.80, `ω_c = 0.28`, frozen-`ν̃` result on p. 936 | Crouch et al. (2009) text: `α_c ≈ 3.02°` at `M = 0.76` (`N_SC = 80`), stable beyond `M ≈ 0.804`; no tabulated values at 0.72 or 0.80 and no numerical onset frequency. | Figure marker moved to `3.02°` and cited to the 2009 paper; `ω_c = 0.28` and the 2007 statements labelled unverified. |
| `L6` | `hopf_fig8` plots twelve "Cook et al. (1979) AGARD Case 6 exp." points | Not in Drive. The points are rounded values at round stations, not tabulated tap data. Case 6/9 were run at uncorrected `M = 0.725/0.730` with corrected incidence; the commonly used corrected pairs also shift Mach. | Relabelled as approximate, unverified anchors; replace with the tabulated data before publication. |
| `L7` | `hopf_fig6` shades a "McDevitt & Okuno exp. zone" with an upper edge `7.6°…3.5°` and a point at `M = 0.70` | `TP-2485` gives an onset boundary only. | Removed; onset ranges from Fig. 25(f) plotted instead. |

Reduced-frequency convention used throughout the repo and this document: `ω = 2πfc/U∞` (= `TP-2485`'s `f̄`); `k = ωc/(2U∞)` half-chord values from the circular-arc literature must be doubled before comparison.

## 6. Lean companion

`lake build` succeeds and the sources contain no `sorry`, `admit` or `axiom`; `#print axioms` on the headline theorems lists only `propext`, `Classical.choice`, `Quot.sound`. The rationals in `Certificates.lean` match `naca0012_m0725_certificates.json`. Findings and changes:

- **`C9`.** `make hopf-formal` and the pytest gate ran `lake build` without `lake exe cache get`; on a clean checkout that compiles Mathlib from source. Both now fetch the cache first.
- **`C10`.** `m0725_a476_certified_stable_81920` took the propagator's Arnoldi residual `η_P(4.76°) = 0.0709` as a bound on the continuous residual `‖Jv − λv‖`, which was measured as 1.52. The implication was valid, its premise false for the data it was instantiated on. Removed, with the reason recorded in the file.
- **`C11`.** The `ℂ⁸¹⁹²⁰` theorems are conditional on an assumed diagonalisation with `κ(X) ≤ 590` or `1490` and an assumed residual bound; they do not certify the CFD operator. `m0725_hopf_crossing_ivt` assumes a continuous branch through the 4.76° and 4.80° values, which §3 shows are on different branches. A "Scope" section now says so in the file; the report's wording ("machine-certifying the crossing") is corrected.
- **`C12`.** Seven theorem names cited in the Stage 2–3 report did not exist (`preconditioned_zero_residual_iff`, `pRK5_imag_axis_normSq`, `over_cfl_counterexample`, `sfd_equilibrium_iff`, `sfd_cannot_stabilize_real_unstable`, `backward_error_exact_eigenpair`, `resolvent_norm_lower_bound`). Replaced by the actual names.
- **`C13`.** Theorem A's `pRK5` is the plain five-stage polynomial with the solver's stage weights `[1/4, 1/6, 3/8, 1/2, 1]`. The C++ smoother additionally blends dissipation between stages (`rk_beta`, `rk_gamma`), applies implicit residual smoothing and runs inside multigrid. The theorem is correct for the scheme it states and is an idealisation of the solver's iteration; this is now stated.
- **New.** `audit_m0725_a480_ritz_value_outside_unit_disk`, `audit_m0725_a480_certified_propagator_unstable_81920` (admissible `κ(X) ≤ 10⁵`, from the inner-converged run with Arnoldi residual 6.8e-7) and `audit_m0725_a480_sfd_stabilizes`, instantiated on [`audit_m0725_certificates.json`](../../experiments/hopf_extension/audit_m0725_certificates.json); a test checks the rationals agree.

## 7. Changes made on the branch

| Area | Change |
| :--- | :--- |
| `src/stability.cpp`, `src/config.*` | `certificate.json` now records `prop_mode`, Krylov size, `δt*`, K, inner cycles and FGMRES settings. New diagnostic `--prop_mode resolvent` (off by default; default path unchanged). |
| `experiments/hopf_extension/run_stage2_hopf_naca0012.py` | `CONVERGED_INNER` (4-level W × 40) at all `321×65` stability call sites; `osc_resolved` and `osc_placeholder` flags; a loud warning instead of a silent `σ = −0.25` substitution; `interpolate_hopf_crossing` refuses a bracket with an unresolved end. |
| `experiments/hopf_extension/run_stage3_envelope_and_airfoils.py` | Docstring notice that its eigenvalue outputs are provisional (settings unchanged; not re-run). |
| `experiments/hopf_extension/run_audit_m0725_branches.py` + `audit_m0725_*.csv/json` | The audit campaign and its compact results. |
| `figures/extension-hopf/plot_hopf_extension.py`, `figures/extension-hopf/plot_hopf_audit.py` | `TP-2485` overlays corrected, Crouch marker corrected, unverified anchors relabelled; new `hopf_fig9`. |
| `formal/SinghHopfFormal/Certificates.lean` | §6. |
| `Makefile`, `tests/` | `lake exe cache get`; `campaign-hopf-audit`; audit figure in `figures`/`hopf-figures`; `tests/extension_hopf/test_hopf_audit.py` (5 tests). |
| `docs/` | This document; status banner and corrected theorem names in the Stage 2–3 report; `TP-2485` row and status note in the Stage 1 plan. |

**Not changed:** the tracked Stage 2–3 CSV/JSON/NPZ caches and the figures drawn from them remain as produced by `AGY-6afe9f10`, because regenerating them with converged settings and branch-resolved continuation is a multi-day campaign on this hardware. `-0.250000` placeholder rows are still present in `biconvex_hopf_and_hysteresis.csv`, `rae2822_steady_and_hopf.csv` and `thickness_series_scans.csv`. `main` is untouched.

## 8. Open items, in order of leverage

1. **Regenerate Stage 2–3 eigenvalue data** with `CONVERGED_INNER`, the residual + Rayleigh-quotient gate of §3, and per-branch continuation; until then treat every crossing, envelope point and `ω_c` outside §2–§4 as provisional.
2. **Sensitivity to the `--smooth_c1` transition widths.** The roughness of `σ(α)` and the branch multiplicity are properties of this discretisation; whether they persist as the smoothing widths are increased, or on `641×129`, decides whether a single `α_c` can be defined at all.
3. **Frozen-`μ_t` comparison** with converged inner iterations, reporting the real eigenvalues as well as the oscillatory ones.
4. **`M = 0.80`.** Resolve the conflict between the "closed tongue" and both the experiment and `main`'s onset at 2.3°.
5. **Long time-accurate runs** (several hundred chord passages, converged inner iterations) started from each steady branch, to establish the nonlinear state, its frequency, and whether onset is hysteretic.
6. **A preconditioner for which FGMRES on the exact `J` converges**, so that the resolvent formulation of the Stage 1 plan, an adjoint, and the structural-sensitivity (wavemaker) analysis become available.
7. **Primary sources.** Add Crouch et al. (2007, 2009), McDevitt et al. (1976), `AGARD-AR-138` and Åkervik et al. (2006) to Drive `references/` and replace the unverified numbers and approximate anchors.
