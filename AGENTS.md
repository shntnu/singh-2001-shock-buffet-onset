# AGENTS.md — Singh (2001) Reproduction Guidelines

## Mission
The sole goal of this repository is to **faithfully reproduce J. P. Singh (2001)**, *"Estimation of shock-induced buffet onset"* (*Acta Mechanica* 151, 245–253), from scratch in 2D—including Figures 1–8 (`NACA 0012`, $Re_c = 10^7$, $M_\infty \in [0.70, 0.80]$). Do not add unrelated demos, 1D toy models, or web explainers.

## Scientific & Verification Discipline
1. **Steady baselines before buffet sweeps:** Never treat an onset angle as validated while steady pre-onset $C_L$, surface $C_p$, or shock position are unverified against Singh (2001), Martinelli & Jameson (1988), and McDevitt & Okuno (1985, `NASA TP-2485`). Steady anchors:
   - $M_\infty = 0.725$: $\alpha = 3.5^\circ$ ($C_L \approx 0.543$), $4.5^\circ$ ($C_L \approx 0.66$), $4.7^\circ$ ($C_L \approx 0.68$)
   - $M_\infty = 0.775$: $\alpha = 2.5^\circ$ ($C_L \approx 0.431$, local pressure $p^* = p/(\rho_\infty U_\infty^2)$ at $x/c = 0.524 \approx 0.695$)
   - $M_\infty = 0.800$: $\alpha = 1.4^\circ$ ($C_L \approx 0.264$, local pressure $p^*$ at $x/c = 0.748 \approx 1.100$)
2. **Ground every unspecified detail & forbid ad-hoc tuning:** Resolve numerical details omitted by Singh (2001) against the primary NAL–DLR and Jameson–Martinelli literature (`docs/solver-spec.md`) or structured sensitivity sweeps. **Never introduce ad-hoc calibration presets** (such as artificial `2x` dissipation multipliers) to force curves to match.
3. **No cherry-picking or hand-waving:** Report both agreements and discrepancies quantitatively (lift error %, local pressure $p^*$, shock location $x_s/c$, oscillation amplitude $\Delta C_L$, waveform differences, and sensitivity to grid, `CFL`, IRS, multigrid schedule, far-field vortex BC, and Baldwin-Lomax closure choices).
4. **Always test solver fundamentals:** Keep the automated `pytest` suite in `tests/` green across freestream preservation, $\alpha = 0^\circ$ machine symmetry ($C_L = 0$), grid metric positivity and wake-cut continuity, inviscid/laminar/Blasius benchmarks, steady-residual convergence, multigrid vs. single-grid fixed-point invariance, and Phase 2–3 quantitative assertions.

## Canonical Documentation & Build/Test Commands
- **Documentation index (read in order):**
  1. `README.md` — Project overview, reproduction status, figure index, and commands.
  2. `paper/singh-2001-shock-buffet-onset.pdf` & `docs/repro-targets.md` — Ground-truth equations, target matrix for Figs. 1–8 (including preprint-recovered Figs. 6c–d), and experimental benchmarks.
  3. `docs/solver-spec.md` — Full mathematical & algorithmic specification (C-grid, finite-volume RANS, JST, Martinelli IRS, FAS multigrid, BCs, Baldwin-Lomax).
  4. `docs/phase1-verification.md` — Grid & solver fundamental verification gates.
  5. `docs/phase2-validation.md` — Steady baselines, literature cross-checks, and 99-run OFAT sensitivity attribution.
  6. `docs/phase3-buffet-reproduction.md` — Mechanism audit (`C_wk`, discrete vs. parabolic BL peak, coarse-grid MG stability), multi-Mach Figs. 1–8 reproduction, and operator-invariance study.
- **Build & verify:**
  - Sync Python env: `uv sync`
  - Build C++20 solver into gitignored `build/`: `cmake -S src -B build && cmake --build build -j4`
  - Run full test suite: `OMP_NUM_THREADS=4 uv run pytest -v`

## Workspace & Reproducibility Hygiene
- **Python environment:** Manage dependencies in `pyproject.toml` and run all scripts/tests via `uv run ...`.
- **C++ & transient outputs:** Keep all compiled binaries, `.x` grid binaries, `.sav` restarts, `.bin` flow fields, and raw `.log` files strictly inside gitignored `build/`.
- **Experiments & figures:** Store reproducible runner scripts, `.cfg` configs, and compact CSV summaries in `experiments/`, and plotting scripts plus verified figures in `figures/`.
