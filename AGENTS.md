# AGENTS.md — Singh (2001) Reproduction Guidelines

## Mission
The sole initial goal of this repository is to **faithfully reproduce J. P. Singh (2001)**, *"Estimation of shock-induced buffet onset"* (*Acta Mechanica* 151, 245–253), from scratch—including Figures 1–8. Do not add unrelated demos, 1D toy models, or web explainers until the 2D paper reproduction is complete and verified.

## Scientific & Verification Discipline
1. **Steady baselines before buffet sweeps:** Never treat an onset angle as validated while steady pre-onset $C_L$, surface $C_p$, or shock position disagree with Singh (2001) or McDevitt & Okuno (1985). Lock down the steady cases first:
   - $M_\infty = 0.725$: $\alpha = 3.5^\circ$ ($C_L \approx 0.543$), $4.5^\circ$ ($C_L \approx 0.66$), $4.7^\circ$ ($C_L \approx 0.68$)
   - $M_\infty = 0.775$: $\alpha = 2.5^\circ$ ($C_L \approx 0.431$, local pressure at $x = 0.524 \approx 0.695$)
   - $M_\infty = 0.800$: $\alpha = 1.4^\circ$ ($C_L \approx 0.264$, local pressure at $x = 0.748 \approx 1.100$)
2. **Ground every unspecified detail:** When Singh (2001) omits a numerical detail (grid spacing, TE closure, Baldwin-Lomax rules, JST/IRS constants, multigrid cycle, pressure scaling), verify it against Singh [11, 12, 13] and Martinelli [9] or test sensitivity systematically and record the findings in `docs/`.
3. **No cherry-picking or hand-waving:** Report discrepancies quantitatively (lift error %, shock location $x_s/c$, oscillation amplitude $\Delta C_L$, and sensitivity to grid/CFL/multigrid/turbulence choices).
4. **Always test solver fundamentals:** Maintain automated checks in `tests/` for freestream preservation, $\alpha = 0^\circ$ symmetry ($C_L = 0$), grid metric positivity and wake-cut continuity, and steady-residual convergence.

## Workspace & Reproducibility Hygiene
- **Python environment:** Manage dependencies in `pyproject.toml` and run scripts/tests via `uv run ...`.
- **C++ / compiled code:** Compile with reproducible flags into `build/` (gitignored). Do not commit binaries, restart `.sav` files, raw solver `.log` dumps, or generated grid binaries.
- **Experiments & figures:** Store experiment configs and compact CSV summaries in `experiments/`, and plotting scripts plus verified comparison figures in `figures/`.
- **Targets reference:** Consult `docs/repro-targets.md` and `paper/singh-2001-shock-buffet-onset.pdf` directly as the ground truth.
