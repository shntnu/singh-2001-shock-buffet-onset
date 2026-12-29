# singh-2001-shock-buffet-onset

A clean-slate numerical reproduction of:

> **J. P. Singh (2001)**, *"Estimation of shock-induced buffet onset"*, *Acta Mechanica* **151**(3–4), 245–253, National Aerospace Laboratories, Bangalore.  
> DOI: [10.1007/BF01246921](https://doi.org/10.1007/BF01246921) · PDF: [paper/singh-2001-shock-buffet-onset.pdf](paper/singh-2001-shock-buffet-onset.pdf)

## Goal

Start from scratch with a single initial objective: **faithfully reproduce the full paper** (Figures 1–8) for transonic flow over the **NACA 0012** airfoil at $Re = 10^7$ across $M_\infty \in \{0.725, 0.775, 0.80\}$, matching both the steady pre-onset aerodynamic baselines and the pseudo-time buffet onset behavior reported by Singh (2001).

See [docs/repro-targets.md](docs/repro-targets.md) for the complete figure-by-figure target matrix, equations, and open discretization details to resolve before running onset sweeps.

## Method Summary (Singh 2001, Section 2)

- **Equations:** 2D compressible Navier-Stokes, cell-centered finite volume.
- **Grid:** $321 \times 65$ algebraic C-grid conforming to Singh (1996) [12].
- **Time integration:** 5-stage Runge-Kutta ($\alpha = 1/4, 1/6, 3/8, 1/2, 1$), viscous fluxes at stage 1 only, JST scalar artificial dissipation at stages 1, 3, 5 with blending weights $\beta = 0.56, \gamma = 0.44$.
- **Acceleration:** Local time stepping, variable-coefficient implicit residual smoothing (IRS), and multigrid with Martinelli (1987) [9] spectral-radius scaling.
- **Turbulence model:** Baldwin-Lomax algebraic model.

## Reproduction Roadmap

1. **Phase 0 — Literature & Spec Lock-in:** Resolve unspecified solver/grid details from Singh [11, 12, 13] and Martinelli [9] (grid spacing, TE geometry, Baldwin-Lomax implementation, JST/IRS constants, pressure normalization, work-unit accounting).
2. **Phase 1 — Grid & Solver Verification:** Build the $321 \times 65$ algebraic C-grid generator and 2D finite-volume solver from scratch with unit/verification tests (freestream preservation, symmetry at $\alpha = 0^\circ$, steady convergence).
3. **Phase 2 — Steady Baseline Validation:** Match Singh's steady pre-onset lift and surface pressure at $(M=0.725, \alpha=3.5^\circ/4.5^\circ/4.7^\circ)$, $(M=0.775, \alpha=2.5^\circ)$, and $(M=0.80, \alpha=1.4^\circ)$, plus cross-check shock location against McDevitt & Okuno (1985) [8].
4. **Phase 3 — Buffet Onset Sweeps & Figures 1–8:** Run $\alpha$-continuation sweeps at $M_\infty = 0.725, 0.775, 0.80$, record $C_L$ and post-shock local pressure histories in work units, and reproduce Figs. 1–8 quantitatively.

## Repository Layout

```text
.
├── AGENTS.md                   # Research & verification guardrails for Antigravity
├── .agents/environment.json    # Automatic setup for Antigravity Remote Agents
├── paper/                      # Original Singh (2001) PDF
├── docs/                       # Reproduction target matrix, literature notes, design logs
├── grids/                      # Algebraic C-grid generation scripts & diagnostics
├── src/                        # From-scratch 2D Navier-Stokes solver source
├── experiments/                # Reproducible sweep drivers, configs, compact CSV outputs
├── figures/                    # Plotting scripts & generated reproduction figures
└── tests/                      # Solver and verification tests
```

## Setup

Requires `g++` (or `cmake`) and [uv](https://docs.astral.sh/uv/):

```bash
uv sync
uv run pytest
```
