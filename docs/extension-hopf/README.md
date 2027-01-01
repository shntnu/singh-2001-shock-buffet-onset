# Extension: Hopf Stability Analysis at $M_\infty = 0.725$

**This is follow-on research, not part of the Singh (2001) reproduction.** Singh (2001) does not contain these results. The work was done under [Issue #2](https://github.com/shntnu/singh-2001-shock-buffet-onset/issues/2), closed 2027-01-01.

## Result

- At $M_\infty = 0.725$ a physical oscillatory instability is verified: eigenvalues match time-domain growth at $4.68^\circ$ and $4.80^\circ$ on the $321\times 65$ grid.
- Several steady flows coexist near onset, so this discretisation does not define a single grid-independent onset angle.
- Multi-Mach and multi-airfoil mapping was not completed and is retired.

## Read

1. [Final report](stage2-3-hopf-bifurcation-report.md): results, limits and what was not established
2. [Independent audit](stage2-3-independent-audit.md): historical record of why the first-pass results were withdrawn
3. [Architecture plan](stage1-hopf-architecture-plan.md): historical design record

## Where things are

| What | Where |
| :--- | :--- |
| Data and run scripts | [`experiments/hopf_extension/`](../../experiments/hopf_extension/) |
| Figures and plot scripts | [`figures/extension-hopf/`](../../figures/extension-hopf/) |
| Lean 4 proofs | [`formal/`](../../formal/) |
| Tests | [`tests/extension_hopf/`](../../tests/extension_hopf/) |
| Stability solver | [`src/stability.cpp`](../../src/stability.cpp) (needs LAPACK; the reproduction does not) |
| Commands | `make hopf-verify`, `make hopf-figures`, `make hopf-formal`, `make campaign-hopf-stage2`, `make campaign-hopf-audit` |

## Shared files

The extension also adds options to `src/` (`config`, `boundary`, `dissipation`, `turbulence`, `main`) and extra airfoils to `grids/generate_cgrid.py`. They are off by default: the default solver output and the default NACA 0012 grid are unchanged. [`tests/test_extension_isolation.py`](../../tests/test_extension_isolation.py) enforces that the solver options stay off and that the reproduction does not use them.

## Caveat for the reproduction

The reproduction's `WP4.2` time-accurate runs used under-converged inner iterations, so their oscillation amplitudes and zero-hysteresis conclusion need re-checking (report §3.2). Those results have not been revised.
