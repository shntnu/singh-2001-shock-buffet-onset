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

The reproduction's fixed-$\alpha$ `WP4.2` BDF2 URANS runs used `22–30` `2L-V` inner iterations per physical step (`median_inner_log10_drop = -0.024..-0.274`), so their inner-converged oscillation amplitudes remain unrevised, while `WP2.2`'s zero-hysteresis check used `0.1°` pseudo-time continuation steps on the `C⁰` operator (coarser than the sub-`0.1°` `4.62°–4.78°` steady-branch coexistence interval found on `321×65`; see [report](stage2-3-hopf-bifurcation-report.md) §§3.1–3.2). Those reproduction results have not been revised.
