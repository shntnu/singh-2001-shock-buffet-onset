# `cod1.f` multigrid-schedule sensitivity (Issue #5)

Extension data, **not a Singh (2001) result**. The unmodified archival solver (`build/nal/nsmg`, grid `c7.inp`) is run with input-deck-only changes: `ntdown` sweep counts, `LVMX` (number of grid levels) and `INREAD = 1` restarts. `LVMX = 1` is a single-grid run (no multigrid).

- `run_nal_variants.py` — runner; job = `[tag, mach, alpha, cycles, ntdown|null, lvmx|null, restart_run|null]`. Run directories go to gitignored `build/mult_inv/nal/`.
- `summarize.py` — rebuilds `summary.csv` from those run directories.
- `summary.csv` — one row per run: mean `C_L` and peak-to-peak `ΔC_L` over the second half and over quarters 2–4 of the history.

Each configuration was run once; `cod1.f` is deterministic for identical input (the `32/16/4` rows reproduce `experiments/nal_reference/summary.csv` to all printed digits). See Issue #5 for the findings and their limits.
