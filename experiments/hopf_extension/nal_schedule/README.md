# `cod1.f` multigrid-schedule sensitivity (Issue #5)

Extension data, **not a Singh (2001) result**. The unmodified archival solver (`build/nal/nsmg`, grid `c7.inp`) is run with input-deck-only changes: `ntdown` sweep counts, `LVMX` (number of grid levels) and `INREAD = 1` restarts. `LVMX = 1` is a single-grid run (no multigrid).

- `run_nal_variants.py` — runner; job = `[tag, mach, alpha, cycles, ntdown|null, lvmx|null, restart_run|null]`. Run directories go to gitignored `build/mult_inv/nal/`.
- `summarize.py` — rebuilds `summary.csv` from those run directories.
- `summary.csv` — one row per run: mean `C_L` and peak-to-peak `ΔC_L` over the second half and over quarters 2–4 of the history.

Each configuration was run once; `cod1.f` is deterministic for identical input (the `32/16/4` rows reproduce `experiments/nal_reference/summary.csv` to all printed digits). See Issue #5 for the findings and their limits.

## Clean-room cross-check (`[M3]`)

`cleanroom_3lv_restart_m0725_a450.csv` is the per-cycle history of the clean-room solver restarted with `cod1.f`'s sweep schedule at `M∞ = 0.725`, `α = 4.50°` on `c7.inp` (grid converted by `ensure_grid_c7()` in `../run_stage2_hopf_naca0012.py`):

```bash
C="--grid build/hopf_grids/c7_nal_321x65.x --mach 0.725 --alpha 4.50 --reynolds 1.0e7 --farfield_vortex false --smooth_c1 true --bl_cwk 1.00 --bl_ckleb 0.52"
./build/singh_ns $C --mg_levels 2 --mg_cycle V --mg_coarse_cfl 3.5 --mg_prolong_relax 0.75 --max_cycles 3000 --out_dir build/mult_inv/cr_base_a4.50
./build/singh_ns $C --fmg false --restart build/mult_inv/cr_base_a4.50/restart.sav --mg_levels 3 --mg_cycle custom --mg_custom_sweeps 4,16,32 --max_cycles 300 --out_dir build/mult_inv/cr_3L_a4.50
```
