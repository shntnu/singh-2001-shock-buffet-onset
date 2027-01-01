#!/usr/bin/env python3
"""Focused M_inf = 0.725 Branch-Multiplicity, Smoothing-Width, 641x129 Grid-Locking & Frozen-Mode Study
(Issue #2 post-audit plan of 2026-12-31 16:09Z; session AGY-6afe9f10).

Addresses items 3, 4, 5, and 9 of the 16:09Z follow-up on GitHub Issue #2 (M = 0.725, Re_c = 10^7, NACA 0012):
  1. 321x65 --smooth_c1_width in {1.0, 2.0, 4.0, 8.0}:
     - Attached pre-onset reference (alpha = 4.50 deg) measuring pure model shift dCL_model(w), dxs_model(w).
     - Direct A-, B-, and C-seeded homotopy continuation across w in {1.0, 2.0, 4.0, 8.0} at overlap angles
       (4.68, 4.70, 4.73, 4.76, 4.80 deg) so lost/merged branches are separated cleanly from model drift.
     - Fine d_alpha = 0.02 deg upward (4.60 -> 4.82 deg) and downward (4.82 -> 4.60 deg) sweeps at every width.
     - CONVERGED_INNER (4L-W x 40, flagging any 2L-V x 80 fallback) stability scans at 0.02 deg spacing near onset.
  2. 641x129 fine-grid multiplicity & shock-cell spacing test (smooth_c1_width = 1.0):
     - Exact 2x2 cell interpolation of converged 321x65 A, B, and C equilibria onto 641x129 + continuation down
       to 4.30 deg, alongside independent upward (4.00 -> 4.70 deg) and downward (4.70 -> 4.30 deg) sweeps.
     - Compares inter-branch shock spacing d(x_s/c) against local streamwise cell width dx_cell on both grids
       to test whether branch multiplicity is shock-grid locking (halving with dx_cell), fixed, or disappears.
     - 5L-W x 30 vs 5L-W x 45 inner-convergence check + fine-grid stability tracking.
  3. Frozen-mu_t real (omega = 0, sigma ~ +1.03) eigenmode spatial inspection from 4L-W x 40 eigenmode_lead.bin.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
import struct
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.ndimage import zoom

REPO_ROOT = Path(__file__).resolve().parents[2]
EXP_DIR = Path(__file__).resolve().parent
BUILD_DIR = REPO_ROOT / "build"
SOLVER = BUILD_DIR / "singh_ns"
STAGE2_DIR = BUILD_DIR / "hopf_stage2"
STUDY_DIR = BUILD_DIR / "m0725_multiplicity_study"

sys.path.insert(0, str(REPO_ROOT / "experiments" / "phase3_buffet"))
sys.path.insert(0, str(EXP_DIR))

from run_phase3_sweeps import extract_surface_shock_and_sep
from run_stage2_hopf_naca0012 import (
    BASE_RES_TOL,
    CONVERGED_INNER,
    ensure_grid_321,
    ensure_grid_641,
    fmt_opt,
    interpolate_hopf_crossing,
    load_stability_summary,
    read_base_cl,
    read_cached_base_res,
    run_solver,
    run_stability_point,
    slice_jobs,
    verify_bracket_same_branch,
)

MACH = 0.725
REYNOLDS = 1.0e7
BL_FLAGS = ["--bl_cwk", "0.25", "--bl_ckleb", "0.30"]
WIDTHS = [1.0, 2.0, 4.0, 8.0]
SWEEP_ALPHAS_002 = [round(4.60 + 0.02 * k, 2) for k in range(12)]  # 4.60, 4.62, ..., 4.82


# ---------------------------------------------------------------------------
# Helpers: Grid streamwise cell size, 2x restart prolongation, Newton-first continuation
# ---------------------------------------------------------------------------
def measure_upper_shock_cell_dx(grid_path: Path, x_target: float = 0.435) -> float:
    """Measure local upper-surface streamwise cell width dx/c near x/c = x_target from binary .x grid."""
    sys.path.insert(0, str(REPO_ROOT / "grids"))
    from generate_cgrid import read_binary_grid

    X, Y, n_wake, _ = read_binary_grid(grid_path)
    xw = X[:, 0]
    yw = Y[:, 0]
    i_le = (len(xw) - 1) // 2
    xu = xw[i_le : len(xw) - n_wake]
    yu = yw[i_le : len(yw) - n_wake]
    dxs = np.abs(np.diff(xu))
    xc_u = 0.5 * (xu[:-1] + xu[1:])
    yc_u = 0.5 * (yu[:-1] + yu[1:])
    mask = (xc_u >= x_target - 0.03) & (xc_u <= x_target + 0.03) & (yc_u >= 0.0)
    return float(np.median(dxs[mask])) if np.any(mask) else math.nan


def interpolate_restart_321_to_641(src_sav: Path, dst_sav: Path) -> None:
    """Prolongate a 321x65 (320x64 cell) SGHSAV01 restart onto 641x129 (640x128 cell) via bilinear zoom."""
    raw = src_sav.read_bytes()
    if raw[:8] != b"SGHSAV01":
        raise RuntimeError(f"Invalid restart magic in {src_sav}")
    ni, nj, cyc = struct.unpack("<3i", raw[8:20])
    if (ni, nj) != (320, 64):
        raise RuntimeError(f"Expected 320x64 coarse restart, got {ni}x{nj}")
    meta = raw[20:52]
    ncell = ni * nj
    W_c = np.frombuffer(raw, dtype="<f8", count=4 * ncell, offset=52).reshape((4, nj, ni))
    # Bilinear interpolation (order=1) in computational coordinates (eta, xi); exact 2x cell refinement
    W_f = np.empty((4, 2 * nj, 2 * ni), dtype="<f8")
    for k in range(4):
        W_f[k] = zoom(W_c[k], (2.0, 2.0), order=1, mode="nearest", grid_mode=True)
    dst_sav.parent.mkdir(parents=True, exist_ok=True)
    with dst_sav.open("wb") as f:
        f.write(b"SGHSAV01")
        f.write(struct.pack("<3i", 2 * ni, 2 * nj, cyc))
        f.write(meta)
        for k in range(4):
            f.write(W_f[k].astype("<f8", copy=False).tobytes())


def converge_equilibrium(
    grid: Path,
    seed_sav: Path,
    out_dir: Path,
    alpha: float,
    smooth_c1_width: float = 1.0,
    mg_levels: int = 4,
    newton_first: bool = True,
    sfd_steps: int = 200,
    sfd_dt: float = 0.20,
    sfd_chi: float = 0.45,
    sfd_delta: float = 8.0,
    inner_cycles: int = 6,
    prec_cycles: int = 3,
    jfnk_iters: int = 10,
    target_res: float = 5.0e-6,
    omp_threads: int = 4,
    force: bool = False,
) -> dict[str, Any]:
    """Converge a steady equilibrium ||F(W*)||_L2 <= target_res, preferring local Newton-FGMRES from seed_sav
    so nearby coexisting branches are not kicked out of their basin unless pure Newton stalls at a fold."""
    sav = out_dir / "restart.sav"
    meta_json = out_dir / "eq_summary.json"
    if not force and sav.exists() and (out_dir / "surface.csv").exists():
        if meta_json.exists():
            return json.loads(meta_json.read_text())
        cached_res = read_cached_base_res(out_dir)
        if cached_res is not None and cached_res <= BASE_RES_TOL:
            cl = read_base_cl(out_dir)
            surf = extract_surface_shock_and_sep(out_dir / "surface.csv", MACH)
            info = {
                "alpha_deg": alpha,
                "smooth_c1_width": smooth_c1_width,
                "CL": cl,
                "res_l2_vol": cached_res,
                "converged": 1,
                "xs_sonic": float(surf["xs_sonic"]),
                "sep_frac": float(surf["sep_frac"]),
                "solver_path": "cached",
            }
            meta_json.write_text(json.dumps(info, indent=2))
            return info

    out_dir.mkdir(parents=True, exist_ok=True)
    w_flags = [] if abs(smooth_c1_width - 1.0) < 1e-9 else ["--smooth_c1_width", f"{smooth_c1_width:.6g}"]
    t0 = time.time()
    solver_path = "sfd_plus_newton"

    if newton_first:
        ndir = out_dir / "_try_newton"
        ncmd = [
            str(SOLVER),
            "--grid", str(grid),
            "--restart", str(seed_sav),
            "--out_dir", str(ndir),
            "--mach", f"{MACH:.4f}",
            "--alpha", f"{alpha:.4f}",
            "--reynolds", f"{REYNOLDS:.6e}",
            "--farfield_vortex", "false",
            "--smooth_c1", "true",
            "--mg_levels", str(mg_levels),
            "--mg_cycle", "W",
            "--fmg", "false",
            "--max_cycles", "0",
            "--prec_cycles", str(prec_cycles),
            "--jfnk_iters", "18",
            "--fgmres_iters", "24",
            "--jfnk_tol", "2.0e-6",
        ] + w_flags + BL_FLAGS
        run_solver(ncmd, ndir / "newton.log", omp_threads)
        nres = read_cached_base_res(ndir)
        if nres is not None and nres <= BASE_RES_TOL:
            for fn in ("restart.sav", "surface.csv", "jfnk_history.csv"):
                if (ndir / fn).exists():
                    shutil.copyfile(ndir / fn, out_dir / fn)
            solver_path = "newton_direct"

    if solver_path != "newton_direct":
        scmd = [
            str(SOLVER),
            "--grid", str(grid),
            "--restart", str(seed_sav),
            "--out_dir", str(out_dir),
            "--mach", f"{MACH:.4f}",
            "--alpha", f"{alpha:.4f}",
            "--reynolds", f"{REYNOLDS:.6e}",
            "--farfield_vortex", "false",
            "--smooth_c1", "true",
            "--mg_levels", str(mg_levels),
            "--mg_cycle", "W",
            "--mg_max_rel_change", "0.25",
            "--fmg", "false",
            "--dual_time_dt", f"{sfd_dt:.4f}",
            "--physical_steps", str(sfd_steps),
            "--inner_cycles", str(inner_cycles),
            "--inner_res_tol", "1e-3",
            "--sfd_chi", f"{sfd_chi:.4f}",
            "--sfd_delta", f"{sfd_delta:.4f}",
            "--res_tol", "1e-9",
            "--prec_cycles", str(prec_cycles),
            "--jfnk_iters", str(jfnk_iters),
            "--fgmres_iters", "28",
            "--jfnk_tol", "2.0e-6",
            "--print_every", "200",
        ] + w_flags + BL_FLAGS
        run_solver(scmd, out_dir / "sfd_newton.log", omp_threads)
        res_after = read_cached_base_res(out_dir)
        # Second Newton polish pass if close (> BASE_RES_TOL but < 5e-2)
        if res_after is not None and BASE_RES_TOL < res_after < 5.0e-2:
            pdir = out_dir / "_polish2"
            pcmd = [
                str(SOLVER),
                "--grid", str(grid),
                "--restart", str(sav),
                "--out_dir", str(pdir),
                "--mach", f"{MACH:.4f}",
                "--alpha", f"{alpha:.4f}",
                "--reynolds", f"{REYNOLDS:.6e}",
                "--farfield_vortex", "false",
                "--smooth_c1", "true",
                "--mg_levels", str(mg_levels),
                "--mg_cycle", "W",
                "--fmg", "false",
                "--max_cycles", "0",
                "--prec_cycles", str(max(prec_cycles, 6)),
                "--jfnk_iters", "14",
                "--fgmres_iters", "32",
                "--jfnk_tol", "2.0e-6",
            ] + w_flags + BL_FLAGS
            run_solver(pcmd, pdir / "polish2.log", omp_threads)
            pres = read_cached_base_res(pdir)
            if pres is not None and pres < res_after:
                for fn in ("restart.sav", "surface.csv", "jfnk_history.csv"):
                    if (pdir / fn).exists():
                        shutil.copyfile(pdir / fn, out_dir / fn)

    final_res = read_cached_base_res(out_dir)
    if final_res is None:
        final_res = math.nan
    cl = read_base_cl(out_dir)
    surf = extract_surface_shock_and_sep(out_dir / "surface.csv", MACH)
    info = {
        "alpha_deg": alpha,
        "smooth_c1_width": smooth_c1_width,
        "CL": cl,
        "res_l2_vol": final_res,
        "converged": int(math.isfinite(final_res) and final_res <= BASE_RES_TOL),
        "xs_sonic": float(surf["xs_sonic"]),
        "sep_frac": float(surf["sep_frac"]),
        "solver_path": solver_path,
        "wall_s": round(time.time() - t0, 1),
    }
    meta_json.write_text(json.dumps(info, indent=2))
    print(
        f"  [Eq w={smooth_c1_width:.1f}] a={alpha:.2f} ({solver_path:15s}): "
        f"CL={cl:.6f} xs={info['xs_sonic']:.4f} ||F||={final_res:.2e} in {info['wall_s']:.1f}s",
        flush=True,
    )
    return info


# ---------------------------------------------------------------------------
# Task 1a: Direct A / B / C Seeded Homotopy & Model-Shift Anchor Across w in {1, 2, 4, 8}
# ---------------------------------------------------------------------------
def task_smooth_abc_seeds(only_width: float | None = None, force: bool = False) -> None:
    print("\n=== [Part 1a] 321x65 Model-Shift Anchor (4.50 deg) & Direct A/B/C-Seeded Multiplicity Test ===", flush=True)
    grid = ensure_grid_321()
    s2_root = STAGE2_DIR / "m0725_321x65_postaudit"
    out_root = STUDY_DIR / "smooth_321"

    # Base w=1.0 seeds already converged in Stage 2.2:
    w1_seeds: dict[tuple[float, str], Path] = {
        (4.50, "A"): s2_root / "branch_A" / "a4.50" / "restart.sav",
        (4.68, "A"): s2_root / "branch_A" / "a4.70" / "restart.sav",
        (4.68, "B"): s2_root / "branch_B_dn" / "a4.68" / "restart.sav",
        (4.70, "A"): s2_root / "branch_A" / "a4.70" / "restart.sav",
        (4.70, "B"): s2_root / "branch_B_dn" / "a4.70" / "restart.sav",
        (4.70, "C"): s2_root / "branch_C_dn" / "a4.73" / "restart.sav",
        (4.73, "A"): s2_root / "branch_A" / "a4.70" / "restart.sav",
        (4.73, "B"): s2_root / "branch_B_up" / "a4.76" / "restart.sav",
        (4.73, "C"): s2_root / "branch_C_dn" / "a4.73" / "restart.sav",
        (4.76, "A"): s2_root / "branch_A" / "a4.70" / "restart.sav",
        (4.76, "B"): s2_root / "branch_B_up" / "a4.76" / "restart.sav",
        (4.76, "C"): s2_root / "branch_C_dn" / "a4.76" / "restart.sav",
        (4.80, "B"): s2_root / "branch_B_up" / "a4.76" / "restart.sav",
        (4.80, "C"): s2_root / "branch_C" / "a4.80" / "restart.sav",
    }

    prev_w_map: dict[tuple[float, str], Path] = dict(w1_seeds)
    for w_val in WIDTHS:
        for (alpha, br_seed), init_sav in sorted(w1_seeds.items()):
            odir = out_root / f"w{w_val:.1f}" / "abc_seeds" / f"a{alpha:.2f}_seed{br_seed}"
            seed_to_use = prev_w_map[(alpha, br_seed)]
            if only_width is None or abs(w_val - only_width) < 1e-6:
                converge_equilibrium(
                    grid, seed_to_use, odir, alpha, smooth_c1_width=w_val,
                    mg_levels=4, newton_first=True, sfd_steps=260, jfnk_iters=18, force=force,
                )
            if (odir / "restart.sav").exists():
                prev_w_map[(alpha, br_seed)] = odir / "restart.sav"


# ---------------------------------------------------------------------------
# Task 1b: Fine d_alpha = 0.02 deg Upward & Downward Sweeps Across [4.60, 4.82]
# ---------------------------------------------------------------------------
def task_smooth_sweeps(width: float, direction: str = "both", force: bool = False) -> None:
    print(f"\n=== [Part 1b] 321x65 d_alpha=0.02 deg Up/Down Sweeps (w={width:.1f}, dir={direction}) ===", flush=True)
    grid = ensure_grid_321()
    s2_root = STAGE2_DIR / "m0725_321x65_postaudit"
    wroot = STUDY_DIR / "smooth_321" / f"w{width:.1f}"

    # Ensure 4.60 deg start exists via homotopy from Stage 2.2's 7e-10 4.60 deg equilibrium so we don't jump 0.10 deg from 4.50!
    seed460_w1 = s2_root / "branch_A" / "a4.60" / "restart.sav"
    up460_dir = wroot / "sweep_up" / "a4.60"
    if not (up460_dir / "restart.sav").exists() or force:
        prev_w460 = seed460_w1
        for w_prev in WIDTHS:
            if w_prev < width - 1e-6:
                cand = STUDY_DIR / "smooth_321" / f"w{w_prev:.1f}" / "sweep_up" / "a4.60" / "restart.sav"
                if cand.exists():
                    prev_w460 = cand
        converge_equilibrium(
            grid, prev_w460, up460_dir, 4.60, smooth_c1_width=width,
            mg_levels=4, newton_first=True, sfd_steps=260, jfnk_iters=18, force=force,
        )

    if direction in ("both", "up"):
        cur_sav = up460_dir / "restart.sav"
        for a in SWEEP_ALPHAS_002:
            odir = wroot / "sweep_up" / f"a{a:.2f}"
            converge_equilibrium(
                grid, cur_sav, odir, a, smooth_c1_width=width,
                mg_levels=4, newton_first=(abs(a - 4.60) < 1e-6), sfd_steps=200, jfnk_iters=18, force=force,
            )
            cur_sav = odir / "restart.sav"

    if direction in ("both", "down"):
        top_up = wroot / "sweep_up" / f"a{SWEEP_ALPHAS_002[-1]:.2f}" / "restart.sav"
        if not top_up.exists():
            raise RuntimeError(f"Run --direction up first for w={width:.1f} so {top_up} exists")
        cur_sav = top_up
        for a in reversed(SWEEP_ALPHAS_002):
            odir = wroot / "sweep_down" / f"a{a:.2f}"
            converge_equilibrium(
                grid, cur_sav, odir, a, smooth_c1_width=width,
                mg_levels=4, newton_first=(abs(a - SWEEP_ALPHAS_002[-1]) < 1e-6), sfd_steps=200, jfnk_iters=18, force=force,
            )
            cur_sav = odir / "restart.sav"


# ---------------------------------------------------------------------------
# Task 1c: CONVERGED_INNER (4L-W x 40) 0.02 deg Stability Smoothness Scan Across Widths
# ---------------------------------------------------------------------------
def build_smooth_stability_jobs(only_width: float | None = None) -> list[tuple[float, str, float, Path, Path]]:
    """Select the exact same 0.02-deg Branch B sequence [4.62, 4.64, 4.66, 4.68, 4.70] + post-onset 4.80 Branch C
    across all model-preserving widths w in {1.0, 2.0, 4.0}, plus converged 4.68 seedB at w = 8.0."""
    s2_root = STAGE2_DIR / "m0725_321x65_postaudit"
    jobs: list[tuple[float, str, float, Path, Path]] = []

    for w_val in WIDTHS:
        if only_width is not None and abs(w_val - only_width) > 1e-6:
            continue
        wroot = STUDY_DIR / "smooth_321" / f"w{w_val:.1f}"
        if abs(w_val - 1.0) < 1e-6:
            for a in [4.62, 4.64, 4.66, 4.68, 4.70]:
                s2_stab = s2_root / f"stab_full_B_a{a:.2f}"
                dn_dir = wroot / "sweep_down" / f"a{a:.2f}"
                s2_b_dir = s2_root / "branch_B_dn" / f"a{a:.2f}"
                src_dir = s2_b_dir if (s2_b_dir / "restart.sav").exists() else dn_dir
                odir = wroot / f"stab_dn_a{a:.2f}"
                if (s2_stab / "certificate.json").exists() and not (odir / "certificate.json").exists():
                    shutil.copytree(s2_stab, odir, dirs_exist_ok=True)
                if (src_dir / "restart.sav").exists():
                    jobs.append((w_val, "sweep_branchB", a, src_dir / "restart.sav", odir))
            s2_480 = s2_root / "stab_full_C_a4.80"
            odir_480 = wroot / "stab_C_a4.80"
            if (s2_480 / "certificate.json").exists() and not (odir_480 / "certificate.json").exists():
                shutil.copytree(s2_480, odir_480, dirs_exist_ok=True)
            c480_sav = s2_root / "branch_C" / "a4.80" / "restart.sav"
            if c480_sav.exists():
                jobs.append((w_val, "branchC_480", 4.80, c480_sav, odir_480))
        elif abs(w_val - 8.0) < 1e-6:
            b468 = wroot / "abc_seeds" / "a4.68_seedB"
            if (b468 / "restart.sav").exists():
                jobs.append((w_val, "abc_seedB", 4.68, b468 / "restart.sav", wroot / "stab_seedB_a4.68"))
        else:
            for a in [4.62, 4.64, 4.66, 4.68, 4.70]:
                # Prefer already-polished abc_seeds/a{a}_seedB when present (e.g., 4.68 & 4.70 on Branch B),
                # else sweep_down/a{a} (which lies on Branch B for 4.62..4.68 on both w=2.0 and w=4.0!).
                seed_b = wroot / "abc_seeds" / f"a{a:.2f}_seedB"
                dn_dir = wroot / "sweep_down" / f"a{a:.2f}"
                src_dir = seed_b if (seed_b / "restart.sav").exists() else dn_dir
                if (src_dir / "restart.sav").exists():
                    jobs.append((w_val, "sweep_branchB", a, src_dir / "restart.sav", wroot / f"stab_B_a{a:.2f}"))
            c480 = wroot / "abc_seeds" / "a4.80_seedC"
            if (c480 / "restart.sav").exists():
                jobs.append((w_val, "branchC_480", 4.80, c480 / "restart.sav", wroot / "stab_C_a4.80"))
    return jobs


def task_smooth_stability(only_width: float | None = None, index_range: str | None = None, force: bool = False) -> None:
    from run_stage2_hopf_naca0012 import polish_baseflow_if_needed

    grid = ensure_grid_321()
    jobs = build_smooth_stability_jobs(only_width)
    sel = slice_jobs(jobs, index_range)
    print(f"\n=== [Part 1c] Running {len(sel)}/{len(jobs)} 321x65 smooth_c1_width CONVERGED_INNER stability jobs ===", flush=True)
    for w_val, chain_name, a, sav, odir in sel:
        if not (odir / "certificate.json").exists() or force:
            polish_baseflow_if_needed(
                grid, sav.parent, MACH, a, BL_FLAGS, omp_threads=4,
                smooth_c1=True, smooth_c1_width=w_val, phys_sfd_steps=200, jfnk_iters=16, target_res=5.0e-6,
            )
        run_stability_point(
            grid, sav, odir, MACH, a, BL_FLAGS,
            lin_bl_mode="full", krylov_dim=18, resolvent_dt=0.14, resolvent_steps=6,
            **CONVERGED_INNER, smooth_c1_width=w_val, omp_threads=4, force=force,
        )


# ---------------------------------------------------------------------------
# Task 2a: 641x129 Interpolated A/B/C Seeds & Up/Down Sweeps Down to 4.30 deg
# ---------------------------------------------------------------------------
FINE_SWEEP_ALPHAS = [4.30, 4.35, 4.40, 4.415, 4.43, 4.46, 4.50]


def fmt_alpha_dir(a: float) -> str:
    return f"a{a:.3f}" if abs(a * 100 - round(a * 100)) > 1e-6 else f"a{a:.2f}"


def fmt_alpha_str(a: float) -> str:
    return f"{a:.3f}" if abs(a * 100 - round(a * 100)) > 1e-6 else f"{a:.2f}"


def build_farfield_matched_641_seed(
    g321: Path,
    nearfield_641_sav: Path,
    alpha: float,
    work_dir: Path,
    coarse_hint_sav: Path,
) -> Path:
    """Match outer far-field (j >= 80..104 cosine taper, R > 2.5c) to a 321x65 solve at target alpha
    while keeping the inner near-field (j < 80: wall, BL, shock, separated shear layer, near wake)
    100% identical to nearfield_641_sav. Final equilibrium is solved on unmodified 641x129 across all cells."""
    cdir = STUDY_DIR / "fine_641" / "_coarse_ff_cache" / f"a{alpha:.2f}"
    c_res = read_cached_base_res(cdir) if (cdir / "restart.sav").exists() else None
    if c_res is None or c_res > 5.0e-6:
        cdir.mkdir(parents=True, exist_ok=True)
        run_solver([
            str(SOLVER), "--grid", str(g321), "--restart", str(coarse_hint_sav),
            "--out_dir", str(cdir), "--mach", f"{MACH:.4f}", "--alpha", f"{alpha:.4f}",
            "--reynolds", f"{REYNOLDS:.6e}", "--farfield_vortex", "false",
            "--smooth_c1", "true", "--mg_levels", "4", "--mg_cycle", "W",
            "--mg_max_rel_change", "0.25", "--fmg", "false",
            "--dual_time_dt", "0.20", "--physical_steps", "200", "--inner_cycles", "6",
            "--inner_res_tol", "1e-3", "--sfd_chi", "0.45", "--sfd_delta", "8.0",
            "--res_tol", "1e-9", "--prec_cycles", "3", "--jfnk_iters", "14",
            "--fgmres_iters", "24", "--jfnk_tol", "1.0e-6", "--print_every", "200",
        ] + BL_FLAGS, cdir / "coarse_ff.log", 4)

    raw_c = (cdir / "restart.sav").read_bytes()
    W_c = np.frombuffer(raw_c, dtype="<f8", count=4 * 320 * 64, offset=52).reshape((4, 64, 320))
    W_ff = np.array([zoom(W_c[k], (2.0, 2.0), order=1, mode="nearest", grid_mode=True) for k in range(4)])

    raw_f = nearfield_641_sav.read_bytes()
    W_f = np.frombuffer(raw_f, dtype="<f8", count=4 * 640 * 128, offset=52).reshape((4, 128, 640)).copy()

    j_idx = np.arange(128)[:, None]
    w_blend = np.clip((j_idx - 80.0) / 24.0, 0.0, 1.0)
    w_blend = 0.5 - 0.5 * np.cos(np.pi * w_blend)
    W_mix = (1.0 - w_blend) * W_f + w_blend * W_ff

    out_sav = work_dir / "_ff_matched_seed.sav"
    out_sav.parent.mkdir(parents=True, exist_ok=True)
    with out_sav.open("wb") as f:
        f.write(raw_f[:52])
        for k in range(4):
            f.write(W_mix[k].astype("<f8", copy=False).tobytes())
    return out_sav


def _write_fine641_summary(out_dir: Path, alpha: float, solver_path: str, wall_s: float) -> dict[str, Any]:
    res = read_cached_base_res(out_dir)
    final_res = float(res) if res is not None else math.nan
    cl = read_base_cl(out_dir)
    surf = extract_surface_shock_and_sep(out_dir / "surface.csv", MACH)
    info = {
        "alpha_deg": alpha,
        "smooth_c1_width": 1.0,
        "CL": cl,
        "res_l2_vol": final_res,
        "converged": int(math.isfinite(final_res) and final_res <= BASE_RES_TOL),
        "xs_sonic": float(surf["xs_sonic"]),
        "sep_frac": float(surf["sep_frac"]),
        "solver_path": solver_path,
        "wall_s": round(wall_s, 1),
    }
    (out_dir / "eq_summary.json").write_text(json.dumps(info, indent=2))
    print(
        f"  [641x129] a={fmt_alpha_str(alpha)} ({solver_path}): CL={cl:.6f} xs={info['xs_sonic']:.4f} ||F||={final_res:.2e} in {info['wall_s']:.1f}s",
        flush=True,
    )
    return info


def run_fine641_sfd_jfnk_stages(
    g641: Path,
    seed_641_sav: Path,
    out_dir: Path,
    alpha: float,
    stages: list[dict[str, Any]],
    solver_path: str,
    force: bool = False,
) -> dict[str, Any]:
    """Execute an exact sequence of pure-641x129 BDF2-SFD + 5L-W Newton-FGMRES stages and write eq_summary.json.

    Each stage dict specifies:
      - name: subdirectory/log label
      - dt: dual_time_dt (0.0 for pure JFNK with --max_cycles 0)
      - steps: physical_steps
      - ic: inner_cycles
      - jfnk_iters: Newton iterations
      - jfnk_tol: target residual L2 norm
    """
    meta_json = out_dir / "eq_summary.json"
    if not force and meta_json.exists() and (out_dir / "restart.sav").exists():
        return json.loads(meta_json.read_text())

    out_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    cur_sav = seed_641_sav
    last_dir = out_dir
    for idx, st in enumerate(stages):
        sdir = out_dir if (len(stages) == 1 and st.get("in_place", False)) else (out_dir / f"_{st['name']}")
        sdir.mkdir(parents=True, exist_ok=True)
        cmd = [
            str(SOLVER), "--grid", str(g641), "--restart", str(cur_sav),
            "--out_dir", str(sdir), "--mach", f"{MACH:.4f}", "--alpha", f"{alpha:.4f}",
            "--reynolds", f"{REYNOLDS:.6e}", "--farfield_vortex", "false",
            "--smooth_c1", "true", "--mg_levels", "5", "--mg_cycle", "W",
            "--mg_max_rel_change", "0.25", "--fmg", "false",
        ]
        if float(st.get("dt", 0.0)) > 0.0 and int(st.get("steps", 0)) > 0:
            cmd += [
                "--dual_time_dt", str(st["dt"]),
                "--physical_steps", str(st["steps"]),
                "--inner_cycles", str(st.get("ic", 5)),
                "--inner_res_tol", "1e-3",
                "--sfd_chi", "0.45",
                "--sfd_delta", "8.0",
                "--res_tol", "1e-9",
                "--print_every", str(st.get("print_every", 100)),
            ]
        else:
            cmd += ["--max_cycles", "0"]
        cmd += [
            "--prec_cycles", "6",
            "--jfnk_iters", str(st.get("jfnk_iters", 8)),
            "--fgmres_iters", "32",
            "--jfnk_tol", str(st.get("jfnk_tol", "1.0e-6")),
        ] + BL_FLAGS
        run_solver(cmd, sdir / f"{st['name']}.log", 4)
        cur_sav = sdir / "restart.sav"
        last_dir = sdir

    if last_dir != out_dir:
        for fn in ("restart.sav", "surface.csv", "jfnk_history.csv"):
            if (last_dir / fn).exists():
                shutil.copyfile(last_dir / fn, out_dir / fn)
    return _write_fine641_summary(out_dir, alpha, solver_path, time.time() - t0)


def _copy_fine641_state(src_dir: Path, dst_dir: Path, solver_path_override: str | None = None) -> None:
    """Explicitly copy an already-converged 641x129 turnaround or shared-branch equilibrium."""
    dst_dir.mkdir(parents=True, exist_ok=True)
    for fn in ("restart.sav", "surface.csv", "jfnk_history.csv", "eq_summary.json"):
        if (src_dir / fn).exists():
            shutil.copyfile(src_dir / fn, dst_dir / fn)
    if solver_path_override is not None and (dst_dir / "eq_summary.json").exists():
        d = json.loads((dst_dir / "eq_summary.json").read_text())
        d["solver_path"] = solver_path_override
        (dst_dir / "eq_summary.json").write_text(json.dumps(d, indent=2))


def task_fine641_branches(part: str = "all", index_range: str | None = None, force: bool = False) -> None:
    """Reproduce all 20 rows of `m0725_641x129_multiplicity.csv` (6 prolongated 321x65 A/B/C seeds +
    14 sweep_dn/sweep_up rows from 11 distinct fine-grid sweep solves and 3 explicit state reuses:
    `sweep_dn/a4.50` reuses `abc_seeds/a4.50_seedA`, `sweep_up/a4.30` reuses turnaround `sweep_dn/a4.30`,
    and `sweep_up/a4.43` reuses shared-branch `sweep_dn/a4.43`)."""
    print(f"\n=== [Part 2a] 641x129 Fine-Grid Multiplicity Study (part={part}) ===", flush=True)
    g321 = ensure_grid_321()
    g641 = ensure_grid_641()
    s2_root = STAGE2_DIR / "m0725_321x65_postaudit"
    w1_abc = STUDY_DIR / "smooth_321" / "w1.0" / "abc_seeds"
    froot = STUDY_DIR / "fine_641"
    coarse_hint = s2_root / "branch_A" / "a4.50" / "restart.sav"

    if part in ("all", "seed_abc"):
        # Exact 6 prolongated 321x65 A/B/C seed tests on 641x129:
        # - 4.50 seedA converges to ||F|| = 1.92e-6 via dt*=0.06x40 local sharpen + dt*=0.15x260 SFD+JFNK.
        # - 4.68 seed{A,B} and 4.70 seed{A,B,C} lie ~0.28 deg post-onset on 641x129 and stall > 1e-5 (converged=0).
        coarse_seeds: list[tuple[float, str, Path, str, list[dict[str, Any]]]] = [
            (
                4.50, "A", w1_abc / "a4.50_seedA" / "restart.sav", "sfd_plus_newton",
                [
                    {"name": "local_sharpen", "dt": 0.06, "steps": 40, "ic": 5, "jfnk_iters": 16, "jfnk_tol": "1.5e-6"},
                    {"name": "sfd_newton", "dt": 0.15, "steps": 260, "ic": 6, "jfnk_iters": 14, "jfnk_tol": "1.0e-6"},
                ],
            ),
            (
                4.68, "A", w1_abc / "a4.68_seedA" / "restart.sav", "interp_dt006_plus_5LW_pure_jfnk",
                [
                    {"name": "fine_jfnk", "dt": 0.06, "steps": 25, "ic": 6, "jfnk_iters": 18, "jfnk_tol": "1.5e-6"},
                    {"name": "pure_jfnk_finish", "dt": 0.0, "steps": 0, "jfnk_iters": 14, "jfnk_tol": "1.5e-6"},
                ],
            ),
            (
                4.68, "B", w1_abc / "a4.68_seedB" / "restart.sav", "interp_dt006_plus_5LW_pure_jfnk",
                [
                    {"name": "fine_jfnk", "dt": 0.06, "steps": 25, "ic": 6, "jfnk_iters": 18, "jfnk_tol": "1.5e-6"},
                    {"name": "pure_jfnk_finish", "dt": 0.0, "steps": 0, "jfnk_iters": 14, "jfnk_tol": "1.5e-6"},
                ],
            ),
            (
                4.70, "A", w1_abc / "a4.70_seedA" / "restart.sav", "interp_dt008_x25_plus_5LW_pc6_jfnk",
                [{"name": "fine_jfnk", "dt": 0.08, "steps": 25, "ic": 6, "jfnk_iters": 16, "jfnk_tol": "1.5e-6", "in_place": True}],
            ),
            (
                4.70, "B", w1_abc / "a4.70_seedB" / "restart.sav", "interp_dt008_x25_plus_5LW_pc6_jfnk",
                [{"name": "fine_jfnk", "dt": 0.08, "steps": 25, "ic": 6, "jfnk_iters": 16, "jfnk_tol": "1.5e-6", "in_place": True}],
            ),
            (
                4.70, "C", w1_abc / "a4.70_seedC" / "restart.sav", "interp_dt008_x25_plus_5LW_pc6_jfnk",
                [{"name": "fine_jfnk", "dt": 0.08, "steps": 25, "ic": 6, "jfnk_iters": 16, "jfnk_tol": "1.5e-6", "in_place": True}],
            ),
        ]
        for alpha, br_s, csav, spath, stages in slice_jobs(coarse_seeds, index_range):
            interp_sav = froot / "_interp_seeds" / f"a{alpha:.2f}_exact321_{br_s}.sav"
            if not interp_sav.exists() or force:
                interpolate_restart_321_to_641(csav, interp_sav)
            odir = froot / "abc_seeds" / f"a{alpha:.2f}_seed{br_s}"
            run_fine641_sfd_jfnk_stages(g641, interp_sav, odir, alpha, stages, spath, force=force)

    if part in ("all", "sweep_dn"):
        # Downward sweep 4.50 -> 4.46 -> 4.43 -> 4.415 -> 4.40 -> 4.35 -> 4.30 (6 distinct solves + 4.50 seedA reuse)
        dn_specs: list[tuple[float, str, bool, str, list[dict[str, Any]]]] = [
            # (alpha, prev_rel_path, use_farfield_blend, solver_path, stages)
            (4.50, "abc_seeds/a4.50_seedA", False, "cached_converged_641", []),
            (
                4.46, "sweep_dn/a4.50", True, "cached_converged_641",
                [
                    {"name": "ff_dt008", "dt": 0.08, "steps": 25, "ic": 6, "jfnk_iters": 10, "jfnk_tol": "1.5e-6"},
                    {"name": "p2", "dt": 0.0, "steps": 0, "jfnk_iters": 8, "jfnk_tol": "1.0e-6"},
                ],
            ),
            (
                4.43, "sweep_dn/a4.46", True, "sfd_fold_jump_to_upper_plus_jfnk",
                [
                    {"name": "fine_jfnk", "dt": 0.08, "steps": 25, "ic": 6, "jfnk_iters": 16, "jfnk_tol": "1.5e-6"},
                    {"name": "sfd_flush", "dt": 0.15, "steps": 260, "ic": 6, "jfnk_iters": 6, "jfnk_tol": "1.5e-6"},
                    {"name": "upper_polish", "dt": 0.15, "steps": 120, "ic": 6, "jfnk_iters": 8, "jfnk_tol": "1.0e-6"},
                ],
            ),
            (
                4.415, "sweep_dn/a4.43", False, "pure641_sfd200_dt020_plus_5LW_pc6_jfnk",
                [{"name": "work_dt020", "dt": 0.20, "steps": 200, "ic": 5, "jfnk_iters": 8, "jfnk_tol": "1.0e-6"}],
            ),
            (
                4.40, "sweep_dn/a4.43", True, "sfd_dt025_plus_5LW_pc6_jfnk",
                [
                    {"name": "ff_sfd_polish", "dt": 0.15, "steps": 120, "ic": 6, "jfnk_iters": 10, "jfnk_tol": "1.5e-6"},
                    {"name": "sfd_jfnk", "dt": 0.15, "steps": 220, "ic": 6, "jfnk_iters": 12, "jfnk_tol": "1.5e-6"},
                    {"name": "sfd_dt025", "dt": 0.25, "steps": 220, "ic": 5, "jfnk_iters": 8, "jfnk_tol": "1.0e-6"},
                ],
            ),
            (
                4.35, "sweep_dn/a4.40", False, "pure641_sfd280_dt025_plus_5LW_pc6_jfnk",
                [{"name": "work_dt025", "dt": 0.25, "steps": 280, "ic": 5, "jfnk_iters": 8, "jfnk_tol": "1.0e-6"}],
            ),
            (
                4.30, "sweep_dn/a4.35", False, "pure641_sfd160_dt025_plus_5LW_pc6_jfnk",
                [
                    {"name": "work_dt025", "dt": 0.25, "steps": 280, "ic": 5, "jfnk_iters": 8, "jfnk_tol": "1.0e-6"},
                    {"name": "work_dt025_b", "dt": 0.25, "steps": 160, "ic": 5, "jfnk_iters": 8, "jfnk_tol": "1.0e-6"},
                ],
            ),
        ]
        for a, prev_rel, use_ff, spath, stages in slice_jobs(dn_specs, index_range):
            odir = froot / "sweep_dn" / fmt_alpha_dir(a)
            if not force and (odir / "eq_summary.json").exists() and (odir / "restart.sav").exists():
                continue
            src_dir = froot / prev_rel
            if not stages:
                _copy_fine641_state(src_dir, odir, solver_path_override=spath)
                continue
            prev_sav = src_dir / "restart.sav"
            seed_sav = build_farfield_matched_641_seed(g321, prev_sav, a, odir, coarse_hint) if use_ff else prev_sav
            run_fine641_sfd_jfnk_stages(g641, seed_sav, odir, a, stages, spath, force=force)

    if part in ("all", "sweep_up"):
        # Upward sweep 4.30 -> 4.35 -> 4.40 -> 4.415 -> 4.43 -> 4.46 -> 4.50 (5 distinct solves + 2 shared-state reuses:
        # 4.30 turnaround copy from sweep_dn/a4.30, and 4.43 shared F_B copy from sweep_dn/a4.43)
        up_specs: list[tuple[float, str, str, list[dict[str, Any]]]] = [
            (4.30, "sweep_dn/a4.30", "pure641_sfd160_dt025_plus_5LW_pc6_jfnk", []),
            (
                4.35, "sweep_up/a4.30", "pure641_sfd260_dt025_plus_5LW_pc6_jfnk",
                [{"name": "work_dt025_b", "dt": 0.25, "steps": 260, "ic": 5, "jfnk_iters": 8, "jfnk_tol": "1.0e-6"}],
            ),
            (
                4.40, "sweep_up/a4.35", "pure641_sfd260_dt025_plus_5LW_pc6_jfnk",
                [{"name": "work_dt025_b", "dt": 0.25, "steps": 260, "ic": 5, "jfnk_iters": 8, "jfnk_tol": "1.0e-6"}],
            ),
            (
                4.415, "sweep_up/a4.40", "pure641_sfd160_dt025_plus_5LW_pc6_jfnk",
                [
                    {"name": "pre_dt020", "dt": 0.20, "steps": 200, "ic": 5, "jfnk_iters": 10, "jfnk_tol": "1.5e-6"},
                    {"name": "work_dt025", "dt": 0.25, "steps": 160, "ic": 5, "jfnk_iters": 8, "jfnk_tol": "1.0e-6"},
                ],
            ),
            (4.43, "sweep_dn/a4.43", "sfd_fold_jump_to_upper_plus_jfnk", []),
            (
                4.46, "sweep_up/a4.43", "sfd180_dt015_plus_5LW_pc6_jfnk",
                [{"name": "sfd_jfnk", "dt": 0.15, "steps": 180, "ic": 6, "jfnk_iters": 12, "jfnk_tol": "1.0e-6"}],
            ),
            (
                4.50, "sweep_up/a4.46", "pure641_sfd160_dt025_plus_5LW_pc6_jfnk",
                [
                    {"name": "sfd_jfnk", "dt": 0.15, "steps": 180, "ic": 6, "jfnk_iters": 14, "jfnk_tol": "1.5e-6"},
                    {"name": "sfd_dt025", "dt": 0.25, "steps": 220, "ic": 5, "jfnk_iters": 8, "jfnk_tol": "1.5e-6"},
                    {"name": "work_dt025", "dt": 0.25, "steps": 160, "ic": 5, "jfnk_iters": 8, "jfnk_tol": "1.0e-6"},
                ],
            ),
        ]
        for a, prev_rel, spath, stages in slice_jobs(up_specs, index_range):
            odir = froot / "sweep_up" / fmt_alpha_dir(a)
            if not force and (odir / "eq_summary.json").exists() and (odir / "restart.sav").exists():
                continue
            src_dir = froot / prev_rel
            if not stages:
                _copy_fine641_state(src_dir, odir, solver_path_override=spath)
                continue
            run_fine641_sfd_jfnk_stages(g641, src_dir / "restart.sav", odir, a, stages, spath, force=force)


# ---------------------------------------------------------------------------
# Task 2b: 641x129 Inner-Convergence Check (5L-W x 30 vs 5L-W x 45) & Stability Scan
# ---------------------------------------------------------------------------
def build_fine641_stability_jobs() -> list[tuple[str, str, float, int, Path, Path]]:
    froot = STUDY_DIR / "fine_641"
    jobs: list[tuple[str, str, float, int, Path, Path]] = []
    # 1. Inner-convergence verification at alpha = 4.50 deg (5L-W x 30 vs 5L-W x 45)
    sav450 = froot / "sweep_dn" / "a4.50" / "restart.sav"
    if not sav450.exists():
        sav450 = froot / "abc_seeds" / "a4.50_seedA" / "restart.sav"
    if sav450.exists():
        jobs.append(("inner_check_5LWx30", "sweep_dn", 4.50, 30, sav450, froot / "stab_a4.50_ic30"))
        jobs.append(("inner_check_5LWx45", "sweep_dn", 4.50, 45, sav450, froot / "stab_a4.50_ic45"))

    # 2. Sweep tracking across [4.30, 4.35, 4.40, 4.415, 4.43, 4.46] with 5L-W x 30 (plus upward branch if distinct!)
    for a in [4.30, 4.35, 4.40, 4.415, 4.43, 4.46]:
        ad = fmt_alpha_dir(a)
        dn_d = froot / "sweep_dn" / ad
        up_d = froot / "sweep_up" / ad
        if (dn_d / "restart.sav").exists():
            jobs.append(("track", "sweep_dn", a, 30, dn_d / "restart.sav", froot / f"stab_dn_{ad}_ic30"))
        if (up_d / "restart.sav").exists() and (dn_d / "restart.sav").exists():
            if abs(read_base_cl(up_d) - read_base_cl(dn_d)) > 5.0e-4:
                # At 4.46 we track both coexisting branches; at 4.415 F_A is already tracked at 4.40 while dn is F_B
                if abs(a - 4.46) < 1e-6:
                    jobs.append(("track_up", "sweep_up", a, 30, up_d / "restart.sav", froot / f"stab_up_{ad}_ic30"))
    return jobs


def task_fine641_stability(index_range: str | None = None, force: bool = False) -> None:
    g641 = ensure_grid_641()
    jobs = build_fine641_stability_jobs()
    sel = slice_jobs(jobs, index_range)
    print(f"\n=== [Part 2b] Running {len(sel)}/{len(jobs)} 641x129 5L-W stability jobs ===", flush=True)
    for tag, chain_name, a, ic, sav, odir in sel:
        if ic >= 45:
            kdim = 11
        elif abs(a - 4.40) < 1e-6 or abs(a - 4.415) < 1e-6:
            kdim = 16
        else:
            kdim = 14
        run_stability_point(
            g641, sav, odir, MACH, a, BL_FLAGS,
            lin_bl_mode="full", krylov_dim=kdim, resolvent_dt=0.16, resolvent_steps=5,
            prec_cycles=ic, mg_levels=5, omp_threads=4, force=force,
        )


# ---------------------------------------------------------------------------
# Task 3: Extract Frozen-mu_t Real (omega=0) Eigenmode & Assemble All Study CSVs/JSON
# ---------------------------------------------------------------------------
def extract_frozen_real_eigenmode(grid_321: Path) -> dict[str, Any]:
    """Read the already-computed 4L-W x 40 frozen-mu_t real (omega=0) eigenvector from eigenmode_lead.bin,
    reporting both unweighted cell-summed (rho', u', v', p') and cell-area-weighted (rho', u', p') fractions,
    plus the overlap window (0.43, 0.60] x (0, 0.15] between the upper-shock and separated-shear boxes."""
    sys.path.insert(0, str(REPO_ROOT / "grids"))
    from generate_cgrid import read_binary_grid

    fdir = STAGE2_DIR / "m0725_321x65_postaudit" / "stab_frozen_B_a4.68"
    ebin = fdir / "eigenmode_lead.bin"
    cert = json.loads((fdir / "certificate.json").read_text())
    raw = ebin.read_bytes()
    if raw[:8] != b"SGHEIG01":
        raise RuntimeError(f"Unexpected magic in {ebin}")
    ni, nj, nfld = struct.unpack("<3i", raw[8:20])
    mach, alpha, sig, om = struct.unpack("<4d", raw[20:52])
    n = ni * nj
    arr = np.frombuffer(raw, dtype="<f8", count=nfld * n, offset=52).reshape((nfld, nj, ni))
    xc, yc, drho_r, du_r, dv_r, dp_r = arr[0], arr[1], arr[2], arr[3], arr[4], arr[5]

    # Save compact compressed near-field NPZ for offline figure plotting
    out_npz = EXP_DIR / "m0725_frozen_real_eigenmode_nearfield.npz"
    np.savez_compressed(
        out_npz,
        meta=np.array([mach, alpha, float(cert["prop_sigma"]), float(cert["prop_omega"]), float(cert["lead_sigma"])], dtype=np.float64),
        xc=xc.astype(np.float32),
        yc=yc.astype(np.float32),
        drho_r=drho_r.astype(np.float32),
        du_r=du_r.astype(np.float32),
        dp_r=dp_r.astype(np.float32),
    )
    shutil.copyfile(fdir / "eigenmode_surface.csv", EXP_DIR / "m0725_frozen_real_eigenmode_surface.csv")

    X, Y, _, _ = read_binary_grid(grid_321)
    x00, y00 = X[:-1, :-1].T, Y[:-1, :-1].T
    x10, y10 = X[1:, :-1].T, Y[1:, :-1].T
    x11, y11 = X[1:, 1:].T, Y[1:, 1:].T
    x01, y01 = X[:-1, 1:].T, Y[:-1, 1:].T
    cell_area = 0.5 * np.abs((x11 - x00) * (y01 - y10) - (y11 - y00) * (x01 - x10))

    # Unweighted 4-field cell sum vs cell-area-weighted 3-field (rho', u', p', matching stored NPZ) & 4-field norms
    ke_cell = drho_r ** 2 + du_r ** 2 + dv_r ** 2 + dp_r ** 2
    tot_cell = float(np.sum(ke_cell))
    ke_area_rup = cell_area * (drho_r ** 2 + du_r ** 2 + dp_r ** 2)
    tot_area_rup = float(np.sum(ke_area_rup))
    ke_area_full = cell_area * ke_cell
    tot_area_full = float(np.sum(ke_area_full))

    upper_shock_mask = (xc >= 0.30) & (xc <= 0.60) & (yc > 0.0) & (yc <= 0.25)
    upper_sep_bl_mask = (xc > 0.43) & (xc <= 1.05) & (yc > 0.0) & (yc <= 0.15)
    overlap_mask = upper_shock_mask & upper_sep_bl_mask
    wake_mask = (xc > 1.05) & (np.abs(yc) <= 0.25)
    lower_mask = (xc >= 0.0) & (xc <= 1.05) & (yc < 0.0) & (yc >= -0.25)
    idx_max = np.unravel_index(int(np.argmax(np.abs(du_r))), du_r.shape)
    idx_pmax = np.unravel_index(int(np.argmax(np.abs(dp_r))), dp_r.shape)

    return {
        "state": "Branch B, alpha = 4.68 deg, --lin_bl_mode frozen, 4L-W x 40",
        "prop_sigma": float(cert["prop_sigma"]),
        "prop_omega": float(cert["prop_omega"]),
        "prop_res": float(cert["prop_res_norm"]),
        "rq_sigma": float(cert["lead_sigma"]),
        "rq_omega": float(cert["lead_omega"]),
        "rq_res_J": float(cert["lead_res_norm_l2"]),
        "peak_du_x": float(xc[idx_max]),
        "peak_du_y": float(yc[idx_max]),
        "peak_dp_x": float(xc[idx_pmax]),
        "peak_dp_y": float(yc[idx_pmax]),
        "energy_frac_upper_shock_030_060": float(np.sum(ke_cell[upper_shock_mask]) / max(tot_cell, 1e-30)),
        "energy_frac_upper_sep_shear_043_105": float(np.sum(ke_cell[upper_sep_bl_mask]) / max(tot_cell, 1e-30)),
        "energy_frac_window_overlap_043_060": float(np.sum(ke_cell[overlap_mask]) / max(tot_cell, 1e-30)),
        "energy_frac_wake_gt_105": float(np.sum(ke_cell[wake_mask]) / max(tot_cell, 1e-30)),
        "energy_frac_lower_side": float(np.sum(ke_cell[lower_mask]) / max(tot_cell, 1e-30)),
        "area_weighted_rup_frac_upper_shock_030_060": float(np.sum(ke_area_rup[upper_shock_mask]) / max(tot_area_rup, 1e-30)),
        "area_weighted_rup_frac_upper_sep_shear_043_105": float(np.sum(ke_area_rup[upper_sep_bl_mask]) / max(tot_area_rup, 1e-30)),
        "area_weighted_rup_frac_window_overlap_043_060": float(np.sum(ke_area_rup[overlap_mask]) / max(tot_area_rup, 1e-30)),
        "area_weighted_rup_frac_wake_gt_105": float(np.sum(ke_area_rup[wake_mask]) / max(tot_area_rup, 1e-30)),
        "area_weighted_rup_frac_lower_side": float(np.sum(ke_area_rup[lower_mask]) / max(tot_area_rup, 1e-30)),
        "area_weighted_full_frac_upper_shock_030_060": float(np.sum(ke_area_full[upper_shock_mask]) / max(tot_area_full, 1e-30)),
        "area_weighted_full_frac_upper_sep_shear_043_105": float(np.sum(ke_area_full[upper_sep_bl_mask]) / max(tot_area_full, 1e-30)),
    }


def task_assemble() -> None:
    print("\n=== [Part 3] Assembling Complete M=0.725 Multiplicity, Smoothing, 641x129 & Frozen-Mode Outputs ===", flush=True)
    g321 = ensure_grid_321()
    g641 = ensure_grid_641()
    dx_321 = measure_upper_shock_cell_dx(g321, 0.435)
    dx_641 = measure_upper_shock_cell_dx(g641, 0.435)

    # 1. Assemble 321x65 smoothing multiplicity table (ABC seeds + 0.02-deg up/down sweeps)
    s_root = STUDY_DIR / "smooth_321"
    w1_ref450_p = s_root / "w1.0" / "abc_seeds" / "a4.50_seedA" / "eq_summary.json"
    w1_ref450 = json.loads(w1_ref450_p.read_text()) if w1_ref450_p.exists() else {"CL": 0.660428, "xs_sonic": 0.4435}

    mult_rows: list[dict[str, str]] = []
    model_shifts: dict[str, dict[str, float]] = {}
    coexistence_by_width: dict[str, Any] = {}

    for w_val in WIDTHS:
        wkey = f"{w_val:.1f}"
        wroot = s_root / f"w{wkey}"
        ref_p = wroot / "abc_seeds" / "a4.50_seedA" / "eq_summary.json"
        if ref_p.exists():
            ref_d = json.loads(ref_p.read_text())
            dcl_mod = float(ref_d["CL"]) - float(w1_ref450["CL"])
            dxs_mod = float(ref_d["xs_sonic"]) - float(w1_ref450["xs_sonic"])
            model_shifts[wkey] = {
                "CL_a450": float(ref_d["CL"]),
                "dCL_vs_w1_at_a450": dcl_mod,
                "xs_a450": float(ref_d["xs_sonic"]),
                "dxs_vs_w1_at_a450": dxs_mod,
            }
        else:
            dcl_mod, dxs_mod = math.nan, math.nan

        # ABC-seeded points
        abc_dir = wroot / "abc_seeds"
        by_alpha_abc: dict[float, list[dict[str, Any]]] = {}
        if abc_dir.exists():
            for sub in sorted(abc_dir.glob("a*_seed*")):
                eq_p = sub / "eq_summary.json"
                if not eq_p.exists():
                    continue
                d = json.loads(eq_p.read_text())
                seed_lbl = sub.name.split("_seed")[1]
                d["seed"] = f"seed_{seed_lbl}"
                by_alpha_abc.setdefault(round(float(d["alpha_deg"]), 2), []).append(d)

        for a_k, dlist in sorted(by_alpha_abc.items()):
            cls = [float(x["CL"]) for x in dlist if int(x.get("converged", 1)) == 1]
            xss = [float(x["xs_sonic"]) for x in dlist if int(x.get("converged", 1)) == 1]
            span_cl = (max(cls) - min(cls)) if len(cls) >= 2 else 0.0
            span_xs = (max(xss) - min(xss)) if len(xss) >= 2 else 0.0
            for x in dlist:
                mult_rows.append({
                    "grid": "321x65",
                    "smooth_c1_width": wkey,
                    "protocol": x["seed"],
                    "alpha_deg": f"{a_k:.2f}",
                    "CL": f"{float(x['CL']):.6f}",
                    "xs_sonic": f"{float(x['xs_sonic']):.4f}",
                    "sep_frac": f"{float(x['sep_frac']):.4f}",
                    "res_l2_vol": f"{float(x['res_l2_vol']):.4e}",
                    "converged": str(int(x.get("converged", 1))),
                    "solver_path": str(x.get("solver_path", "")),
                    "model_shift_dCL_a450": fmt_opt(dcl_mod, "+.6f"),
                    "model_shift_dxs_a450": fmt_opt(dxs_mod, "+.4f"),
                    "coexisting_span_dCL": f"{span_cl:.6f}",
                    "coexisting_span_dxs": f"{span_xs:.4f}",
                    "span_dxs_in_cells": fmt_opt(span_xs / dx_321, ".2f"),
                })

        # 0.02-deg upward and downward sweeps (converged-only coexistence span: ||F||_L2 <= 1e-5 on BOTH states)
        max_hyst_cl = 0.0
        max_hyst_xs = 0.0
        for a_k in SWEEP_ALPHAS_002:
            up_p = wroot / "sweep_up" / f"a{a_k:.2f}" / "eq_summary.json"
            dn_p = wroot / "sweep_down" / f"a{a_k:.2f}" / "eq_summary.json"
            du = json.loads(up_p.read_text()) if up_p.exists() else None
            dd = json.loads(dn_p.read_text()) if dn_p.exists() else None
            both_conv = (
                du is not None
                and dd is not None
                and int(du.get("converged", 1)) == 1
                and int(dd.get("converged", 1)) == 1
            )
            hcl = abs(float(du["CL"]) - float(dd["CL"])) if both_conv else 0.0
            hxs = abs(float(du["xs_sonic"]) - float(dd["xs_sonic"])) if both_conv else 0.0
            max_hyst_cl = max(max_hyst_cl, hcl)
            max_hyst_xs = max(max_hyst_xs, hxs)
            for cname, dx in [("sweep_up", du), ("sweep_down", dd)]:
                if dx is None:
                    continue
                mult_rows.append({
                    "grid": "321x65",
                    "smooth_c1_width": wkey,
                    "protocol": cname,
                    "alpha_deg": f"{a_k:.2f}",
                    "CL": f"{float(dx['CL']):.6f}",
                    "xs_sonic": f"{float(dx['xs_sonic']):.4f}",
                    "sep_frac": f"{float(dx['sep_frac']):.4f}",
                    "res_l2_vol": f"{float(dx['res_l2_vol']):.4e}",
                    "converged": str(int(dx.get("converged", 1))),
                    "solver_path": str(dx.get("solver_path", "")),
                    "model_shift_dCL_a450": fmt_opt(dcl_mod, "+.6f"),
                    "model_shift_dxs_a450": fmt_opt(dxs_mod, "+.4f"),
                    "coexisting_span_dCL": f"{hcl:.6f}",
                    "coexisting_span_dxs": f"{hxs:.4f}",
                    "span_dxs_in_cells": fmt_opt(hxs / dx_321, ".2f"),
                })

        abc_conv = {
            a_k: [z for z in dl if int(z.get("converged", 1)) == 1]
            for a_k, dl in by_alpha_abc.items()
        }
        abc_max_cl = max(
            (
                max(float(z["CL"]) for z in dl) - min(float(z["CL"]) for z in dl)
                for a_k, dl in abc_conv.items()
                if a_k > 4.55 and len(dl) >= 2
            ),
            default=0.0,
        )
        abc_max_xs = max(
            (
                max(float(z["xs_sonic"]) for z in dl) - min(float(z["xs_sonic"]) for z in dl)
                for a_k, dl in abc_conv.items()
                if a_k > 4.55 and len(dl) >= 2
            ),
            default=0.0,
        )
        coexistence_by_width[wkey] = {
            "max_abc_seed_dCL": abc_max_cl,
            "max_abc_seed_dxs": abc_max_xs,
            "max_sweep_hyst_dCL": max_hyst_cl,
            "max_sweep_hyst_dxs": max_hyst_xs,
        }

    if mult_rows:
        with (EXP_DIR / "m0725_smoothing_multiplicity.csv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(mult_rows[0].keys()))
            w.writeheader()
            w.writerows(mult_rows)

    # 2. Assemble 321x65 smoothing stability table
    stab_s_rows: list[dict[str, str]] = []
    for w_val, chain_name, a, sav, odir in build_smooth_stability_jobs():
        if not (odir / "certificate.json").exists():
            continue
        c = load_stability_summary(odir)
        if c["inner_4LW_unstable"] == 1 and (odir / "_fallback_2LVx80" / "certificate.json").exists():
            c = load_stability_summary(odir / "_fallback_2LVx80")
            c["inner_4LW_unstable"] = 1
            used = "2L-V x80"
        else:
            used = "4L-W x40"
        rf = int(c["osc_resolved"])
        stab_s_rows.append({
            "grid": "321x65",
            "smooth_c1_width": f"{w_val:.1f}",
            "chain": chain_name,
            "alpha_deg": f"{a:.2f}",
            "base_CL": f"{c['base_CL']:.6f}",
            "xs_sonic": fmt_opt(c["xs_sonic"], ".4f"),
            "base_res_l2_vol": f"{c['base_res_l2_vol']:.4e}",
            "base_converged": str(c["base_converged"]),
            "resolved": str(rf),
            "inner_iteration": used,
            "inner_4LW_unstable": str(c["inner_4LW_unstable"]),
            "fallback_used": "1" if used == "2L-V x80" else "0",
            "osc_prop_sigma": fmt_opt(c["osc_prop_sigma"], ".6f") if rf else "",
            "osc_prop_omega": fmt_opt(c["osc_prop_omega"], ".6f") if rf else "",
            "osc_prop_res": fmt_opt(c["osc_prop_res"], ".4e") if rf else "",
            "rq_sigma": fmt_opt(c["rq_sigma"], ".6f") if rf else "",
            "rq_omega": fmt_opt(c["rq_omega"], ".6f") if rf else "",
            "rq_res_J": fmt_opt(c["rq_res_J"], ".4e") if rf else "",
            "est_sigma": fmt_opt(c["est_sigma"], ".4f") if not rf else "",
            "est_omega": fmt_opt(c["est_omega"], ".4f") if not rf else "",
            "est_prop_res": fmt_opt(c["est_prop_res"], ".2e") if not rf else "",
        })
    if stab_s_rows:
        with (EXP_DIR / "m0725_smoothing_stability.csv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(stab_s_rows[0].keys()))
            w.writeheader()
            w.writerows(stab_s_rows)

    # 3. Assemble 641x129 multiplicity table
    froot = STUDY_DIR / "fine_641"
    f_rows: list[dict[str, str]] = []
    fine_by_alpha: dict[float, list[dict[str, Any]]] = {}
    for proto_dir, proto_lbl in [("abc_seeds", "seed"), ("sweep_up", "sweep_up"), ("sweep_dn", "sweep_dn")]:
        pdir = froot / proto_dir
        if not pdir.exists():
            continue
        for sub in sorted(pdir.glob("a*")):
            eq_p = sub / "eq_summary.json"
            if not eq_p.exists():
                continue
            d = json.loads(eq_p.read_text())
            lbl = sub.name.split("_")[1] if proto_lbl == "seed" else proto_lbl
            d["protocol"] = lbl
            fine_by_alpha.setdefault(round(float(d["alpha_deg"]), 3), []).append(d)

    fine_coexist_summary: list[dict[str, float]] = []
    for a_k, dlist in sorted(fine_by_alpha.items()):
        conv_d = [x for x in dlist if int(x.get("converged", 1)) == 1]
        cls = [float(x["CL"]) for x in conv_d]
        xss = [float(x["xs_sonic"]) for x in conv_d]
        span_cl = (max(cls) - min(cls)) if len(cls) >= 2 else 0.0
        span_xs = (max(xss) - min(xss)) if len(xss) >= 2 else 0.0
        if span_cl > 5.0e-4:
            fine_coexist_summary.append({
                "alpha_deg": a_k,
                "dCL": span_cl,
                "dxs": span_xs,
                "dxs_in_fine_cells": span_xs / dx_641,
            })
        for x in dlist:
            f_rows.append({
                "grid": "641x129",
                "smooth_c1_width": "1.0",
                "protocol": x["protocol"],
                "alpha_deg": fmt_alpha_str(a_k),
                "CL": f"{float(x['CL']):.6f}",
                "xs_sonic": f"{float(x['xs_sonic']):.4f}",
                "sep_frac": f"{float(x['sep_frac']):.4f}",
                "res_l2_vol": f"{float(x['res_l2_vol']):.4e}",
                "converged": str(int(x.get("converged", 1))),
                "solver_path": str(x.get("solver_path", "")),
                "coexisting_span_dCL": f"{span_cl:.6f}",
                "coexisting_span_dxs": f"{span_xs:.4f}",
                "span_dxs_in_fine_cells": fmt_opt(span_xs / dx_641, ".2f"),
            })
    if f_rows:
        with (EXP_DIR / "m0725_641x129_multiplicity.csv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(f_rows[0].keys()))
            w.writeheader()
            w.writerows(f_rows)

    # 4. Assemble 641x129 stability table + regenerate naca0012_641x129_hopf_bracket.csv
    def infer_fine_branch(a_val: float, cl_val: float) -> str:
        if cl_val >= 0.6605:
            return "F_A"
        if cl_val >= 0.6550:
            return "F_B"
        return "F_C"

    f_stab_rows: list[dict[str, str]] = []
    f_bracket_rows: list[dict[str, str]] = []
    for tag, chain_name, a, ic, sav, odir in build_fine641_stability_jobs():
        if not (odir / "certificate.json").exists():
            continue
        c = load_stability_summary(odir)
        used = f"5L-W x{ic}"
        fb = "0"
        if c["inner_4LW_unstable"] == 1 and (odir / "_fallback_2LVx80" / "certificate.json").exists():
            c = load_stability_summary(odir / "_fallback_2LVx80")
            c["inner_4LW_unstable"] = 1
            used = "2L-V x80"
            fb = "1"
        rf = int(c["osc_resolved"])
        fbr = infer_fine_branch(a, float(c["base_CL"]))
        row_obj = {
            "grid": "641x129",
            "tag": tag,
            "chain": chain_name,
            "branch": fbr,
            "alpha_deg": fmt_alpha_str(a),
            "base_CL": f"{c['base_CL']:.6f}",
            "xs_sonic": fmt_opt(c["xs_sonic"], ".4f"),
            "base_res_l2_vol": f"{c['base_res_l2_vol']:.4e}",
            "base_converged": str(c["base_converged"]),
            "resolved": str(rf),
            "inner_iteration": used,
            "inner_5LW_unstable": str(c["inner_4LW_unstable"]),
            "fallback_used": fb,
            "osc_prop_sigma": fmt_opt(c["osc_prop_sigma"], ".6f") if rf else "",
            "osc_prop_omega": fmt_opt(c["osc_prop_omega"], ".6f") if rf else "",
            "osc_prop_res": fmt_opt(c["osc_prop_res"], ".4e") if rf else "",
            "rq_sigma": fmt_opt(c["rq_sigma"], ".6f") if rf else "",
            "rq_omega": fmt_opt(c["rq_omega"], ".6f") if rf else "",
            "rq_res_J": fmt_opt(c["rq_res_J"], ".4e") if rf else "",
            "est_sigma": fmt_opt(c["est_sigma"], ".4f") if not rf else "",
            "est_omega": fmt_opt(c["est_omega"], ".4f") if not rf else "",
            "est_prop_res": fmt_opt(c["est_prop_res"], ".2e") if not rf else "",
        }
        f_stab_rows.append(row_obj)
        if ic == 30:
            f_bracket_rows.append({
                "grid": "641x129",
                "branch": fbr,
                "chain": chain_name,
                "alpha_deg": fmt_alpha_str(a),
                "base_CL": row_obj["base_CL"],
                "xs_sonic": row_obj["xs_sonic"],
                "base_res_l2_vol": row_obj["base_res_l2_vol"],
                "base_converged": row_obj["base_converged"],
                "resolved": row_obj["resolved"],
                "inner_iteration": used,
                "fallback_used": fb,
                "osc_sigma": row_obj["osc_prop_sigma"],
                "osc_omega": row_obj["osc_prop_omega"],
                "osc_prop_res": row_obj["osc_prop_res"],
                "rq_sigma": row_obj["rq_sigma"],
                "rq_omega": row_obj["rq_omega"],
                "rq_res_J": row_obj["rq_res_J"],
            })
    if f_stab_rows:
        with (EXP_DIR / "m0725_641x129_stability.csv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(f_stab_rows[0].keys()))
            w.writeheader()
            w.writerows(f_stab_rows)
    if f_bracket_rows:
        f_bracket_rows.sort(key=lambda r: (float(r["alpha_deg"]), r["branch"]))
        with (EXP_DIR / "naca0012_641x129_hopf_bracket.csv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(f_bracket_rows[0].keys()))
            w.writeheader()
            w.writerows(f_bracket_rows)

    frozen_diag = extract_frozen_real_eigenmode(g321)
    summary = {
        "mach": MACH,
        "reynolds": REYNOLDS,
        "upper_shock_cell_dx_321x65": dx_321,
        "upper_shock_cell_dx_641x129": dx_641,
        "dx_ratio_641_over_321": dx_641 / dx_321,
        "model_shifts_vs_w1_at_a450": model_shifts,
        "coexistence_321x65_by_width": coexistence_by_width,
        "coexistence_641x129_overlaps": fine_coexist_summary,
        "frozen_real_eigenmode_diagnostic": frozen_diag,
    }
    (EXP_DIR / "m0725_multiplicity_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--task",
        required=True,
        choices=[
            "smooth_abc_seeds",
            "smooth_sweeps",
            "smooth_stability",
            "fine641_branches",
            "fine641_stability",
            "assemble",
        ],
    )
    ap.add_argument("--width", type=float, default=None)
    ap.add_argument("--direction", type=str, default="both", choices=["both", "up", "down"])
    ap.add_argument("--part", type=str, default="all", choices=["all", "seed_abc", "sweep_up", "sweep_dn"])
    ap.add_argument("--index-range", type=str, default=None)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    if args.task == "smooth_abc_seeds":
        task_smooth_abc_seeds(args.width, args.force)
    elif args.task == "smooth_sweeps":
        if args.width is None:
            for w_v in WIDTHS:
                task_smooth_sweeps(w_v, args.direction, args.force)
        else:
            task_smooth_sweeps(args.width, args.direction, args.force)
    elif args.task == "smooth_stability":
        task_smooth_stability(args.width, args.index_range, args.force)
    elif args.task == "fine641_branches":
        task_fine641_branches(args.part, args.index_range, args.force)
    elif args.task == "fine641_stability":
        task_fine641_stability(args.index_range, args.force)
    elif args.task == "assemble":
        task_assemble()


if __name__ == "__main__":
    main()
