#!/usr/bin/env python3
"""Phase 3 Master Runner: Multi-Mach Buffet-Onset Sweeps (Figs. 1-8), Flow Snapshots & Operator-Invariance Study.

Stages:
  --stage mach_sweeps    : 0.1-deg alpha-continuation sweeps across M = 0.700, 0.725, 0.750, 0.775, 0.800
                           using primary 2L-V positivity-guarded protocol (C_wk=0.25, bl_peak_interp=true),
                           plus 1L-SG cross-checks on M = 0.775 and M = 0.800 and C_wk=1.0 comparison sweeps.
  --stage snapshots      : Time-resolved surface Cp(x,t)/Cf(x,t) + 2D field.bin dump over one buffet cycle
                           at M = 0.725, alpha = 5.4 deg to verify shock-induced oscillation vs TE vortex shedding.
  --stage operator_study : M = 0.725 operator-invariance & physical-sensitivity sweeps (CFL=3.5/6.5 consistent,
                           stronger IRS cfl_star=2.0, unsmoothed explicit RK5 1L-SG CFL=2.0 IRS=off,
                           k4=1/64, farfield_vortex=true, and compact domain R_far=12c + sigma=2/3).
  --stage export         : Aggregate all Mach sweeps + pilot + mechanism audit + operator study into compact
                           reproducible CSVs under `experiments/phase3_buffet/`.

All transient grids, restarts, logs, and raw run directories remain strictly inside gitignored `build/`.
"""

from __future__ import annotations

import argparse
import csv
import glob
import json
import math
import os
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
EXP_DIR = Path(__file__).resolve().parent
BUILD_DIR = REPO_ROOT / "build"
SOLVER_BIN = BUILD_DIR / "singh_ns"
GRID_DIR = BUILD_DIR / "phase3_grids"
RUNS_DIR = BUILD_DIR / "phase3_runs"

sys.path.insert(0, str(REPO_ROOT / "grids"))
from generate_cgrid import generate_cgrid, write_binary_grid


def ensure_grid(r_far: float = 15.0) -> Path:
    GRID_DIR.mkdir(parents=True, exist_ok=True)
    rf_s = f"{r_far:g}"
    gpath = GRID_DIR / f"cgrid_321x65_y5.0e-6_R{rf_s}_mod_x4_vinokur.x"
    if not gpath.exists():
        X, Y, diag = generate_cgrid(
            n_af=96,
            n_wake=64,
            n_eta=64,
            y1=5e-6,
            r_far=r_far,
            te_mode="mod_x4",
            dist_mode="vinokur",
            ds_le=0.0015,
            ds_te=0.0020,
        )
        write_binary_grid(gpath, X, Y, n_wake=64, grid_type="cgrid")
        with open(gpath.with_suffix(".diag.json"), "w") as f:
            json.dump(diag, f, indent=2)
    return gpath


PRIMARY_2LV_FLAGS: dict[str, Any] = {
    "bl_cwk": 0.25,
    "bl_peak_interp": "true",
    "bl_tau_mode": "tau_max",
    "bl_fmax_mode": "degani_schiff",
    "mg_levels": 2,
    "mg_cycle": "V",
    "mg_coarsest_sweeps": 2,
    "mg_coarse_cfl": 3.5,
    "mg_max_rel_change": 0.25,
    "mg_prolong_relax": 0.75,
}


# Stage 1: Multi-Mach alpha-continuation sweeps for Figures 1-8
MACH_SWEEPS: list[dict[str, Any]] = [
    {
        "series": "M0725_2LV_cwk025",
        "group": "primary_2LV_cwk025",
        "mach": 0.725,
        "r_far": 15.0,
        "alphas": [3.5, 3.7, 3.9, 4.1, 4.3, 4.4, 4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.2, 5.4],
        "max_cycles": 1800,  # 2700 WU (covers Singh Figs. 1-3 0..2000 WU + >=2 full settled periods)
        "flags": dict(PRIMARY_2LV_FLAGS),
    },
    {
        "series": "M0775_2LV_cwk025",
        "group": "primary_2LV_cwk025",
        "mach": 0.775,
        "r_far": 15.0,
        "alphas": [2.2, 2.5, 2.6, 2.7, 2.8, 2.9, 3.0, 3.1, 3.2, 3.3, 3.4, 3.5],
        "max_cycles": 1600,  # 2400 WU (covers Singh Figs. 4, 6a-d 0..1500 WU + >=2 full settled periods)
        "flags": dict(PRIMARY_2LV_FLAGS),
    },
    {
        "series": "M0800_2LV_cwk025",
        "group": "primary_2LV_cwk025",
        "mach": 0.800,
        "r_far": 15.0,
        "alphas": [1.0, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.1, 2.2, 2.3, 2.4, 2.5, 3.0],
        "max_cycles": 1600,  # 2400 WU baseline (extended to 9000 WU in WP2 long-horizon sweep)
        "flags": dict(PRIMARY_2LV_FLAGS),
    },
    {
        "series": "M0700_2LV_cwk025",
        "group": "primary_2LV_cwk025",
        "mach": 0.700,
        "r_far": 15.0,
        "alphas": [4.5, 5.0, 5.2, 5.4, 5.5, 5.6, 5.7, 5.8, 5.9, 6.0, 6.2],
        "max_cycles": 1600,
        "flags": dict(PRIMARY_2LV_FLAGS),
    },
    {
        "series": "M0750_2LV_cwk025",
        "group": "primary_2LV_cwk025",
        "mach": 0.750,
        "r_far": 15.0,
        "alphas": [3.0, 3.3, 3.4, 3.5, 3.6, 3.7, 3.8, 3.9, 4.0, 4.1, 4.2],
        "max_cycles": 1600,
        "flags": dict(PRIMARY_2LV_FLAGS),
    },
    # Single-grid 1L-SG cross-checks on M = 0.725, 0.775, and 0.800
    {
        "series": "M0725_1LSG_cwk025",
        "group": "crosscheck_1LSG_cwk025",
        "mach": 0.725,
        "r_far": 15.0,
        "alphas": [4.5, 4.7, 4.8, 5.0, 5.4],
        "max_cycles": 4000,
        "restart_rel": "mach_sweeps/M0725_2LV_cwk025/alpha_4.40/restart.sav",
        "flags": {
            "bl_cwk": 0.25,
            "bl_peak_interp": "true",
            "mg_levels": 1,
            "fmg": "false",
        },
    },
    {
        "series": "M0775_1LSG_cwk025",
        "group": "crosscheck_1LSG_cwk025",
        "mach": 0.775,
        "r_far": 15.0,
        "alphas": [2.5, 2.7, 2.8, 2.9, 3.0, 3.1, 3.2, 3.3, 3.5],
        "max_cycles": 4000,
        "restart_rel": "mach_sweeps/M0775_2LV_cwk025/alpha_2.20/restart.sav",
        "flags": {
            "bl_cwk": 0.25,
            "bl_peak_interp": "true",
            "mg_levels": 1,
            "fmg": "false",
        },
    },
    {
        "series": "M0800_1LSG_cwk025",
        "group": "crosscheck_1LSG_cwk025",
        "mach": 0.800,
        "r_far": 15.0,
        "alphas": [1.2, 1.4, 1.6, 1.8, 1.9, 2.0, 2.1, 2.2, 2.3, 3.0],
        "max_cycles": 4000,
        "restart_rel": "mach_sweeps/M0800_2LV_cwk025/alpha_1.00/restart.sav",
        "flags": {
            "bl_cwk": 0.25,
            "bl_peak_interp": "true",
            "mg_levels": 1,
            "fmg": "false",
        },
    },
    # C_wk = 1.0 (smooth peak, 4L-W) reference sweeps on M = 0.775 and M = 0.800 (showing over-stabilization across Mach)
    {
        "series": "M0775_4LW_cwk100",
        "group": "overstabilized_4LW_cwk100",
        "mach": 0.775,
        "r_far": 15.0,
        "alphas": [2.5, 2.9, 3.2, 3.5, 4.0],
        "max_cycles": 800,
        "flags": {
            "bl_cwk": 1.0,
            "bl_peak_interp": "true",
            "mg_levels": 4,
            "mg_cycle": "W",
        },
    },
    {
        "series": "M0800_4LW_cwk100",
        "group": "overstabilized_4LW_cwk100",
        "mach": 0.800,
        "r_far": 15.0,
        "alphas": [1.4, 1.6, 2.0, 2.5, 3.0],
        "max_cycles": 800,
        "flags": {
            "bl_cwk": 1.0,
            "bl_peak_interp": "true",
            "mg_levels": 4,
            "mg_cycle": "W",
        },
    },
]


# Stage 3: M = 0.725 Operator-Invariance & Physical-Sensitivity Sweeps
OPERATOR_STUDY_SWEEPS: list[dict[str, Any]] = [
    {
        "series": "OP_2LV_cfl3.5_consistent",
        "group": "1_Operator_CFL_IRS",
        "mach": 0.725,
        "r_far": 15.0,
        "alphas": [4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.4],
        "max_cycles": 1600,  # smaller dt -> run 2400 WU
        "restart_rel": "mach_sweeps/M0725_2LV_cwk025/alpha_4.40/restart.sav",
        "flags": {
            **PRIMARY_2LV_FLAGS,
            "cfl": 3.5,
            "cfl_star": 1.75,  # keeps CFL/CFL* = 2.0 identical
            "mg_coarse_cfl": 2.45,
            "fmg": "false",
        },
    },
    {
        "series": "OP_2LV_cfl6.5_consistent",
        "group": "1_Operator_CFL_IRS",
        "mach": 0.725,
        "r_far": 15.0,
        "alphas": [4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.4],
        "max_cycles": 1400,
        "restart_rel": "mach_sweeps/M0725_2LV_cwk025/alpha_4.40/restart.sav",
        "flags": {
            **PRIMARY_2LV_FLAGS,
            "cfl": 6.5,
            "cfl_star": 3.25,  # keeps CFL/CFL* = 2.0 identical
            "mg_coarse_cfl": 4.5,
            "fmg": "false",
        },
    },
    {
        "series": "OP_2LV_strong_irs_cflstar2.0",
        "group": "1_Operator_CFL_IRS",
        "mach": 0.725,
        "r_far": 15.0,
        "alphas": [4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.4],
        "max_cycles": 1400,
        "restart_rel": "mach_sweeps/M0725_2LV_cwk025/alpha_4.40/restart.sav",
        "flags": {
            **PRIMARY_2LV_FLAGS,
            "cfl": 5.0,
            "cfl_star": 2.0,  # CFL/CFL* = 2.5 -> higher IRS eps
            "fmg": "false",
        },
    },
    {
        "series": "OP_1LSG_no_irs_cfl2.0",
        "group": "1_Operator_CFL_IRS",
        "mach": 0.725,
        "r_far": 15.0,
        "alphas": [4.6, 4.7, 4.8, 5.0],
        "max_cycles": 5000,  # CFL=2.0 has 2.5x smaller dt than CFL=5.0 -> 5000 steps == 2000 CFL=5 steps
        "restart_rel": "mach_sweeps/M0725_2LV_cwk025/alpha_4.50/restart.sav",
        "flags": {
            "bl_cwk": 0.25,
            "bl_peak_interp": "true",
            "mg_levels": 1,
            "irs": "false",
            "cfl": 2.0,
            "fmg": "false",
        },
    },
    {
        "series": "OP_1LSG_no_irs_cfl2.0_long",
        "group": "1_Operator_CFL_IRS",
        "mach": 0.725,
        "r_far": 15.0,
        "alphas": [4.7, 4.8],
        "max_cycles": 10000,  # 10,000 CFL=2.0 steps == 4,000 CFL=5.0 steps (matched pseudo-time)
        "restart_rel": "operator_study/OP_1LSG_no_irs_cfl2.0/alpha_4.60/restart.sav",
        "flags": {
            "bl_cwk": 0.25,
            "bl_peak_interp": "true",
            "mg_levels": 1,
            "irs": "false",
            "cfl": 2.0,
            "fmg": "false",
        },
    },
    {
        "series": "PH_2LV_k4_1_64",
        "group": "2_Dissipation_k4",
        "mach": 0.725,
        "r_far": 15.0,
        "alphas": [3.5, 4.4, 4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.4],
        "max_cycles": 1400,
        "flags": {
            **PRIMARY_2LV_FLAGS,
            "k4": 1.0 / 64.0,
        },
    },
    {
        "series": "PH_2LV_vortex_on",
        "group": "3_Farfield_Domain",
        "mach": 0.725,
        "r_far": 15.0,
        "alphas": [3.5, 4.3, 4.4, 4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.4],
        "max_cycles": 1400,
        "flags": {
            **PRIMARY_2LV_FLAGS,
            "farfield_vortex": "true",
        },
    },
    {
        "series": "PH_2LV_compact_R12_sig23",
        "group": "3_Farfield_Domain",
        "mach": 0.725,
        "r_far": 12.0,
        "alphas": [3.5, 4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.1, 5.2, 5.4],
        "max_cycles": 1400,
        "flags": {
            **PRIMARY_2LV_FLAGS,
            "farfield_vortex": "false",
            "sigma": 2.0 / 3.0,
        },
    },
]


def estimate_dominant_period_wu(wu: np.ndarray, sig: np.ndarray) -> float:
    if len(sig) < 32:
        return 0.0
    s = sig - np.mean(sig)
    if np.ptp(s) < 1e-7:
        return 0.0
    dwu = float(np.median(np.diff(wu)))
    if dwu <= 0.0:
        return 0.0
    n = len(s)
    win = np.hanning(n)
    nfft = max(1024, 4 * n)
    spec = np.abs(np.fft.rfft(s * win, n=nfft))
    freqs = np.fft.rfftfreq(nfft, d=dwu)
    min_f = 1.15 / max((wu[-1] - wu[0]), dwu * n)
    mask = freqs >= min_f
    if not np.any(mask):
        return 0.0
    idx = int(np.argmax(spec[mask]))
    f_peak = float(freqs[mask][idx])
    return round(1.0 / f_peak, 2) if f_peak > 0.0 else 0.0


def compute_cycle_locked_stats(
    wu: np.ndarray,
    cl: np.ndarray,
    cd: np.ndarray | None = None,
    p5: np.ndarray | None = None,
    p6: np.ndarray | None = None,
    p7: np.ndarray | None = None,
) -> dict[str, Any]:
    """Compute post-onset means and ptp amplitudes over the last k >= 2 complete oscillation periods.

    Detects upward mid-level crossings in the settled tail (validated by positive/negative excursion
    bounds and FFT period estimate) and integrates over an exact integer number of complete cycles
    via trapezoidal rule, falling back to the final 25% window (Q4) only for steady/aperiodic runs.
    """
    n = len(cl)
    q2 = slice(n // 4, n // 2)
    q3 = slice(n // 2, 3 * n // 4)
    q4 = slice(3 * n // 4, n)
    d_q2 = float(np.ptp(cl[q2])) if n >= 8 else float(np.ptp(cl))
    d_q3 = float(np.ptp(cl[q3])) if n >= 8 else float(np.ptp(cl))
    d_q4 = float(np.ptp(cl[q4])) if n >= 8 else float(np.ptp(cl))

    seg_start = n // 4 if n >= 2400 else n // 5
    wu_seg = wu[seg_start:]
    cl_seg = cl[seg_start:]
    t_fft = estimate_dominant_period_wu(wu_seg, cl_seg) if d_q4 >= 2e-4 else 0.0

    i0, i1, k_periods = q4.start, n - 1, 0
    if n >= 32 and d_q4 >= 4.0e-4 and d_q4 >= 0.45 * max(d_q3, 1e-12):
        half_cl = cl[n // 2 :]
        c_mid = 0.5 * (float(np.max(half_cl)) + float(np.min(half_cl)))
        amp_ref = max(float(np.ptp(half_cl)), d_q4)
        y = cl_seg - c_mid
        min_gap_wu = max(25.0, 0.55 * t_fft) if t_fft > 0.0 else 25.0

        raw_cross = np.where((y[:-1] <= 0.0) & (y[1:] > 0.0))[0]
        accepted: list[int] = []
        for idx_c in raw_cross:
            c_pos = int(idx_c)
            if not accepted:
                accepted.append(c_pos)
            else:
                prev = accepted[-1]
                if (wu_seg[c_pos] - wu_seg[prev]) >= min_gap_wu:
                    y_span = y[prev : c_pos + 2]
                    if float(np.max(y_span)) >= 0.18 * amp_ref and float(np.min(y_span)) <= -0.18 * amp_ref:
                        accepted.append(c_pos)

        m_tot = len(accepted) - 1
        half2_cross = [c for c in accepted if (seg_start + c) >= (n // 2)]
        q2_settled = d_q2 <= 2.0 * max(d_q4, 1e-12)
        if len(half2_cross) - 1 >= 2:
            k_periods = len(half2_cross) - 1
            i0 = seg_start + half2_cross[0]
            i1 = seg_start + half2_cross[-1]
        elif m_tot >= 2 and q2_settled:
            k_periods = 2
            i0 = seg_start + accepted[-3]
            i1 = seg_start + accepted[-1]
        elif len(half2_cross) - 1 == 1:
            k_periods = 1
            i0 = seg_start + half2_cross[0]
            i1 = seg_start + half2_cross[1]
        elif m_tot == 1 and q2_settled:
            k_periods = 1
            i0 = seg_start + accepted[0]
            i1 = seg_start + accepted[1]

    def eval_mean_ptp(arr: np.ndarray | None) -> tuple[float, float]:
        if arr is None:
            return math.nan, math.nan
        if k_periods >= 1 and i1 > i0 and float(wu[i1] - wu[i0]) > 0.0:
            sub = arr[i0 : i1 + 1]
            w_sub = wu[i0 : i1 + 1]
            mean_v = float(np.trapezoid(sub, w_sub) / (w_sub[-1] - w_sub[0]))
            ptp_v = float(np.ptp(sub))
            return mean_v, ptp_v
        sub = arr[q4]
        return float(np.mean(sub)), float(np.ptp(sub))

    cl_mean, dcl_ptp = eval_mean_ptp(cl)
    cd_mean, _ = eval_mean_ptp(cd)
    p5_mean, dp5_ptp = eval_mean_ptp(p5)
    p6_mean, dp6_ptp = eval_mean_ptp(p6)
    p7_mean, dp7_ptp = eval_mean_ptp(p7)

    win_slice = slice(i0, i1 + 1) if (k_periods >= 1 and i1 > i0) else q4
    period_wu = (
        round(float(wu[i1] - wu[i0]) / k_periods, 2)
        if (k_periods >= 1 and i1 > i0)
        else (t_fft if d_q4 >= 2e-4 else 0.0)
    )

    return {
        "CL_mean": cl_mean,
        "CL_min": float(np.min(cl[win_slice])),
        "CL_max": float(np.max(cl[win_slice])),
        "CD_mean": cd_mean,
        "dCL_Q3_ptp": d_q3,
        "dCL_Q4_raw_ptp": d_q4,
        "dCL_ptp": dcl_ptp,
        "p524_mean": p5_mean,
        "dp524_ptp": dp5_ptp,
        "p630_mean": p6_mean,
        "dp630_ptp": dp6_ptp,
        "p748_mean": p7_mean,
        "dp748_ptp": dp7_ptp,
        "period_wu": period_wu,
        "n_periods_win": k_periods,
        "win_wu_start": round(float(wu[win_slice.start]), 2),
        "win_wu_end": round(float(wu[win_slice.stop - 1]), 2),
    }


def extract_surface_shock_and_sep(surface_csv: Path, mach: float, gamma: float = 1.4) -> dict[str, float]:
    """Compute upper-surface sonic shock location, max-gradient shock location, and separation fraction."""
    if not surface_csv.exists():
        return {"xs_sonic": math.nan, "xs_grad": math.nan, "sep_frac": math.nan, "x_sep": math.nan, "x_reatt": math.nan, "cf_te_up": math.nan}
    xs, cps, cfs = [], [], []
    with open(surface_csv) as f:
        for r in csv.DictReader(f):
            if r["side"] == "upper":
                xs.append(float(r["x"]))
                cps.append(float(r["Cp"]))
                cfs.append(float(r["Cf"]))
    if not xs:
        return {"xs_sonic": math.nan, "xs_grad": math.nan, "sep_frac": math.nan, "x_sep": math.nan, "x_reatt": math.nan, "cf_te_up": math.nan}
    order = np.argsort(xs)
    x = np.array(xs)[order]
    cp = np.array(cps)[order]
    cf = np.array(cfs)[order]

    # Critical sonic Cp*
    ratio = (2.0 + (gamma - 1.0) * mach * mach) / (gamma + 1.0)
    cp_star = (2.0 / (gamma * mach * mach)) * (ratio ** (gamma / (gamma - 1.0)) - 1.0)

    xs_sonic = math.nan
    for k in range(len(x) - 1):
        if x[k] > 0.05 and cp[k] < cp_star <= cp[k + 1]:
            t = (cp_star - cp[k]) / max(cp[k + 1] - cp[k], 1e-15)
            xs_sonic = float(x[k] + t * (x[k + 1] - x[k]))

    # Max adverse dCp/dx in [0.15, 0.85]
    mask = (x >= 0.15) & (x <= 0.85)
    idx_m = np.where(mask)[0]
    xs_grad = math.nan
    if len(idx_m) >= 3:
        dcp_dx = np.gradient(cp, x)
        k_best = idx_m[int(np.argmax(dcp_dx[idx_m]))]
        xs_grad = float(x[k_best])

    # Separation on upper surface (x in [0.10, 0.99])
    sep_mask = (x >= 0.10) & (x <= 0.995) & (cf < 0.0)
    if np.any(sep_mask):
        x_sep = float(np.min(x[sep_mask]))
        x_reatt = float(np.max(x[sep_mask]))
        sep_frac = float(np.sum(sep_mask)) / float(np.sum((x >= 0.10) & (x <= 0.995)))
    else:
        x_sep = math.nan
        x_reatt = math.nan
        sep_frac = 0.0

    return {
        "xs_sonic": round(xs_sonic, 4) if math.isfinite(xs_sonic) else math.nan,
        "xs_grad": round(xs_grad, 4) if math.isfinite(xs_grad) else math.nan,
        "sep_frac": round(sep_frac, 4),
        "x_sep": round(x_sep, 4) if math.isfinite(x_sep) else math.nan,
        "x_reatt": round(x_reatt, 4) if math.isfinite(x_reatt) else math.nan,
        "cf_te_up": round(float(cf[-1]), 6),
    }


def run_sweep_job(args_tuple: tuple[dict[str, Any], str, bool, int]) -> str:
    spec, sub_stage, force, omp_threads = args_tuple
    series = spec["series"]
    out_dir = RUNS_DIR / sub_stage / series
    alphas = spec["alphas"]
    last_hist = out_dir / f"alpha_{alphas[-1]:.2f}" / "history.csv"
    if last_hist.exists() and not force:
        return f"[SKIP] {series} already complete."

    gpath = ensure_grid(spec.get("r_far", 15.0))
    out_dir.mkdir(parents=True, exist_ok=True)
    alpha_str = ",".join(f"{a:.2f}" for a in alphas)

    cmd = [
        str(SOLVER_BIN),
        "--grid",
        str(gpath),
        "--out_dir",
        str(out_dir),
        "--mach",
        str(spec["mach"]),
        "--reynolds",
        "1.0e7",
        "--farfield_vortex",
        "false",
        "--max_cycles",
        str(spec["max_cycles"]),
        "--res_tol",
        "0.0",
        "--print_every",
        "0",
        "--history_every",
        "1",
        "--alpha_sweep",
        alpha_str,
    ]
    if "restart_rel" in spec:
        rpath = RUNS_DIR / spec["restart_rel"]
        if not rpath.exists():
            return f"[ERR] Missing restart {rpath} for {series}"
        cmd.extend(["--restart", str(rpath)])

    for k, v in spec["flags"].items():
        cmd.extend([f"--{k}", str(v)])

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(omp_threads)

    t0 = time.perf_counter()
    with open(out_dir / "run.log", "w") as lf:
        proc = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT, env=env)
    dt = time.perf_counter() - t0
    st = "OK" if proc.returncode == 0 else f"EXIT={proc.returncode}"
    return f"[{st}] {series} (M={spec['mach']}, {len(alphas)} alphas) in {dt:.1f}s"


def run_snapshots_m0725_a54(force: bool = False) -> None:
    """Capture 35 time-resolved surface snapshots + peak/trough 2D field.bin over one buffet cycle at M=0.725, alpha=5.4 deg."""
    src_sav = RUNS_DIR / "mach_sweeps" / "M0725_2LV_cwk025" / "alpha_5.40" / "restart.sav"
    if not src_sav.exists():
        src_sav = RUNS_DIR / "mechanism_audit" / "B1b_cwk0.25_2LV_posguard" / "alpha_5.40" / "restart.sav"
    if not src_sav.exists():
        raise FileNotFoundError(f"Need M=0.725 alpha=5.40 restart.sav first ({src_sav})")

    snap_dir = RUNS_DIR / "snapshots_m0725_a540"
    if (snap_dir / "field.bin").exists() and not force:
        print("[SKIP] snapshots_m0725_a540 already complete.", flush=True)
    else:
        snap_dir.mkdir(parents=True, exist_ok=True)
        gpath = ensure_grid(15.0)
        cmd = [
            str(SOLVER_BIN),
            "--grid",
            str(gpath),
            "--out_dir",
            str(snap_dir),
            "--restart",
            str(src_sav),
            "--mach",
            "0.725",
            "--alpha",
            "5.40",
            "--reynolds",
            "1.0e7",
            "--farfield_vortex",
            "false",
            "--fmg",
            "false",
            "--max_cycles",
            "500",
            "--res_tol",
            "0.0",
            "--print_every",
            "0",
            "--history_every",
            "1",
            "--snapshot_every",
            "10",
            "--write_field",
            "true",
        ]
        for k, v in PRIMARY_2LV_FLAGS.items():
            cmd.extend([f"--{k}", str(v)])
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = "4"
        t0 = time.perf_counter()
        with open(snap_dir / "run.log", "w") as lf:
            subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT, env=env, check=True)
        print(f"[OK] snapshots_m0725_a540 (50 surface snapshots + field.bin) in {time.perf_counter()-t0:.1f}s", flush=True)

    # Summarize shock excursion xs(t)/c and separation bubble across the 50 snapshots into compact CSV
    rows = []
    h = np.loadtxt(snap_dir / "history.csv", delimiter=",", skiprows=1)
    cyc_to_cl = {int(r[0]): (float(r[1]), float(r[8]), float(r[13]), float(r[14])) for r in h}
    for sp in sorted(glob.glob(str(snap_dir / "surface_cyc*.csv"))):
        cyc = int(Path(sp).stem.split("cyc")[-1])
        wu, cl, p5, p6 = cyc_to_cl.get(cyc, (0.0, math.nan, math.nan, math.nan))
        sinfo = extract_surface_shock_and_sep(Path(sp), 0.725)
        # Also verify lower surface stays completely attached (one-sided buffet, Singh p. 246)
        lo_min_cf = 1.0
        with open(sp) as f:
            for r in csv.DictReader(f):
                if r["side"] == "lower" and 0.05 <= float(r["x"]) <= 0.99:
                    lo_min_cf = min(lo_min_cf, float(r["Cf"]))
        rows.append(
            {
                "cycle": cyc,
                "wu": round(wu, 2),
                "CL": round(cl, 6),
                "p524": round(p5, 6),
                "p630": round(p6, 6),
                **sinfo,
                "lower_min_Cf": round(lo_min_cf, 6),
            }
        )

    out_csv = EXP_DIR / "m0725_a540_cycle_snapshots.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {len(rows)} cycle snapshot rows -> {out_csv}", flush=True)


def summarize_series_list(specs: list[dict[str, Any]], sub_stage: str) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for spec in specs:
        series = spec["series"]
        mach = spec["mach"]
        base = RUNS_DIR / sub_stage / series
        if not base.exists():
            continue
        target_n = spec["max_cycles"]
        for a in spec["alphas"]:
            d = base / f"alpha_{a:.2f}"
            hp = d / "history.csv"
            sp = d / "surface.csv"
            if not hp.exists():
                continue
            h = np.loadtxt(hp, delimiter=",", skiprows=1)
            if h.ndim == 1:
                h = h[None, :]
            n = len(h)
            wu = h[:, 1]
            cl = h[:, 8]
            cd = h[:, 9]
            p5 = h[:, 13]
            p6 = h[:, 14]
            p7 = h[:, 15]
            crashed = (not np.all(np.isfinite(cl))) or (np.max(np.abs(cl)) > 10.0) or (n < int(0.9 * target_n))
            if crashed:
                rows.append(
                    {
                        "series": series,
                        "group": spec["group"],
                        "mach": mach,
                        "alpha_deg": a,
                        "cycles": n,
                        "wu_end": round(float(wu[-1]), 2),
                        "status": "diverged",
                        "CL_mean_Q4": "",
                        "CL_min_Q4": "",
                        "CL_max_Q4": "",
                        "CD_mean_Q4": "",
                        "dCL_Q3_ptp": "",
                        "dCL_Q4_ptp": "",
                        "p524_mean_Q4": "",
                        "dp524_Q4_ptp": "",
                        "p630_mean_Q4": "",
                        "dp630_Q4_ptp": "",
                        "p748_mean_Q4": "",
                        "dp748_Q4_ptp": "",
                        "period_wu": "",
                        "n_periods_win": 0,
                        "xs_sonic_end": "",
                        "xs_grad_end": "",
                        "sep_frac_end": "",
                        "log10_res_end": round(float(h[-1, 3]), 4),
                    }
                )
                continue

            stats = compute_cycle_locked_stats(wu, cl, cd=cd, p5=p5, p6=p6, p7=p7)
            d_q3 = float(stats["dCL_Q3_ptp"])
            d_q4_raw = float(stats["dCL_Q4_raw_ptp"])
            d_win = float(stats["dCL_ptp"])
            k_per = int(stats["n_periods_win"])
            log_res_end = float(h[-1, 3])

            # Undamped buffet onset threshold:
            # Must not be a deeply converged steady state (log10_res_end > -2.0) and must not be a rapidly
            # decaying step-jump ringdown (d_q4_raw >= 0.45 * d_q3), with sustained integer-period amplitude.
            if log_res_end > -2.0 and d_q4_raw >= 0.45 * max(d_q3, 1e-12) and (
                d_win >= 5.0e-3 or (d_win >= 1.0e-3 and k_per >= 1 and d_q4_raw >= 0.75 * max(d_q3, 1e-12))
            ):
                status = "buffet"
            elif d_win >= 3.0e-5:
                status = "marginal_wiggles"
            else:
                status = "steady"

            sinfo = extract_surface_shock_and_sep(sp, mach)

            rows.append(
                {
                    "series": series,
                    "group": spec["group"],
                    "mach": mach,
                    "alpha_deg": a,
                    "cycles": n,
                    "wu_end": round(float(wu[-1]), 2),
                    "status": status,
                    "CL_mean_Q4": round(float(stats["CL_mean"]), 6),
                    "CL_min_Q4": round(float(stats["CL_min"]), 6),
                    "CL_max_Q4": round(float(stats["CL_max"]), 6),
                    "CD_mean_Q4": round(float(stats["CD_mean"]), 6),
                    "dCL_Q3_ptp": f"{d_q3:.3e}",
                    "dCL_Q4_ptp": f"{d_win:.3e}",
                    "p524_mean_Q4": round(float(stats["p524_mean"]), 6),
                    "dp524_Q4_ptp": f"{float(stats['dp524_ptp']):.3e}",
                    "p630_mean_Q4": round(float(stats["p630_mean"]), 6),
                    "dp630_Q4_ptp": f"{float(stats['dp630_ptp']):.3e}",
                    "p748_mean_Q4": round(float(stats["p748_mean"]), 6),
                    "dp748_Q4_ptp": f"{float(stats['dp748_ptp']):.3e}",
                    "period_wu": stats["period_wu"],
                    "n_periods_win": k_per,
                    "xs_sonic_end": sinfo["xs_sonic"],
                    "xs_grad_end": sinfo["xs_grad"],
                    "sep_frac_end": sinfo["sep_frac"],
                    "log10_res_end": round(log_res_end, 4),
                }
            )
    return rows


def export_all_summaries() -> None:
    mach_rows = summarize_series_list(MACH_SWEEPS, "mach_sweeps")
    if mach_rows:
        out_mach = EXP_DIR / "multi_mach_buffet_sweeps.csv"
        with open(out_mach, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(mach_rows[0].keys()))
            w.writeheader()
            w.writerows(mach_rows)
        print(f"Wrote {len(mach_rows)} rows -> {out_mach}", flush=True)

        # Extract onset boundary table across Mach numbers (transition to sustained high-alpha buffet branch)
        boundary_rows = []
        for ser in [
            "M0700_2LV_cwk025",
            "M0725_2LV_cwk025",
            "M0750_2LV_cwk025",
            "M0775_2LV_cwk025",
            "M0800_2LV_cwk025",
            "M0725_1LSG_cwk025",
            "M0775_1LSG_cwk025",
            "M0800_1LSG_cwk025",
        ]:
            sub = [r for r in mach_rows if r["series"] == ser and r["status"] != "diverged"]
            if not sub:
                continue
            pre_pts = [r for r in sub if r["status"] != "buffet"]
            if pre_pts:
                r_pre = pre_pts[-1]
                above = [r for r in sub if float(r["alpha_deg"]) > float(r_pre["alpha_deg"]) and r["status"] == "buffet"]
                if above:
                    r_on = above[0]
                    boundary_rows.append(
                        {
                            "series": ser,
                            "protocol": "2L-V (C_wk=0.25)" if "2LV" in ser else "1L-SG (C_wk=0.25)",
                            "mach": r_on["mach"],
                            "alpha_pre_deg": r_pre["alpha_deg"],
                            "CL_pre": r_pre["CL_mean_Q4"],
                            "dCL_pre_ptp": r_pre["dCL_Q4_ptp"],
                            "alpha_onset_deg": r_on["alpha_deg"],
                            "alpha_bracket_mid_deg": round(0.5 * (float(r_pre["alpha_deg"]) + float(r_on["alpha_deg"])), 3),
                            "CL_onset_mean": r_on["CL_mean_Q4"],
                            "CL_critical_pre": r_pre["CL_mean_Q4"],
                            "dCL_onset_ptp": r_on["dCL_Q4_ptp"],
                            "period_onset_wu": r_on["period_wu"],
                            "xs_sonic_pre": r_pre["xs_sonic_end"],
                        }
                    )
        if boundary_rows:
            out_b = EXP_DIR / "buffet_onset_boundary.csv"
            with open(out_b, "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(boundary_rows[0].keys()))
                w.writeheader()
                w.writerows(boundary_rows)
            print(f"Wrote {len(boundary_rows)} rows -> {out_b}", flush=True)

    op_rows = summarize_series_list(OPERATOR_STUDY_SWEEPS, "operator_study")
    if op_rows:
        out_op = EXP_DIR / "operator_sensitivity_m0725.csv"
        with open(out_op, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(op_rows[0].keys()))
            w.writeheader()
            w.writerows(op_rows)
        print(f"Wrote {len(op_rows)} rows -> {out_op}", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage", choices=["mach_sweeps", "snapshots", "operator_study", "export", "all"], required=True)
    parser.add_argument("--only", type=str, default="")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--omp", type=int, default=2)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    ensure_grid(15.0)
    ensure_grid(12.0)

    if args.stage in ("mach_sweeps", "all"):
        # Run independent cold-start sweeps first, then dependent restart sweeps
        indep = [s for s in MACH_SWEEPS if "restart_rel" not in s and (not args.only or args.only in s["series"])]
        dep = [s for s in MACH_SWEEPS if "restart_rel" in s and (not args.only or args.only in s["series"])]
        for batch in (indep, dep):
            if not batch:
                continue
            with ProcessPoolExecutor(max_workers=args.workers) as ex:
                futs = [ex.submit(run_sweep_job, (s, "mach_sweeps", args.force, args.omp)) for s in batch]
                for fut in as_completed(futs):
                    print(fut.result(), flush=True)

    if args.stage in ("snapshots", "all"):
        run_snapshots_m0725_a54(force=args.force)

    if args.stage in ("operator_study", "all"):
        specs = [s for s in OPERATOR_STUDY_SWEEPS if (not args.only or args.only in s["series"])]
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            futs = [ex.submit(run_sweep_job, (s, "operator_study", args.force, args.omp)) for s in specs]
            for fut in as_completed(futs):
                print(fut.result(), flush=True)

    if args.stage in ("mach_sweeps", "operator_study", "export", "all"):
        export_all_summaries()


if __name__ == "__main__":
    main()
