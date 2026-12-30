#!/usr/bin/env python3
"""Targeted Mechanism & Multigrid Robustness Audit (Phase 3 Task 1).

Tests:
  (a) Discrete vs. quadratic-interpolated Baldwin-Lomax peak (`bl_peak_interp = false` vs `true`)
      across C_wk in {1.0, 0.25}, F_max search in {degani_schiff, global}, 4L-W vs 1L-SG,
      including fine 0.1 deg pre-onset resolution (3.8..4.5 deg at M=0.725, plus M=0.775 & M=0.800
      checks to test whether discrete BL peak chattering is strictly triggered by shock-induced
      separation or contaminates attached pre-onset baselines).
  (b) Multigrid coarse-level stability at C_wk = 0.25 across 2L-V, 3L-V, Singh 1999 3L custom
      (4,16,32 -> 10 WU/cycle), and 4L-W with positivity-preserving relative step/prolongation
      bounds (exact steady fixed-point invariance), plus intermediate C_wk = 0.50 sensitivity.

All working directories and binary grids live strictly under gitignored `build/`.
Compact quantitative CSV results are saved to `experiments/phase3_buffet/mechanism_audit_m0725.csv`.
"""

from __future__ import annotations

import argparse
import csv
import json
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
RUNS_DIR = BUILD_DIR / "phase3_runs" / "mechanism_audit"

sys.path.insert(0, str(REPO_ROOT / "grids"))
from generate_cgrid import generate_cgrid, write_binary_grid


def ensure_default_grid() -> Path:
    GRID_DIR.mkdir(parents=True, exist_ok=True)
    gpath = GRID_DIR / "cgrid_321x65_y5.0e-6_R15_mod_x4_vinokur.x"
    if not gpath.exists():
        X, Y, diag = generate_cgrid(
            n_af=96,
            n_wake=64,
            n_eta=64,
            y1=5e-6,
            r_far=15.0,
            te_mode="mod_x4",
            dist_mode="vinokur",
            ds_le=0.0015,
            ds_te=0.0020,
        )
        write_binary_grid(gpath, X, Y, n_wake=64, grid_type="cgrid")
        with open(gpath.with_suffix(".diag.json"), "w") as f:
            json.dump(diag, f, indent=2)
    return gpath


def estimate_dominant_period_wu(wu: np.ndarray, sig: np.ndarray) -> float:
    """Estimate dominant pseudo-time oscillation period in WU from tail half via FFT."""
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


def count_sign_changes_diff(sig: np.ndarray) -> float:
    """Fraction of steps in tail where d(CL)/d(step) changes sign."""
    if len(sig) < 10:
        return 0.0
    d = np.diff(sig)
    if np.max(np.abs(d)) < 1e-10:
        return 0.0
    signs = np.sign(d)
    flips = np.sum(signs[1:] * signs[:-1] < 0)
    return round(float(flips) / max(len(d) - 1, 1), 4)


def analyze_sweep_dir(spec: dict[str, Any], base_dir: Path) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    series = spec["series"]
    category = spec["category"]
    desc = spec["desc"]
    mach = spec.get("mach", 0.725)
    alphas = spec["alphas"]
    target_cycles = spec["max_cycles"]

    for a in alphas:
        sub = base_dir / f"alpha_{a:.2f}"
        hp = sub / "history.csv"
        if not hp.exists():
            rows.append(
                {
                    "series": series,
                    "category": category,
                    "mach": mach,
                    "description": desc,
                    "alpha_deg": a,
                    "cycles": 0,
                    "wu_end": 0.0,
                    "status": "missing_or_crashed",
                    "CL_mean_Q4": "",
                    "CL_min_Q4": "",
                    "CL_max_Q4": "",
                    "dCL_Q3_ptp": "",
                    "dCL_Q4_ptp": "",
                    "dCL_Q4_std": "",
                    "p524_mean_Q4": "",
                    "dp524_Q4_ptp": "",
                    "p630_mean_Q4": "",
                    "dp630_Q4_ptp": "",
                    "p748_mean_Q4": "",
                    "dp748_Q4_ptp": "",
                    "period_wu": "",
                    "chatter_flip_rate": "",
                    "log10_res_end": "",
                }
            )
            continue

        h = np.loadtxt(hp, delimiter=",", skiprows=1)
        if h.ndim == 1:
            h = h[None, :]
        n = len(h)
        wu = h[:, 1]
        cl = h[:, 8]
        p5 = h[:, 13]
        p6 = h[:, 14]
        p7 = h[:, 15]
        crashed = (
            (not np.all(np.isfinite(cl)))
            or (np.max(np.abs(cl)) > 10.0)
            or (n < int(0.9 * target_cycles))
        )
        if crashed:
            rows.append(
                {
                    "series": series,
                    "category": category,
                    "mach": mach,
                    "description": desc,
                    "alpha_deg": a,
                    "cycles": n,
                    "wu_end": round(float(wu[-1]), 2),
                    "status": "diverged",
                    "CL_mean_Q4": "",
                    "CL_min_Q4": "",
                    "CL_max_Q4": "",
                    "dCL_Q3_ptp": "",
                    "dCL_Q4_ptp": "",
                    "dCL_Q4_std": "",
                    "p524_mean_Q4": "",
                    "dp524_Q4_ptp": "",
                    "p630_mean_Q4": "",
                    "dp630_Q4_ptp": "",
                    "p748_mean_Q4": "",
                    "dp748_Q4_ptp": "",
                    "period_wu": "",
                    "chatter_flip_rate": "",
                    "log10_res_end": round(float(h[-1, 3]), 4),
                }
            )
            continue

        q3 = slice(n // 2, 3 * n // 4)
        q4 = slice(3 * n // 4, n)
        half2 = slice(n // 2, n)
        d_q3 = float(np.ptp(cl[q3]))
        d_q4 = float(np.ptp(cl[q4]))
        std_q4 = float(np.std(cl[q4]))
        if d_q4 >= 5e-4 and d_q4 >= 0.40 * max(d_q3, 1e-12):
            status = "oscillatory"
        elif d_q4 >= 2e-5:
            status = "marginal_wiggles"
        else:
            status = "steady"

        period = estimate_dominant_period_wu(wu[half2], cl[half2]) if d_q4 >= 1e-4 else 0.0
        chatter = count_sign_changes_diff(cl[q4])

        rows.append(
            {
                "series": series,
                "category": category,
                "mach": mach,
                "description": desc,
                "alpha_deg": a,
                "cycles": n,
                "wu_end": round(float(wu[-1]), 2),
                "status": status,
                "CL_mean_Q4": round(float(np.mean(cl[q4])), 6),
                "CL_min_Q4": round(float(np.min(cl[q4])), 6),
                "CL_max_Q4": round(float(np.max(cl[q4])), 6),
                "dCL_Q3_ptp": f"{d_q3:.3e}",
                "dCL_Q4_ptp": f"{d_q4:.3e}",
                "dCL_Q4_std": f"{std_q4:.3e}",
                "p524_mean_Q4": round(float(np.mean(p5[q4])), 6),
                "dp524_Q4_ptp": f"{float(np.ptp(p5[q4])):.3e}",
                "p630_mean_Q4": round(float(np.mean(p6[q4])), 6),
                "dp630_Q4_ptp": f"{float(np.ptp(p6[q4])):.3e}",
                "p748_mean_Q4": round(float(np.mean(p7[q4])), 6),
                "dp748_Q4_ptp": f"{float(np.ptp(p7[q4])):.3e}",
                "period_wu": period,
                "chatter_flip_rate": chatter,
                "log10_res_end": round(float(h[-1, 3]), 4),
            }
        )
    return rows


SWEEP_SPECS: list[dict[str, Any]] = [
    # --- Part A: Discrete vs. Quadratic-Interpolated BL Peak ---
    {
        "series": "A1_cwk1.0_4LW_nointerp_ds",
        "category": "A_BL_Peak",
        "mach": 0.725,
        "desc": "C_wk=1.0, 4L-W, discrete BL peak (bl_peak_interp=false), degani_schiff",
        "alphas": [3.5, 4.5, 4.6, 4.7, 4.8, 5.0, 5.4, 5.8],
        "max_cycles": 1100,
        "flags": {
            "bl_cwk": 1.0,
            "bl_peak_interp": "false",
            "bl_fmax_mode": "degani_schiff",
            "mg_levels": 4,
            "mg_cycle": "W",
        },
    },
    {
        "series": "A1b_cwk1.0_4LW_nointerp_preonset",
        "category": "A_BL_Peak",
        "mach": 0.725,
        "desc": "C_wk=1.0, 4L-W, discrete BL peak fine pre-onset sweep 3.8..4.5 deg",
        "alphas": [3.8, 4.0, 4.1, 4.2, 4.3, 4.4, 4.5],
        "max_cycles": 900,
        "restart_rel": "A1_cwk1.0_4LW_nointerp_ds/alpha_3.50/restart.sav",
        "flags": {
            "bl_cwk": 1.0,
            "bl_peak_interp": "false",
            "bl_fmax_mode": "degani_schiff",
            "mg_levels": 4,
            "mg_cycle": "W",
            "fmg": "false",
        },
    },
    {
        "series": "A1c_m0775_cwk1.0_4LW_nointerp_ds",
        "category": "A_BL_Peak",
        "mach": 0.775,
        "desc": "M=0.775, C_wk=1.0, 4L-W, discrete BL peak check (2.2..3.3 deg)",
        "alphas": [2.2, 2.5, 2.6, 2.7, 2.8, 2.9, 3.1, 3.5],
        "max_cycles": 850,
        "flags": {
            "bl_cwk": 1.0,
            "bl_peak_interp": "false",
            "bl_fmax_mode": "degani_schiff",
            "mg_levels": 4,
            "mg_cycle": "W",
        },
    },
    {
        "series": "A1d_m0800_cwk1.0_4LW_nointerp_ds",
        "category": "A_BL_Peak",
        "mach": 0.800,
        "desc": "M=0.800, C_wk=1.0, 4L-W, discrete BL peak check (1.2..2.0 deg)",
        "alphas": [1.2, 1.4, 1.5, 1.6, 1.8, 2.0],
        "max_cycles": 850,
        "flags": {
            "bl_cwk": 1.0,
            "bl_peak_interp": "false",
            "bl_fmax_mode": "degani_schiff",
            "mg_levels": 4,
            "mg_cycle": "W",
        },
    },
    {
        "series": "A2_cwk1.0_4LW_nointerp_global",
        "category": "A_BL_Peak",
        "mach": 0.725,
        "desc": "C_wk=1.0, 4L-W, discrete BL peak (bl_peak_interp=false), global F_max",
        "alphas": [3.5, 4.2, 4.4, 4.5, 4.7, 4.8, 5.0, 5.4],
        "max_cycles": 900,
        "flags": {
            "bl_cwk": 1.0,
            "bl_peak_interp": "false",
            "bl_fmax_mode": "global",
            "mg_levels": 4,
            "mg_cycle": "W",
        },
    },
    {
        "series": "A2b_cwk1.0_4LW_nointerp_global_pre",
        "category": "A_BL_Peak",
        "mach": 0.725,
        "desc": "C_wk=1.0, 4L-W, discrete BL peak (global F_max) fine 3.8..4.4 deg sweep",
        "alphas": [3.8, 4.0, 4.1, 4.2, 4.3, 4.4],
        "max_cycles": 900,
        "restart_rel": "A2_cwk1.0_4LW_nointerp_global/alpha_3.50/restart.sav",
        "flags": {
            "bl_cwk": 1.0,
            "bl_peak_interp": "false",
            "bl_fmax_mode": "global",
            "mg_levels": 4,
            "mg_cycle": "W",
            "fmg": "false",
        },
    },
    {
        "series": "A2c_m0800_cwk1.0_4LW_nointerp_global",
        "category": "A_BL_Peak",
        "mach": 0.800,
        "desc": "M=0.800, C_wk=1.0, 4L-W, discrete BL peak (global F_max) 1.2..2.0 deg",
        "alphas": [1.2, 1.4, 1.5, 1.6, 1.7, 1.8, 2.0],
        "max_cycles": 850,
        "flags": {
            "bl_cwk": 1.0,
            "bl_peak_interp": "false",
            "bl_fmax_mode": "global",
            "mg_levels": 4,
            "mg_cycle": "W",
        },
    },
    {
        "series": "A3_cwk1.0_1LSG_nointerp_ds",
        "category": "A_BL_Peak",
        "mach": 0.725,
        "desc": "C_wk=1.0, 1L-SG (2000 WU), discrete BL peak (bl_peak_interp=false), degani_schiff",
        "alphas": [4.3, 4.5, 4.7, 4.8, 5.0, 5.4],
        "max_cycles": 2000,
        "restart_rel": "A1_cwk1.0_4LW_nointerp_ds/alpha_3.50/restart.sav",
        "flags": {
            "bl_cwk": 1.0,
            "bl_peak_interp": "false",
            "bl_fmax_mode": "degani_schiff",
            "mg_levels": 1,
            "fmg": "false",
        },
    },
    {
        "series": "A4_cwk0.25_1LSG_nointerp_ds",
        "category": "A_BL_Peak",
        "mach": 0.725,
        "desc": "C_wk=0.25, 1L-SG (3000 WU), discrete BL peak (bl_peak_interp=false), degani_schiff",
        "alphas": [4.5, 4.6, 4.7, 4.8, 5.0, 5.4],
        "max_cycles": 3000,
        "restart_rel": "_anchor_cwk0.25_a3.50/restart.sav",
        "flags": {
            "bl_cwk": 0.25,
            "bl_peak_interp": "false",
            "bl_fmax_mode": "degani_schiff",
            "mg_levels": 1,
            "fmg": "false",
        },
    },
    {
        "series": "A5_cwk0.25_1LSG_nointerp_global",
        "category": "A_BL_Peak",
        "mach": 0.725,
        "desc": "C_wk=0.25, 1L-SG (3000 WU), discrete BL peak (bl_peak_interp=false), global F_max",
        "alphas": [4.5, 4.6, 4.7, 4.8, 5.0, 5.4],
        "max_cycles": 3000,
        "restart_rel": "_anchor_cwk0.25_a3.50/restart.sav",
        "flags": {
            "bl_cwk": 0.25,
            "bl_peak_interp": "false",
            "bl_fmax_mode": "global",
            "mg_levels": 1,
            "fmg": "false",
        },
    },
    # --- Part B: Multigrid Coarse-Level Stability at C_wk = 0.25 & Intermediate C_wk = 0.50 ---
    {
        "series": "B1_cwk0.25_2LV",
        "category": "B_MG_Stability",
        "mach": 0.725,
        "desc": "C_wk=0.25, 2L-V (cs=2, 1.50 WU/cyc -> 2100 WU), un-guarded",
        "alphas": [4.5, 4.6, 4.7, 4.8, 5.0, 5.4],
        "max_cycles": 1400,
        "restart_rel": "_anchor_cwk0.25_a3.50/restart.sav",
        "flags": {
            "bl_cwk": 0.25,
            "mg_levels": 2,
            "mg_cycle": "V",
            "mg_coarsest_sweeps": 2,
            "fmg": "false",
        },
    },
    {
        "series": "B1b_cwk0.25_2LV_posguard",
        "category": "B_MG_Stability",
        "mach": 0.725,
        "desc": "C_wk=0.25, 2L-V (1.50 WU/cyc -> 2100 WU), coarse_cfl=3.5, max_rel=0.25, prolong_relax=0.75",
        "alphas": [4.5, 4.6, 4.7, 4.8, 5.0, 5.4],
        "max_cycles": 1400,
        "restart_rel": "_anchor_cwk0.25_a3.50/restart.sav",
        "flags": {
            "bl_cwk": 0.25,
            "mg_levels": 2,
            "mg_cycle": "V",
            "mg_coarsest_sweeps": 2,
            "mg_coarse_cfl": 3.5,
            "mg_max_rel_change": 0.25,
            "mg_prolong_relax": 0.75,
            "fmg": "false",
        },
    },
    {
        "series": "B2_cwk0.25_3LV_posguard",
        "category": "B_MG_Stability",
        "mach": 0.725,
        "desc": "C_wk=0.25, 3L-V (1.375 WU/cyc -> 2062.5 WU), coarse_cfl=3.5, max_rel=0.25, prolong_relax=0.50",
        "alphas": [4.5, 4.6, 4.7, 4.8, 5.0, 5.4],
        "max_cycles": 1500,
        "restart_rel": "_anchor_cwk0.25_a3.50/restart.sav",
        "flags": {
            "bl_cwk": 0.25,
            "mg_levels": 3,
            "mg_cycle": "V",
            "mg_coarsest_sweeps": 2,
            "mg_coarse_cfl": 3.5,
            "mg_max_rel_change": 0.25,
            "mg_prolong_relax": 0.50,
            "fmg": "false",
        },
    },
    {
        "series": "B3_cwk0.25_3L_custom4_16_32_raw",
        "category": "B_MG_Stability",
        "mach": 0.725,
        "desc": "C_wk=0.25, Singh 1999 3L custom 4,16,32 (10 WU/cyc -> 2000 WU), un-guarded",
        "alphas": [4.5, 4.6, 4.7, 4.8, 5.0, 5.4],
        "max_cycles": 200,
        "restart_rel": "_anchor_cwk0.25_a3.50/restart.sav",
        "flags": {
            "bl_cwk": 0.25,
            "mg_levels": 3,
            "mg_cycle": "custom",
            "mg_custom_sweeps": "4,16,32",
            "fmg": "false",
        },
    },
    {
        "series": "B4_cwk0.25_3L_custom4_16_32_posguard",
        "category": "B_MG_Stability",
        "mach": 0.725,
        "desc": "C_wk=0.25, Singh 1999 3L custom 4,16,32 (10 WU/cyc -> 2000 WU), coarse_cfl=2.5, max_rel=0.20, prolong_relax=0.5",
        "alphas": [4.5, 4.6, 4.7, 4.8, 5.0, 5.4],
        "max_cycles": 200,
        "restart_rel": "_anchor_cwk0.25_a3.50/restart.sav",
        "flags": {
            "bl_cwk": 0.25,
            "mg_levels": 3,
            "mg_cycle": "custom",
            "mg_custom_sweeps": "4,16,32",
            "mg_coarse_cfl": 2.5,
            "mg_max_rel_change": 0.20,
            "mg_prolong_relax": 0.50,
            "fmg": "false",
        },
    },
    {
        "series": "B5_cwk0.25_4LW_posguard",
        "category": "B_MG_Stability",
        "mach": 0.725,
        "desc": "C_wk=0.25, 4L-W (1.875 WU/cyc -> 2062.5 WU), coarse_cfl=2.5, max_rel=0.20, prolong_relax=0.5",
        "alphas": [4.5, 4.6, 4.7, 4.8, 5.0, 5.4],
        "max_cycles": 1100,
        "restart_rel": "_anchor_cwk0.25_a3.50/restart.sav",
        "flags": {
            "bl_cwk": 0.25,
            "mg_levels": 4,
            "mg_cycle": "W",
            "mg_coarse_cfl": 2.5,
            "mg_max_rel_change": 0.20,
            "mg_prolong_relax": 0.50,
            "fmg": "false",
        },
    },
    {
        "series": "B6_cwk0.50_1LSG",
        "category": "B_Intermediate_Cwk",
        "mach": 0.725,
        "desc": "Intermediate C_wk=0.50, 1L-SG (3000 WU)",
        "alphas": [4.5, 4.7, 4.8, 5.0, 5.2, 5.4, 5.8],
        "max_cycles": 3000,
        "restart_rel": "_anchor_cwk0.25_a3.50/restart.sav",
        "flags": {
            "bl_cwk": 0.50,
            "mg_levels": 1,
            "fmg": "false",
        },
    },
    {
        "series": "B7_cwk0.50_2LV_posguard",
        "category": "B_Intermediate_Cwk",
        "mach": 0.725,
        "desc": "Intermediate C_wk=0.50, 2L-V (1400 cyc -> 2100 WU), posguard",
        "alphas": [4.5, 4.7, 4.8, 5.0, 5.2, 5.4, 5.8],
        "max_cycles": 1400,
        "restart_rel": "_anchor_cwk0.25_a3.50/restart.sav",
        "flags": {
            "bl_cwk": 0.50,
            "mg_levels": 2,
            "mg_cycle": "V",
            "mg_coarsest_sweeps": 2,
            "mg_coarse_cfl": 3.5,
            "mg_max_rel_change": 0.25,
            "mg_prolong_relax": 0.75,
            "fmg": "false",
        },
    },
]


def ensure_cwk025_anchor(gpath: Path) -> Path:
    anchor_dir = RUNS_DIR / "_anchor_cwk0.25_a3.50"
    sav = anchor_dir / "restart.sav"
    if sav.exists():
        return sav
    anchor_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        str(SOLVER_BIN),
        "--grid",
        str(gpath),
        "--out_dir",
        str(anchor_dir),
        "--mach",
        "0.725",
        "--alpha",
        "3.5",
        "--reynolds",
        "1.0e7",
        "--farfield_vortex",
        "false",
        "--bl_cwk",
        "0.25",
        "--mg_levels",
        "4",
        "--mg_cycle",
        "W",
        "--max_cycles",
        "500",
        "--res_tol",
        "1e-8",
        "--print_every",
        "0",
    ]
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "4"
    with open(anchor_dir / "run.log", "w") as lf:
        subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT, env=env, check=True)
    print(f"[ANCHOR] Generated shared M=0.725, alpha=3.50, C_wk=0.25 steady restart -> {sav}", flush=True)
    return sav


def run_sweep_worker(args_tuple: tuple[dict[str, Any], str, bool, int]) -> str:
    spec, gpath_str, force, omp_threads = args_tuple
    series = spec["series"]
    out_dir = RUNS_DIR / series
    alphas = spec["alphas"]
    last_hist = out_dir / f"alpha_{alphas[-1]:.2f}" / "history.csv"
    if last_hist.exists() and not force:
        return f"[SKIP] {series} already complete."

    out_dir.mkdir(parents=True, exist_ok=True)
    alpha_str = ",".join(f"{a:.2f}" for a in alphas)
    mach = spec.get("mach", 0.725)
    cmd = [
        str(SOLVER_BIN),
        "--grid",
        gpath_str,
        "--out_dir",
        str(out_dir),
        "--mach",
        str(mach),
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
        cmd.extend(["--restart", str(rpath)])
    for k, v in spec["flags"].items():
        cmd.extend([f"--{k}", str(v)])

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(omp_threads)

    t0 = time.perf_counter()
    log_path = out_dir / "run.log"
    with open(log_path, "w") as lf:
        proc = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT, env=env)
    dt = time.perf_counter() - t0
    status_str = "OK" if proc.returncode == 0 else f"EXIT={proc.returncode}"
    return f"[{status_str}] {series} (M={mach}, {len(alphas)} alphas) in {dt:.1f}s"


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--only", type=str, default="", help="Substring filter on series name")
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--omp", type=int, default=1)
    args = parser.parse_args()

    gpath = ensure_default_grid()
    RUNS_DIR.mkdir(parents=True, exist_ok=True)
    ensure_cwk025_anchor(gpath)

    # Ensure A1 completes before jobs depending on A1's restart
    a1_spec = next(s for s in SWEEP_SPECS if s["series"] == "A1_cwk1.0_4LW_nointerp_ds")
    if not args.only or args.only in a1_spec["series"]:
        msg = run_sweep_worker((a1_spec, str(gpath), args.force, 4))
        print(msg, flush=True)

    jobs = [
        (spec, str(gpath), args.force, args.omp)
        for spec in SWEEP_SPECS
        if spec["series"] != "A1_cwk1.0_4LW_nointerp_ds"
        and (not args.only or args.only in spec["series"])
    ]

    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(run_sweep_worker, j) for j in jobs]
        for fut in as_completed(futs):
            print(fut.result(), flush=True)

    all_rows: list[dict[str, Any]] = []
    for spec in SWEEP_SPECS:
        out_dir = RUNS_DIR / spec["series"]
        if not out_dir.exists():
            continue
        all_rows.extend(analyze_sweep_dir(spec, out_dir))

    out_csv = EXP_DIR / "mechanism_audit_m0725.csv"
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
        w.writeheader()
        w.writerows(all_rows)
    print(f"\nWrote {len(all_rows)} rows to {out_csv}", flush=True)


if __name__ == "__main__":
    main()
