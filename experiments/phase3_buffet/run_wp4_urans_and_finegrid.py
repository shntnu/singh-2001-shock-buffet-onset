#!/usr/bin/env python3
"""Phase 4 WP4 Runner: 641x129 Fine-Grid Verification (WP4.1) & Physical BDF2 Dual-Time URANS (WP4.2).

Stages:
  --stage fine_grid : [E3 / WP4.1] Generate 641x129 C-grid (n_af=192, n_wake=128, n_eta=128, y1=2.5e-6, R_far=15c),
                      verify L0..L3 metric positivity, wake continuity, mirror symmetry, and BL orthogonality,
                      and run M=0.725, Re=1e7, C_wk=0.25 continuation across alpha in {3.5, 4.0, 4.3, 4.5, 4.6, 4.7, 4.8, 4.9, 5.0}
                      -> experiments/phase3_buffet/fine_grid_641x129_m0725.csv.
  --stage urans     : [E3 / WP4.2] Physical BDF2 dual-time URANS at M=0.725, Re=1e7 on 321x65 C-grid across
                      C_wk = 0.25 (alpha = 4.7, 4.8, 5.0 deg at dt* = 0.10 to t* = 70.0; plus dt* = 0.05 step-size
                      convergence at alpha = 5.0 deg to t* = 70.0) and C_wk = 1.0 (alpha = 4.8, 5.0 deg at dt* = 0.10),
                      computing cycle-locked physical period T* and NASA TP-2485 reduced frequency f_bar = 2*pi / T*
                      -> experiments/phase3_buffet/urans_dual_time_m0725.csv + urans_m0725_timeseries.csv.
  --stage export    : Re-summarize cached build/phase3_runs/wp4_* outputs into compact CSVs without re-running CFD.

All binary grids, restarts, logs, and raw run directories remain strictly inside gitignored `build/`.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
PHASE3_EXP_DIR = Path(__file__).resolve().parent
BUILD_DIR = REPO_ROOT / "build"
SOLVER_BIN = BUILD_DIR / "singh_ns"
GRID_DIR = BUILD_DIR / "phase3_grids"
RUNS_DIR = BUILD_DIR / "phase3_runs"

sys.path.insert(0, str(REPO_ROOT / "grids"))
sys.path.insert(0, str(PHASE3_EXP_DIR))

from generate_cgrid import generate_cgrid, write_binary_grid
from run_phase3_sweeps import (
    compute_cycle_locked_stats,
    extract_surface_shock_and_sep,
)


def ensure_grid_321x65() -> Path:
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


def ensure_and_verify_grid_641x129() -> tuple[Path, dict[str, Any]]:
    """Generate uniform 2x-refined 641x129 C-grid and verify all metric and symmetry gates."""
    GRID_DIR.mkdir(parents=True, exist_ok=True)
    gpath = GRID_DIR / "cgrid_641x129_y2.5e-6_R15_mod_x4_vinokur.x"
    dpath = gpath.with_suffix(".diag.json")

    if not gpath.exists() or not dpath.exists():
        X, Y, diag = generate_cgrid(
            n_af=192,
            n_wake=128,
            n_eta=128,
            y1=2.5e-6,
            r_far=15.0,
            te_mode="mod_x4",
            dist_mode="vinokur",
            ds_le=0.00075,
            ds_te=0.0010,
        )
        write_binary_grid(gpath, X, Y, n_wake=128, grid_type="cgrid")
        with open(dpath, "w") as f:
            json.dump(diag, f, indent=2)
    else:
        with open(dpath) as f:
            diag = json.load(f)

    for lv in range(len(diag["multigrid_levels"])):
        lv_info = diag["multigrid_levels"][lv]
        if not (float(lv_info["min_area"]) > 0.0) or int(lv_info["n_nonpositive_cells"]) != 0:
            raise RuntimeError(f"641x129 grid failed level {lv} area positivity: {lv_info}")
    if float(diag["wake_cut_max_error"]) >= 1e-14:
        raise RuntimeError(f"641x129 wake-cut continuity error: {diag['wake_cut_max_error']}")
    if float(diag["mirror_sym_x_max_error"]) >= 1e-14 or float(diag["mirror_sym_y_max_error"]) >= 1e-14:
        raise RuntimeError("641x129 mirror symmetry error exceeded 1e-14")
    if float(diag["bl_min_angle_deg"]) <= 75.0:
        raise RuntimeError(f"641x129 BL orthogonality failed: {diag['bl_min_angle_deg']}")

    return gpath, diag


# ---------------------------------------------------------------------------
# WP4.1: 641 x 129 Fine-Grid Continuation Steps
# ---------------------------------------------------------------------------
FINE_GRID_STEPS: list[dict[str, Any]] = [
    {"tag": "a3.50", "alphas": [3.50], "max_cycles": 1600, "prev_alpha": None, "fmg": "true"},
    {"tag": "a4.00", "alphas": [4.00], "max_cycles": 1800, "prev_alpha": 3.50, "fmg": "false"},
    {"tag": "a4.30", "alphas": [4.30], "max_cycles": 2000, "prev_alpha": 4.00, "fmg": "false"},
    {"tag": "a4.40", "alphas": [4.40], "max_cycles": 4000, "prev_alpha": 4.30, "fmg": "false"},
    {"tag": "a4.50", "alphas": [4.50], "max_cycles": 2600, "prev_alpha": 4.40, "fmg": "false"},
    {"tag": "a4.60", "alphas": [4.60], "max_cycles": 2600, "prev_alpha": 4.50, "fmg": "false"},
    {"tag": "a4.70", "alphas": [4.70], "max_cycles": 2200, "prev_alpha": 4.60, "fmg": "false"},
    {"tag": "a4.80", "alphas": [4.80], "max_cycles": 2200, "prev_alpha": 4.70, "fmg": "false"},
    {"tag": "a4.90", "alphas": [4.90], "max_cycles": 2200, "prev_alpha": 4.80, "fmg": "false"},
    {"tag": "a5.00", "alphas": [5.00], "max_cycles": 2200, "prev_alpha": 4.90, "fmg": "false"},
]


def run_fine_grid_stage(only_tags: set[str] | None, force: bool, omp_threads: int) -> None:
    gpath, diag = ensure_and_verify_grid_641x129()
    print(
        f"[WP4.1] Verified 641x129 C-grid ({gpath.name}): "
        f"L0 min_area={diag['multigrid_levels'][0]['min_area']:.3e}, "
        f"bl_min_angle={diag['bl_min_angle_deg']:.2f} deg"
    )
    base_dir = RUNS_DIR / "wp4_fine_641x129"
    base_dir.mkdir(parents=True, exist_ok=True)

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(omp_threads)

    for step in FINE_GRID_STEPS:
        tag = step["tag"]
        if only_tags and tag not in only_tags:
            continue
        alphas = step["alphas"]
        done_all = all((base_dir / f"alpha_{a:.2f}" / "history.csv").exists() for a in alphas)
        if done_all and not force:
            print(f"[SKIP] Fine-grid step {tag} already complete.")
            continue

        cmd = [
            str(SOLVER_BIN),
            "--grid", str(gpath),
            "--out_dir", str(base_dir),
            "--mach", "0.725",
            "--reynolds", "1.0e7",
            "--farfield_vortex", "false",
            "--bl_cwk", "0.25",
            "--bl_peak_interp", "true",
            "--mg_levels", "3",
            "--mg_cycle", "V",
            "--mg_coarse_viscous", "false",
            "--mg_coarse_cfl", "3.0",
            "--mg_prolong_relax", "0.70",
            "--mg_max_rel_change", "0.25",
            "--fmg", step["fmg"],
            "--max_cycles", str(step["max_cycles"]),
            "--res_tol", "0.0",
            "--print_every", "200",
            "--history_every", "1",
            "--alpha_sweep", ",".join(f"{a:.2f}" for a in alphas),
        ]
        if step["prev_alpha"] is not None:
            sav = base_dir / f"alpha_{step['prev_alpha']:.2f}" / "restart.sav"
            if not sav.exists():
                raise FileNotFoundError(f"Missing prerequisite fine-grid restart: {sav}")
            cmd.extend(["--restart", str(sav)])

        t0 = time.time()
        log_path = base_dir / f"run_{tag}.log"
        print(f"[RUN] Fine-grid 641x129 {tag} (alphas={alphas}, cycles={step['max_cycles']})...")
        with open(log_path, "w") as lf:
            subprocess.run(cmd, env=env, stdout=lf, stderr=subprocess.STDOUT, check=True)
        print(f"[DONE] Fine-grid 641x129 {tag} in {time.time() - t0:.1f}s")


def export_fine_grid_summary() -> None:
    base_dir = RUNS_DIR / "wp4_fine_641x129"
    out_csv = PHASE3_EXP_DIR / "fine_grid_641x129_m0725.csv"

    # Load 321x65 reference lookup
    ref_321: dict[float, dict[str, str]] = {}
    sweeps_csv = PHASE3_EXP_DIR / "multi_mach_buffet_sweeps.csv"
    if sweeps_csv.exists():
        with open(sweeps_csv) as f:
            for r in csv.DictReader(f):
                if r["series"] == "M0725_2LV_cwk025":
                    ref_321[round(float(r["alpha_deg"]), 2)] = r

    all_alphas = [3.50, 4.00, 4.30, 4.40, 4.50, 4.60, 4.70, 4.80, 4.90, 5.00]
    rows: list[dict[str, Any]] = []
    for a in all_alphas:
        adir = base_dir / f"alpha_{a:.2f}"
        hp = adir / "history.csv"
        if not hp.exists():
            continue
        data = np.loadtxt(hp, delimiter=",", skiprows=1)
        if data.ndim == 1:
            data = data[None, :]
        wu = data[:, 1]
        log_res = float(data[-1, 3])
        cl = data[:, 8]
        cd = data[:, 9]
        p5 = data[:, 13] if data.shape[1] > 13 else None
        p6 = data[:, 14] if data.shape[1] > 14 else None
        p7 = data[:, 15] if data.shape[1] > 15 else None

        stats = compute_cycle_locked_stats(wu, cl, cd, p5, p6, p7)
        surf = extract_surface_shock_and_sep(adir / "surface.csv", 0.725)

        d_q3 = stats["dCL_Q3_ptp"]
        d_q4 = stats["dCL_Q4_raw_ptp"]
        d_ptp = stats["dCL_ptp"]
        is_buffet = (
            (d_ptp >= 5.0e-3)
            and (d_q4 >= 5.0e-3)
            and (d_q4 >= 0.88 * max(d_q3, 1e-12))
            and (stats["n_periods_win"] >= 1)
        )
        status = "buffet" if is_buffet else ("damped" if d_q4 < 1.5e-3 else "marginal_decaying")

        ref_r = ref_321.get(round(a, 2))
        cl_321 = float(ref_r["CL_mean_Q4"]) if ref_r else math.nan
        dcl_321 = float(ref_r["dCL_Q4_ptp"]) if ref_r else math.nan
        status_321 = ref_r["status"] if ref_r else ""

        rows.append(
            {
                "grid": "641x129",
                "mach": "0.725",
                "alpha_deg": f"{a:.2f}",
                "cycles": int(data[-1, 0]),
                "wu_end": f"{float(wu[-1]):.2f}",
                "log10_res_rho": f"{log_res:.4f}",
                "CL_mean": f"{stats['CL_mean']:.6f}",
                "CD_mean": f"{stats['CD_mean']:.6f}",
                "dCL_Q3_ptp": f"{d_q3:.6e}",
                "dCL_Q4_raw_ptp": f"{stats['dCL_Q4_raw_ptp']:.6e}",
                "dCL_ptp": f"{d_ptp:.6e}",
                "period_wu": f"{stats['period_wu']:.2f}",
                "n_periods_win": stats["n_periods_win"],
                "p524_mean": f"{stats['p524_mean']:.6f}",
                "xs_sonic_end": f"{surf['xs_sonic']:.4f}" if math.isfinite(surf["xs_sonic"]) else "",
                "sep_frac_end": f"{surf['sep_frac']:.4f}",
                "status": status,
                "CL_321x65": f"{cl_321:.6f}" if math.isfinite(cl_321) else "",
                "dCL_ptp_321x65": f"{dcl_321:.6e}" if math.isfinite(dcl_321) else "",
                "status_321x65": status_321,
                "diff_CL_vs_321": f"{(stats['CL_mean'] - cl_321):+.6f}" if math.isfinite(cl_321) else "",
            }
        )

    if rows:
        with open(out_csv, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(rows)
        print(f"[EXPORT] Wrote {len(rows)} rows to {out_csv}")


# ---------------------------------------------------------------------------
# WP4.2: Physical BDF2 Dual-Time URANS Campaign & Cycle-Locked Analysis
# ---------------------------------------------------------------------------
URANS_CASES: list[dict[str, Any]] = [
    {
        "case_id": "URANS_cwk025_a4.70_dt0.10",
        "alpha_deg": 4.70,
        "bl_cwk": 0.25,
        "dt_star": 0.10,
        "seg_steps": [350, 350],  # 700 steps -> t* = 70.0
        "inner_cycles": 30,
        "init_restart": "mach_sweeps/M0725_2LV_cwk025/alpha_4.70/restart.sav",
        "seg_prefix": "M0725_a4.70_dt0.10_cwk025",
    },
    {
        "case_id": "URANS_cwk025_a4.80_dt0.10",
        "alpha_deg": 4.80,
        "bl_cwk": 0.25,
        "dt_star": 0.10,
        "seg_steps": [300, 300, 300],  # 900 steps -> t* = 90.0 (>=4 physical periods)
        "inner_cycles": 30,
        "init_restart": "mach_sweeps/M0725_2LV_cwk025/alpha_4.80/restart.sav",
        "seg_prefix": "M0725_a4.80_dt0.10_cwk025",
    },
    {
        "case_id": "URANS_cwk025_a5.00_dt0.10",
        "alpha_deg": 5.00,
        "bl_cwk": 0.25,
        "dt_star": 0.10,
        "seg_steps": [350, 300, 250],  # 900 steps -> t* = 90.0 (seg1=350 already complete)
        "inner_cycles": 30,
        "init_restart": "mach_sweeps/M0725_2LV_cwk025/alpha_5.00/restart.sav",
        "seg_prefix": "M0725_a5.00_dt0.10_cwk025",
    },
    {
        "case_id": "URANS_cwk025_a5.00_dt0.05",
        "alpha_deg": 5.00,
        "bl_cwk": 0.25,
        "dt_star": 0.05,
        "seg_steps": [450, 450, 450, 450],  # 1800 steps -> t* = 90.0 (dt* convergence check)
        "inner_cycles": 25,
        "mg_levels": 2,
        "cfl": 5.0,
        "init_restart": "mach_sweeps/M0725_2LV_cwk025/alpha_5.00/restart.sav",
        "seg_prefix": "M0725_a5.00_dt0.05_cwk025",
    },
    {
        "case_id": "URANS_cwk100_a4.80_dt0.10",
        "alpha_deg": 4.80,
        "bl_cwk": 1.00,
        "dt_star": 0.10,
        "seg_steps": [450],  # 450 steps -> t* = 45.0
        "inner_cycles": 22,
        "init_restart": "mach_sweeps/M0725_2LV_cwk025/alpha_4.80/restart.sav",
        "seg_prefix": "M0725_a4.80_dt0.10_cwk100",
    },
    {
        "case_id": "URANS_cwk100_a5.00_dt0.10",
        "alpha_deg": 5.00,
        "bl_cwk": 1.00,
        "dt_star": 0.10,
        "seg_steps": [450],  # 450 steps -> t* = 45.0
        "inner_cycles": 22,
        "init_restart": "mach_sweeps/M0725_2LV_cwk025/alpha_5.00/restart.sav",
        "seg_prefix": "M0725_a5.00_dt0.10_cwk100",
    },
]


def estimate_dominant_period_tstar(t: np.ndarray, cl: np.ndarray) -> float:
    if len(t) < 24:
        return 0.0
    dt = float(np.median(np.diff(t)))
    if dt <= 0.0:
        return 0.0
    y = cl - np.mean(cl)
    if float(np.ptp(y)) < 1e-6:
        return 0.0
    win = np.hanning(len(y))
    n_pad = max(2048, 4 * (1 << int(math.ceil(math.log2(len(y))))))
    spec = np.abs(np.fft.rfft(y * win, n=n_pad))
    freqs = np.fft.rfftfreq(n_pad, d=dt)
    # Physical transonic shock-buffet periods lie in T* in [3.0, 40.0]
    valid = (freqs >= 1.0 / 40.0) & (freqs <= 1.0 / 3.0)
    if not np.any(valid):
        return 0.0
    idx = np.where(valid)[0]
    f_peak = float(freqs[idx[int(np.argmax(spec[idx]))]])
    return (1.0 / f_peak) if f_peak > 0.0 else 0.0


def compute_urans_cycle_locked_stats(
    t_star: np.ndarray,
    cl: np.ndarray,
    cd: np.ndarray,
    p5: np.ndarray,
    p6: np.ndarray,
    p7: np.ndarray,
) -> dict[str, Any]:
    """Compute integer-period cycle-locked physical URANS statistics, T*, and TP-2485 f_bar = 2*pi/T*."""
    n = len(t_star)
    q2 = slice(n // 4, n // 2)
    q3 = slice(n // 2, 3 * n // 4)
    q4 = slice(3 * n // 4, n)
    d_q2 = float(np.ptp(cl[q2])) if n >= 16 else float(np.ptp(cl))
    d_q3 = float(np.ptp(cl[q3])) if n >= 16 else float(np.ptp(cl))
    d_q4 = float(np.ptp(cl[q4])) if n >= 16 else float(np.ptp(cl))

    seg_start = n // 4
    t_seg = t_star[seg_start:]
    cl_seg = cl[seg_start:]
    t_fft = estimate_dominant_period_tstar(t_seg, cl_seg) if d_q4 >= 5e-4 else 0.0

    i0, i1, k_periods = q4.start, n - 1, 0
    t_cross_exact: list[float] = []

    if n >= 40 and d_q4 >= 1.0e-3 and d_q4 >= 0.50 * max(d_q3, 1e-12):
        half_cl = cl[n // 2 :]
        c_mid = 0.5 * (float(np.max(half_cl)) + float(np.min(half_cl)))
        amp_ref = max(float(np.ptp(half_cl)), d_q4)
        y = cl_seg - c_mid
        min_gap_t = max(3.5, 0.55 * t_fft) if t_fft > 0.0 else 3.5

        raw_cross = np.where((y[:-1] <= 0.0) & (y[1:] > 0.0))[0]
        accepted: list[int] = []
        for idx_c in raw_cross:
            c_pos = int(idx_c)
            frac = -float(y[c_pos]) / max(float(y[c_pos + 1] - y[c_pos]), 1e-15)
            tc = float(t_seg[c_pos] + frac * (t_seg[c_pos + 1] - t_seg[c_pos]))
            if not accepted:
                accepted.append(c_pos)
                t_cross_exact.append(tc)
            else:
                prev = accepted[-1]
                if (tc - t_cross_exact[-1]) >= min_gap_t:
                    y_span = y[prev : c_pos + 2]
                    if float(np.max(y_span)) >= 0.18 * amp_ref and float(np.min(y_span)) <= -0.18 * amp_ref:
                        accepted.append(c_pos)
                        t_cross_exact.append(tc)

        if len(accepted) - 1 >= 2:
            # Prefer last min(k, 4) settled periods after initial quarter transient
            k_use = min(len(accepted) - 1, 4)
            k_periods = k_use
            i0 = seg_start + accepted[-1 - k_use]
            i1 = seg_start + accepted[-1]
            t_span = t_cross_exact[-1] - t_cross_exact[-1 - k_use]
            period_tstar = t_span / k_use
        elif len(accepted) - 1 == 1 and d_q2 <= 2.0 * max(d_q4, 1e-12):
            k_periods = 1
            i0 = seg_start + accepted[0]
            i1 = seg_start + accepted[1]
            period_tstar = t_cross_exact[1] - t_cross_exact[0]
        else:
            period_tstar = t_fft if d_q4 >= 1.0e-3 else 0.0
    else:
        period_tstar = 0.0

    def eval_mean_ptp(arr: np.ndarray) -> tuple[float, float]:
        if k_periods >= 1 and i1 > i0 and float(t_star[i1] - t_star[i0]) > 0.0:
            sub = arr[i0 : i1 + 1]
            ts = t_star[i0 : i1 + 1]
            return float(np.trapezoid(sub, ts) / (ts[-1] - ts[0])), float(np.ptp(sub))
        sub = arr[q4]
        return float(np.mean(sub)), float(np.ptp(sub))

    cl_mean, dcl_ptp = eval_mean_ptp(cl)
    cd_mean, _ = eval_mean_ptp(cd)
    p5_mean, dp5_ptp = eval_mean_ptp(p5)
    p6_mean, dp6_ptp = eval_mean_ptp(p6)
    p7_mean, dp7_ptp = eval_mean_ptp(p7)
    win_slice = slice(i0, i1 + 1) if (k_periods >= 1 and i1 > i0) else q4

    f_bar = (2.0 * math.pi / period_tstar) if (k_periods >= 1 and period_tstar > 0.0) else 0.0
    strouhal = (1.0 / period_tstar) if (k_periods >= 1 and period_tstar > 0.0) else 0.0

    return {
        "CL_mean": cl_mean,
        "CL_min": float(np.min(cl[win_slice])),
        "CL_max": float(np.max(cl[win_slice])),
        "CD_mean": cd_mean,
        "dCL_Q2_ptp": d_q2,
        "dCL_Q3_ptp": d_q3,
        "dCL_Q4_raw_ptp": d_q4,
        "dCL_ptp": dcl_ptp,
        "p524_mean": p5_mean,
        "dp524_ptp": dp5_ptp,
        "p630_mean": p6_mean,
        "dp630_ptp": dp6_ptp,
        "p748_mean": p7_mean,
        "dp748_ptp": dp7_ptp,
        "T_star": period_tstar,
        "f_bar_tp2485": f_bar,
        "strouhal_fc_U": strouhal,
        "n_periods_win": k_periods,
        "win_t_start": float(t_star[win_slice.start]),
        "win_t_end": float(t_star[win_slice.stop - 1]),
    }


def run_urans_stage(only_cases: set[str] | None, only_seg: int | None, force: bool, omp_threads: int) -> None:
    gpath = ensure_grid_321x65()
    urans_root = RUNS_DIR / "wp4_urans"
    urans_root.mkdir(parents=True, exist_ok=True)

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(omp_threads)

    for case in URANS_CASES:
        cid = case["case_id"]
        if only_cases and cid not in only_cases and case["seg_prefix"] not in only_cases:
            continue

        seg_steps = case["seg_steps"]
        for s_idx, n_steps in enumerate(seg_steps, start=1):
            if only_seg is not None and s_idx != only_seg:
                continue
            seg_dir = urans_root / f"{case['seg_prefix']}_seg{s_idx}"
            ph_path = seg_dir / "phys_history.csv"
            sav_out = seg_dir / "restart.sav"
            if ph_path.exists() and sav_out.exists() and not force:
                with open(ph_path) as f:
                    n_rows = sum(1 for _ in f) - 1
                if n_rows >= n_steps:
                    print(f"[SKIP] {cid} seg{s_idx} already complete ({n_rows} steps).")
                    continue

            if s_idx == 1:
                restart_in = RUNS_DIR / case["init_restart"]
            else:
                restart_in = urans_root / f"{case['seg_prefix']}_seg{s_idx - 1}" / "restart.sav"
            if not restart_in.exists():
                raise FileNotFoundError(f"Missing prerequisite URANS restart for {cid} seg{s_idx}: {restart_in}")

            seg_dir.mkdir(parents=True, exist_ok=True)
            cmd = [
                str(SOLVER_BIN),
                "--grid", str(gpath),
                "--restart", str(restart_in),
                "--out_dir", str(seg_dir),
                "--mach", "0.725",
                "--alpha", f"{case['alpha_deg']:.2f}",
                "--reynolds", "1.0e7",
                "--farfield_vortex", "false",
                "--bl_cwk", str(case["bl_cwk"]),
                "--bl_peak_interp", "true",
                "--cfl", str(case.get("cfl", 5.0)),
                "--mg_levels", str(case.get("mg_levels", 2)),
                "--mg_cycle", "V",
                "--mg_coarse_viscous", "false",
                "--mg_coarse_cfl", str(case.get("mg_coarse_cfl", 3.0)),
                "--mg_prolong_relax", str(case.get("mg_prolong_relax", 0.70)),
                "--mg_max_rel_change", "0.25",
                "--dual_time_dt", f"{case['dt_star']:.4f}",
                "--physical_steps", str(n_steps),
                "--inner_cycles", str(case["inner_cycles"]),
                "--inner_res_tol", "1e-4",
                "--print_every", "50",
            ]
            t0 = time.time()
            log_path = seg_dir / "run.log"
            print(f"[RUN] {cid} seg{s_idx}/{len(seg_steps)} ({n_steps} steps, dt*={case['dt_star']})...")
            with open(log_path, "w") as lf:
                subprocess.run(cmd, env=env, stdout=lf, stderr=subprocess.STDOUT, check=True)
            print(f"[DONE] {cid} seg{s_idx}/{len(seg_steps)} in {time.time() - t0:.1f}s")


def export_urans_summary() -> None:
    urans_root = RUNS_DIR / "wp4_urans"
    out_csv = PHASE3_EXP_DIR / "urans_dual_time_m0725.csv"
    ts_csv = PHASE3_EXP_DIR / "urans_m0725_timeseries.csv"

    rows: list[dict[str, Any]] = []
    ts_rows: list[dict[str, Any]] = []

    for case in URANS_CASES:
        cid = case["case_id"]
        seg_arrays: list[np.ndarray] = []
        last_surf_path: Path | None = None
        for s_idx in range(1, len(case["seg_steps"]) + 1):
            seg_dir = urans_root / f"{case['seg_prefix']}_seg{s_idx}"
            ph = seg_dir / "phys_history.csv"
            if not ph.exists():
                break
            arr = np.loadtxt(ph, delimiter=",", skiprows=1)
            if arr.ndim == 1:
                arr = arr[None, :]
            seg_arrays.append(arr)
            if (seg_dir / "surface.csv").exists():
                last_surf_path = seg_dir / "surface.csv"

        if not seg_arrays:
            continue

        data = np.vstack(seg_arrays)
        phys_step = data[:, 0]
        t_star = data[:, 1]
        inner_cyc = data[:, 4]
        inner_drop = data[:, 5]
        res_init = data[:, 6]
        res_end = data[:, 7]
        cl = data[:, 8]
        cd = data[:, 9]
        p5 = data[:, 13]
        p6 = data[:, 14]
        p7 = data[:, 15]

        stats = compute_urans_cycle_locked_stats(t_star, cl, cd, p5, p6, p7)
        surf = extract_surface_shock_and_sep(last_surf_path, 0.725) if last_surf_path else {
            "xs_sonic": math.nan,
            "sep_frac": math.nan,
        }

        d_q3 = stats["dCL_Q3_ptp"]
        d_ptp = stats["dCL_ptp"]
        is_buffet = (d_ptp >= 5.0e-3) and (d_ptp >= 0.65 * max(d_q3, 1e-12)) and (stats["n_periods_win"] >= 1)
        status = "buffet" if is_buffet else ("damped" if d_ptp < 1.5e-3 else "decaying")

        rows.append(
            {
                "case_id": cid,
                "mach": "0.725",
                "alpha_deg": f"{case['alpha_deg']:.2f}",
                "bl_cwk": f"{case['bl_cwk']:.2f}",
                "dt_star": f"{case['dt_star']:.2f}",
                "total_steps": int(phys_step[-1]),
                "t_star_end": f"{float(t_star[-1]):.2f}",
                "inner_cycles_cfg": int(np.median(inner_cyc)),
                "median_inner_log10_drop": f"{float(np.median(inner_drop)):.4f}",
                "median_res_dual_init": f"{float(np.median(res_init)):.6e}",
                "median_res_dual_end": f"{float(np.median(res_end)):.6e}",
                "CL_mean": f"{stats['CL_mean']:.6f}",
                "CL_min": f"{stats['CL_min']:.6f}",
                "CL_max": f"{stats['CL_max']:.6f}",
                "CD_mean": f"{stats['CD_mean']:.6f}",
                "dCL_Q2_ptp": f"{stats['dCL_Q2_ptp']:.6e}",
                "dCL_Q3_ptp": f"{d_q3:.6e}",
                "dCL_Q4_raw_ptp": f"{stats['dCL_Q4_raw_ptp']:.6e}",
                "dCL_ptp": f"{d_ptp:.6e}",
                "T_star": f"{stats['T_star']:.4f}",
                "f_bar_tp2485": f"{stats['f_bar_tp2485']:.4f}",
                "strouhal_fc_U": f"{stats['strouhal_fc_U']:.5f}",
                "n_periods_win": stats["n_periods_win"],
                "win_t_start": f"{stats['win_t_start']:.2f}",
                "win_t_end": f"{stats['win_t_end']:.2f}",
                "p524_mean": f"{stats['p524_mean']:.6f}",
                "dp524_ptp": f"{stats['dp524_ptp']:.6e}",
                "p630_mean": f"{stats['p630_mean']:.6f}",
                "dp630_ptp": f"{stats['dp630_ptp']:.6e}",
                "xs_sonic_end": f"{surf['xs_sonic']:.4f}" if math.isfinite(surf["xs_sonic"]) else "",
                "sep_frac_end": f"{surf['sep_frac']:.4f}" if math.isfinite(surf["sep_frac"]) else "",
                "status": status,
            }
        )

        # Compact stride timeseries for clean-checkout synthesis plotting (dt*=0.10 stride 2, dt*=0.05 stride 4 -> ~350 pts/curve)
        stride = 4 if case["dt_star"] < 0.08 else 2
        idxs = list(range(0, len(t_star), stride))
        if idxs[-1] != len(t_star) - 1:
            idxs.append(len(t_star) - 1)
        for k_i in idxs:
            ts_rows.append(
                {
                    "case_id": cid,
                    "t_star": f"{float(t_star[k_i]):.3f}",
                    "CL": f"{float(cl[k_i]):.6f}",
                    "CD": f"{float(cd[k_i]):.6f}",
                    "p_x0.524": f"{float(p5[k_i]):.6f}",
                    "p_x0.630": f"{float(p6[k_i]):.6f}",
                }
            )

    if rows:
        with open(out_csv, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(rows)
        print(f"[EXPORT] Wrote {len(rows)} URANS summary rows to {out_csv}")

    if ts_rows:
        with open(ts_csv, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=["case_id", "t_star", "CL", "CD", "p_x0.524", "p_x0.630"])
            writer.writeheader()
            writer.writerows(ts_rows)
        print(f"[EXPORT] Wrote {len(ts_rows)} compact URANS time-series rows to {ts_csv}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Run Phase 4 WP4 (641x129 fine-grid & BDF2 dual-time URANS).")
    parser.add_argument("--stage", choices=["fine_grid", "urans", "export", "all"], default="all")
    parser.add_argument("--only", type=str, default=None, help="Comma-separated step tags or URANS case_ids")
    parser.add_argument("--seg", type=int, default=None, help="Optional 1-based segment index for URANS")
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--omp", type=int, default=4)
    args = parser.parse_args()

    only_set = {s.strip() for s in args.only.split(",") if s.strip()} if args.only else None

    if args.stage in ("fine_grid", "all"):
        run_fine_grid_stage(only_set, args.force, args.omp)
        export_fine_grid_summary()
    if args.stage in ("urans", "all"):
        run_urans_stage(only_set, args.seg, args.force, args.omp)
        export_urans_summary()
    if args.stage == "export":
        export_fine_grid_summary()
        export_urans_summary()


if __name__ == "__main__":
    main()
