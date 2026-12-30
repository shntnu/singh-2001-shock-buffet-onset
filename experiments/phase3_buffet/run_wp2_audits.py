#!/usr/bin/env python3
"""Phase 4 WP2 Runner: Compact R_far Bound (S1/S4/S5), M=0.725 Downward Hysteresis & M=0.800 9000-WU Long-Horizon Audit.

Stages:
  --stage rfar_bound : [E6-AGY-f85f064e] + [P4-AGY-f69b18c2]
                       1) Assert C-grid metric positivity across L0..L3, wake-cut continuity, symmetry, and BL
                          orthogonality down to R_far = 6c.
                       2) Run steady anchors S1 (0.725, 3.5 deg), S4 (0.775, 2.5 deg), S5 (0.800, 1.4 deg) across
                          R_far in {6, 8, 10, 12, 15, 18} x sigma in {0.5, 2/3} (farfield_vortex=false, untuned JST
                          k2=0.5, k4=1/32, bl_cwk=0.25) -> experiments/phase2_steady/rfar_compact_bound.csv.
  --stage hysteresis : [E1] Downward-alpha continuation at M=0.725 (5.0 -> 4.9 -> 4.8 -> 4.7 -> 4.6 -> 4.5 deg,
                       3600 WU/step) on both 2L-V and 1L-SG (plus 0.1-deg 1L-SG upward reference 4.5..5.0 deg)
                       -> experiments/phase3_buffet/hysteresis_m0725.csv.
  --stage m0800_long : [E2] & [S3] Long-horizon 9000-WU/step 0.1-deg continuation across alpha in [1.8, 2.3] deg
                       at M=0.800 on 2L-V and 1L-SG with cycle-locked integer-period windowing
                       -> experiments/phase3_buffet/m0800_long_horizon.csv, and sync settled 1.8..2.3 deg rows
                       into build/phase3_runs/mach_sweeps/ for unified multi_mach_buffet_sweeps.csv export.
  --stage export     : Re-summarize cached build/phase3_runs/wp2_* outputs into compact CSVs without re-running CFD.

All transient binary grids, restarts, logs, and raw run directories remain strictly inside gitignored `build/`.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
PHASE2_EXP_DIR = REPO_ROOT / "experiments" / "phase2_steady"
PHASE3_EXP_DIR = Path(__file__).resolve().parent
BUILD_DIR = REPO_ROOT / "build"
SOLVER_BIN = BUILD_DIR / "singh_ns"
GRID_DIR = BUILD_DIR / "phase3_grids"
RUNS_DIR = BUILD_DIR / "phase3_runs"

sys.path.insert(0, str(REPO_ROOT / "grids"))
sys.path.insert(0, str(PHASE3_EXP_DIR))

from generate_cgrid import generate_cgrid, write_binary_grid
from run_phase3_sweeps import (
    PRIMARY_2LV_FLAGS,
    compute_cycle_locked_stats,
    export_all_summaries,
    extract_surface_shock_and_sep,
)

RFAR_VALUES: list[float] = [6.0, 8.0, 10.0, 12.0, 15.0, 18.0]
SIGMA_VALUES: list[tuple[str, float]] = [("0.5000", 0.5), ("0.6667", 2.0 / 3.0)]

STEADY_ANCHORS: list[dict[str, Any]] = [
    {"case_id": "S1", "mach": 0.725, "alpha_deg": 3.5, "CL_singh": 0.543, "CL_tp2485": 0.579, "probe_col": None, "probe_singh": None},
    {"case_id": "S4", "mach": 0.775, "alpha_deg": 2.5, "CL_singh": 0.431, "CL_tp2485": 0.488, "probe_col": "p_x0.524", "probe_singh": 0.695},
    {"case_id": "S5", "mach": 0.800, "alpha_deg": 1.4, "CL_singh": 0.264, "CL_tp2485": 0.301, "probe_col": "p_x0.748", "probe_singh": 1.100},
]


def ensure_and_verify_cgrid(r_far: float) -> tuple[Path, dict[str, Any]]:
    """Generate 321x65 C-grid for r_far and verify L0..L3 metric positivity, wake continuity, symmetry, and BL angle."""
    GRID_DIR.mkdir(parents=True, exist_ok=True)
    rf_s = f"{r_far:g}"
    gpath = GRID_DIR / f"cgrid_321x65_y5.0e-6_R{rf_s}_mod_x4_vinokur.x"
    dpath = gpath.with_suffix(".diag.json")

    if not gpath.exists() or not dpath.exists():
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
        with open(dpath, "w") as f:
            json.dump(diag, f, indent=2)
    else:
        with open(dpath) as f:
            diag = json.load(f)

    # [P4-AGY-f69b18c2] Explicit metric assertions across all 4 MG levels L0..L3
    for lv in range(4):
        lv_info = diag["multigrid_levels"][lv]
        min_v = float(lv_info["min_area"])
        if not (min_v > 0.0) or int(lv_info["n_nonpositive_cells"]) != 0:
            raise RuntimeError(f"R_far={r_far} failed MG level_{lv} cell-area positivity: min_area={min_v}")
    if float(diag["wake_cut_max_error"]) >= 1e-14:
        raise RuntimeError(f"R_far={r_far} failed wake-cut continuity: {diag['wake_cut_max_error']}")
    if float(diag["mirror_sym_x_max_error"]) >= 1e-14 or float(diag["mirror_sym_y_max_error"]) >= 1e-14:
        raise RuntimeError(
            f"R_far={r_far} failed mirror symmetry: {diag['mirror_sym_x_max_error']}, {diag['mirror_sym_y_max_error']}"
        )
    if float(diag["bl_min_angle_deg"]) <= 60.0:
        raise RuntimeError(f"R_far={r_far} failed BL orthogonality gate: bl_min_angle_deg={diag['bl_min_angle_deg']}")

    return gpath, diag


def _run_rfar_steady_job(task: tuple[dict[str, Any], float, str, float, Path, bool, int]) -> str:
    anchor, r_far, sig_tag, sig_val, gpath, force, omp_threads = task
    cid = anchor["case_id"]
    rf_s = f"{r_far:g}"
    job_id = f"{cid}_R{rf_s}_sig{sig_tag}"
    out_dir = RUNS_DIR / "wp2_rfar_bound" / job_id
    hp = out_dir / "history.csv"
    if hp.exists() and not force:
        return f"[SKIP] {job_id}"

    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        str(SOLVER_BIN),
        "--grid",
        str(gpath),
        "--out_dir",
        str(out_dir),
        "--mach",
        str(anchor["mach"]),
        "--alpha",
        str(anchor["alpha_deg"]),
        "--reynolds",
        "1.0e7",
        "--farfield_vortex",
        "false",
        "--bl_cwk",
        "0.25",
        "--bl_peak_interp",
        "true",
        "--k2",
        "0.5",
        "--k4",
        str(1.0 / 32.0),
        "--sigma",
        f"{sig_val:.12f}",
        "--mg_levels",
        "4",
        "--mg_cycle",
        "W",
        "--fmg",
        "true",
        "--fmg_cycles",
        "20",
        "--max_cycles",
        "600",
        "--res_tol",
        "1.0e-9",
        "--print_every",
        "0",
        "--history_every",
        "1",
    ]
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(omp_threads)
    t0 = time.perf_counter()
    with open(out_dir / "run.log", "w") as lf:
        proc = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT, env=env)
    dt = time.perf_counter() - t0
    st = "OK" if proc.returncode == 0 else f"EXIT={proc.returncode}"
    return f"[{st}] {job_id} in {dt:.1f}s"


def export_rfar_bound_csv(diags: dict[float, dict[str, Any]]) -> None:
    raw_rows: list[dict[str, Any]] = []
    ref_cl: dict[str, float] = {}

    for anchor in STEADY_ANCHORS:
        cid = anchor["case_id"]
        for r_far in RFAR_VALUES:
            rf_s = f"{r_far:g}"
            diag = diags[r_far]
            for sig_tag, sig_val in SIGMA_VALUES:
                job_id = f"{cid}_R{rf_s}_sig{sig_tag}"
                out_dir = RUNS_DIR / "wp2_rfar_bound" / job_id
                hp = out_dir / "history.csv"
                sp = out_dir / "surface.csv"
                if not hp.exists():
                    continue
                h = np.loadtxt(hp, delimiter=",", skiprows=1)
                if h.ndim == 1:
                    h = h[None, :]
                tail = h[-max(1, len(h) // 5) :]
                cl_end = float(h[-1, 8])
                cd_end = float(h[-1, 9])
                cm_end = float(h[-1, 12])
                p524 = float(h[-1, 13])
                p630 = float(h[-1, 14])
                p748 = float(h[-1, 15])
                log_res = float(h[-1, 3])
                dcl_tail = float(np.ptp(tail[:, 8]))
                sinfo = extract_surface_shock_and_sep(sp, anchor["mach"])

                if abs(r_far - 15.0) < 1e-9 and sig_tag == "0.5000":
                    ref_cl[cid] = cl_end

                p_col = anchor["probe_col"]
                p_singh = anchor["probe_singh"]
                p_val = p524 if p_col == "p_x0.524" else (p748 if p_col == "p_x0.748" else math.nan)
                p_err_pct = round(100.0 * (p_val - p_singh) / p_singh, 3) if p_singh is not None else ""

                raw_rows.append(
                    {
                        "case_id": cid,
                        "mach": anchor["mach"],
                        "alpha_deg": anchor["alpha_deg"],
                        "r_far_c": r_far,
                        "inv_r_far": round(1.0 / r_far, 6),
                        "sigma": round(sig_val, 4),
                        "r_eta_stretch": round(float(diag["r_eta_ref"]), 5),
                        "min_vol_L0": f"{float(diag['multigrid_levels'][0]['min_area']):.3e}",
                        "min_vol_L3": f"{float(diag['multigrid_levels'][3]['min_area']):.3e}",
                        "bl_min_angle_deg": round(float(diag["bl_min_angle_deg"]), 2),
                        "cycles": int(h[-1, 0]),
                        "wu_end": round(float(h[-1, 1]), 1),
                        "log10_res_rho": round(log_res, 4),
                        "dCL_tail_ptp": f"{dcl_tail:.2e}",
                        "CL": round(cl_end, 6),
                        "CD": round(cd_end, 6),
                        "CM": round(cm_end, 6),
                        "CL_singh_target": anchor["CL_singh"],
                        "CL_tp2485_free_air": anchor["CL_tp2485"],
                        "dCL_vs_singh": round(cl_end - anchor["CL_singh"], 6),
                        "CL_err_singh_pct": round(100.0 * (cl_end - anchor["CL_singh"]) / anchor["CL_singh"], 2),
                        "p_x0.524": round(p524, 6),
                        "p_x0.630": round(p630, 6),
                        "p_x0.748": round(p748, 6),
                        "probe_err_singh_pct": p_err_pct,
                        "xs_sonic": sinfo["xs_sonic"],
                        "sep_frac": sinfo["sep_frac"],
                    }
                )

    for r in raw_rows:
        cid = r["case_id"]
        base_v = ref_cl.get(cid, math.nan)
        r["dCL_vs_R15_sig05"] = round(float(r["CL"]) - base_v, 6) if math.isfinite(base_v) else ""

    if raw_rows:
        out_csv = PHASE2_EXP_DIR / "rfar_compact_bound.csv"
        with open(out_csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(raw_rows[0].keys()))
            w.writeheader()
            w.writerows(raw_rows)
        print(f"Wrote {len(raw_rows)} rows -> {out_csv}", flush=True)


def run_rfar_bound(workers: int, omp_threads: int, force: bool) -> None:
    diags: dict[float, dict[str, Any]] = {}
    gpaths: dict[float, Path] = {}
    for r_far in RFAR_VALUES:
        gp, dg = ensure_and_verify_cgrid(r_far)
        gpaths[r_far] = gp
        diags[r_far] = dg
        print(
            f"[GRID OK] R_far={r_far:g}c: r_eta={dg['r_eta_ref']:.5f}, "
            f"min_area(L0..L3)=({dg['multigrid_levels'][0]['min_area']:.2e} .. "
            f"{dg['multigrid_levels'][3]['min_area']:.2e}), "
            f"bl_min_angle={dg['bl_min_angle_deg']:.2f} deg",
            flush=True,
        )

    tasks = [
        (anchor, r_far, sig_tag, sig_val, gpaths[r_far], force, omp_threads)
        for anchor in STEADY_ANCHORS
        for r_far in RFAR_VALUES
        for sig_tag, sig_val in SIGMA_VALUES
    ]
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(_run_rfar_steady_job, t) for t in tasks]
        for fut in as_completed(futs):
            print(fut.result(), flush=True)

    export_rfar_bound_csv(diags)


HYSTERESIS_SPECS: list[dict[str, Any]] = [
    {
        "series": "HYST_M0725_2LV_down",
        "protocol": "2L-V (C_wk=0.25)",
        "direction": "downward",
        "mach": 0.725,
        "alphas": [4.9, 4.8, 4.7, 4.6, 4.5],
        "max_cycles": 2400,  # 3600 WU/step
        "restart_rel": "mach_sweeps/M0725_2LV_cwk025/alpha_5.00/restart.sav",
        "flags": {**PRIMARY_2LV_FLAGS, "fmg": "false"},
    },
    {
        "series": "HYST_M0725_1LSG_up_fine",
        "protocol": "1L-SG (C_wk=0.25)",
        "direction": "upward",
        "mach": 0.725,
        "alphas": [4.6, 4.7, 4.8, 4.9, 5.0],
        "max_cycles": 3600,  # 3600 WU/step
        "restart_rel": "mach_sweeps/M0725_1LSG_cwk025/alpha_4.50/restart.sav",
        "flags": {"bl_cwk": 0.25, "bl_peak_interp": "true", "mg_levels": 1, "fmg": "false"},
    },
    {
        "series": "HYST_M0725_1LSG_down",
        "protocol": "1L-SG (C_wk=0.25)",
        "direction": "downward",
        "mach": 0.725,
        "alphas": [4.9, 4.8, 4.7, 4.6, 4.5],
        "max_cycles": 3600,  # 3600 WU/step
        "restart_rel": "wp2_hysteresis/HYST_M0725_1LSG_up_fine/alpha_5.00/restart.sav",
        "flags": {"bl_cwk": 0.25, "bl_peak_interp": "true", "mg_levels": 1, "fmg": "false"},
    },
    {
        "series": "HYST_M0725_1LSG_down_a47_9000WU",
        "protocol": "1L-SG (C_wk=0.25, 9000 WU = 5 SG periods)",
        "direction": "downward_long_check",
        "mach": 0.725,
        "alphas": [4.7],
        "max_cycles": 9000,  # 9000 WU (~5.1 single-grid periods, matching ~4.7 2L-V periods at 3600 WU)
        "restart_rel": "wp2_hysteresis/HYST_M0725_1LSG_down/alpha_4.80/restart.sav",
        "flags": {"bl_cwk": 0.25, "bl_peak_interp": "true", "mg_levels": 1, "fmg": "false"},
    },
]


M0800_LONG_SPECS: list[dict[str, Any]] = [
    {
        "series": "M0800_2LV_9000WU_p1",
        "protocol": "2L-V (C_wk=0.25)",
        "target_series": "M0800_2LV_cwk025",
        "mach": 0.800,
        "alphas": [1.8, 1.9, 2.0],
        "max_cycles": 6000,  # 9000 WU/step
        "restart_rel": "mach_sweeps/M0800_2LV_cwk025/alpha_1.70/restart.sav",
        "flags": {**PRIMARY_2LV_FLAGS, "fmg": "false"},
    },
    {
        "series": "M0800_2LV_9000WU_p2",
        "protocol": "2L-V (C_wk=0.25)",
        "target_series": "M0800_2LV_cwk025",
        "mach": 0.800,
        "alphas": [2.1, 2.2, 2.3],
        "max_cycles": 6000,  # 9000 WU/step
        "restart_rel": "wp2_m0800_long/M0800_2LV_9000WU_p1/alpha_2.00/restart.sav",
        "flags": {**PRIMARY_2LV_FLAGS, "fmg": "false"},
    },
    {
        "series": "M0800_1LSG_9000WU_p1",
        "protocol": "1L-SG (C_wk=0.25)",
        "target_series": "M0800_1LSG_cwk025",
        "mach": 0.800,
        "alphas": [1.8, 1.9, 2.0],
        "max_cycles": 9000,  # 9000 WU/step
        "restart_rel": "mach_sweeps/M0800_1LSG_cwk025/alpha_1.60/restart.sav",
        "flags": {"bl_cwk": 0.25, "bl_peak_interp": "true", "mg_levels": 1, "fmg": "false"},
    },
    {
        "series": "M0800_1LSG_9000WU_p2",
        "protocol": "1L-SG (C_wk=0.25)",
        "target_series": "M0800_1LSG_cwk025",
        "mach": 0.800,
        "alphas": [2.1, 2.2, 2.3],
        "max_cycles": 9000,  # 9000 WU/step
        "restart_rel": "wp2_m0800_long/M0800_1LSG_9000WU_p1/alpha_2.00/restart.sav",
        "flags": {"bl_cwk": 0.25, "bl_peak_interp": "true", "mg_levels": 1, "fmg": "false"},
    },
]


def _run_continuation_spec(spec: dict[str, Any], sub_dir: str, omp_threads: int, force: bool) -> str:
    series = spec["series"]
    out_dir = RUNS_DIR / sub_dir / series
    alphas = spec["alphas"]
    last_hp = out_dir / f"alpha_{alphas[-1]:.2f}" / "history.csv"
    if last_hp.exists() and not force:
        return f"[SKIP] {series} already complete."

    rpath = RUNS_DIR / spec["restart_rel"]
    if not rpath.exists():
        raise FileNotFoundError(f"Missing restart {rpath} for {series}")

    gpath, _ = ensure_and_verify_cgrid(15.0)
    out_dir.mkdir(parents=True, exist_ok=True)
    alpha_str = ",".join(f"{a:.2f}" for a in alphas)
    cmd = [
        str(SOLVER_BIN),
        "--grid",
        str(gpath),
        "--out_dir",
        str(out_dir),
        "--restart",
        str(rpath),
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
    for k, v in spec["flags"].items():
        cmd.extend([f"--{k}", str(v)])

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(omp_threads)
    t0 = time.perf_counter()
    with open(out_dir / "run.log", "w") as lf:
        proc = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT, env=env)
    dt = time.perf_counter() - t0
    if proc.returncode != 0:
        raise RuntimeError(f"{series} failed with exit code {proc.returncode}")
    return f"[OK] {series} ({alphas}) in {dt:.1f}s"


def _classify_history_dir(d: Path, mach: float) -> dict[str, Any] | None:
    hp = d / "history.csv"
    sp = d / "surface.csv"
    if not hp.exists():
        return None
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
    stats = compute_cycle_locked_stats(wu, cl, cd=cd, p5=p5, p6=p6, p7=p7)
    d_q1 = float(np.ptp(cl[: n // 4])) if n >= 8 else float(np.ptp(cl))
    d_q2 = float(np.ptp(cl[n // 4 : n // 2])) if n >= 8 else float(np.ptp(cl))
    d_q3 = float(stats["dCL_Q3_ptp"])
    d_q4_raw = float(stats["dCL_Q4_raw_ptp"])
    d_win = float(stats["dCL_ptp"])
    k_per = int(stats["n_periods_win"])
    log_res_end = float(h[-1, 3])

    if log_res_end > -2.0 and d_q4_raw >= 0.45 * max(d_q3, 1e-12) and (
        d_win >= 5.0e-3 or (d_win >= 1.0e-3 and k_per >= 1 and d_q4_raw >= 0.75 * max(d_q3, 1e-12))
    ):
        status = "buffet"
    elif d_win >= 3.0e-5:
        status = "marginal_wiggles"
    else:
        status = "steady"

    sinfo = extract_surface_shock_and_sep(sp, mach)
    return {
        "cycles": n,
        "wu_end": round(float(wu[-1]), 2),
        "status": status,
        "CL_mean": round(float(stats["CL_mean"]), 6),
        "CL_min": round(float(stats["CL_min"]), 6),
        "CL_max": round(float(stats["CL_max"]), 6),
        "CD_mean": round(float(stats["CD_mean"]), 6),
        "dCL_Q1_ptp": f"{d_q1:.3e}",
        "dCL_Q2_ptp": f"{d_q2:.3e}",
        "dCL_Q3_ptp": f"{d_q3:.3e}",
        "dCL_Q4_raw_ptp": f"{d_q4_raw:.3e}",
        "dCL_ptp": f"{d_win:.3e}",
        "p524_mean": round(float(stats["p524_mean"]), 6),
        "dp524_ptp": f"{float(stats['dp524_ptp']):.3e}",
        "p630_mean": round(float(stats["p630_mean"]), 6),
        "dp630_ptp": f"{float(stats['dp630_ptp']):.3e}",
        "p748_mean": round(float(stats["p748_mean"]), 6),
        "dp748_ptp": f"{float(stats['dp748_ptp']):.3e}",
        "period_wu": stats["period_wu"],
        "n_periods_win": k_per,
        "xs_sonic_end": sinfo["xs_sonic"],
        "xs_grad_end": sinfo["xs_grad"],
        "sep_frac_end": sinfo["sep_frac"],
        "log10_res_end": round(log_res_end, 4),
    }


def export_hysteresis_csv() -> None:
    rows: list[dict[str, Any]] = []
    alphas = [4.5, 4.6, 4.7, 4.8, 4.9, 5.0]

    # 1) 2L-V upward (from mach_sweeps/M0725_2LV_cwk025) & downward (from wp2_hysteresis/HYST_M0725_2LV_down + 5.00 start)
    for direction, base_dir, start_50_dir in [
        ("upward", RUNS_DIR / "mach_sweeps" / "M0725_2LV_cwk025", None),
        ("downward", RUNS_DIR / "wp2_hysteresis" / "HYST_M0725_2LV_down", RUNS_DIR / "mach_sweeps" / "M0725_2LV_cwk025" / "alpha_5.00"),
    ]:
        seq = alphas if direction == "upward" else list(reversed(alphas))
        for a in seq:
            d = start_50_dir if (direction == "downward" and abs(a - 5.0) < 1e-9) else (base_dir / f"alpha_{a:.2f}")
            info = _classify_history_dir(d, 0.725)
            if info is not None:
                rows.append({"protocol": "2L-V (C_wk=0.25)", "direction": direction, "alpha_deg": a, **info})

    # 2) 1L-SG upward (4.50 from M0725_1LSG_cwk025 + 4.60..5.00 from HYST_M0725_1LSG_up_fine) & downward
    for direction in ("upward", "downward"):
        seq = alphas if direction == "upward" else list(reversed(alphas))
        for a in seq:
            if direction == "upward":
                if abs(a - 4.5) < 1e-9:
                    d = RUNS_DIR / "mach_sweeps" / "M0725_1LSG_cwk025" / "alpha_4.50"
                else:
                    d = RUNS_DIR / "wp2_hysteresis" / "HYST_M0725_1LSG_up_fine" / f"alpha_{a:.2f}"
            else:
                if abs(a - 5.0) < 1e-9:
                    d = RUNS_DIR / "wp2_hysteresis" / "HYST_M0725_1LSG_up_fine" / "alpha_5.00"
                else:
                    d = RUNS_DIR / "wp2_hysteresis" / "HYST_M0725_1LSG_down" / f"alpha_{a:.2f}"
            info = _classify_history_dir(d, 0.725)
            if info is not None:
                rows.append({"protocol": "1L-SG (C_wk=0.25)", "direction": direction, "alpha_deg": a, **info})

    d_ext = RUNS_DIR / "wp2_hysteresis" / "HYST_M0725_1LSG_down_a47_9000WU" / "alpha_4.70"
    info_ext = _classify_history_dir(d_ext, 0.725)
    if info_ext is not None:
        rows.append({"protocol": "1L-SG (C_wk=0.25)", "direction": "downward_9000WU", "alpha_deg": 4.7, **info_ext})

    if rows:
        out_csv = PHASE3_EXP_DIR / "hysteresis_m0725.csv"
        with open(out_csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"Wrote {len(rows)} rows -> {out_csv}", flush=True)


def export_m0800_long_csv(sync_mach_sweeps: bool = True) -> None:
    rows: list[dict[str, Any]] = []

    # Include short-horizon baseline rows (2400 WU on 2L-V, 4000 WU on 1L-SG) BEFORE syncing if backup exists or read from archive
    short_backup_dir = RUNS_DIR / "wp2_m0800_long" / "short_horizon_backup"
    if sync_mach_sweeps:
        for tser in ("M0800_2LV_cwk025", "M0800_1LSG_cwk025"):
            for a in (1.8, 1.9, 2.0, 2.1, 2.2, 2.3):
                src_short = RUNS_DIR / "mach_sweeps" / tser / f"alpha_{a:.2f}"
                bkp_short = short_backup_dir / tser / f"alpha_{a:.2f}"
                if src_short.exists() and not bkp_short.exists():
                    hp = src_short / "history.csv"
                    if hp.exists():
                        h = np.loadtxt(hp, delimiter=",", skiprows=1)
                        # Only back up if it is actually the short-horizon run (< 5000 cycles)
                        if len(h) < 5000:
                            bkp_short.parent.mkdir(parents=True, exist_ok=True)
                            shutil.copytree(src_short, bkp_short)

    for protocol, tser, short_wu_label in [
        ("2L-V (C_wk=0.25)", "M0800_2LV_cwk025", "short_2400WU"),
        ("1L-SG (C_wk=0.25)", "M0800_1LSG_cwk025", "short_4000WU"),
    ]:
        for a in (1.8, 1.9, 2.0, 2.1, 2.2, 2.3):
            bkp_d = short_backup_dir / tser / f"alpha_{a:.2f}"
            if not bkp_d.exists():
                bkp_d = RUNS_DIR / "mach_sweeps" / tser / f"alpha_{a:.2f}"
            info_s = _classify_history_dir(bkp_d, 0.800)
            if info_s is not None and int(info_s["cycles"]) < 5000:
                rows.append({"protocol": protocol, "horizon": short_wu_label, "alpha_deg": a, **info_s})

    # Long-horizon 9000 WU rows
    for spec in M0800_LONG_SPECS:
        base_d = RUNS_DIR / "wp2_m0800_long" / spec["series"]
        for a in spec["alphas"]:
            d = base_d / f"alpha_{a:.2f}"
            info = _classify_history_dir(d, 0.800)
            if info is not None:
                rows.append({"protocol": spec["protocol"], "horizon": "long_9000WU", "alpha_deg": a, **info})
                if sync_mach_sweeps:
                    dst = RUNS_DIR / "mach_sweeps" / spec["target_series"] / f"alpha_{a:.2f}"
                    dst.mkdir(parents=True, exist_ok=True)
                    for fname in ("history.csv", "surface.csv", "restart.sav"):
                        sf = d / fname
                        if sf.exists():
                            shutil.copy2(sf, dst / fname)

    if rows:
        rows.sort(key=lambda r: (0 if "2L-V" in r["protocol"] else 1, 0 if "short" in r["horizon"] else 1, float(r["alpha_deg"])))
        out_csv = PHASE3_EXP_DIR / "m0800_long_horizon.csv"
        with open(out_csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"Wrote {len(rows)} rows -> {out_csv}", flush=True)

    # Also extend M0800_1LSG_cwk025 alphas in run_phase3_sweeps export if 1.90 is now present
    if sync_mach_sweeps:
        export_all_summaries()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage", choices=["rfar_bound", "hysteresis", "m0800_long", "export", "all"], required=True)
    parser.add_argument("--only", type=str, default="")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--omp", type=int, default=2)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    if args.stage in ("rfar_bound", "all"):
        run_rfar_bound(workers=args.workers, omp_threads=args.omp, force=args.force)

    if args.stage in ("hysteresis", "all"):
        for spec in HYSTERESIS_SPECS:
            if args.only and args.only not in spec["series"]:
                continue
            print(_run_continuation_spec(spec, "wp2_hysteresis", omp_threads=args.omp, force=args.force), flush=True)
        export_hysteresis_csv()

    if args.stage in ("m0800_long", "all"):
        # Back up short-horizon 1.8..2.3 directories before running/syncing
        export_m0800_long_csv(sync_mach_sweeps=True)
        for spec in M0800_LONG_SPECS:
            if args.only and args.only not in spec["series"]:
                continue
            print(_run_continuation_spec(spec, "wp2_m0800_long", omp_threads=args.omp, force=args.force), flush=True)
        export_m0800_long_csv(sync_mach_sweeps=True)

    if args.stage == "export":
        diags = {rf: ensure_and_verify_cgrid(rf)[1] for rf in RFAR_VALUES}
        export_rfar_bound_csv(diags)
        export_hysteresis_csv()
        export_m0800_long_csv(sync_mach_sweeps=True)


if __name__ == "__main__":
    main()
