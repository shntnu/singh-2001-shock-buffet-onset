#!/usr/bin/env python3
"""Phase 4 WP3 Runner: Literature-Grounded NAL/DLR Mechanism Checks for [S1] ([E4]).

Tests two literature-grounded numerical mechanisms without altering the fine-grid steady RANS operator R_fine(W) = 0:
  1) WP3.1 ([P1-AGY-f69b18c2]): Convective-only coarse FAS operator (`--mg_coarse_viscous false`, Qv = 0 on levels >= 1,
     Swanson & Turkel 1987 p. 59 / Radespiel, Rossow & Swanson 1990 §III.D).
  2) WP3.2 ([P2-AGY-d6278752], [P2-AGY-f69b18c2]): Multi-cycle-lagged (`--bl_update_every K`, K in {5, 10, 20}),
     under-relaxed (`--bl_relax omega`, omega in {0.25, 0.10, 0.05, 0.02}), and post-settling frozen
     (`--bl_freeze_after_wu 300`) Baldwin-Lomax eddy-viscosity updates with unrelaxed first-cycle seeding.

Stages:
  --stage s1_invariance : Verify exact steady fixed-point invariance (|dCL| < 1e-6) and >= 5-order steady MG damping
                          on S1 (M=0.725, alpha=3.5 deg, C_wk=0.25, 4L-W) -> wp3_s1_fixed_point_invariance.csv.
  --stage m0725_matrix  : Execute 15 continuation sweeps across alpha in [4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.4] deg at
                          M=0.725, C_wk=0.25 -> wp3_nal_dlr_mechanism_m0725.csv.
  --stage export        : Re-summarize cached build/phase3_runs/wp3_* runs into compact CSVs.

All transient grids, restarts, logs, and raw run directories remain strictly inside gitignored `build/`.
"""

from __future__ import annotations

import argparse
import csv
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
RUNS_DIR = BUILD_DIR / "phase3_runs"

sys.path.insert(0, str(EXP_DIR))
from run_phase3_sweeps import (
    PRIMARY_2LV_FLAGS,
    ensure_grid,
    summarize_series_list,
)

POSGUARD_4LW_FLAGS: dict[str, Any] = {
    "bl_cwk": 0.25,
    "bl_peak_interp": "true",
    "bl_tau_mode": "tau_max",
    "bl_fmax_mode": "degani_schiff",
    "mg_levels": 4,
    "mg_cycle": "W",
    "mg_coarsest_sweeps": 2,
    "mg_coarse_cfl": 3.5,
    "mg_max_rel_change": 0.25,
    "mg_prolong_relax": 0.75,
}

S1_INVARIANCE_CASES: list[dict[str, Any]] = [
    {"case_id": "S1_base_4LW", "desc": "Baseline 4L-W (viscous coarse FAS, BL every cycle, omega=1.0)", "max_cycles": 900, "flags": {}},
    {
        "case_id": "S1_euler_coarse_2LV",
        "desc": "2L-V posguard with convective-only coarse FAS (--mg_coarse_viscous false)",
        "max_cycles": 1400,
        "flags": {**PRIMARY_2LV_FLAGS, "mg_coarse_viscous": "false"},
    },
    {
        "case_id": "S1_euler_coarse_4LW_posguard",
        "desc": "4L-W posguard with convective-only coarse FAS (--mg_coarse_viscous false)",
        "max_cycles": 900,
        "flags": {**POSGUARD_4LW_FLAGS, "mg_coarse_viscous": "false"},
    },
    {"case_id": "S1_euler_coarse_4LW_raw", "desc": "Un-guarded 4L-W with convective-only coarse FAS (--mg_coarse_viscous false)", "max_cycles": 900, "flags": {"mg_coarse_viscous": "false"}},
    {"case_id": "S1_lag_K10_4LW", "desc": "4L-W with BL update lag K=10 (--bl_update_every 10)", "max_cycles": 900, "flags": {"bl_update_every": 10}},
    {"case_id": "S1_relax_w010_4LW", "desc": "4L-W with BL under-relaxation omega=0.10 (--bl_relax 0.10)", "max_cycles": 1000, "flags": {"bl_relax": 0.10}},
    {
        "case_id": "S1_euler_coarse_2LV_relax_w005",
        "desc": "2L-V posguard with Euler coarse FAS + BL under-relaxation omega=0.05",
        "max_cycles": 1600,
        "flags": {**PRIMARY_2LV_FLAGS, "mg_coarse_viscous": "false", "bl_relax": 0.05},
    },
]

WP3_SWEEPS: list[dict[str, Any]] = [
    # --- Group A: WP3.1 Convective-Only Euler+JST Coarse FAS (Swanson & Turkel 1987 p. 59) ---
    {
        "series": "WP3_A1_4LW_euler_coarse_raw",
        "group": "A_Euler_Coarse_FAS",
        "mach": 0.725,
        "r_far": 15.0,
        "alphas": [4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.4],
        "max_cycles": 1400,
        "restart_rel": "mach_sweeps/M0725_2LV_cwk025/alpha_4.40/restart.sav",
        "flags": {
            "bl_cwk": 0.25,
            "bl_peak_interp": "true",
            "mg_levels": 4,
            "mg_cycle": "W",
            "mg_coarse_viscous": "false",
            "fmg": "false",
        },
    },
    {
        "series": "WP3_A2_4LW_euler_coarse_posguard",
        "group": "A_Euler_Coarse_FAS",
        "mach": 0.725,
        "r_far": 15.0,
        "alphas": [4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.4],
        "max_cycles": 1400,
        "restart_rel": "mach_sweeps/M0725_2LV_cwk025/alpha_4.40/restart.sav",
        "flags": {
            **POSGUARD_4LW_FLAGS,
            "mg_coarse_viscous": "false",
            "fmg": "false",
        },
    },
    {
        "series": "WP3_A3_4LV_euler_coarse_posguard",
        "group": "A_Euler_Coarse_FAS",
        "mach": 0.725,
        "r_far": 15.0,
        "alphas": [4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.4],
        "max_cycles": 1600,
        "restart_rel": "mach_sweeps/M0725_2LV_cwk025/alpha_4.40/restart.sav",
        "flags": {
            **POSGUARD_4LW_FLAGS,
            "mg_cycle": "V",
            "mg_coarse_viscous": "false",
            "fmg": "false",
        },
    },
    {
        "series": "WP3_A4_2LV_euler_coarse_posguard",
        "group": "A_Euler_Coarse_FAS",
        "mach": 0.725,
        "r_far": 15.0,
        "alphas": [4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.4],
        "max_cycles": 1600,
        "restart_rel": "mach_sweeps/M0725_2LV_cwk025/alpha_4.40/restart.sav",
        "flags": {
            **PRIMARY_2LV_FLAGS,
            "mg_coarse_viscous": "false",
            "fmg": "false",
        },
    },
    # --- Group B: WP3.2a Multi-Cycle-Lagged Baldwin-Lomax Updates (K in {5, 10, 20}) ---
    {
        "series": "WP3_B1_2LV_lag_K5",
        "group": "B_BL_Update_Lag",
        "mach": 0.725,
        "r_far": 15.0,
        "alphas": [4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.4],
        "max_cycles": 1600,
        "restart_rel": "mach_sweeps/M0725_2LV_cwk025/alpha_4.40/restart.sav",
        "flags": {**PRIMARY_2LV_FLAGS, "bl_update_every": 5, "fmg": "false"},
    },
    {
        "series": "WP3_B2_2LV_lag_K10",
        "group": "B_BL_Update_Lag",
        "mach": 0.725,
        "r_far": 15.0,
        "alphas": [4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.4],
        "max_cycles": 1600,
        "restart_rel": "mach_sweeps/M0725_2LV_cwk025/alpha_4.40/restart.sav",
        "flags": {**PRIMARY_2LV_FLAGS, "bl_update_every": 10, "fmg": "false"},
    },
    {
        "series": "WP3_B3_2LV_lag_K20",
        "group": "B_BL_Update_Lag",
        "mach": 0.725,
        "r_far": 15.0,
        "alphas": [4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.4],
        "max_cycles": 1600,
        "restart_rel": "mach_sweeps/M0725_2LV_cwk025/alpha_4.40/restart.sav",
        "flags": {**PRIMARY_2LV_FLAGS, "bl_update_every": 20, "fmg": "false"},
    },
    {
        "series": "WP3_B4_4LW_euler_lag_K20",
        "group": "B_BL_Update_Lag",
        "mach": 0.725,
        "r_far": 15.0,
        "alphas": [4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.4],
        "max_cycles": 1400,
        "restart_rel": "mach_sweeps/M0725_2LV_cwk025/alpha_4.40/restart.sav",
        "flags": {**POSGUARD_4LW_FLAGS, "mg_coarse_viscous": "false", "bl_update_every": 20, "fmg": "false"},
    },
    # --- Group C: WP3.2b Under-Relaxed & Post-Settling Frozen mu_t (omega in {0.25, 0.10, 0.05, 0.02} + freeze) ---
    {
        "series": "WP3_C1_2LV_relax_w025",
        "group": "C1_BL_UnderRelax",
        "mach": 0.725,
        "r_far": 15.0,
        "alphas": [4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.4],
        "max_cycles": 1600,
        "restart_rel": "mach_sweeps/M0725_2LV_cwk025/alpha_4.40/restart.sav",
        "flags": {**PRIMARY_2LV_FLAGS, "bl_relax": 0.25, "fmg": "false"},
    },
    {
        "series": "WP3_C2_2LV_relax_w010",
        "group": "C1_BL_UnderRelax",
        "mach": 0.725,
        "r_far": 15.0,
        "alphas": [4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.4],
        "max_cycles": 1600,
        "restart_rel": "mach_sweeps/M0725_2LV_cwk025/alpha_4.40/restart.sav",
        "flags": {**PRIMARY_2LV_FLAGS, "bl_relax": 0.10, "fmg": "false"},
    },
    {
        "series": "WP3_C3_2LV_relax_w005",
        "group": "C1_BL_UnderRelax",
        "mach": 0.725,
        "r_far": 15.0,
        "alphas": [4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.4],
        "max_cycles": 1600,
        "restart_rel": "mach_sweeps/M0725_2LV_cwk025/alpha_4.40/restart.sav",
        "flags": {**PRIMARY_2LV_FLAGS, "bl_relax": 0.05, "fmg": "false"},
    },
    {
        "series": "WP3_C4_2LV_relax_w002",
        "group": "C1_BL_UnderRelax",
        "mach": 0.725,
        "r_far": 15.0,
        "alphas": [4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.4],
        "max_cycles": 1600,
        "restart_rel": "mach_sweeps/M0725_2LV_cwk025/alpha_4.40/restart.sav",
        "flags": {**PRIMARY_2LV_FLAGS, "bl_relax": 0.02, "fmg": "false"},
    },
    {
        "series": "WP3_C5_2LV_freeze_300WU",
        "group": "C2_BL_Freeze_Combined",
        "mach": 0.725,
        "r_far": 15.0,
        "alphas": [4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.4],
        "max_cycles": 1600,
        "restart_rel": "mach_sweeps/M0725_2LV_cwk025/alpha_4.40/restart.sav",
        "flags": {**PRIMARY_2LV_FLAGS, "bl_freeze_after_wu": 300.0, "fmg": "false"},
    },
    {
        "series": "WP3_C6_4LW_euler_relax_w002",
        "group": "C2_BL_Freeze_Combined",
        "mach": 0.725,
        "r_far": 15.0,
        "alphas": [4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.4],
        "max_cycles": 1400,
        "restart_rel": "mach_sweeps/M0725_2LV_cwk025/alpha_4.40/restart.sav",
        "flags": {**POSGUARD_4LW_FLAGS, "mg_coarse_viscous": "false", "bl_relax": 0.02, "fmg": "false"},
    },
    {
        "series": "WP3_C7_4LW_euler_freeze_300WU",
        "group": "C2_BL_Freeze_Combined",
        "mach": 0.725,
        "r_far": 15.0,
        "alphas": [4.5, 4.6, 4.7, 4.8, 4.9, 5.0, 5.4],
        "max_cycles": 1400,
        "restart_rel": "mach_sweeps/M0725_2LV_cwk025/alpha_4.40/restart.sav",
        "flags": {**POSGUARD_4LW_FLAGS, "mg_coarse_viscous": "false", "bl_freeze_after_wu": 300.0, "fmg": "false"},
    },
]


def _run_s1_case(task: tuple[dict[str, Any], Path, bool, int]) -> str:
    spec, gpath, force, omp_threads = task
    cid = spec["case_id"]
    out_dir = RUNS_DIR / "wp3_s1_invariance" / cid
    hp = out_dir / "history.csv"
    if hp.exists() and not force:
        return f"[SKIP] {cid}"

    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        str(SOLVER_BIN),
        "--grid",
        str(gpath),
        "--out_dir",
        str(out_dir),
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
        "--bl_peak_interp",
        "true",
        "--mg_levels",
        "4",
        "--mg_cycle",
        "W",
        "--fmg",
        "true",
        "--fmg_cycles",
        "20",
        "--max_cycles",
        str(spec["max_cycles"]),
        "--res_tol",
        "1.0e-11",
        "--print_every",
        "0",
        "--history_every",
        "1",
    ]
    for k, v in spec["flags"].items():
        cmd.extend([f"--{k}", str(v)])

    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(omp_threads)
    t0 = time.perf_counter()
    with open(out_dir / "run.log", "w") as lf:
        proc = subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT, env=env)
    dt = time.perf_counter() - t0
    st = "OK" if proc.returncode == 0 else f"EXIT={proc.returncode}"
    return f"[{st}] {cid} in {dt:.1f}s"


def export_s1_invariance_csv() -> None:
    rows: list[dict[str, Any]] = []
    base_cl = math.nan
    base_cd = math.nan
    for spec in S1_INVARIANCE_CASES:
        cid = spec["case_id"]
        hp = RUNS_DIR / "wp3_s1_invariance" / cid / "history.csv"
        if not hp.exists():
            continue
        h = np.loadtxt(hp, delimiter=",", skiprows=1)
        if h.ndim == 1:
            h = h[None, :]
        cl = float(h[-1, 8])
        cd = float(h[-1, 9])
        cm = float(h[-1, 12])
        p524 = float(h[-1, 13])
        log_res = float(h[-1, 3])
        if cid == "S1_base_4LW":
            base_cl = cl
            base_cd = cd
        rows.append(
            {
                "case_id": cid,
                "description": spec["desc"],
                "cycles": int(h[-1, 0]),
                "wu_end": round(float(h[-1, 1]), 2),
                "log10_res_rho": round(log_res, 4),
                "res_rho_end": f"{float(h[-1, 4]):.3e}",
                "CL": f"{cl:.8f}",
                "CD": f"{cd:.8f}",
                "CM": f"{cm:.8f}",
                "p_x0.524": f"{p524:.8f}",
                "abs_dCL_vs_base": f"{abs(cl - base_cl):.3e}" if math.isfinite(base_cl) else "",
                "abs_dCD_vs_base": f"{abs(cd - base_cd):.3e}" if math.isfinite(base_cd) else "",
            }
        )
    if rows:
        out_csv = EXP_DIR / "wp3_s1_fixed_point_invariance.csv"
        with open(out_csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"Wrote {len(rows)} rows -> {out_csv}", flush=True)


def _run_wp3_sweep_job(task: tuple[dict[str, Any], Path, bool, int]) -> str:
    spec, gpath, force, omp_threads = task
    series = spec["series"]
    out_dir = RUNS_DIR / "wp3_mechanism" / series
    alphas = spec["alphas"]
    last_hp = out_dir / f"alpha_{alphas[-1]:.2f}" / "history.csv"
    if last_hp.exists() and not force:
        return f"[SKIP] {series} already complete."

    rpath = RUNS_DIR / spec["restart_rel"]
    if not rpath.exists():
        return f"[ERR] Missing restart {rpath} for {series}"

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
    st = "OK" if proc.returncode == 0 else f"EXIT={proc.returncode}"
    return f"[{st}] {series} in {dt:.1f}s"


def export_wp3_matrix_csv() -> None:
    rows = summarize_series_list(WP3_SWEEPS, "wp3_mechanism")
    if rows:
        out_csv = EXP_DIR / "wp3_nal_dlr_mechanism_m0725.csv"
        with open(out_csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"Wrote {len(rows)} rows -> {out_csv}", flush=True)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage", choices=["s1_invariance", "m0725_matrix", "export", "all"], required=True)
    parser.add_argument("--group", type=str, default="")
    parser.add_argument("--only", type=str, default="")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--omp", type=int, default=2)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    gpath = ensure_grid(15.0)

    if args.stage in ("s1_invariance", "all"):
        tasks = [(s, gpath, args.force, args.omp) for s in S1_INVARIANCE_CASES]
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            futs = [ex.submit(_run_s1_case, t) for t in tasks]
            for fut in as_completed(futs):
                print(fut.result(), flush=True)
        export_s1_invariance_csv()

    if args.stage in ("m0725_matrix", "all"):
        only_toks = [t.strip() for t in args.only.split(",") if t.strip()]
        specs = [
            s
            for s in WP3_SWEEPS
            if (not args.group or args.group in s["group"])
            and (not only_toks or any(tok in s["series"] for tok in only_toks))
        ]
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            futs = [ex.submit(_run_wp3_sweep_job, (s, gpath, args.force, args.omp)) for s in specs]
            for fut in as_completed(futs):
                print(fut.result(), flush=True)
        export_wp3_matrix_csv()

    if args.stage == "export":
        export_s1_invariance_csv()
        export_wp3_matrix_csv()


if __name__ == "__main__":
    main()
