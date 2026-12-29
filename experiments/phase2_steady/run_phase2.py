#!/usr/bin/env python3
"""Phase 2 Steady Baseline Validation & Structured OFAT Sensitivity Runner.

Executes:
  1) Independent turbulent NACA 0012 cross-checks:
     - Martinelli & Jameson (1988, Table 1): M=0.70, Re=9e6, x_tr=0.05, vortex=true
     - McDevitt & Okuno (1985, NASA TP-2485): Data Sets 6, 5, 4 (Fig. 18f, 17f, 16e, 16f)
  2) All 5 Singh (2001) steady pre-onset targets (S1-S5) at Re=1e7
  3) Structured OFAT sensitivity matrix across all 6 solver/grid groups on S1, S4, S5
     + 641x129 grid refinement check.

All binary grids and raw solver working directories are placed under gitignored `build/`,
while compact reproducible CSV summaries are written to `experiments/phase2_steady/`.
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
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
EXP_DIR = Path(__file__).resolve().parent
BUILD_DIR = REPO_ROOT / "build"
SOLVER_BIN = BUILD_DIR / "singh_ns"
GRID_CACHE_DIR = BUILD_DIR / "phase2_grids"
RUNS_DIR = BUILD_DIR / "phase2_runs"

sys.path.insert(0, str(REPO_ROOT / "grids"))
sys.path.insert(0, str(EXP_DIR))

from generate_cgrid import generate_cgrid, write_binary_grid
from reference_data import (
    LOWER_X,
    MARTINELLI_JAMESON_1988_TABLE1,
    MCDEVITT_OKUNO_DATASETS,
    SINGH_2001_STEADY_TARGETS,
    UPPER_X,
    critical_cp,
    trapz_cn_from_mcdevitt,
    verify_and_export_tp2485_csv,
)


@dataclass(frozen=True)
class GridSpec:
    n_af: int = 96
    n_wake: int = 64
    n_eta: int = 64
    y1: float = 5e-6
    r_far: float = 15.0
    te_mode: str = "mod_x4"
    dist_mode: str = "vinokur"
    ds_le: float = 0.0015
    ds_te: float = 0.0020

    def tag(self) -> str:
        ni = 2 * (self.n_af + self.n_wake) + 1
        nj = self.n_eta + 1
        y1_s = f"{self.y1:.1e}".replace("-0", "-").replace("+0", "")
        rf_s = f"{self.r_far:g}"
        base = f"cgrid_{ni}x{nj}_y{y1_s}_R{rf_s}_{self.te_mode}_{self.dist_mode}"
        if abs(self.ds_le - 0.0015) > 1e-12 or abs(self.ds_te - 0.0020) > 1e-12:
            base += f"_le{self.ds_le:g}_te{self.ds_te:g}"
        return base


@dataclass
class RunJob:
    job_id: str
    group: str
    label: str
    case_id: str
    mach: float
    alpha_deg: float
    reynolds: float
    grid_spec: GridSpec = field(default_factory=GridSpec)
    overrides: dict[str, Any] = field(default_factory=dict)
    max_cycles: int = 500
    res_tol: float = 1e-8
    fmg: bool = True
    fmg_cycles: int = 20
    restart_from_job: str | None = None


def ensure_grid(spec: GridSpec) -> Path:
    GRID_CACHE_DIR.mkdir(parents=True, exist_ok=True)
    gpath = GRID_CACHE_DIR / f"{spec.tag()}.x"
    if not gpath.exists():
        X, Y, diag = generate_cgrid(
            n_af=spec.n_af,
            n_wake=spec.n_wake,
            n_eta=spec.n_eta,
            y1=spec.y1,
            r_far=spec.r_far,
            te_mode=spec.te_mode,
            dist_mode=spec.dist_mode,
            ds_le=spec.ds_le,
            ds_te=spec.ds_te,
        )
        write_binary_grid(gpath, X, Y, n_wake=spec.n_wake, grid_type="cgrid")
        with open(gpath.with_suffix(".diag.json"), "w") as f:
            json.dump(diag, f, indent=2)
    return gpath


def load_surface_data(surface_csv: Path) -> dict[str, dict[str, np.ndarray]]:
    """Load upper and lower surface arrays sorted from LE (x=0) to TE (x=1)."""
    up_rows = []
    lo_rows = []
    with open(surface_csv) as f:
        reader = csv.DictReader(f)
        for r in reader:
            item = (
                float(r["x"]),
                float(r["y"]),
                float(r["p_star"]),
                float(r["Cp"]),
                float(r["Cf"]),
                float(r["y_plus"]),
                float(r["mu_t_max"]),
            )
            if r["side"] == "upper":
                up_rows.append(item)
            else:
                lo_rows.append(item)

    up_rows.sort(key=lambda t: t[0])
    lo_rows.sort(key=lambda t: t[0])

    def to_dict(rows: list[tuple[float, ...]]) -> dict[str, np.ndarray]:
        arr = np.array(rows, dtype=np.float64)
        return {
            "x": arr[:, 0],
            "y": arr[:, 1],
            "p_star": arr[:, 2],
            "Cp": arr[:, 3],
            "Cf": arr[:, 4],
            "y_plus": arr[:, 5],
            "mu_t_max": arr[:, 6],
        }

    return {"upper": to_dict(up_rows), "lower": to_dict(lo_rows)}


def analyze_upper_shock_and_bl(mach: float, surf: dict[str, dict[str, np.ndarray]]) -> dict[str, float]:
    """Extract quantitative upper-surface shock position, peak Cp, TE Cp, and separation extent."""
    up = surf["upper"]
    x = up["x"]
    cp = up["Cp"]
    cf = up["Cf"]
    cp_star = critical_cp(mach)

    # Peak suction on upper surface
    idx_min = int(np.argmin(cp))
    cp_peak = float(cp[idx_min])
    x_peak = float(x[idx_min])

    # Trailing-edge Cp (average of last upper and lower cells adjacent to x=1)
    cp_te_up = float(cp[-1])
    cp_te_lo = float(surf["lower"]["Cp"][-1])
    cp_te = 0.5 * (cp_te_up + cp_te_lo)

    # 1) Sonic crossing x_s_sonic: last crossing from Cp < Cp* to Cp >= Cp* in x in [0.08, 0.92]
    xs_sonic = float("nan")
    for k in range(len(x) - 1):
        if 0.08 <= x[k] <= 0.92 and cp[k] < cp_star <= cp[k + 1]:
            denom = cp[k + 1] - cp[k]
            t = (cp_star - cp[k]) / denom if abs(denom) > 1e-15 else 0.5
            xs_sonic = float(x[k] + t * (x[k + 1] - x[k]))

    # 2) Maximum adverse pressure gradient dCp/dx in x in [0.15, 0.88]
    dcp_dx = np.zeros(len(x) - 1)
    x_mid = np.zeros(len(x) - 1)
    for k in range(len(x) - 1):
        dx = max(x[k + 1] - x[k], 1e-12)
        dcp_dx[k] = (cp[k + 1] - cp[k]) / dx
        x_mid[k] = 0.5 * (x[k] + x[k + 1])

    mask = (x_mid >= 0.15) & (x_mid <= 0.88)
    xs_grad = float("nan")
    max_grad = 0.0
    xs_foot = float("nan")
    if np.any(mask):
        idxs = np.where(mask)[0]
        rel_k = int(idxs[int(np.argmax(dcp_dx[idxs]))])
        max_grad = float(dcp_dx[rel_k])
        xs_grad = float(x_mid[rel_k])
        # Parabolic sub-interval refinement on dCp/dx
        if 0 < rel_k < len(dcp_dx) - 1 and max_grad > 0.5:
            h1 = x_mid[rel_k] - x_mid[rel_k - 1]
            h2 = x_mid[rel_k + 1] - x_mid[rel_k]
            d1 = (dcp_dx[rel_k] - dcp_dx[rel_k - 1]) / h1
            d2 = (dcp_dx[rel_k + 1] - dcp_dx[rel_k]) / h2
            a = (d2 - d1) / (h1 + h2)
            if a < -1e-12:
                b = (d1 * h2 + d2 * h1) / (h1 + h2)
                dx_sub = max(-0.5 * h1, min(0.5 * h2, -b / (2.0 * a)))
                xs_grad = float(x_mid[rel_k] + dx_sub)

            # Shock base / foot: first interval downstream of rel_k where dCp/dx drops below 25% of peak
            thresh = 0.25 * max_grad
            xs_foot = xs_grad
            for m in range(rel_k, min(len(dcp_dx), rel_k + 15)):
                if dcp_dx[m] < thresh:
                    if m > rel_k and dcp_dx[m - 1] > dcp_dx[m]:
                        frac = (dcp_dx[m - 1] - thresh) / (dcp_dx[m - 1] - dcp_dx[m])
                        xs_foot = float(x_mid[m - 1] + frac * (x_mid[m] - x_mid[m - 1]))
                    else:
                        xs_foot = float(x_mid[m])
                    break

    # 3) Shock-induced / TE separation check (Cf < 0 for x in [0.10, 0.995])
    sep_mask = (x >= 0.10) & (x <= 0.995) & (cf < 0.0)
    if np.any(sep_mask):
        x_sep_pts = x[sep_mask]
        x_sep_start = float(x_sep_pts[0])
        x_sep_end = float(x_sep_pts[-1])
        sep_len = float(x_sep_end - x_sep_start)
        min_cf = float(np.min(cf[(x >= 0.10) & (x <= 0.995)]))
    else:
        x_sep_start = float("nan")
        x_sep_end = float("nan")
        sep_len = 0.0
        min_cf = float(np.min(cf[(x >= 0.10) & (x <= 0.995)]))

    return {
        "Cp_star": cp_star,
        "Cp_peak": cp_peak,
        "x_peak": x_peak,
        "xs_sonic": xs_sonic,
        "xs_grad": xs_grad,
        "xs_foot": xs_foot,
        "max_dCp_dx": max_grad,
        "Cp_TE": cp_te,
        "min_Cf_upper": min_cf,
        "x_sep_start": x_sep_start,
        "x_sep_end": x_sep_end,
        "sep_len": sep_len,
        "y_plus_median": float(np.median(up["y_plus"])),
        "y_plus_max": float(np.max(up["y_plus"])),
        "mu_t_peak": float(np.max(up["mu_t_max"])),
    }


def execute_job(job: RunJob, omp_threads: int = 2, reuse_existing: bool = False) -> dict[str, Any]:
    """Run a single solver job (or parse cached output if reuse_existing) and return metrics."""
    gpath = ensure_grid(job.grid_spec)
    out_dir = RUNS_DIR / job.job_id
    out_dir.mkdir(parents=True, exist_ok=True)

    cached_ok = (
        reuse_existing
        and (out_dir / "history.csv").exists()
        and (out_dir / "surface.csv").exists()
        and (out_dir / "restart.sav").exists()
    )
    elapsed = 0.0
    if not cached_ok:
        cmd = [
            str(SOLVER_BIN),
            "--grid", str(gpath),
            "--out_dir", str(out_dir),
            "--mach", f"{job.mach:.6f}",
            "--alpha", f"{job.alpha_deg:.6f}",
            "--re", f"{job.reynolds:.8e}",
            "--max_cycles", str(job.max_cycles),
            "--res_tol", f"{job.res_tol:.3e}",
            "--fmg", "true" if job.fmg else "false",
            "--fmg_cycles", str(job.fmg_cycles),
            "--print_every", "100",
            "--probes_x", "0.524,0.630,0.748",
        ]
        if job.restart_from_job is not None:
            sav = RUNS_DIR / job.restart_from_job / "restart.sav"
            cmd.extend(["--restart", str(sav)])

        for k, v in job.overrides.items():
            if isinstance(v, bool):
                sval = "true" if v else "false"
            elif isinstance(v, float):
                sval = f"{v:.12g}"
            else:
                sval = str(v)
            cmd.extend([f"--{k}", sval])

        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = str(omp_threads)

        t0 = time.perf_counter()
        proc = subprocess.run(cmd, cwd=REPO_ROOT, env=env, capture_output=True, text=True)
        elapsed = time.perf_counter() - t0
        if proc.returncode != 0:
            raise RuntimeError(
                f"Solver failed on job {job.job_id} (rc={proc.returncode}):\n"
                f"CMD: {' '.join(cmd)}\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
            )

    # Parse history.csv
    with open(out_dir / "history.csv") as f:
        h_rows = list(csv.DictReader(f))
    if not h_rows:
        raise RuntimeError(f"Empty history.csv for job {job.job_id}")

    last = h_rows[-1]
    n_hist = len(h_rows)
    tail_start = max(0, n_hist - min(100, max(10, n_hist // 4)))
    cl_tail = np.array([float(r["CL"]) for r in h_rows[tail_start:]], dtype=np.float64)
    p524_tail = np.array([float(r["p_x0.524"]) for r in h_rows[tail_start:]], dtype=np.float64)
    p748_tail = np.array([float(r["p_x0.748"]) for r in h_rows[tail_start:]], dtype=np.float64)

    cl_final = float(last["CL"])
    cd_final = float(last["CD"])
    cdp_final = float(last["CDp"])
    cdv_final = float(last["CDv"])
    cm_final = float(last["CM"])
    a_rad = math.radians(job.alpha_deg)
    cn_final = cl_final * math.cos(a_rad) + cd_final * math.sin(a_rad)

    # Settling WU (when CL permanently enters +/- 0.5% of tail mean)
    cl_mean = float(np.mean(cl_tail))
    settle_wu = 0.0
    tol_cl = max(0.005 * abs(cl_mean), 1e-4)
    for idx in range(n_hist - 1, -1, -1):
        if abs(float(h_rows[idx]["CL"]) - cl_mean) > tol_cl:
            if idx + 1 < n_hist:
                settle_wu = float(h_rows[idx + 1]["wu"])
            else:
                settle_wu = float(last["wu"])
            break

    surf = load_surface_data(out_dir / "surface.csv")
    bl_shock = analyze_upper_shock_and_bl(job.mach, surf)

    p524 = float(last["p_x0.524"])
    p630 = float(last["p_x0.630"])
    p748 = float(last["p_x0.748"])
    p_inf = 1.0 / (1.4 * job.mach * job.mach)

    res = {
        "job_id": job.job_id,
        "group": job.group,
        "label": job.label,
        "case_id": job.case_id,
        "grid_tag": job.grid_spec.tag(),
        "mach": job.mach,
        "alpha_deg": job.alpha_deg,
        "reynolds": job.reynolds,
        "cycles": int(last["cycle"]),
        "wu": float(last["wu"]),
        "wu_stage": float(last["wu_stage"]),
        "settle_wu_0p5pct": settle_wu,
        "log10_res_rho": float(last["log10_res_rho"]),
        "res_rho_abs": float(last["res_rho"]),
        "CL": cl_final,
        "CL_tail_mean": cl_mean,
        "dCL_tail_ptp": float(np.max(cl_tail) - np.min(cl_tail)),
        "CN": cn_final,
        "CD": cd_final,
        "CDp": cdp_final,
        "CDv": cdv_final,
        "CM": cm_final,
        "p_x0524": p524,
        "Cp_x0524": 2.0 * (p524 - p_inf),
        "dp_x0524_tail_ptp": float(np.max(p524_tail) - np.min(p524_tail)),
        "p_x0630": p630,
        "Cp_x0630": 2.0 * (p630 - p_inf),
        "p_x0748": p748,
        "Cp_x0748": 2.0 * (p748 - p_inf),
        "dp_x0748_tail_ptp": float(np.max(p748_tail) - np.min(p748_tail)),
        "wall_time_s": round(elapsed, 2),
        **bl_shock,
    }
    return res


def run_batch(
    jobs: list[RunJob], workers: int = 2, omp_threads: int = 2, reuse_existing: bool = False
) -> dict[str, dict[str, Any]]:
    """Pre-build distinct grids, then execute independent jobs in parallel and dependent jobs sequentially."""
    unique_specs = {j.grid_spec.tag(): j.grid_spec for j in jobs}
    for spec in unique_specs.values():
        ensure_grid(spec)

    indep = [j for j in jobs if j.restart_from_job is None]
    dep = [j for j in jobs if j.restart_from_job is not None]
    results: dict[str, dict[str, Any]] = {}

    if indep:
        print(
            f"Running {len(indep)} independent jobs ({workers} workers x {omp_threads} OMP threads, reuse={reuse_existing})...",
            flush=True,
        )
        with ProcessPoolExecutor(max_workers=workers) as ex:
            fut_map = {ex.submit(execute_job, j, omp_threads, reuse_existing): j for j in indep}
            done_cnt = 0
            for fut in as_completed(fut_map):
                j = fut_map[fut]
                r = fut.result()
                results[j.job_id] = r
                done_cnt += 1
                print(
                    f"  [{done_cnt:2d}/{len(indep):2d}] {j.job_id:<36s} "
                    f"CL={r['CL']:.5f} CD={r['CD']:.5f} xs={r['xs_sonic']:.3f} "
                    f"logR={r['log10_res_rho']:.2f} dCL={r['dCL_tail_ptp']:.2e} ({r['wall_time_s']:.1f}s)",
                    flush=True,
                )

    for j in dep:
        print(f"Running dependent job {j.job_id} (restarting from {j.restart_from_job})...", flush=True)
        r = execute_job(j, omp_threads=min(4, workers * omp_threads), reuse_existing=reuse_existing)
        results[j.job_id] = r
        print(
            f"  [dep] {j.job_id:<36s} "
            f"CL={r['CL']:.5f} CD={r['CD']:.5f} xs={r['xs_sonic']:.3f} "
            f"logR={r['log10_res_rho']:.2f} dCL={r['dCL_tail_ptp']:.2e} ({r['wall_time_s']:.1f}s)",
            flush=True,
        )

    return results


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {len(rows)} rows -> {path}")


def run_stage_cross_checks(workers: int, omp_threads: int) -> None:
    verify_and_export_tp2485_csv(EXP_DIR / "mcdevitt_okuno_tp2485_cp.csv")

    jobs: list[RunJob] = []
    # 1. Martinelli & Jameson (1988, Table 1): M=0.70, Re=9e6, x_tr=0.05, vortex=true
    mj_exact_grid = GridSpec(n_af=96, n_wake=64, n_eta=64, y1=4e-6, r_far=20.0)
    for row in MARTINELLI_JAMESON_1988_TABLE1:
        cid = row["case_id"]
        # (a) Default 321x65 grid (R_far=15, y1=5e-6, sigma=0.5, Cwk=0.25)
        jobs.append(
            RunJob(
                job_id=f"mj88_{cid}_base_cwk025",
                group="MJ88_base_cwk025",
                label=f"M&J 1988 alpha={row['alpha_deg']:.2f} (default grid, Cwk=0.25)",
                case_id=cid,
                mach=row["mach"],
                alpha_deg=row["alpha_deg"],
                reynolds=row["reynolds"],
                grid_spec=GridSpec(),
                overrides={
                    "farfield_vortex": True,
                    "bl_transition": "forced",
                    "bl_x_tr": row["x_tr"],
                    "bl_cwk": 0.25,
                },
                max_cycles=500,
            )
        )
        # (b) Default 321x65 grid with Swanson-Radespiel Cwk=1.0
        jobs.append(
            RunJob(
                job_id=f"mj88_{cid}_base_cwk100",
                group="MJ88_base_cwk100",
                label=f"M&J 1988 alpha={row['alpha_deg']:.2f} (default grid, Cwk=1.0)",
                case_id=cid,
                mach=row["mach"],
                alpha_deg=row["alpha_deg"],
                reynolds=row["reynolds"],
                grid_spec=GridSpec(),
                overrides={
                    "farfield_vortex": True,
                    "bl_transition": "forced",
                    "bl_x_tr": row["x_tr"],
                    "bl_cwk": 1.0,
                },
                max_cycles=500,
            )
        )
        # (c) Exact M&J 1988 §7A grid & scaling (R_far=20, y1=4e-6, sigma=2/3) + Cwk=1.0
        jobs.append(
            RunJob(
                job_id=f"mj88_{cid}_mjgrid_cwk100",
                group="MJ88_exact_cwk100",
                label=f"M&J 1988 alpha={row['alpha_deg']:.2f} (R=20, y1=4e-6, sig=2/3, Cwk=1.0)",
                case_id=cid,
                mach=row["mach"],
                alpha_deg=row["alpha_deg"],
                reynolds=row["reynolds"],
                grid_spec=mj_exact_grid,
                overrides={
                    "farfield_vortex": True,
                    "bl_transition": "forced",
                    "bl_x_tr": row["x_tr"],
                    "sigma": 2.0 / 3.0,
                    "bl_cwk": 1.0,
                },
                max_cycles=500,
            )
        )

    # 2. McDevitt & Okuno (1985, NASA TP-2485): Sets 6, 5, 4a, 4b (vortex ON and OFF, plus Cwk=1.0 check on Set 6)
    for key, ds in MCDEVITT_OKUNO_DATASETS.items():
        for v_on in (True, False):
            vtag = "vortex_on" if v_on else "vortex_off"
            jobs.append(
                RunJob(
                    job_id=f"mcdevitt_{key}_{vtag}",
                    group="McDevitt_Okuno",
                    label=f"{ds['dataset']} ({vtag})",
                    case_id=key,
                    mach=ds["mach"],
                    alpha_deg=ds["alpha_deg"],
                    reynolds=ds["reynolds"],
                    grid_spec=GridSpec(),
                    overrides={"farfield_vortex": v_on},
                    max_cycles=500,
                )
            )

    res_map = run_batch(jobs, workers=workers, omp_threads=omp_threads)

    # Summarize Martinelli & Jameson (1988)
    mj_out = []
    for row in MARTINELLI_JAMESON_1988_TABLE1:
        cid = row["case_id"]
        for variant, jid in [
            ("default_321x65_R15_sig0.5_Cwk0.25", f"mj88_{cid}_base_cwk025"),
            ("default_321x65_R15_sig0.5_Cwk1.0", f"mj88_{cid}_base_cwk100"),
            ("mj88_321x65_R20_y4e-6_sig0.67_Cwk1.0", f"mj88_{cid}_mjgrid_cwk100"),
        ]:
            r = res_map[jid]
            cl_err_tab1_pct = 100.0 * (r["CL"] - row["CL_ref"]) / row["CL_ref"]
            cl_err_fig74_pct = 100.0 * (r["CL"] - row["CL_mj88_fig74"]) / row["CL_mj88_fig74"]
            cl_err_coakley_pct = (
                round(100.0 * (r["CL"] - row["CL_coakley87"]) / row["CL_coakley87"], 3)
                if row["CL_coakley87"] is not None
                else ""
            )
            cd_diff_cnts = 1e4 * (r["CD"] - row["CD_ref"])
            mj_out.append({
                "case_id": cid,
                "variant": variant,
                "mach": row["mach"],
                "reynolds": row["reynolds"],
                "alpha_deg": row["alpha_deg"],
                "x_tr": row["x_tr"],
                "CL_computed": round(r["CL"], 5),
                "CL_mj88_tab1": row["CL_ref"],
                "CL_err_tab1_pct": round(cl_err_tab1_pct, 3),
                "CL_mj88_fig74_ccsb": row["CL_mj88_fig74"],
                "CL_err_fig74_pct": round(cl_err_fig74_pct, 3),
                "CL_coakley87": row["CL_coakley87"] if row["CL_coakley87"] is not None else "",
                "CL_err_coakley_pct": cl_err_coakley_pct,
                "CL_arc2d87": row["CL_arc2d87"] if row["CL_arc2d87"] is not None else "",
                "CDp_computed": round(r["CDp"], 5),
                "CDp_mj88": row["CDp_ref"],
                "CDv_computed": round(r["CDv"], 5),
                "CDv_mj88": row["CDv_ref"],
                "CD_computed": round(r["CD"], 5),
                "CD_mj88": row["CD_ref"],
                "CD_diff_counts": round(cd_diff_cnts, 2),
                "xs_sonic": round(r["xs_sonic"], 4),
                "log10_res_rho": round(r["log10_res_rho"], 3),
                "dCL_tail_ptp": float(f"{r['dCL_tail_ptp']:.2e}"),
            })
    write_csv(EXP_DIR / "martinelli_jameson_1988.csv", mj_out)

    # Summarize McDevitt & Okuno (1985) + save surface Cp curves for plotting
    md_out = []
    md_surf_rows = []
    for key, ds in MCDEVITT_OKUNO_DATASETS.items():
        cn_exp_taps = trapz_cn_from_mcdevitt(key)
        cn_fig21_lin = ds["cn_over_alpha_per_deg"] * ds["alpha_deg"]
        exp_up_cp = np.array([p[0] for p in ds["upper"]], dtype=np.float64)
        exp_lo_cp = np.array([p[0] for p in ds["lower"]], dtype=np.float64)

        for v_on in (True, False):
            vtag = "vortex_on" if v_on else "vortex_off"
            jid = f"mcdevitt_{key}_{vtag}"
            r = res_map[jid]
            surf = load_surface_data(RUNS_DIR / jid / "surface.csv")

            cfd_up_at_taps = np.interp(UPPER_X, surf["upper"]["x"], surf["upper"]["Cp"])
            cfd_lo_at_taps = np.interp(LOWER_X, surf["lower"]["x"], surf["lower"]["Cp"])
            rmse_up = float(np.sqrt(np.mean((cfd_up_at_taps - exp_up_cp) ** 2)))
            rmse_lo = float(np.sqrt(np.mean((cfd_lo_at_taps - exp_lo_cp) ** 2)))
            rmse_all = float(
                np.sqrt(
                    np.mean(
                        np.concatenate([cfd_up_at_taps - exp_up_cp, cfd_lo_at_taps - exp_lo_cp]) ** 2
                    )
                )
            )
            pre_mask = (np.array(UPPER_X) >= 0.05) & (np.array(UPPER_X) <= ds["xs_exp_interval"][0])
            rmse_preshock = float(np.sqrt(np.mean((cfd_up_at_taps[pre_mask] - exp_up_cp[pre_mask]) ** 2)))

            xl_cl = [0.0] + LOWER_X + [1.0]
            cpl_cl = [float(cfd_up_at_taps[0])] + list(cfd_lo_at_taps) + [float(cfd_up_at_taps[-1])]
            iu_cfd = sum(
                0.5 * (cfd_up_at_taps[k] + cfd_up_at_taps[k + 1]) * (UPPER_X[k + 1] - UPPER_X[k])
                for k in range(len(UPPER_X) - 1)
            )
            il_cfd = sum(
                0.5 * (cpl_cl[k] + cpl_cl[k + 1]) * (xl_cl[k + 1] - xl_cl[k])
                for k in range(len(xl_cl) - 1)
            )
            cn_cfd_taps = float(il_cfd - iu_cfd)
            cp_post_tap = float(np.interp(ds["post_shock_tap_x"], surf["upper"]["x"], surf["upper"]["Cp"]))

            md_out.append({
                "dataset_key": key,
                "dataset": ds["dataset"],
                "farfield_vortex": v_on,
                "mach": ds["mach"],
                "alpha_deg": ds["alpha_deg"],
                "reynolds": ds["reynolds"],
                "CL_cfd": round(r["CL"], 5),
                "CN_cfd": round(r["CN"], 5),
                "CN_cfd_40taps": round(cn_cfd_taps, 5),
                "CN_exp_40taps": round(cn_exp_taps, 5),
                "CN_fig21_linear_est": round(cn_fig21_lin, 4),
                "CD_cfd": round(r["CD"], 5),
                "xs_sonic_cfd": round(r["xs_sonic"], 4),
                "xs_grad_cfd": round(r["xs_grad"], 4),
                "xs_foot_cfd": round(r["xs_foot"], 4),
                "xs_exp_range": f"{ds['xs_exp_interval'][0]:.2f}-{ds['xs_exp_interval'][1]:.2f}",
                "Cp_peak_cfd": round(r["Cp_peak"], 4),
                "Cp_peak_exp": ds["peak_Cp"],
                "post_tap_x": ds["post_shock_tap_x"],
                "Cp_post_cfd": round(cp_post_tap, 4),
                "Cp_post_exp": ds["post_shock_Cp"],
                "Cp_TE_cfd": round(r["Cp_TE"], 4),
                "Cp_TE_exp": ds["te_Cp"],
                "Cp_RMSE_all40": round(rmse_all, 4),
                "Cp_RMSE_upper25": round(rmse_up, 4),
                "Cp_RMSE_lower15": round(rmse_lo, 4),
                "Cp_RMSE_preshock": round(rmse_preshock, 4),
                "sep_len_cfd": round(r["sep_len"], 4),
                "log10_res_rho": round(r["log10_res_rho"], 3),
            })

            for side in ("upper", "lower"):
                for xv, cpv, cfv in zip(surf[side]["x"], surf[side]["Cp"], surf[side]["Cf"]):
                    md_surf_rows.append({
                        "dataset_key": key,
                        "farfield_vortex": v_on,
                        "side": side,
                        "x_c": round(float(xv), 6),
                        "Cp": round(float(cpv), 6),
                        "Cf": round(float(cfv), 7),
                    })

    write_csv(EXP_DIR / "mcdevitt_okuno_comparison.csv", md_out)
    write_csv(EXP_DIR / "surface_cp_mcdevitt_cfd.csv", md_surf_rows)


def run_stage_singh_targets(workers: int, omp_threads: int) -> None:
    jobs: list[RunJob] = []
    for t in SINGH_2001_STEADY_TARGETS:
        cid = t["case_id"]
        # 1) Cold-start (no FMG, Cwk=0.25, vortex=off) 800 cycles (~1500 WU)
        jobs.append(
            RunJob(
                job_id=f"singh_{cid}_cold_nofmg",
                group="Singh_baseline_cold",
                label=f"{cid} baseline cold-start (no FMG, vortex=off, Cwk=0.25)",
                case_id=cid,
                mach=t["mach"],
                alpha_deg=t["alpha_deg"],
                reynolds=t["reynolds"],
                fmg=False,
                max_cycles=800,
                res_tol=1e-9,
            )
        )
        # 2) Cold-start (no FMG, Cwk=1.0, vortex=off) 800 cycles (~1500 WU)
        jobs.append(
            RunJob(
                job_id=f"singh_{cid}_cold_cwk1",
                group="Singh_cwk1_cold",
                label=f"{cid} cold-start (no FMG, vortex=off, Cwk=1.0)",
                case_id=cid,
                mach=t["mach"],
                alpha_deg=t["alpha_deg"],
                reynolds=t["reynolds"],
                overrides={"bl_cwk": 1.0},
                fmg=False,
                max_cycles=800,
                res_tol=1e-9,
            )
        )
        # 3) Standard FMG baseline (Cwk=0.25, vortex=off)
        jobs.append(
            RunJob(
                job_id=f"singh_{cid}_fmg_base",
                group="Singh_baseline_fmg",
                label=f"{cid} baseline FMG (vortex=off, Cwk=0.25)",
                case_id=cid,
                mach=t["mach"],
                alpha_deg=t["alpha_deg"],
                reynolds=t["reynolds"],
                fmg=True,
                max_cycles=600,
                res_tol=1e-9,
            )
        )
        # 4) Swanson-Radespiel Cwk=1.0 FMG (vortex=off)
        jobs.append(
            RunJob(
                job_id=f"singh_{cid}_fmg_cwk1",
                group="Singh_cwk1_fmg",
                label=f"{cid} FMG (vortex=off, Cwk=1.0)",
                case_id=cid,
                mach=t["mach"],
                alpha_deg=t["alpha_deg"],
                reynolds=t["reynolds"],
                overrides={"bl_cwk": 1.0},
                fmg=True,
                max_cycles=600,
                res_tol=1e-9,
            )
        )
        # 5) Free-air vortex=on reference (with Cwk=1.0 so high-alpha S2/S3 stay steady for clean vortex-BC delta)
        jobs.append(
            RunJob(
                job_id=f"singh_{cid}_vortex_on_cwk1",
                group="Singh_vortex_on_cwk1",
                label=f"{cid} free-air vortex=on (Cwk=1.0)",
                case_id=cid,
                mach=t["mach"],
                alpha_deg=t["alpha_deg"],
                reynolds=t["reynolds"],
                overrides={"farfield_vortex": True, "bl_cwk": 1.0},
                fmg=True,
                max_cycles=600,
                res_tol=1e-9,
            )
        )
        # 6) Free-air vortex=on with Cwk=0.25 on S1, S4, S5 (attached / mild SBLI anchors)
        if cid in ("S1", "S4", "S5"):
            jobs.append(
                RunJob(
                    job_id=f"singh_{cid}_vortex_on",
                    group="Singh_vortex_on",
                    label=f"{cid} free-air vortex=on (Cwk=0.25)",
                    case_id=cid,
                    mach=t["mach"],
                    alpha_deg=t["alpha_deg"],
                    reynolds=t["reynolds"],
                    overrides={"farfield_vortex": True},
                    fmg=True,
                    max_cycles=600,
                    res_tol=1e-9,
                )
            )

    # 7) Continuation chain at M=0.725: S1 (3.5) -> S2 (4.5) -> S3 (4.7) for both Cwk=0.25 and Cwk=1.0
    jobs.append(
        RunJob(
            job_id="singh_S2_cont_cwk025",
            group="Singh_continuation",
            label="S2 alpha=4.5 restarted from S1 (Cwk=0.25)",
            case_id="S2",
            mach=0.725,
            alpha_deg=4.5,
            reynolds=1.0e7,
            fmg=False,
            max_cycles=600,
            res_tol=1e-9,
            restart_from_job="singh_S1_fmg_base",
        )
    )
    jobs.append(
        RunJob(
            job_id="singh_S3_cont_cwk025",
            group="Singh_continuation",
            label="S3 alpha=4.7 restarted from S2 (Cwk=0.25)",
            case_id="S3",
            mach=0.725,
            alpha_deg=4.7,
            reynolds=1.0e7,
            fmg=False,
            max_cycles=800,
            res_tol=1e-9,
            restart_from_job="singh_S2_cont_cwk025",
        )
    )
    jobs.append(
        RunJob(
            job_id="singh_S2_cont_cwk1",
            group="Singh_continuation",
            label="S2 alpha=4.5 restarted from S1 (Cwk=1.0)",
            case_id="S2",
            mach=0.725,
            alpha_deg=4.5,
            reynolds=1.0e7,
            overrides={"bl_cwk": 1.0},
            fmg=False,
            max_cycles=600,
            res_tol=1e-9,
            restart_from_job="singh_S1_fmg_cwk1",
        )
    )
    jobs.append(
        RunJob(
            job_id="singh_S3_cont_cwk1",
            group="Singh_continuation",
            label="S3 alpha=4.7 restarted from S2 (Cwk=1.0)",
            case_id="S3",
            mach=0.725,
            alpha_deg=4.7,
            reynolds=1.0e7,
            overrides={"bl_cwk": 1.0},
            fmg=False,
            max_cycles=800,
            res_tol=1e-9,
            restart_from_job="singh_S2_cont_cwk1",
        )
    )

    res_map = run_batch(jobs, workers=workers, omp_threads=omp_threads)

    out_rows = []
    surf_rows = []
    for t in SINGH_2001_STEADY_TARGETS:
        cid = t["case_id"]
        variants = [
            ("baseline_cold_cwk0.25", f"singh_{cid}_cold_nofmg"),
            ("baseline_fmg_cwk0.25", f"singh_{cid}_fmg_base"),
            ("cold_cwk1.0", f"singh_{cid}_cold_cwk1"),
            ("fmg_cwk1.0", f"singh_{cid}_fmg_cwk1"),
            ("free_air_vortex_on_cwk1.0", f"singh_{cid}_vortex_on_cwk1"),
        ]
        if cid in ("S1", "S4", "S5"):
            variants.append(("free_air_vortex_on_cwk0.25", f"singh_{cid}_vortex_on"))
        if cid == "S2":
            variants.append(("continuation_cwk0.25", "singh_S2_cont_cwk025"))
            variants.append(("continuation_cwk1.0", "singh_S2_cont_cwk1"))
        elif cid == "S3":
            variants.append(("continuation_cwk0.25", "singh_S3_cont_cwk025"))
            variants.append(("continuation_cwk1.0", "singh_S3_cont_cwk1"))

        for vname, jid in variants:
            r = res_map[jid]
            cl_err_singh = 100.0 * (r["CL"] - t["CL_target"]) / t["CL_target"]
            cl_err_mcdev = (
                100.0 * (r["CL"] - t["CL_mcdevitt_free_air"]) / t["CL_mcdevitt_free_air"]
                if t["CL_mcdevitt_free_air"] is not None
                else None
            )
            p_probe_val = None
            p_probe_err_pct = None
            if t["probe_x"] == 0.524:
                p_probe_val = r["p_x0524"]
                p_probe_err_pct = 100.0 * (p_probe_val - t["p_star_target"]) / t["p_star_target"]
            elif t["probe_x"] == 0.748:
                p_probe_val = r["p_x0748"]
                p_probe_err_pct = 100.0 * (p_probe_val - t["p_star_target"]) / t["p_star_target"]

            out_rows.append({
                "case_id": cid,
                "figure": t["figure"],
                "variant": vname,
                "mach": t["mach"],
                "alpha_deg": t["alpha_deg"],
                "CL_computed": round(r["CL"], 5),
                "CL_singh": t["CL_target"],
                "CL_err_vs_singh_pct": round(cl_err_singh, 3),
                "CL_mcdevitt_fig21": t["CL_mcdevitt_free_air"] if t["CL_mcdevitt_free_air"] is not None else "",
                "CL_err_vs_mcdevitt_pct": round(cl_err_mcdev, 3) if cl_err_mcdev is not None else "",
                "CD_computed": round(r["CD"], 5),
                "CDp": round(r["CDp"], 5),
                "CDv": round(r["CDv"], 5),
                "probe_x": t["probe_x"] if t["probe_x"] is not None else "",
                "p_star_probe": round(p_probe_val, 5) if p_probe_val is not None else "",
                "p_star_singh": t["p_star_target"] if t["p_star_target"] is not None else "",
                "p_star_err_pct": round(p_probe_err_pct, 3) if p_probe_err_pct is not None else "",
                "p_x0524": round(r["p_x0524"], 5),
                "p_x0630": round(r["p_x0630"], 5),
                "p_x0748": round(r["p_x0748"], 5),
                "xs_sonic": round(r["xs_sonic"], 4),
                "xs_grad": round(r["xs_grad"], 4),
                "xs_foot": round(r["xs_foot"], 4),
                "xs_mcdevitt_fig34": t["xs_mcdevitt_fig34"] if t["xs_mcdevitt_fig34"] is not None else "",
                "xs_constraint": t["xs_constraint"],
                "sep_len": round(r["sep_len"], 4),
                "min_Cf_upper": round(r["min_Cf_upper"], 6),
                "cycles": r["cycles"],
                "wu": round(r["wu"], 1),
                "settle_wu_0p5pct": round(r["settle_wu_0p5pct"], 1),
                "log10_res_rho": round(r["log10_res_rho"], 3),
                "dCL_tail_ptp": float(f"{r['dCL_tail_ptp']:.2e}"),
            })

            if vname in ("baseline_fmg_cwk0.25", "fmg_cwk1.0", "free_air_vortex_on_cwk1.0"):
                surf = load_surface_data(RUNS_DIR / jid / "surface.csv")
                for side in ("upper", "lower"):
                    for xv, cpv, cfv, pv in zip(
                        surf[side]["x"], surf[side]["Cp"], surf[side]["Cf"], surf[side]["p_star"]
                    ):
                        surf_rows.append({
                            "case_id": cid,
                            "variant": vname,
                            "side": side,
                            "x_c": round(float(xv), 6),
                            "p_star": round(float(pv), 6),
                            "Cp": round(float(cpv), 6),
                            "Cf": round(float(cfv), 7),
                        })

    write_csv(EXP_DIR / "singh_steady_targets.csv", out_rows)
    write_csv(EXP_DIR / "surface_cp_singh_s1_s5.csv", surf_rows)


def build_ofat_variants() -> list[tuple[str, str, str, GridSpec, dict[str, Any], int, bool, str | None]]:
    """Return list of (variant_id, group, description, grid_spec, overrides, max_cycles, fmg, restart_suffix)."""
    base_grid = GridSpec()
    variants: list[tuple[str, str, str, GridSpec, dict[str, Any], int, bool, str | None]] = [
        # Baseline anchor
        ("baseline", "0_Baseline", "Default baseline (R=15c, vortex=off, y1=5e-6, mod_x4, BL Cwk=0.25, JST B1/face/2pt)", base_grid, {}, 400, True, None),

        # Group 1: Far-field vortex BC x R_far in {12c, 15c, 18c}
        ("g1_voff_R12", "1_Farfield_Domain", "farfield_vortex=false, R_far=12c", GridSpec(r_far=12.0), {"farfield_vortex": False}, 400, True, None),
        ("g1_voff_R18", "1_Farfield_Domain", "farfield_vortex=false, R_far=18c", GridSpec(r_far=18.0), {"farfield_vortex": False}, 400, True, None),
        ("g1_von_R12",  "1_Farfield_Domain", "farfield_vortex=true, R_far=12c",  GridSpec(r_far=12.0), {"farfield_vortex": True},  400, True, None),
        ("g1_von_R15",  "1_Farfield_Domain", "farfield_vortex=true, R_far=15c",  GridSpec(r_far=15.0), {"farfield_vortex": True},  400, True, None),
        ("g1_von_R18",  "1_Farfield_Domain", "farfield_vortex=true, R_far=18c",  GridSpec(r_far=18.0), {"farfield_vortex": True},  400, True, None),

        # Group 2: Trailing-edge closure (+ surface clustering check)
        ("g2_te_tmr_scaled",     "2_Geometry_Clustering", "TE closure: NASA TMR scaled (-0.1015/s0)", GridSpec(te_mode="tmr_scaled"), {}, 400, True, None),
        ("g2_dist_cosine",       "2_Geometry_Clustering", "Surface clustering: pure cosine", GridSpec(dist_mode="cosine"), {}, 400, True, None),
        ("g2_dist_vinokur_mid",  "2_Geometry_Clustering", "Surface clustering: Vinokur mid-weighted (ds_le=0.004, ds_te=0.004)", GridSpec(ds_le=0.0040, ds_te=0.0040), {}, 400, True, None),

        # Group 3: Wall spacing y1 in {1e-6, 5e-6, 1e-5} + 641x129 grid refinement
        ("g3_y1_1e-6",      "3_WallSpacing_Refinement", "Wall spacing y1 = 1e-6 c", GridSpec(y1=1e-6), {}, 400, True, None),
        ("g3_y1_1e-5",      "3_WallSpacing_Refinement", "Wall spacing y1 = 1e-5 c", GridSpec(y1=1e-5), {}, 400, True, None),
        ("g3_fine_641x129", "3_WallSpacing_Refinement", "Fine mesh 641x129 (n_af=192, n_wake=128, n_eta=128, y1=2.5e-6)", GridSpec(n_af=192, n_wake=128, n_eta=128, y1=2.5e-6, r_far=15.0), {"mg_levels": 5}, 450, True, None),

        # Group 4: Baldwin-Lomax parameters & Swanson-Radespiel fixes
        ("g4_bl_tau_wall",   "4_Baldwin_Lomax", "bl_tau_mode = tau_wall (original BL 1978)", base_grid, {"bl_tau_mode": "tau_wall"}, 400, True, None),
        ("g4_bl_cwk_1p0",    "4_Baldwin_Lomax", "C_wk = 1.0 (Swanson & Radespiel 1991 fix)", base_grid, {"bl_cwk": 1.0}, 400, True, None),
        ("g4_bl_tr_natural", "4_Baldwin_Lomax", "Transition: bl_natural (C_mutm = 14)", base_grid, {"bl_transition": "bl_natural"}, 400, True, None),
        ("g4_bl_tr_x0p03",   "4_Baldwin_Lomax", "Transition: forced x_tr = 0.03", base_grid, {"bl_transition": "forced", "bl_x_tr": 0.03}, 400, True, None),
        ("g4_bl_tr_x0p05",   "4_Baldwin_Lomax", "Transition: forced x_tr = 0.05", base_grid, {"bl_transition": "forced", "bl_x_tr": 0.05}, 400, True, None),
        ("g4_bl_ckleb_0p35", "4_Baldwin_Lomax", "Klebanoff C_kleb = 0.35", base_grid, {"bl_ckleb": 0.35}, 400, True, None),
        ("g4_bl_ckleb_0p40", "4_Baldwin_Lomax", "Klebanoff C_kleb = 0.40", base_grid, {"bl_ckleb": 0.40}, 400, True, None),
        ("g4_bl_fmax_global","4_Baldwin_Lomax", "F_max search: global (y <= 0.2c)", base_grid, {"bl_fmax_mode": "global"}, 400, True, None),
        ("g4_bl_wake_cut",   "4_Baldwin_Lomax", "Wake centerline: grid_cut (vs min_vel)", base_grid, {"bl_wake_y_mode": "grid_cut"}, 400, True, None),

        # Group 5: JST artificial dissipation & boundary stencils
        ("g5_jst_wall_B3",    "5_JST_Dissipation", "Wall stencil B3 (d_{-1/2}=d_{1/2}=0)", base_grid, {"jst_wall": "B3"}, 400, True, None),
        ("g5_jst_4th_cell",   "5_JST_Dissipation", "4th-diff form: cell (Swanson-Turkel Eq. 15)", base_grid, {"jst_4th": "cell"}, 400, True, None),
        ("g5_jst_sensor_4pt", "5_JST_Dissipation", "Pressure sensor: 4pt shock switch", base_grid, {"jst_sensor": "4pt"}, 400, True, None),
        ("g5_jst_sigma_23",   "5_JST_Dissipation", "Martinelli exponent sigma = 2/3", base_grid, {"sigma": 2.0 / 3.0}, 400, True, None),
        ("g5_jst_energy_rhoE","5_JST_Dissipation", "Energy dissipation on rhoE (vs rhoH)", base_grid, {"jst_energy": "rhoE"}, 400, True, None),
        ("g5_jst_k4_1_64",    "5_JST_Dissipation", "Background 4th-diff k4 = 1/64 (0.015625)", base_grid, {"k4": 1.0 / 64.0}, 400, True, None),
        ("g5_jst_2x_diss",    "5_JST_Dissipation", "Un-halved face sum k2 = 1.0, k4 = 1/16 (0.0625)", base_grid, {"k2": 1.0, "k4": 1.0 / 16.0}, 400, True, None),

        # Group 6: Multigrid steady-state invariance
        ("g6_mg_4LV",     "6_Multigrid_Invariance", "4-level V-cycle (coarse=1, coarsest=2)", base_grid, {"mg_cycle": "V"}, 500, True, None),
        ("g6_mg_4LW_cs1", "6_Multigrid_Invariance", "4-level W-cycle (coarse=1, coarsest=1)", base_grid, {"mg_cycle": "W", "mg_coarse_pre": 1, "mg_coarsest_sweeps": 1}, 500, True, None),
        ("g6_mg_4LW_all2","6_Multigrid_Invariance", "4-level W-cycle (coarse=2, coarsest=2, Radespiel 1990)", base_grid, {"mg_cycle": "W", "mg_coarse_pre": 2, "mg_coarsest_sweeps": 2}, 400, True, None),
        ("g6_mg_3LW",     "6_Multigrid_Invariance", "3-level W-cycle (coarse=1, coarsest=2)", base_grid, {"mg_levels": 3, "mg_cycle": "W"}, 500, True, None),
        ("g6_mg_1L_SG",   "6_Multigrid_Invariance", "1-level single-grid fixed-point check (1000 steps from 4L-W)", base_grid, {"mg_levels": 1}, 1000, False, "baseline"),
    ]
    return variants


def run_stage_ofat(workers: int, omp_threads: int, reuse_existing: bool = False) -> None:
    anchors = {t["case_id"]: t for t in SINGH_2001_STEADY_TARGETS if t["case_id"] in ("S1", "S4", "S5")}
    variants = build_ofat_variants()

    jobs: list[RunJob] = []
    for cid in ("S1", "S4", "S5"):
        t = anchors[cid]
        for vid, grp, desc, gspec, ovr, mcyc, use_fmg, r_suf in variants:
            jid = f"ofat_{cid}_{vid}"
            r_job = f"ofat_{cid}_{r_suf}" if r_suf is not None else None
            jobs.append(
                RunJob(
                    job_id=jid,
                    group=grp,
                    label=desc,
                    case_id=cid,
                    mach=t["mach"],
                    alpha_deg=t["alpha_deg"],
                    reynolds=t["reynolds"],
                    grid_spec=gspec,
                    overrides=ovr,
                    max_cycles=mcyc,
                    res_tol=1e-9 if r_suf is None else 1e-12,
                    fmg=use_fmg,
                    restart_from_job=r_job,
                )
            )

    res_map = run_batch(jobs, workers=workers, omp_threads=omp_threads, reuse_existing=reuse_existing)

    rows = []
    for cid in ("S1", "S4", "S5"):
        t = anchors[cid]
        base_r = res_map[f"ofat_{cid}_baseline"]
        for vid, grp, desc, gspec, ovr, mcyc, use_fmg, r_suf in variants:
            r = res_map[f"ofat_{cid}_{vid}"]
            dcl_vs_base = r["CL"] - base_r["CL"]
            dcl_vs_base_pct = 100.0 * dcl_vs_base / base_r["CL"]
            cl_err_singh_pct = 100.0 * (r["CL"] - t["CL_target"]) / t["CL_target"]
            dxs_vs_base = r["xs_sonic"] - base_r["xs_sonic"]

            probe_val = ""
            probe_err_pct = ""
            dprobe_vs_base = ""
            if cid == "S4":
                probe_val = round(r["p_x0524"], 5)
                probe_err_pct = round(100.0 * (r["p_x0524"] - t["p_star_target"]) / t["p_star_target"], 3)
                dprobe_vs_base = round(r["p_x0524"] - base_r["p_x0524"], 5)
            elif cid == "S5":
                probe_val = round(r["p_x0748"], 5)
                probe_err_pct = round(100.0 * (r["p_x0748"] - t["p_star_target"]) / t["p_star_target"], 3)
                dprobe_vs_base = round(r["p_x0748"] - base_r["p_x0748"], 5)

            rows.append({
                "case_id": cid,
                "mach": t["mach"],
                "alpha_deg": t["alpha_deg"],
                "group": grp,
                "variant_id": vid,
                "description": desc,
                "CL": round(r["CL"], 5),
                "dCL_vs_base": round(dcl_vs_base, 5),
                "dCL_vs_base_pct": round(dcl_vs_base_pct, 3),
                "CL_singh": t["CL_target"],
                "CL_err_vs_singh_pct": round(cl_err_singh_pct, 3),
                "CD": round(r["CD"], 5),
                "CDp": round(r["CDp"], 5),
                "CDv": round(r["CDv"], 5),
                "xs_sonic": round(r["xs_sonic"], 4),
                "dxs_vs_base": round(dxs_vs_base, 4),
                "xs_grad": round(r["xs_grad"], 4),
                "probe_p_star": probe_val,
                "dprobe_vs_base": dprobe_vs_base,
                "probe_err_vs_singh_pct": probe_err_pct,
                "sep_len": round(r["sep_len"], 4),
                "cycles": r["cycles"],
                "wu": round(r["wu"], 1),
                "log10_res_rho": round(r["log10_res_rho"], 3),
                "dCL_tail_ptp": float(f"{r['dCL_tail_ptp']:.2e}"),
            })

    write_csv(EXP_DIR / "ofat_sensitivity_matrix.csv", rows)


def main() -> None:
    parser = argparse.ArgumentParser(description="Execute Phase 2 validation & sensitivity sweeps.")
    parser.add_argument(
        "--stage",
        choices=["cross_checks", "singh_s1_s5", "ofat", "all"],
        default="all",
    )
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--omp-threads", type=int, default=2)
    parser.add_argument("--reuse-existing", action="store_true")
    args = parser.parse_args()

    if not SOLVER_BIN.exists():
        raise RuntimeError(f"Solver binary missing at {SOLVER_BIN}; build first.")

    if args.stage in ("cross_checks", "all"):
        run_stage_cross_checks(args.workers, args.omp_threads)
    if args.stage in ("singh_s1_s5", "all"):
        run_stage_singh_targets(args.workers, args.omp_threads)
    if args.stage in ("ofat", "all"):
        run_stage_ofat(args.workers, args.omp_threads, reuse_existing=args.reuse_existing)


if __name__ == "__main__":
    main()
