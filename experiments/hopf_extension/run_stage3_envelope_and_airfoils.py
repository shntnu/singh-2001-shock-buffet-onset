#!/usr/bin/env python3
"""Stage 3 Campaign Runner: Complete NACA 0012 (M_inf, alpha) Hopf Envelope & Contrasting Airfoil Families.

Sub-stages (--stage <name> or --stage all):
  1. naca0012_envelope : Complete NACA 0012 (M_inf, alpha) Hopf stability envelope (Re_c = 10^7,
                         321x65, C_wk = 0.25, C_kleb = 0.30), covering low-Mach high-alpha crossover
                         (M = 0.680, 0.700), primary onset branch (0.725, 0.750, 0.760, 0.775, 0.790, 0.800),
                         and high-Mach nose / high-alpha restabilization scan (M = 0.800..0.820).
  2. thickness_series  : Symmetric NACA 4-digit thickness series (NACA 0009, 0010, 0012, 0015)
                         at M_inf in {0.725, 0.760}, Re_c = 10^7.
  3. biconvex          : Symmetric sharp-LE/TE circular-arc biconvex airfoils (14% and 18%,
                         McDevitt, Levy & Deiwert 1976, Re_c = 10^7): alpha = 0 deg global stability
                         Mach sweep + upward/downward BDF2 URANS Mach-hysteresis sweep testing
                         two-sided antisymmetric buffet and subcritical bistability.
  4. rae2822           : Cambered supercritical benchmark RAE 2822 (Cook et al. 1979 AGARD-AR-138,
                         Re_c = 6.5e6): steady AGARD Case 6 & Case 9 baseline validation FIRST,
                         followed by Hopf eigenvalue tracking across M_inf in {0.725, 0.735, 0.750}
                         and BDF2 URANS limit-cycle verification.

All binary grids, restarts, logs, and scratch run folders stay strictly inside gitignored `build/`.
Compact reproducible CSVs are written to `experiments/hopf_extension/`.


AUDIT NOTE (session CLAUDE-39175c0a, 2026-12-31, Issue #2 findings C1/C3/C8): every `--mode stability`
call in this campaign uses 8-10 two-level inner cycles per physical step.  At NACA 0012, M = 0.725,
alpha = 4.80 deg that setting leaves the propagator eigenvalue 35-40% away from its inner-converged
value (`audit_m0725_inner_convergence.csv`), and most scan points are unresolved Ritz pairs
(Arnoldi residual 0.1-0.34).  The eigenvalues, crossings, envelope and "closed tongue" in the Stage 3
CSVs are therefore PROVISIONAL until this campaign is re-run with `CONVERGED_INNER` from
`run_stage2_hopf_naca0012.py` and branch-resolved continuation.  The URANS and steady-validation rows
are unaffected by that particular issue (see the report for their own caveats).
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
import json
import math
import shutil
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
EXP_DIR = Path(__file__).resolve().parent
BUILD_DIR = REPO_ROOT / "build"
SOLVER = BUILD_DIR / "singh_ns"
GRID_DIR = BUILD_DIR / "hopf_grids"
STAGE2_DIR = BUILD_DIR / "hopf_stage2"
STAGE3_DIR = BUILD_DIR / "hopf_stage3"

sys.path.insert(0, str(REPO_ROOT / "grids"))
sys.path.insert(0, str(REPO_ROOT / "experiments" / "phase3_buffet"))
sys.path.insert(0, str(EXP_DIR))

from generate_cgrid import airfoil_info, generate_cgrid, write_binary_grid
from run_phase3_sweeps import compute_cycle_locked_stats, extract_surface_shock_and_sep
from run_wp4_urans_and_finegrid import compute_urans_cycle_locked_stats
from run_stage2_hopf_naca0012 import (
    ensure_grid_321,
    interpolate_hopf_crossing,
    load_stability_summary,
    run_solver,
)


def ensure_airfoil_grid(airfoil: str) -> Path:
    if airfoil == "naca0012":
        return ensure_grid_321()
    GRID_DIR.mkdir(parents=True, exist_ok=True)
    gpath = GRID_DIR / f"cgrid_{airfoil}_321x65_y5.0e-6_R15.x"
    if not gpath.exists():
        X, Y, diag = generate_cgrid(
            n_af=96, n_wake=64, n_eta=64, y1=5.0e-6, r_far=15.0,
            te_mode="mod_x4", dist_mode="vinokur", ds_le=0.0015, ds_te=0.0020,
            airfoil=airfoil,
        )
        nonpos = sum(lv["n_nonpositive_cells"] for lv in diag["multigrid_levels"])
        if nonpos != 0 or diag["wake_cut_max_error"] != 0.0:
            raise RuntimeError(f"Grid metric gate failed for {airfoil}: nonpos={nonpos}, wake_err={diag['wake_cut_max_error']}")
        write_binary_grid(gpath, X, Y, n_wake=64, grid_type="cgrid")
        gpath.with_suffix(".diag.json").write_text(json.dumps(diag, indent=2))
    return gpath


def converge_chain_general(
    grid: Path,
    chain_dir: Path,
    mach: float,
    reynolds: float,
    alphas: list[float],
    extra_flags: list[str],
    sfd_after_alpha: float,
    omp_threads: int = 4,
    phys_sfd_steps: int = 300,
    sfd_chi: float = 0.45,
    sfd_delta: float = 8.0,
    jfnk_iters: int = 10,
    force: bool = False,
) -> list[Path]:
    chain_dir.mkdir(parents=True, exist_ok=True)
    out_dirs: list[Path] = []
    prev_sav: Path | None = None

    for idx, a in enumerate(alphas):
        adir = chain_dir / f"a{a:.2f}"
        sav = adir / "restart.sav"
        if sav.exists() and (adir / "surface.csv").exists() and not force:
            prev_sav = sav
            out_dirs.append(adir)
            continue

        t0 = time.time()
        use_phys_sfd = (a >= sfd_after_alpha - 1e-9)

        if use_phys_sfd:
            if prev_sav is None:
                warm_dir = chain_dir / f"_warm_a{a:.2f}"
                wcmd = [
                    str(SOLVER), "--grid", str(grid), "--out_dir", str(warm_dir),
                    "--mach", f"{mach:.4f}", "--alpha", f"{a:.4f}",
                    "--reynolds", f"{reynolds:.6e}", "--farfield_vortex", "false",
                    "--smooth_c1", "true", "--mg_levels", "4", "--mg_cycle", "W",
                    "--fmg", "true", "--fmg_cycles", "20",
                    "--sfd_chi", "0.03", "--sfd_delta", "80.0",
                    "--max_cycles", "400", "--res_tol", "1e-8", "--print_every", "200",
                ] + extra_flags
                run_solver(wcmd, warm_dir / "run.log", omp_threads)
                prev_sav = warm_dir / "restart.sav"

            steps_eff = phys_sfd_steps
            cmd = [
                str(SOLVER), "--grid", str(grid), "--out_dir", str(adir),
                "--restart", str(prev_sav), "--fmg", "false",
                "--mach", f"{mach:.4f}", "--alpha", f"{a:.4f}",
                "--reynolds", f"{reynolds:.6e}", "--farfield_vortex", "false",
                "--smooth_c1", "true", "--mg_levels", "4", "--mg_cycle", "W",
                "--mg_max_rel_change", "0.25",
                "--print_every", "150",
                "--dual_time_dt", "0.25",
                "--physical_steps", str(steps_eff),
                "--inner_cycles", "7",
                "--inner_res_tol", "1e-3",
                "--sfd_chi", f"{sfd_chi:.4f}",
                "--sfd_delta", f"{sfd_delta:.4f}",
                "--res_tol", "1e-8",
                "--jfnk_iters", str(jfnk_iters),
                "--fgmres_iters", "24",
                "--jfnk_tol", "1e-8",
            ] + extra_flags
        else:
            max_cyc = 420 if idx == 0 else 300
            cmd = [
                str(SOLVER),
                "--grid", str(grid),
                "--out_dir", str(adir),
                "--mach", f"{mach:.4f}",
                "--alpha", f"{a:.4f}",
                "--reynolds", f"{reynolds:.6e}",
                "--farfield_vortex", "false",
                "--smooth_c1", "true",
                "--mg_levels", "4",
                "--mg_cycle", "W",
                "--print_every", "200",
                "--sfd_chi", "0.03",
                "--sfd_delta", "80.0",
                "--max_cycles", str(max_cyc),
                "--res_tol", "1e-9",
                "--jfnk_iters", "2",
                "--fgmres_iters", "16",
                "--jfnk_tol", "1e-7",
            ] + extra_flags
            if prev_sav is None:
                cmd += ["--fmg", "true", "--fmg_cycles", "20"]
            else:
                cmd += ["--restart", str(prev_sav), "--fmg", "false"]

        run_solver(cmd, adir / "baseflow.log", omp_threads)
        print(f"  [BaseFlow] {grid.stem[:18]} M={mach:.3f} a={a:.2f} in {time.time()-t0:.1f}s", flush=True)
        prev_sav = sav
        out_dirs.append(adir)

    return out_dirs


def run_stab_general(
    grid: Path,
    restart_sav: Path,
    out_dir: Path,
    mach: float,
    alpha: float,
    reynolds: float,
    extra_flags: list[str],
    krylov_dim: int = 18,
    resolvent_dt: float = 0.14,
    resolvent_steps: int = 6,
    prec_cycles: int = 10,
    omp_threads: int = 2,
    force: bool = False,
) -> dict[str, Any]:
    cert_path = out_dir / "certificate.json"
    spec_path = out_dir / "spectrum.csv"
    if cert_path.exists() and spec_path.exists() and not force:
        return load_stability_summary(out_dir)

    t0 = time.time()
    cmd = [
        str(SOLVER),
        "--grid", str(grid),
        "--restart", str(restart_sav),
        "--out_dir", str(out_dir),
        "--mach", f"{mach:.4f}",
        "--alpha", f"{alpha:.4f}",
        "--reynolds", f"{reynolds:.6e}",
        "--farfield_vortex", "false",
        "--smooth_c1", "true",
        "--lin_bl_mode", "full",
        "--mg_levels", "2",
        "--mg_cycle", "V",
        "--mg_coarse_cfl", "3.5",
        "--mg_prolong_relax", "0.75",
        "--fmg", "false",
        "--max_cycles", "0",
        "--mode", "stability",
        "--krylov_dim", str(krylov_dim),
        "--resolvent_dt", f"{resolvent_dt:.4f}",
        "--resolvent_steps", str(resolvent_steps),
        "--prec_cycles", str(prec_cycles),
    ] + extra_flags
    run_solver(cmd, out_dir / "stability.log", omp_threads)
    res = load_stability_summary(out_dir)
    print(
        f"  [Stab] {grid.stem[:16]} M={mach:.3f} a={alpha:.2f}: "
        f"osc_sig={res['osc_sigma']:+.5f}, osc_om={res['osc_omega']:.4f} "
        f"(lead={res['lead_sigma']:+.5f}+/-{res['lead_omega']:.4f}i, dCL={res['osc_dCL_amp']:.3f}) "
        f"CL={res['base_CL']:.4f} in {time.time()-t0:.1f}s",
        flush=True,
    )
    return res


def find_all_hopf_crossings(points: list[dict[str, Any]], sig_key: str = "osc_sigma", om_key: str = "osc_omega") -> list[dict[str, Any]]:
    """Detect primary lower onset (sigma: - -> +), upper restabilization (sigma: + -> -), and any secondary re-entry."""
    pts = sorted([p for p in points if float(p[om_key]) > 0.04], key=lambda x: float(x["alpha_deg"]))
    crossings: list[dict[str, Any]] = []
    seen_lower = False
    for i in range(len(pts) - 1):
        s0, s1 = float(pts[i][sig_key]), float(pts[i + 1][sig_key])
        if (s0 <= 0.0 < s1) or (s0 > 0.0 >= s1):
            a0, a1 = float(pts[i]["alpha_deg"]), float(pts[i + 1]["alpha_deg"])
            w0, w1 = float(pts[i][om_key]), float(pts[i + 1][om_key])
            c0, c1 = float(pts[i]["base_CL"]), float(pts[i + 1]["base_CL"])
            x0 = float(pts[i].get("xs_sonic", math.nan))
            x1 = float(pts[i + 1].get("xs_sonic", math.nan))
            sp0, sp1 = float(pts[i].get("sep_frac", 0.0)), float(pts[i + 1].get("sep_frac", 0.0))
            t = -s0 / (s1 - s0) if abs(s1 - s0) > 1e-15 else 0.5
            ac = a0 + t * (a1 - a0)
            wc = w0 + t * (w1 - w0)
            clc = c0 + t * (c1 - c0)
            xsc = (x0 + t * (x1 - x0)) if (math.isfinite(x0) and math.isfinite(x1)) else math.nan
            sepc = sp0 + t * (sp1 - sp0)
            ds_da = (s1 - s0) / (a1 - a0)
            if s1 > s0:
                btype = "lower_onset" if not seen_lower else "secondary_onset"
                seen_lower = True
            else:
                btype = "upper_restabilization"
            crossings.append({
                "branch_type": btype,
                "alpha_c_deg": ac,
                "CL_c": clc,
                "omega_c": wc,
                "strouhal_c": wc / (2.0 * math.pi),
                "dsigma_dalpha_per_deg": ds_da,
                "xs_sonic_c": xsc,
                "sep_frac_c": sepc,
                "bracket_low_deg": a0,
                "bracket_high_deg": a1,
            })
    return crossings


# ---------------------------------------------------------------------------
# Sub-stage 3.1: Complete NACA 0012 (M_inf, alpha) Hopf Envelope
# ---------------------------------------------------------------------------
def stage_naca0012_envelope(force: bool = False, only_machs: list[float] | None = None) -> None:
    print("\n=== [Stage 3.1] Complete NACA 0012 (M_inf, alpha) Hopf Stability Envelope ===", flush=True)
    grid = ensure_grid_321()
    flags = ["--bl_cwk", "0.25", "--bl_ckleb", "0.30"]

    # Additional Mach sweeps complementing Stage 2's M in {0.725, 0.760, 0.775, 0.800}
    extra_sweeps = [
        (0.680, [5.40, 5.85, 6.05, 6.18, 6.32],                         [5.40, 5.85, 6.05, 6.18, 6.32],       6.00),
        (0.700, [4.50, 5.20, 5.40, 5.50, 5.56, 5.62, 5.72],             [5.20, 5.40, 5.50, 5.56, 5.72],       5.43),
        (0.750, [3.50, 3.85, 3.95, 4.05, 4.15, 4.19, 4.29],             [3.85, 3.95, 4.05, 4.15, 4.19, 4.29], 3.97),
        (0.790, [2.00, 2.45, 2.70, 2.85, 2.95],                         [2.45, 2.70, 2.85, 2.95],             2.68),
        (0.800, [1.40, 1.90, 2.10, 2.20, 2.30, 2.40, 2.50, 2.62, 2.75, 2.85, 3.15], [3.15],                   2.25),
        (0.810, [1.20, 1.85, 2.35],                                     [1.20, 1.85, 2.35],                   1.95),
        (0.820, [0.80, 1.50, 2.10],                                     [0.80, 1.50, 2.10],                   1.60),
    ]

    stab_jobs = []
    for mach, all_a, track_a, sfd_a in extra_sweeps:
        if only_machs is not None and not any(abs(mach - m) < 1e-4 for m in only_machs):
            continue
        # Reuse Stage 2 baseflow folder for M=0.800 if present so continuation extends smoothly to high alpha
        if abs(mach - 0.800) < 1e-4:
            bdir = STAGE2_DIR / "M0800_321x65" / "baseflows"
            sdir_root = STAGE2_DIR / "M0800_321x65"
        else:
            bdir = STAGE3_DIR / f"naca0012_M{round(mach*1000):04d}" / "baseflows"
            sdir_root = STAGE3_DIR / f"naca0012_M{round(mach*1000):04d}"
        converge_chain_general(
            grid, bdir, mach, 1.0e7, all_a, flags,
            sfd_after_alpha=sfd_a, omp_threads=4, force=force,
        )
        for a in track_a:
            sav = bdir / f"a{a:.2f}" / "restart.sav"
            odir = sdir_root / f"stab_a{a:.2f}"
            stab_jobs.append((mach, a, sav, odir))

    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = [
            ex.submit(run_stab_general, grid, sav, odir, mach, a, 1.0e7, flags, 18, 0.14, 6, 10, 2, force)
            for (mach, a, sav, odir) in stab_jobs
        ]
        for fut in as_completed(futs):
            fut.result()

    if only_machs is not None:
        return

    # Aggregate ALL NACA 0012 321x65 points across Stage 2 + Stage 3
    all_points_by_mach: dict[float, list[dict[str, Any]]] = {}

    def collect_dir(mach: float, root: Path, prefix: str = "stab_a") -> None:
        if not root.exists():
            return
        for sub in sorted(root.glob(f"{prefix}*")):
            if (sub / "certificate.json").exists() and (sub / "spectrum.csv").exists():
                c = load_stability_summary(sub)
                all_points_by_mach.setdefault(round(mach, 3), []).append(c)

    collect_dir(0.680, STAGE3_DIR / "naca0012_M0680")
    collect_dir(0.700, STAGE3_DIR / "naca0012_M0700")
    collect_dir(0.725, STAGE2_DIR / "m0725_321x65", prefix="stab_full_a")
    collect_dir(0.750, STAGE3_DIR / "naca0012_M0750")
    collect_dir(0.760, STAGE2_DIR / "M0760_321x65")
    collect_dir(0.775, STAGE2_DIR / "M0775_321x65")
    collect_dir(0.790, STAGE3_DIR / "naca0012_M0790")
    collect_dir(0.800, STAGE2_DIR / "M0800_321x65")
    collect_dir(0.810, STAGE3_DIR / "naca0012_M0810")
    collect_dir(0.820, STAGE3_DIR / "naca0012_M0820")

    scan_rows = []
    env_rows = []
    for mach in sorted(all_points_by_mach):
        # Deduplicate by alpha_deg
        by_a = {round(float(c["alpha_deg"]), 2): c for c in all_points_by_mach[mach]}
        pts = [by_a[a] for a in sorted(by_a)]
        for c in pts:
            scan_rows.append({
                "airfoil": "naca0012",
                "mach": f"{mach:.3f}",
                "alpha_deg": f"{float(c['alpha_deg']):.2f}",
                "base_CL": f"{float(c['base_CL']):.6f}",
                "base_CD": f"{float(c['base_CD']):.6f}",
                "base_res_l2_vol": f"{float(c['base_res_l2_vol']):.4e}",
                "xs_sonic": f"{c['xs_sonic']:.4f}" if math.isfinite(c["xs_sonic"]) else "",
                "sep_frac": f"{c['sep_frac']:.4f}",
                "osc_sigma": f"{c['osc_sigma']:.6f}",
                "osc_omega": f"{c['osc_omega']:.6f}",
                "osc_strouhal": f"{c['osc_omega'] / (2.0 * math.pi):.5f}",
                "osc_prop_res": f"{c['osc_prop_res']:.4e}",
                "dCL_amp": f"{c['osc_dCL_amp']:.4f}",
            })
        crossings = find_all_hopf_crossings(pts)
        if crossings:
            for cr in crossings:
                print(f"  [Envelope M={mach:.3f}] {cr['branch_type']}: alpha_c={cr['alpha_c_deg']:.3f} deg, CL_c={cr['CL_c']:.4f}, omega_c={cr['omega_c']:.4f}", flush=True)
                env_rows.append({
                    "airfoil": "naca0012",
                    "mach": f"{mach:.3f}",
                    "branch_type": cr["branch_type"],
                    "alpha_c_deg": f"{cr['alpha_c_deg']:.4f}",
                    "CL_c": f"{cr['CL_c']:.6f}",
                    "omega_c": f"{cr['omega_c']:.6f}",
                    "strouhal_c": f"{cr['strouhal_c']:.5f}",
                    "dsigma_dalpha_per_deg": f"{cr['dsigma_dalpha_per_deg']:.6f}",
                    "xs_sonic_c": f"{cr['xs_sonic_c']:.4f}" if math.isfinite(cr["xs_sonic_c"]) else "",
                    "sep_frac_c": f"{cr['sep_frac_c']:.4f}",
                    "bracket_low_deg": f"{cr['bracket_low_deg']:.2f}",
                    "bracket_high_deg": f"{cr['bracket_high_deg']:.2f}",
                    "max_sigma_scanned": f"{max(float(x['osc_sigma']) for x in pts):.6f}",
                })
        else:
            max_sig = max(float(x["osc_sigma"]) for x in pts)
            print(f"  [Envelope M={mach:.3f}] no zero crossing in scan (max sigma = {max_sig:+.5f})", flush=True)
            env_rows.append({
                "airfoil": "naca0012",
                "mach": f"{mach:.3f}",
                "branch_type": "always_stable_above_tip" if max_sig <= 0.0 else "always_unstable_in_scan",
                "alpha_c_deg": "",
                "CL_c": "",
                "omega_c": "",
                "strouhal_c": "",
                "dsigma_dalpha_per_deg": "",
                "xs_sonic_c": "",
                "sep_frac_c": "",
                "bracket_low_deg": f"{float(pts[0]['alpha_deg']):.2f}",
                "bracket_high_deg": f"{float(pts[-1]['alpha_deg']):.2f}",
                "max_sigma_scanned": f"{max_sig:.6f}",
            })

    with (EXP_DIR / "naca0012_mach_alpha_scans.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(scan_rows[0].keys()))
        w.writeheader()
        w.writerows(scan_rows)

    with (EXP_DIR / "naca0012_mach_alpha_envelope.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(env_rows[0].keys()))
        w.writeheader()
        w.writerows(env_rows)


# ---------------------------------------------------------------------------
# Sub-stage 3.2: Symmetric NACA 4-Digit Thickness Series (0009, 0010, 0012, 0015)
# ---------------------------------------------------------------------------
def stage_thickness_series(
    force: bool = False,
    only_airfoil: str | None = None,
    only_mach: float | None = None,
) -> None:
    print("\n=== [Stage 3.2] NACA 4-Digit Thickness Series (0009, 0010, 0012, 0015) ===", flush=True)
    flags = ["--bl_cwk", "0.25", "--bl_ckleb", "0.30"]

    series = [
        ("naca0009", 0.725, [3.50, 4.40, 4.70, 4.90, 5.05, 5.20, 5.45, 5.54, 5.62], [4.90, 5.20, 5.45, 5.54, 5.62], 5.40),
        ("naca0009", 0.760, [3.00, 3.85, 4.20, 4.38, 4.44, 4.50, 4.62, 4.75, 4.88], [4.20, 4.38, 4.44, 4.50, 4.62, 4.75, 4.88], 4.35),
        ("naca0010", 0.725, [3.80, 4.70, 5.10, 5.25, 5.38, 5.50], [5.10, 5.25, 5.38, 5.50], 5.22),
        ("naca0010", 0.760, [2.80, 3.70, 4.12, 4.30, 4.44, 4.58, 4.70], [4.12, 4.30, 4.44, 4.58, 4.70], 4.26),
        ("naca0015", 0.725, [3.20, 3.75, 4.00, 4.15, 4.30, 4.44], [4.00, 4.15, 4.30, 4.44], 4.12),
        ("naca0015", 0.760, [1.60, 2.20, 2.55, 2.75, 2.92, 3.10], [2.55, 2.75, 2.92, 3.10], 2.70),
    ]

    stab_jobs = []
    for af, mach, all_a, track_a, sfd_a in series:
        if only_airfoil is not None and af != only_airfoil:
            continue
        if only_mach is not None and abs(mach - only_mach) > 1e-4:
            continue
        grid = ensure_airfoil_grid(af)
        root = STAGE3_DIR / f"{af}_M{round(mach*1000):04d}"
        converge_chain_general(
            grid, root / "baseflows", mach, 1.0e7, all_a, flags,
            sfd_after_alpha=sfd_a, omp_threads=4, phys_sfd_steps=280, force=force,
        )
        for a in track_a:
            stab_jobs.append((af, mach, a, grid, root / "baseflows" / f"a{a:.2f}" / "restart.sav", root / f"stab_a{a:.2f}"))

    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = [
            ex.submit(run_stab_general, grid, sav, odir, mach, a, 1.0e7, flags, 18, 0.14, 6, 10, 2, force)
            for (af, mach, a, grid, sav, odir) in stab_jobs
        ]
        for fut in as_completed(futs):
            fut.result()

    if only_airfoil is not None or only_mach is not None:
        return

    # Combine with NACA 0012 at M=0.725 and M=0.760
    combos = [
        ("naca0009", 0.725, STAGE3_DIR / "naca0009_M0725", "stab_a"),
        ("naca0010", 0.725, STAGE3_DIR / "naca0010_M0725", "stab_a"),
        ("naca0012", 0.725, STAGE2_DIR / "m0725_321x65",   "stab_full_a"),
        ("naca0015", 0.725, STAGE3_DIR / "naca0015_M0725", "stab_a"),
        ("naca0009", 0.760, STAGE3_DIR / "naca0009_M0760", "stab_a"),
        ("naca0010", 0.760, STAGE3_DIR / "naca0010_M0760", "stab_a"),
        ("naca0012", 0.760, STAGE2_DIR / "M0760_321x65",   "stab_a"),
        ("naca0015", 0.760, STAGE3_DIR / "naca0015_M0760", "stab_a"),
    ]

    scan_rows = []
    hopf_rows = []
    for af, mach, root, pref in combos:
        tc = airfoil_info(af)["tc"]
        pts = []
        if root.exists():
            for sub in sorted(root.glob(f"{pref}*")):
                if (sub / "certificate.json").exists():
                    pts.append(load_stability_summary(sub))
        pts.sort(key=lambda c: float(c["alpha_deg"]))
        for c in pts:
            scan_rows.append({
                "airfoil": af,
                "tc": f"{tc:.2f}",
                "mach": f"{mach:.3f}",
                "alpha_deg": f"{float(c['alpha_deg']):.2f}",
                "base_CL": f"{float(c['base_CL']):.6f}",
                "xs_sonic": f"{c['xs_sonic']:.4f}" if math.isfinite(c["xs_sonic"]) else "",
                "sep_frac": f"{c['sep_frac']:.4f}",
                "osc_sigma": f"{c['osc_sigma']:.6f}",
                "osc_omega": f"{c['osc_omega']:.6f}",
                "osc_strouhal": f"{c['osc_omega'] / (2.0 * math.pi):.5f}",
                "osc_prop_res": f"{c['osc_prop_res']:.4e}",
            })
        cr = interpolate_hopf_crossing(pts)
        max_sig = max((float(x["osc_sigma"]) for x in pts), default=math.nan)
        print(f"  [Thickness {af} M={mach:.3f}] found={cr['found']}, alpha_c={cr['alpha_c_deg']:.3f}, CL_c={cr['CL_c']:.4f}, omega_c={cr['omega_c']:.4f} (max_sig={max_sig:+.4f})", flush=True)
        hopf_rows.append({
            "airfoil": af,
            "tc": f"{tc:.2f}",
            "mach": f"{mach:.3f}",
            "found": int(cr["found"]),
            "alpha_c_deg": f"{cr['alpha_c_deg']:.4f}" if cr["found"] else "",
            "CL_c": f"{cr['CL_c']:.6f}" if cr["found"] else "",
            "omega_c": f"{cr['omega_c']:.6f}" if cr["found"] else "",
            "strouhal_c": f"{cr['strouhal_c']:.5f}" if cr["found"] else "",
            "dsigma_dalpha_per_deg": f"{cr['dsigma_dalpha_per_deg']:.6f}" if cr["found"] else "",
            "max_sigma_scanned": f"{max_sig:.6f}" if math.isfinite(max_sig) else "",
        })

    with (EXP_DIR / "thickness_series_scans.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(scan_rows[0].keys()))
        w.writeheader()
        w.writerows(scan_rows)

    with (EXP_DIR / "thickness_series_hopf.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(hopf_rows[0].keys()))
        w.writeheader()
        w.writerows(hopf_rows)


# ---------------------------------------------------------------------------
# Sub-stage 3.3: 14% & 18% Circular-Arc Biconvex Airfoils (McDevitt et al. 1976)
# ---------------------------------------------------------------------------
def stage_biconvex(force: bool = False, part: str = "all") -> None:
    print(f"\n=== [Stage 3.3] 14% & 18% Biconvex Circular-Arc Airfoils (part={part}) ===", flush=True)
    flags = ["--bl_cwk", "0.25", "--bl_ckleb", "0.30"]

    biconvex_configs = [
        ("biconvex18", [0.710, 0.730, 0.750, 0.765, 0.780, 0.800]),
        ("biconvex14", [0.780, 0.800, 0.820, 0.835, 0.850, 0.865]),
    ]

    stab_rows = []
    for af, machs in biconvex_configs:
        if part == "lin18" and af != "biconvex18":
            continue
        if part == "lin14" and af != "biconvex14":
            continue
        if part in ("urans_up", "urans_dn"):
            continue
        grid = ensure_airfoil_grid(af)
        root = STAGE3_DIR / af
        prev_sav: Path | None = None
        for idx, m in enumerate(machs):
            bdir = root / f"base_M{round(m*1000):04d}_a0"
            sav = bdir / "restart.sav"
            if not (sav.exists() and (bdir / "surface.csv").exists()) or force:
                # Because alpha = 0.0000 on an exact mirror-symmetric mesh restricts residual symmetry
                # to the symmetric subspace (CL === 0), 4LW + SFD converges symmetric base flows directly!
                cmd = [
                    str(SOLVER),
                    "--grid", str(grid),
                    "--out_dir", str(bdir),
                    "--mach", f"{m:.4f}",
                    "--alpha", "0.0000",
                    "--reynolds", "1.0e7",
                    "--farfield_vortex", "false",
                    "--smooth_c1", "true",
                    "--mg_levels", "4",
                    "--mg_cycle", "W",
                    "--mg_coarse_cfl", "3.0",
                    "--mg_prolong_relax", "0.70",
                    "--mg_max_rel_change", "0.25",
                    "--sfd_chi", "0.05",
                    "--sfd_delta", "40.0",
                    "--max_cycles", "800" if idx == 0 else "600",
                    "--res_tol", "1e-9",
                    "--jfnk_iters", "6",
                    "--fgmres_iters", "20",
                    "--jfnk_tol", "1e-8",
                    "--print_every", "200",
                ] + flags
                if prev_sav is None:
                    cmd += ["--fmg", "true", "--fmg_cycles", "20"]
                else:
                    cmd += ["--restart", str(prev_sav), "--fmg", "false"]
                run_solver(cmd, bdir / "baseflow.log", omp_threads=4)
            prev_sav = sav

            sdir = root / f"stab_M{round(m*1000):04d}_a0"
            c = run_stab_general(
                grid, sav, sdir, m, 0.0, 1.0e7,
                flags + ["--mg_coarse_cfl", "3.0", "--mg_prolong_relax", "0.70"],
                krylov_dim=18, resolvent_dt=0.14, resolvent_steps=6, prec_cycles=8, omp_threads=4, force=force,
            )
            stab_rows.append({
                "airfoil": af,
                "experiment": "linear_stability_alpha0",
                "sweep_dir": "mach_up",
                "mach": f"{m:.3f}",
                "alpha_deg": "0.00",
                "base_CL": f"{c['base_CL']:.6e}",
                "base_CD": f"{c['base_CD']:.6f}",
                "base_res_l2_vol": f"{c['base_res_l2_vol']:.4e}",
                "xs_sonic": f"{c['xs_sonic']:.4f}" if math.isfinite(c["xs_sonic"]) else "",
                "sep_frac": f"{c['sep_frac']:.4f}",
                "lead_sigma": f"{c['lead_sigma']:.6f}",
                "lead_omega": f"{c['lead_omega']:.6f}",
                "osc_sigma": f"{c['osc_sigma']:.6f}",
                "osc_omega": f"{c['osc_omega']:.6f}",
                "osc_strouhal": f"{c['osc_omega'] / (2.0 * math.pi):.5f}",
                "dCL_amp": f"{c['osc_dCL_amp']:.4f}",
                "urans_CL_mean": "",
                "urans_dCL_ptp": "",
                "urans_omega": "",
                "urans_status": "",
            })

    if part in ("lin18", "lin14"):
        return

    # Upward & downward BDF2 URANS Mach-hysteresis test on 18% biconvex at alpha = 0 deg
    g18 = ensure_airfoil_grid("biconvex18")
    root18 = STAGE3_DIR / "biconvex18"
    up_machs = [0.730, 0.745, 0.760, 0.775, 0.790]
    dn_machs = [0.760, 0.745, 0.735, 0.725]

    def run_biconvex_urans(m: float, udir: Path, seed_sav: Path, kick_asym: bool) -> tuple[Path, dict[str, Any]]:
        ph_csv = udir / "phys_history.csv"
        sav_out = udir / "restart.sav"
        if not (ph_csv.exists() and sav_out.exists()) or force:
            cur_seed = seed_sav
            if kick_asym:
                kdir = udir / "_kick"
                kcmd = [
                    str(SOLVER), "--grid", str(g18), "--restart", str(seed_sav), "--out_dir", str(kdir),
                    "--mach", f"{m:.4f}", "--alpha", "0.0800", "--reynolds", "1.0e7",
                    "--farfield_vortex", "false", "--smooth_c1", "true", "--fmg", "false",
                    "--mg_levels", "2", "--mg_cycle", "V", "--mg_coarse_cfl", "3.0",
                    "--mg_prolong_relax", "0.70", "--mg_max_rel_change", "0.25",
                    "--dual_time_dt", "0.08", "--physical_steps", "20", "--inner_cycles", "20",
                    "--inner_res_tol", "1e-4", "--print_every", "50",
                ] + flags
                run_solver(kcmd, kdir / "kick.log", omp_threads=4)
                cur_seed = kdir / "restart.sav"

            ucmd = [
                str(SOLVER), "--grid", str(g18), "--restart", str(cur_seed), "--out_dir", str(udir),
                "--mach", f"{m:.4f}", "--alpha", "0.0000", "--reynolds", "1.0e7",
                "--farfield_vortex", "false", "--smooth_c1", "true", "--fmg", "false",
                "--mg_levels", "2", "--mg_cycle", "V", "--mg_coarse_cfl", "3.0",
                "--mg_prolong_relax", "0.70", "--mg_max_rel_change", "0.25",
                "--dual_time_dt", "0.10", "--physical_steps", "560", "--inner_cycles", "15",
                "--inner_res_tol", "2e-4", "--print_every", "250",
            ] + flags
            run_solver(ucmd, udir / "urans.log", omp_threads=4)

        data = np.loadtxt(ph_csv, delimiter=",", skiprows=1)
        t_arr, cl_arr, cd_arr = data[:, 1], data[:, 8], data[:, 9]
        z_arr = np.zeros_like(cl_arr)
        stats = compute_urans_cycle_locked_stats(t_arr, cl_arr, cd_arr, z_arr, z_arr, z_arr)
        om_s = float(stats["f_bar_tp2485"])
        dcl = float(stats["dCL_ptp"])
        st = "two_sided_buffet" if (dcl >= 5.0e-3 and stats["n_periods_win"] >= 1) else (
            "asymmetric_static" if abs(float(stats["CL_mean"])) >= 5.0e-3 else "symmetric_steady"
        )
        print(f"  [Biconvex18 URANS] {udir.name} M={m:.3f}: CL_mean={stats['CL_mean']:+.4f}, dCL={dcl:.4f}, om={om_s:.4f} ({st})", flush=True)
        return sav_out, {"CL_mean": float(stats["CL_mean"]), "dCL_ptp": dcl, "omega": om_s, "status": st}

    last_active_sav = root18 / "base_M0780_a0" / "restart.sav"
    if part in ("all", "urans_up", "urans_dn"):
        for m in up_machs:
            if part == "urans_dn":
                udir_chk = root18 / f"urans_up_M{round(m*1000):04d}"
                if (udir_chk / "phys_history.csv").exists():
                    sav_u, st_u = run_biconvex_urans(m, udir_chk, last_active_sav, kick_asym=False)
                    if st_u["dCL_ptp"] >= 5.0e-3 or m >= 0.775:
                        last_active_sav = sav_u
                continue
            near_base = min([0.710, 0.730, 0.750, 0.765, 0.780, 0.800], key=lambda bm: abs(bm - m))
            base_sav = root18 / f"base_M{round(near_base*1000):04d}_a0" / "restart.sav"
            sav_u, st_u = run_biconvex_urans(m, root18 / f"urans_up_M{round(m*1000):04d}", base_sav, kick_asym=True)
            if st_u["dCL_ptp"] >= 5.0e-3 or m >= 0.775:
                last_active_sav = sav_u
            stab_rows.append({
                "airfoil": "biconvex18",
                "experiment": "urans_hysteresis_alpha0",
                "sweep_dir": "mach_up",
                "mach": f"{m:.3f}",
                "alpha_deg": "0.00",
                "base_CL": "", "base_CD": "", "base_res_l2_vol": "", "xs_sonic": "", "sep_frac": "",
                "lead_sigma": "", "lead_omega": "", "osc_sigma": "", "osc_omega": "", "osc_strouhal": "", "dCL_amp": "",
                "urans_CL_mean": f"{st_u['CL_mean']:.6f}",
                "urans_dCL_ptp": f"{st_u['dCL_ptp']:.6e}",
                "urans_omega": f"{st_u['omega']:.6f}",
                "urans_status": st_u["status"],
            })

    if part == "urans_up":
        return

    cur_dn_sav = last_active_sav
    for m in dn_machs:
        cur_dn_sav, st_d = run_biconvex_urans(m, root18 / f"urans_dn_M{round(m*1000):04d}", cur_dn_sav, kick_asym=False)
        stab_rows.append({
            "airfoil": "biconvex18",
            "experiment": "urans_hysteresis_alpha0",
            "sweep_dir": "mach_down",
            "mach": f"{m:.3f}",
            "alpha_deg": "0.00",
            "base_CL": "", "base_CD": "", "base_res_l2_vol": "", "xs_sonic": "", "sep_frac": "",
            "lead_sigma": "", "lead_omega": "", "osc_sigma": "", "osc_omega": "", "osc_strouhal": "", "dCL_amp": "",
            "urans_CL_mean": f"{st_d['CL_mean']:.6f}",
            "urans_dCL_ptp": f"{st_d['dCL_ptp']:.6e}",
            "urans_omega": f"{st_d['omega']:.6f}",
            "urans_status": st_d["status"],
        })

    if part != "all":
        return

    with (EXP_DIR / "biconvex_hopf_and_hysteresis.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(stab_rows[0].keys()))
        w.writeheader()
        w.writerows(stab_rows)


# ---------------------------------------------------------------------------
# Sub-stage 3.4: Cambered Supercritical RAE 2822 (AGARD-AR-138 Steady + Hopf + URANS)
# ---------------------------------------------------------------------------
def stage_rae2822(force: bool = False, part: str = "all") -> None:
    print(f"\n=== [Stage 3.4] Cambered Supercritical RAE 2822 (part={part}) ===", flush=True)
    grid = ensure_airfoil_grid("rae2822")
    re_rae = 6.5e6
    flags = ["--bl_cwk", "0.25", "--bl_ckleb", "0.30"]
    root = STAGE3_DIR / "rae2822"

    # 1. Steady Baseline Validation FIRST (AGENTS.md Rule #1):
    #    AGARD-AR-138 Case 6 (M=0.725, Re=6.5e6, alpha_corr=2.31 & 2.54 deg, exp CL=0.743, CD=0.0127)
    #    and Case 9 (M=0.730, Re=6.5e6, alpha_corr=2.79 deg, exp CL=0.803, CD=0.0168).
    steady_cases = [
        ("AGARD_Case6_vortexOff_a231", 0.725, 2.31, "false", 0.743, 0.0127),
        ("AGARD_Case6_vortexOn_a231",  0.725, 2.31, "true",  0.743, 0.0127),
        ("AGARD_Case6_vortexOn_a254",  0.725, 2.54, "true",  0.743, 0.0127),
        ("AGARD_Case9_vortexOn_a279",  0.730, 2.79, "true",  0.803, 0.0168),
    ]

    all_rows = []
    if part in ("all", "steady"):
        for cname, m, a, vort, exp_cl, exp_cd in steady_cases:
            cdir = root / "steady_validation" / cname
            if not ((cdir / "restart.sav").exists() and (cdir / "surface.csv").exists()) or force:
                cmd = [
                    str(SOLVER), "--grid", str(grid), "--out_dir", str(cdir),
                    "--mach", f"{m:.4f}", "--alpha", f"{a:.4f}", "--reynolds", f"{re_rae:.6e}",
                    "--farfield_vortex", vort, "--smooth_c1", "true",
                    "--mg_levels", "4", "--mg_cycle", "W", "--fmg", "true", "--fmg_cycles", "20",
                    "--max_cycles", "900", "--res_tol", "1e-10", "--print_every", "300",
                ] + flags
                run_solver(cmd, cdir / "steady.log", omp_threads=4)
            hist_last = list(csv.DictReader((cdir / "history.csv").open()))[-1]
            surf = extract_surface_shock_and_sep(cdir / "surface.csv", m)
            cl_v, cd_v = float(hist_last["CL"]), float(hist_last["CD"])
            print(
                f"  [RAE2822 Steady] {cname}: CL={cl_v:.4f} (exp {exp_cl:.3f}, {100*(cl_v-exp_cl)/exp_cl:+.2f}%), "
                f"CD={cd_v:.5f} (exp {exp_cd:.4f}), xs={surf['xs_sonic']:.4f}",
                flush=True,
            )
            if cname == "AGARD_Case6_vortexOn_a231":
                shutil.copyfile(cdir / "surface.csv", EXP_DIR / "rae2822_agard_case6_surface.csv")
            all_rows.append({
                "case_type": "steady_validation",
                "label": cname,
                "mach": f"{m:.3f}",
                "alpha_deg": f"{a:.2f}",
                "farfield_vortex": vort,
                "CL": f"{cl_v:.6f}",
                "CD": f"{cd_v:.6f}",
                "exp_CL": f"{exp_cl:.4f}",
                "CL_err_pct": f"{100.0 * (cl_v - exp_cl) / exp_cl:+.2f}",
                "xs_sonic": f"{surf['xs_sonic']:.4f}" if math.isfinite(surf["xs_sonic"]) else "",
                "sep_frac": f"{surf['sep_frac']:.4f}",
                "osc_sigma": "",
                "osc_omega": "",
                "osc_strouhal": "",
                "urans_dCL_ptp": "",
                "urans_omega": "",
            })

    if part == "steady":
        return

    # 2. Hopf Eigenvalue Tracking across M in {0.725, 0.735, 0.750}
    hopf_sweeps = [
        (0.725, [2.31, 3.10, 3.60, 3.95, 4.25, 4.55], [3.60, 3.95, 4.25, 4.55], 3.90),
        (0.735, [2.50, 3.10, 3.50, 3.85, 4.12, 4.38], [3.50, 3.85, 4.12, 4.38], 3.80),
        (0.750, [1.80, 2.40, 2.80, 3.15, 3.45, 3.75], [2.80, 3.15, 3.45, 3.75], 3.10),
    ]

    stab_jobs = []
    for m, all_a, track_a, sfd_a in hopf_sweeps:
        mtag = f"M{round(m*1000):04d}"
        if part in ("M0725", "M0735", "M0750") and part != mtag:
            continue
        if part == "urans":
            continue
        mroot = root / mtag
        converge_chain_general(
            grid, mroot / "baseflows", m, re_rae, all_a, flags,
            sfd_after_alpha=sfd_a, omp_threads=4, phys_sfd_steps=250, force=force,
        )
        for a in track_a:
            stab_jobs.append((m, a, mroot / "baseflows" / f"a{a:.2f}" / "restart.sav", mroot / f"stab_a{a:.2f}"))

    stab_map: dict[tuple[float, float], dict[str, Any]] = {}
    if stab_jobs:
        with ThreadPoolExecutor(max_workers=2) as ex:
            futs = {
                ex.submit(run_stab_general, grid, sav, odir, m, a, re_rae, flags, 18, 0.14, 6, 10, 2, force): (m, a)
                for (m, a, sav, odir) in stab_jobs
            }
            for fut in as_completed(futs):
                stab_map[futs[fut]] = fut.result()

    if part in ("M0725", "M0735", "M0750"):
        m_sel = float(part[1:]) / 1000.0
        track_sel = [ta for (mm, _, ta, _) in hopf_sweeps if abs(mm - m_sel) < 1e-4][0]
        cr_sel = interpolate_hopf_crossing([stab_map[(m_sel, a)] for a in track_sel])
        print(f"  [RAE2822 Hopf M={m_sel:.3f}] {cr_sel}", flush=True)
        return

    if part == "urans":
        for a in [3.50, 3.85, 4.12, 4.38]:
            stab_map[(0.735, a)] = load_stability_summary(root / "M0735" / f"stab_a{a:.2f}")

    if part == "all":
        for m, _, track_a, _ in hopf_sweeps:
            mpts = [stab_map[(m, a)] for a in track_a]
            for a, c in zip(track_a, mpts):
                all_rows.append({
                    "case_type": "hopf_tracking",
                    "label": f"M{round(m*1000):04d}_a{a:.2f}",
                    "mach": f"{m:.3f}",
                    "alpha_deg": f"{a:.2f}",
                    "farfield_vortex": "false",
                    "CL": f"{c['base_CL']:.6f}",
                    "CD": f"{c['base_CD']:.6f}",
                    "exp_CL": "",
                    "CL_err_pct": "",
                    "xs_sonic": f"{c['xs_sonic']:.4f}" if math.isfinite(c["xs_sonic"]) else "",
                    "sep_frac": f"{c['sep_frac']:.4f}",
                    "osc_sigma": f"{c['osc_sigma']:.6f}",
                    "osc_omega": f"{c['osc_omega']:.6f}",
                    "osc_strouhal": f"{c['osc_omega'] / (2.0 * math.pi):.5f}",
                    "urans_dCL_ptp": "",
                    "urans_omega": "",
                })
            cr = interpolate_hopf_crossing(mpts)
            print(f"  [RAE2822 Hopf M={m:.3f}] {cr}", flush=True)
            if cr["found"]:
                all_rows.append({
                    "case_type": "hopf_crossing_interpolated",
                    "label": f"M{round(m*1000):04d}_onset",
                    "mach": f"{m:.3f}",
                    "alpha_deg": f"{cr['alpha_c_deg']:.4f}",
                    "farfield_vortex": "false",
                    "CL": f"{cr['CL_c']:.6f}",
                    "CD": "",
                    "exp_CL": "",
                    "CL_err_pct": "",
                    "xs_sonic": "",
                    "sep_frac": "",
                    "osc_sigma": "0.000000",
                    "osc_omega": f"{cr['omega_c']:.6f}",
                    "osc_strouhal": f"{cr['strouhal_c']:.5f}",
                    "urans_dCL_ptp": "",
                    "urans_omega": "",
                })

    # 3. BDF2 URANS confirmation across the M=0.735 Hopf bracket
    m0735_pts = [stab_map[(0.735, a)] for a in [3.50, 3.85, 4.12, 4.38]]
    cr_735 = interpolate_hopf_crossing(m0735_pts)
    if cr_735["found"]:
        a_pre = max(3.10, round(cr_735["alpha_c_deg"] - 0.15, 2))
        a_post = round(cr_735["alpha_c_deg"] + 0.15, 2)
    else:
        a_pre, a_post = 3.70, 4.15
    seed_rae = root / "M0735" / "baseflows" / "a3.50" / "restart.sav"
    for a_u in [a_pre, a_post]:
        udir = root / "M0735" / f"urans_a{a_u:.2f}"
        ph_csv = udir / "phys_history.csv"
        if not ph_csv.exists() or force:
            ucmd = [
                str(SOLVER), "--grid", str(grid), "--restart", str(seed_rae), "--out_dir", str(udir),
                "--mach", "0.7350", "--alpha", f"{a_u:.4f}", "--reynolds", f"{re_rae:.6e}",
                "--farfield_vortex", "false", "--smooth_c1", "true", "--fmg", "false",
                "--mg_levels", "2", "--mg_cycle", "V", "--mg_coarse_cfl", "3.5",
                "--mg_prolong_relax", "0.75", "--mg_max_rel_change", "0.25",
                "--dual_time_dt", "0.10", "--physical_steps", "650", "--inner_cycles", "15",
                "--inner_res_tol", "2e-4", "--print_every", "250",
            ] + flags
            run_solver(ucmd, udir / "urans.log", omp_threads=4)
        data = np.loadtxt(ph_csv, delimiter=",", skiprows=1)
        z_arr = np.zeros_like(data[:, 8])
        stats = compute_urans_cycle_locked_stats(data[:, 1], data[:, 8], data[:, 9], z_arr, z_arr, z_arr)
        om_s = float(stats["f_bar_tp2485"])
        print(f"  [RAE2822 URANS M=0.735] a={a_u:.2f}: CL_mean={stats['CL_mean']:.4f}, dCL={stats['dCL_ptp']:.4e}, om={om_s:.4f}", flush=True)
        all_rows.append({
            "case_type": "urans_verification",
            "label": f"URANS_M0735_a{a_u:.2f}",
            "mach": "0.735",
            "alpha_deg": f"{a_u:.2f}",
            "farfield_vortex": "false",
            "CL": f"{float(stats['CL_mean']):.6f}",
            "CD": f"{float(stats['CD_mean']):.6f}",
            "exp_CL": "",
            "CL_err_pct": "",
            "xs_sonic": "",
            "sep_frac": "",
            "osc_sigma": "",
            "osc_omega": "",
            "osc_strouhal": "",
            "urans_dCL_ptp": f"{float(stats['dCL_ptp']):.6e}",
            "urans_omega": f"{om_s:.6f}",
        })

    if part != "all":
        return

    with (EXP_DIR / "rae2822_steady_and_hopf.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
        w.writeheader()
        w.writerows(all_rows)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--stage",
        default="all",
        choices=["all", "naca0012_envelope", "thickness_series", "biconvex", "rae2822"],
    )
    ap.add_argument("--airfoil", default=None)
    ap.add_argument("--mach", type=float, default=None)
    ap.add_argument("--part", default="all")
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    EXP_DIR.mkdir(parents=True, exist_ok=True)
    if args.stage in ("all", "naca0012_envelope"):
        stage_naca0012_envelope(args.force)
    if args.stage in ("all", "thickness_series"):
        stage_thickness_series(args.force, only_airfoil=args.airfoil, only_mach=args.mach)
    if args.stage in ("all", "biconvex"):
        stage_biconvex(args.force, part=args.part)
    if args.stage in ("all", "rae2822"):
        stage_rae2822(args.force, part=args.part)


if __name__ == "__main__":
    main()
