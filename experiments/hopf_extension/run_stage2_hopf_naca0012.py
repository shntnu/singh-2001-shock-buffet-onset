#!/usr/bin/env python3
"""Stage 2 Campaign Runner: Direct Hopf Eigenvalue Tracking, Two-Regime Proof & Stuart-Landau Fit
on NACA 0012 (Re_c = 10^7, M_inf in {0.725, 0.760, 0.775, 0.800}).

Sub-stages (--stage <name> or --stage all):
  1. g1_baseflow   : Export smooth_c1=false vs smooth_c1=true base-flow consistency CSV at M=0.725.
  2. m0725_curve   : Fine-alpha SFD+JFNK base flows & Linearized BDF2 Propagator Arnoldi stability
                     across alpha in [4.30..5.20] deg on 321x65 (both full & frozen Baldwin-Lomax),
                     pinpointing alpha_c, omega_c, d(sigma)/d(alpha)|_c, 2D critical eigenmode,
                     and rationalized certificates for Lean 4 Theorem C.
  3. fine_641      : Mesh-refinement Hopf crossing verification on 641x129 across [4.30..4.60] deg.
  4. multi_mach    : Hopf tracking across Crouch's M=0.760 bridge and Singh's M=0.775, 0.800 anchors.
  5. two_regime    : Direct continuous Jacobian J vs discrete pseudo-time map DM multiplier proof on
                     archived NAL c7.inp mesh comparing (C_wk=1.00, C_kleb=0.52) vs (C_wk=0.25, C_kleb=0.52)
                     across 1L-SG, 2L-V, and archival 32/16/4 3L-V schedules.
  6. stuart_landau : BDF2 physical dual-time URANS limit-cycle sweep near alpha_c at M=0.725 and
                     supercritical Stuart-Landau normal-form scaling fit.

All binary grids, restarts, logs, and scratch run folders remain strictly inside gitignored `build/`.
Compact reproducible summary CSVs and JSON certificates are written to `experiments/hopf_extension/`.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from fractions import Fraction
import json
import math
import os
import shutil
import subprocess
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
RUN_DIR = BUILD_DIR / "hopf_stage2"
NAL_C7 = REPO_ROOT / "paper" / "supplement" / "nal-code" / "cases" / "archive_validation_m080" / "c7.inp"

sys.path.insert(0, str(REPO_ROOT / "grids"))
sys.path.insert(0, str(REPO_ROOT / "experiments" / "phase3_buffet"))

from generate_cgrid import generate_cgrid, write_binary_grid
from run_phase3_sweeps import compute_cycle_locked_stats, extract_surface_shock_and_sep
from run_wp4_urans_and_finegrid import compute_urans_cycle_locked_stats


# Inner dual-time iteration used by `--mode stability` on the 321x65 grids.  The audit of 2026-12-31
# (Issue #2 finding C1, `audit_m0725_inner_convergence.csv`) showed that the original 10 two-level
# V-cycles per physical step leave the propagator eigenvalue 35-40% off in both sigma and omega at
# alpha = 4.80 deg, while 40 four-level W-cycles agree with 60 to 0.3% and with 160 two-level cycles to
# 2%.  The tracked Stage 2 CSVs that predate this change were NOT regenerated with it.
CONVERGED_INNER = dict(prec_cycles=40, mg_levels=4)
# Arnoldi residual below which a Ritz pair is treated as resolved (see `osc_resolved`).
RESOLVED_PROP_RES = 2.0e-2


def make_env(omp_threads: int) -> dict[str, str]:
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(omp_threads)
    return env


def ensure_grid_321() -> Path:
    GRID_DIR.mkdir(parents=True, exist_ok=True)
    p2 = BUILD_DIR / "phase2_grids" / "cgrid_321x65_y5.0e-6_R15_mod_x4_vinokur.x"
    if p2.exists():
        return p2
    gpath = GRID_DIR / "cgrid_321x65_y5.0e-6_R15_mod_x4_vinokur.x"
    if not gpath.exists():
        X, Y, diag = generate_cgrid(
            n_af=96, n_wake=64, n_eta=64, y1=5.0e-6, r_far=15.0,
            te_mode="mod_x4", dist_mode="vinokur", ds_le=0.0015, ds_te=0.0020,
        )
        write_binary_grid(gpath, X, Y, n_wake=64, grid_type="cgrid")
        gpath.with_suffix(".diag.json").write_text(json.dumps(diag, indent=2))
    return gpath


def ensure_grid_641() -> Path:
    GRID_DIR.mkdir(parents=True, exist_ok=True)
    p3 = BUILD_DIR / "phase3_grids" / "cgrid_641x129_y2.5e-6_R15_mod_x4_vinokur.x"
    if p3.exists():
        return p3
    gpath = GRID_DIR / "cgrid_641x129_y2.5e-6_R15_mod_x4_vinokur.x"
    if not gpath.exists():
        X, Y, diag = generate_cgrid(
            n_af=192, n_wake=128, n_eta=128, y1=2.5e-6, r_far=15.0,
            te_mode="mod_x4", dist_mode="vinokur", ds_le=0.00075, ds_te=0.0010,
        )
        write_binary_grid(gpath, X, Y, n_wake=128, grid_type="cgrid")
        gpath.with_suffix(".diag.json").write_text(json.dumps(diag, indent=2))
    return gpath


def ensure_grid_c7() -> Path:
    GRID_DIR.mkdir(parents=True, exist_ok=True)
    g_c7 = GRID_DIR / "c7_nal_321x65.x"
    if not g_c7.exists():
        tok = NAL_C7.read_text().split()
        ni, nk = int(tok[0].rstrip(",")), int(tok[1].rstrip(","))
        vals = np.array(tok[3:], float)
        n = ni * nk
        X = vals[:n].reshape((nk, ni)).T
        Y = vals[n : 2 * n].reshape((nk, ni)).T
        write_binary_grid(g_c7, X, Y, n_wake=32, grid_type="cgrid")
    return g_c7


def run_solver(cmd: list[str], log_path: Path, omp_threads: int) -> None:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with open(log_path, "w") as lf:
        p = subprocess.run(cmd, env=make_env(omp_threads), stdout=lf, stderr=subprocess.STDOUT)
    if p.returncode != 0:
        tail = "\n".join(log_path.read_text(errors="replace").splitlines()[-35:])
        raise RuntimeError(f"Command failed ({' '.join(cmd[:6])}...):\n{tail}")


def converge_baseflow_chain(
    grid: Path,
    chain_dir: Path,
    mach: float,
    alphas: list[float],
    extra_flags: list[str],
    omp_threads: int = 4,
    smooth_c1: bool = True,
    sfd_after_alpha: float = 0.0,
    phys_sfd_steps: int = 300,
    jfnk_iters: int = 8,
    pre_max_cycles: int = 420,
    force: bool = False,
) -> list[Path]:
    """Converge a continuation chain of steady (and SFD+JFNK unstable) equilibria."""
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
        cmd = [
            str(SOLVER),
            "--grid", str(grid),
            "--out_dir", str(adir),
            "--mach", f"{mach:.4f}",
            "--alpha", f"{a:.4f}",
            "--reynolds", "1.0e7",
            "--farfield_vortex", "false",
            "--smooth_c1", "true" if smooth_c1 else "false",
            "--mg_levels", "4",
            "--mg_cycle", "W",
            "--print_every", "200",
        ] + extra_flags

        if prev_sav is None:
            cmd += ["--fmg", "true", "--fmg_cycles", "20"]
        else:
            cmd += ["--restart", str(prev_sav), "--fmg", "false"]

        if use_phys_sfd:
            # First quick pseudo-time SFD warm-up if cold start, else direct 4L-W physical-time SFD + JFNK
            if prev_sav is None:
                warm_dir = chain_dir / f"_warm_a{a:.2f}"
                wcmd = cmd + [
                    "--out_dir", str(warm_dir),
                    "--sfd_chi", "0.03", "--sfd_delta", "80.0",
                    "--max_cycles", "400", "--res_tol", "1e-8",
                ]
                run_solver(wcmd, warm_dir / "run.log", omp_threads)
                prev_sav = warm_dir / "restart.sav"

            sfd_steps_eff = phys_sfd_steps
            # 4L-W viscous-coarse BDF2 physical-time SFD (dt*=0.25, 300 steps -> t*=75, ic=7 + JFNK=8 -> ||F||_L2 ~ 1e-7)
            cmd = [
                str(SOLVER),
                "--grid", str(grid),
                "--out_dir", str(adir),
                "--restart", str(prev_sav),
                "--fmg", "false",
                "--mach", f"{mach:.4f}",
                "--alpha", f"{a:.4f}",
                "--reynolds", "1.0e7",
                "--farfield_vortex", "false",
                "--smooth_c1", "true" if smooth_c1 else "false",
                "--mg_levels", "4",
                "--mg_cycle", "W",
                "--mg_max_rel_change", "0.25",
                "--print_every", "150",
                "--dual_time_dt", "0.25",
                "--physical_steps", str(sfd_steps_eff),
                "--inner_cycles", "7",
                "--inner_res_tol", "1e-3",
                "--sfd_chi", "0.45",
                "--sfd_delta", "8.0",
                "--res_tol", "1e-8",
                "--jfnk_iters", str(jfnk_iters if smooth_c1 else 0),
                "--fgmres_iters", "24",
                "--jfnk_tol", "1e-8",
            ] + extra_flags
        else:
            max_cyc = pre_max_cycles if idx == 0 else max(300, (2 * pre_max_cycles) // 3)
            cmd += [
                "--sfd_chi", "0.03",
                "--sfd_delta", "80.0",
                "--max_cycles", str(max_cyc),
                "--res_tol", "1e-9",
                "--jfnk_iters", "2",
                "--fgmres_iters", "16",
                "--jfnk_tol", "1e-7",
            ]

        run_solver(cmd, adir / "baseflow.log", omp_threads)
        print(f"  [BaseFlow] M={mach:.3f} alpha={a:.2f} ({'PhysSFD+JFNK' if use_phys_sfd else '4LW+SFD+JFNK'}) in {time.time()-t0:.1f}s", flush=True)
        prev_sav = sav
        out_dirs.append(adir)

    return out_dirs


def run_stability_point(
    grid: Path,
    restart_sav: Path,
    out_dir: Path,
    mach: float,
    alpha: float,
    extra_flags: list[str],
    lin_bl_mode: str = "full",
    krylov_dim: int = 18,
    resolvent_dt: float = 0.14,
    resolvent_steps: int = 6,
    prec_cycles: int = 10,
    mg_levels: int = 2,
    omp_threads: int = 2,
    force: bool = False,
) -> dict[str, Any]:
    cert_path = out_dir / "certificate.json"
    spec_path = out_dir / "spectrum.csv"
    if cert_path.exists() and spec_path.exists() and not force:
        return load_stability_summary(out_dir)

    t0 = time.time()
    mg_cyc = "V" if mg_levels <= 2 else "W"
    cmd = [
        str(SOLVER),
        "--grid", str(grid),
        "--restart", str(restart_sav),
        "--out_dir", str(out_dir),
        "--mach", f"{mach:.4f}",
        "--alpha", f"{alpha:.4f}",
        "--reynolds", "1.0e7",
        "--farfield_vortex", "false",
        "--smooth_c1", "true",
        "--lin_bl_mode", lin_bl_mode,
        "--mg_levels", str(mg_levels),
        "--mg_cycle", mg_cyc,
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
        f"  [Stability] M={mach:.3f} a={alpha:.2f} ({lin_bl_mode:6s}): "
        f"osc_sig={res['osc_sigma']:+.5f}, osc_om={res['osc_omega']:.5f} "
        f"(prop={res['osc_prop_sigma']:+.5f}+/-{res['osc_prop_omega']:.5f}i, prop_res={res['osc_prop_res']:.2e}) "
        f"CL={res['base_CL']:.5f} in {time.time()-t0:.1f}s",
        flush=True,
    )
    return res


def load_stability_summary(out_dir: Path) -> dict[str, Any]:
    cert = json.loads((out_dir / "certificate.json").read_text())
    spec_rows = list(csv.DictReader((out_dir / "spectrum.csv").open()))

    # Identify leading physical low-frequency shock-buffet mode (0.06 <= omega <= 1.65, St in [0.01, 0.26])
    phys_osc_candidates = []
    other_phys_sigmas = []
    for r in spec_rows:
        if int(r["is_physical"]) == 1:
            om_rq = float(r["omega"])
            sig_rq = float(r["sigma"])
            om_pr = float(r.get("prop_omega", om_rq))
            sig_pr = float(r.get("prop_sigma", sig_rq))
            pres = float(r.get("prop_res_norm", 0.0))
            res_n = float(r["res_norm"])
            rq_clean = (abs(sig_rq - sig_pr) <= 1.5 and res_n <= 25.0)
            # Reject Nyquist-aliased high-frequency grid/switch modes (omega_rq >> 2*pi/tau aliasing into low prop_omega)
            if abs(sig_pr) > 1.25 or (om_rq > 4.5 and sig_rq > -200.0):
                continue
            om_eff = om_rq if rq_clean else om_pr
            sig_eff = sig_rq if rq_clean else sig_pr
            if 0.06 <= om_eff <= 1.65 and pres <= 0.35 and (rq_clean or float(r.get("dCL_amp", 1.0)) >= 0.10):
                tier = 0 if (rq_clean and res_n <= 4.5) else (1 if pres <= 0.12 else 2)
                phys_osc_candidates.append((tier, -sig_eff, r, rq_clean))
            else:
                if rq_clean:
                    other_phys_sigmas.append(sig_rq)

    phys_osc_candidates.sort(key=lambda t: (t[0], t[1]))
    osc_entry = phys_osc_candidates[0] if phys_osc_candidates else None
    if len(phys_osc_candidates) >= 2:
        other_phys_sigmas.append(-phys_osc_candidates[1][1])

    if osc_entry is not None:
        _, _, osc_mode, rq_clean = osc_entry
        cert["osc_prop_sigma"] = float(osc_mode["prop_sigma"])
        cert["osc_prop_omega"] = float(osc_mode["prop_omega"])
        cert["osc_prop_res"] = float(osc_mode["prop_res_norm"])
        cert["osc_sigma"] = float(osc_mode["sigma"]) if rq_clean else cert["osc_prop_sigma"]
        cert["osc_omega"] = float(osc_mode["omega"]) if rq_clean else cert["osc_prop_omega"]
        cert["osc_res_l2"] = float(osc_mode["res_norm"]) if rq_clean else cert["osc_prop_res"]
        cert["osc_nearfield"] = float(osc_mode["nearfield_frac"])
        cert["osc_dCL_amp"] = float(osc_mode["dCL_amp"])
        cert["osc_placeholder"] = 0
    else:
        any_osc = [
            r for r in spec_rows
            if int(r["is_physical"]) == 1
            and max(float(r["omega"]), float(r.get("prop_omega", 0.0))) >= 0.05
            and abs(float(r.get("prop_sigma", r["sigma"]))) <= 1.25
            and float(r.get("prop_res_norm", 1.0)) <= 0.40
            and float(r.get("dCL_amp", 1.0)) >= 0.10
            and not (float(r["omega"]) > 4.5 and float(r["sigma"]) > -200.0)
        ]
        if any_osc:
            any_osc.sort(key=lambda r: -float(r.get("prop_sigma", r["sigma"])))
            m0 = any_osc[0]
            rq_ok = (abs(float(m0["sigma"]) - float(m0.get("prop_sigma", m0["sigma"]))) <= 1.5 and float(m0["res_norm"]) <= 50.0)
            cert["osc_prop_sigma"] = float(m0["prop_sigma"])
            cert["osc_prop_omega"] = float(m0["prop_omega"])
            cert["osc_prop_res"] = float(m0["prop_res_norm"])
            cert["osc_sigma"] = float(m0["sigma"]) if rq_ok else cert["osc_prop_sigma"]
            cert["osc_omega"] = float(m0["omega"]) if rq_ok else cert["osc_prop_omega"]
            cert["osc_res_l2"] = float(m0["res_norm"]) if rq_ok else cert["osc_prop_res"]
            cert["osc_nearfield"] = float(m0["nearfield_frac"])
            cert["osc_dCL_amp"] = float(m0["dCL_amp"])
            cert["osc_placeholder"] = 0
        else:
            # No Ritz pair passed the filters.  The numeric values below are PLACEHOLDERS, not results
            # (kept numeric because downstream table writers format them); `osc_placeholder = 1` marks
            # them and they must never be interpolated or reported as a growth rate.
            print(f"  WARNING: no oscillatory Ritz pair resolved in {out_dir}; writing placeholder sigma=-0.25, omega=0",
                  flush=True)
            cert["osc_placeholder"] = 1
            cert["osc_sigma"] = -0.25
            cert["osc_omega"] = 0.0
            cert["osc_res_l2"] = float(cert["lead_res_norm_l2"])
            cert["osc_prop_sigma"] = -0.25
            cert["osc_prop_omega"] = 0.0
            cert["osc_prop_res"] = float(cert.get("prop_res_norm", 1.0))
            cert["osc_nearfield"] = float(cert["lead_nearfield_frac"])
            cert["osc_dCL_amp"] = 0.0

    cert["second_phys_sigma"] = max(other_phys_sigmas) if other_phys_sigmas else math.nan
    # A selected pair counts as resolved only if its Arnoldi residual is small.  Unresolved pairs
    # typically sit at sigma ~ -0.2 +/- 0.05 regardless of alpha and are artefacts of the Krylov space.
    cert["osc_resolved"] = int(cert["osc_placeholder"] == 0 and float(cert["osc_prop_res"]) <= RESOLVED_PROP_RES)
    surf = extract_surface_shock_and_sep(out_dir / "surface.csv", float(cert["mach"]))
    cert["xs_sonic"] = surf["xs_sonic"]
    cert["sep_frac"] = surf["sep_frac"]
    return cert


def interpolate_hopf_crossing(points: list[dict[str, Any]], sig_key: str = "osc_sigma", om_key: str = "osc_omega") -> dict[str, float]:
    """Linear & local cubic interpolation of isolated Hopf crossing sigma(alpha_c) = 0."""
    pts = sorted([p for p in points if float(p[om_key]) > 0.05], key=lambda x: float(x["alpha_deg"]))
    for i in range(len(pts) - 1):
        s0, s1 = float(pts[i][sig_key]), float(pts[i + 1][sig_key])
        # Both bracket points must be resolved Ritz pairs (when the flag is available); a sign change
        # between an unresolved pair and a resolved one is not a crossing.  NOTE: the caller is still
        # responsible for the two states lying on the same steady-solution branch (audit finding C4).
        if int(pts[i].get("osc_resolved", 1)) == 0 or int(pts[i + 1].get("osc_resolved", 1)) == 0:
            continue
        if s0 <= 0.0 < s1:
            a0, a1 = float(pts[i]["alpha_deg"]), float(pts[i + 1]["alpha_deg"])
            w0, w1 = float(pts[i][om_key]), float(pts[i + 1][om_key])
            c0, c1 = float(pts[i]["base_CL"]), float(pts[i + 1]["base_CL"])
            t = -s0 / (s1 - s0)
            ac = a0 + t * (a1 - a0)
            wc = w0 + t * (w1 - w0)
            clc = c0 + t * (c1 - c0)
            ds_da = (s1 - s0) / (a1 - a0)
            return {
                "found": 1.0,
                "alpha_c_deg": ac,
                "omega_c": wc,
                "strouhal_c": wc / (2.0 * math.pi),
                "CL_c": clc,
                "dsigma_dalpha_per_deg": ds_da,
                "dsigma_dalpha_per_rad": ds_da * (180.0 / math.pi),
                "bracket_low_deg": a0,
                "bracket_high_deg": a1,
            }
    return {"found": 0.0, "alpha_c_deg": math.nan, "omega_c": math.nan, "strouhal_c": math.nan,
            "CL_c": math.nan, "dsigma_dalpha_per_deg": math.nan, "dsigma_dalpha_per_rad": math.nan,
            "bracket_low_deg": math.nan, "bracket_high_deg": math.nan}


# ---------------------------------------------------------------------------
# Sub-stage 1: Gate G1 Base-Flow C^0 vs C^1 Audit
# ---------------------------------------------------------------------------
def stage_g1_baseflow(force: bool = False) -> None:
    print("\n=== [Stage 2.1] Gate G1 Base-Flow C^0 vs C^1 Consistency Audit ===", flush=True)
    grid = ensure_grid_321()
    alphas = [3.50, 4.50, 4.70, 4.80]
    flags = ["--bl_cwk", "0.25", "--bl_ckleb", "0.30"]

    dirs_c0 = converge_baseflow_chain(
        grid, RUN_DIR / "g1_c0", 0.725, alphas, flags,
        omp_threads=4, smooth_c1=False, sfd_after_alpha=4.75, phys_sfd_steps=450, jfnk_iters=0, force=force,
    )
    dirs_c1 = converge_baseflow_chain(
        grid, RUN_DIR / "g1_c1", 0.725, alphas, flags,
        omp_threads=4, smooth_c1=True, sfd_after_alpha=4.75, phys_sfd_steps=450, jfnk_iters=5, force=force,
    )

    rows = []
    for a, d0, d1 in zip(alphas, dirs_c0, dirs_c1):
        h0 = list(csv.DictReader((d0 / "history.csv").open()))[-1]
        h1 = list(csv.DictReader((d1 / "history.csv").open()))[-1]
        s0 = extract_surface_shock_and_sep(d0 / "surface.csv", 0.725)
        s1 = extract_surface_shock_and_sep(d1 / "surface.csv", 0.725)
        cl0, cl1 = float(h0["CL"]), float(h1["CL"])
        cd0, cd1 = float(h0["CD"]), float(h1["CD"])
        rows.append({
            "mach": "0.725",
            "alpha_deg": f"{a:.2f}",
            "CL_c0": f"{cl0:.6f}",
            "CL_c1": f"{cl1:.6f}",
            "rel_diff_CL_pct": f"{100.0 * (cl1 - cl0) / max(abs(cl0), 1e-12):+.4f}",
            "CD_c0": f"{cd0:.6f}",
            "CD_c1": f"{cd1:.6f}",
            "p524_c0": f"{float(h0['p_x0.524']):.6f}",
            "p524_c1": f"{float(h1['p_x0.524']):.6f}",
            "xs_c0": f"{s0['xs_sonic']:.4f}",
            "xs_c1": f"{s1['xs_sonic']:.4f}",
            "sep_c0": f"{s0['sep_frac']:.4f}",
            "sep_c1": f"{s1['sep_frac']:.4f}",
        })

    out_csv = EXP_DIR / "smooth_c1_baseflow_audit.csv"
    with out_csv.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"  Wrote {out_csv}", flush=True)


# ---------------------------------------------------------------------------
# Sub-stage 2: Primary M = 0.725 Hopf Curve (Gates 1, 2, 3 & Full vs Frozen BL)
# ---------------------------------------------------------------------------
def stage_m0725_curve(force: bool = False) -> None:
    print("\n=== [Stage 2.2] NACA 0012 M=0.725 Fine-Alpha Hopf Eigenvalue Tracking (321x65) ===", flush=True)
    grid = ensure_grid_321()
    alphas = [3.50, 4.30, 4.50, 4.60, 4.70, 4.73, 4.76, 4.80, 4.90, 5.00, 5.20]
    track_alphas = [a for a in alphas if a >= 4.25]
    frozen_alphas = {4.60, 4.70, 4.73, 4.80, 5.00}
    flags = ["--bl_cwk", "0.25", "--bl_ckleb", "0.30"]

    base_dir = RUN_DIR / "m0725_321x65" / "baseflows"
    converge_baseflow_chain(
        grid, base_dir, 0.725, alphas, flags,
        omp_threads=4, smooth_c1=True, sfd_after_alpha=4.71, phys_sfd_steps=720, jfnk_iters=8, force=force,
    )

    jobs = []
    for a in track_alphas:
        sav = base_dir / f"a{a:.2f}" / "restart.sav"
        jobs.append((a, "full", sav, RUN_DIR / "m0725_321x65" / f"stab_full_a{a:.2f}"))
        if round(a, 2) in frozen_alphas:
            jobs.append((a, "frozen", sav, RUN_DIR / "m0725_321x65" / f"stab_frozen_a{a:.2f}"))

    results: list[tuple[float, str, dict[str, Any], Path]] = []
    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = {
            ex.submit(
                run_stability_point, grid, sav, odir, 0.725, a, flags,
                lin_bl_mode=mode, krylov_dim=18, resolvent_dt=0.14, resolvent_steps=6,
                **CONVERGED_INNER, omp_threads=2, force=force,
            ): (a, mode, odir)
            for (a, mode, sav, odir) in jobs
        }
        for fut in as_completed(futs):
            a, mode, odir = futs[fut]
            results.append((a, mode, fut.result(), odir))

    results.sort(key=lambda t: (0 if t[1] == "full" else 1, t[0]))

    rows = []
    full_pts = []
    for a, mode, c, odir in results:
        if mode == "full":
            full_pts.append((c, odir))
        rows.append({
            "mach": "0.725",
            "grid": "321x65",
            "lin_bl_mode": mode,
            "alpha_deg": f"{a:.2f}",
            "base_CL": f"{c['base_CL']:.6f}",
            "base_CD": f"{c['base_CD']:.6f}",
            "base_res_l2_vol": f"{c['base_res_l2_vol']:.4e}",
            "base_res_l2_pure": f"{c['base_res_l2_pure']:.4e}",
            "xs_sonic": f"{c['xs_sonic']:.4f}" if math.isfinite(c["xs_sonic"]) else "",
            "sep_frac": f"{c['sep_frac']:.4f}",
            "lead_sigma": f"{c['lead_sigma']:.6f}",
            "lead_omega": f"{c['lead_omega']:.6f}",
            "osc_sigma": f"{c['osc_sigma']:.6f}",
            "osc_omega": f"{c['osc_omega']:.6f}",
            "osc_strouhal": f"{c['osc_omega'] / (2.0 * math.pi):.5f}",
            "osc_res_l2": f"{c['osc_res_l2']:.4e}",
            "osc_prop_sigma": f"{c['osc_prop_sigma']:.6f}",
            "osc_prop_omega": f"{c['osc_prop_omega']:.6f}",
            "osc_prop_res": f"{c['osc_prop_res']:.4e}",
            "second_phys_sigma": f"{c['second_phys_sigma']:.6f}" if math.isfinite(c["second_phys_sigma"]) else "",
            "nearfield_frac": f"{c['osc_nearfield']:.4f}",
            "dCL_amp": f"{c['osc_dCL_amp']:.4f}",
        })

    out_csv = EXP_DIR / "naca0012_m0725_hopf_curve.csv"
    with out_csv.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    hopf_info = interpolate_hopf_crossing([p[0] for p in full_pts])
    print(f"  [M=0.725 Hopf Crossing] {hopf_info}", flush=True)

    # Copy surface/spectrum/nearfield eigenmode closest to alpha_c and export rationalized certificates for Lean 4
    if full_pts:
        ac_est = hopf_info["alpha_c_deg"] if hopf_info["found"] else 4.74
        best_c, best_dir = min(full_pts, key=lambda t: abs(float(t[0]["alpha_deg"]) - ac_est))
        if (best_dir / "eigenmode_surface.csv").exists():
            shutil.copyfile(best_dir / "eigenmode_surface.csv", EXP_DIR / "naca0012_m0725_eigenmode_surface_critical.csv")
        if (best_dir / "surface.csv").exists():
            shutil.copyfile(best_dir / "surface.csv", EXP_DIR / "naca0012_m0725_base_surface_critical.csv")
        if (best_dir / "spectrum.csv").exists():
            shutil.copyfile(best_dir / "spectrum.csv", EXP_DIR / "naca0012_m0725_spectrum_critical.csv")
        eig_bin = best_dir / "eigenmode_lead.bin"
        if eig_bin.exists():
            raw = eig_bin.read_bytes()
            if raw[:8] == b"SGHEIG01":
                ni_e, nj_e, nf_e = np.frombuffer(raw, dtype=np.int32, count=3, offset=8)
                meta_e = np.frombuffer(raw, dtype=np.float64, count=4, offset=20)
                arr_e = np.frombuffer(raw, dtype=np.float64, offset=52).reshape((nf_e, nj_e, ni_e))
                j_cut = min(int(nj_e), 50)
                np.savez_compressed(
                    EXP_DIR / "naca0012_m0725_eigenmode_nearfield.npz",
                    meta=meta_e,
                    xc=arr_e[0, :j_cut, :].astype(np.float32),
                    yc=arr_e[1, :j_cut, :].astype(np.float32),
                    drho_r=arr_e[2, :j_cut, :].astype(np.float32),
                    du_r=arr_e[3, :j_cut, :].astype(np.float32),
                    dv_r=arr_e[4, :j_cut, :].astype(np.float32),
                    dp_r=arr_e[5, :j_cut, :].astype(np.float32),
                    drho_i=arr_e[6, :j_cut, :].astype(np.float32),
                    du_i=arr_e[7, :j_cut, :].astype(np.float32),
                    dv_i=arr_e[8, :j_cut, :].astype(np.float32),
                    dp_i=arr_e[9, :j_cut, :].astype(np.float32),
                )

        def rat_pair(val: float, max_den: int = 10**9) -> list[int]:
            fr = Fraction(val).limit_denominator(max_den)
            return [int(fr.numerator), int(fr.denominator)]

        cert_bundle = {
            "hopf_crossing": hopf_info,
            "certificates": [
                {
                    "alpha_deg": float(c["alpha_deg"]),
                    "base_CL": float(c["base_CL"]),
                    "base_res_l2_vol": float(c["base_res_l2_vol"]),
                    "osc_sigma": float(c["osc_sigma"]),
                    "osc_omega": float(c["osc_omega"]),
                    "osc_res_l2": float(c["osc_res_l2"]),
                    "osc_prop_sigma": float(c["osc_prop_sigma"]),
                    "osc_prop_omega": float(c["osc_prop_omega"]),
                    "osc_prop_res": float(c["osc_prop_res"]),
                    "rat_osc_sigma": rat_pair(float(c["osc_sigma"])),
                    "rat_osc_omega": rat_pair(float(c["osc_omega"])),
                    "rat_osc_prop_res": rat_pair(float(c["osc_prop_res"])),
                    "rat_osc_res_l2": rat_pair(float(c["osc_res_l2"])),
                }
                for c, _ in full_pts
            ],
        }
        (EXP_DIR / "naca0012_m0725_certificates.json").write_text(json.dumps(cert_bundle, indent=2))


# ---------------------------------------------------------------------------
# Sub-stage 3: 641 x 129 Fine-Grid Hopf Bracket Verification (Gate 3)
# ---------------------------------------------------------------------------
def stage_fine_641(force: bool = False, only_baseflows: bool = False) -> None:
    print("\n=== [Stage 2.3] NACA 0012 M=0.725 2x-Refined 641x129 Hopf Crossing Check ===", flush=True)
    grid = ensure_grid_641()
    alphas = [3.50, 4.00, 4.30, 4.40, 4.50, 4.60]
    track_alphas = [4.30, 4.40, 4.50, 4.60]
    flags_3lv = [
        "--bl_cwk", "0.25",
        "--bl_ckleb", "0.30",
        "--bl_peak_interp", "true",
        "--mg_levels", "3",
        "--mg_cycle", "V",
        "--mg_coarse_viscous", "false",
        "--mg_coarse_cfl", "3.0",
        "--mg_prolong_relax", "0.70",
        "--mg_max_rel_change", "0.25",
    ]

    base_dir = RUN_DIR / "m0725_641x129" / "baseflows"
    base_dir.mkdir(parents=True, exist_ok=True)
    prev_sav: Path | None = None
    for idx, a in enumerate(alphas):
        adir = base_dir / f"a{a:.2f}"
        sav = adir / "restart.sav"
        if sav.exists() and (adir / "surface.csv").exists() and not force:
            prev_sav = sav
            continue
        t0 = time.time()
        max_cyc = 1800 if a <= 4.05 else 1500
        sfd_chi = "0.03" if a <= 4.35 else "0.08"
        sfd_del = "60.0" if a <= 4.35 else "28.0"
        jfnk_it = "2" if a <= 4.05 else "4"
        cmd = [
            str(SOLVER),
            "--grid", str(grid),
            "--out_dir", str(adir),
            "--mach", "0.7250",
            "--alpha", f"{a:.4f}",
            "--reynolds", "1.0e7",
            "--farfield_vortex", "false",
            "--smooth_c1", "true",
            "--print_every", "400",
            "--sfd_chi", sfd_chi,
            "--sfd_delta", sfd_del,
            "--max_cycles", str(max_cyc),
            "--res_tol", "1e-9",
            "--jfnk_iters", jfnk_it,
            "--fgmres_iters", "22",
            "--jfnk_tol", "1e-7",
        ] + flags_3lv
        if prev_sav is None:
            cmd += ["--fmg", "true", "--fmg_cycles", "20"]
        else:
            cmd += ["--restart", str(prev_sav), "--fmg", "false"]
        run_solver(cmd, adir / "baseflow.log", omp_threads=4)
        hlast = list(csv.DictReader((adir / "history.csv").open()))[-1]
        print(f"  [641x129 BaseFlow] alpha={a:.2f} CL={float(hlast['CL']):.6f} in {time.time()-t0:.1f}s", flush=True)
        prev_sav = sav

    if only_baseflows:
        return

    stab_flags = [
        "--bl_cwk", "0.25",
        "--bl_ckleb", "0.30",
        "--bl_peak_interp", "true",
        "--mg_levels", "3",
        "--mg_cycle", "V",
        "--mg_coarse_viscous", "false",
        "--mg_coarse_cfl", "3.0",
        "--mg_prolong_relax", "0.70",
    ]
    rows = []
    pts = []
    for a in track_alphas:
        sav = base_dir / f"a{a:.2f}" / "restart.sav"
        odir = RUN_DIR / "m0725_641x129" / f"stab_a{a:.2f}"
        c = run_stability_point(
            grid, sav, odir, 0.725, a, stab_flags,
            lin_bl_mode="full", krylov_dim=16, resolvent_dt=0.14, resolvent_steps=6,
            # NOTE (audit C1/C7): 11 three-level cycles per step is not inner-converged and the 641x129 base
            # flows reach only ||F|| ~ 2e-3..4e-3; the tracked fine-grid eigenvalues are provisional.
            prec_cycles=11, mg_levels=3, omp_threads=4, force=force,
        )
        pts.append(c)
        rows.append({
            "mach": "0.725",
            "grid": "641x129",
            "alpha_deg": f"{a:.2f}",
            "base_CL": f"{c['base_CL']:.6f}",
            "base_CD": f"{c['base_CD']:.6f}",
            "base_res_l2_vol": f"{c['base_res_l2_vol']:.4e}",
            "xs_sonic": f"{c['xs_sonic']:.4f}" if math.isfinite(c["xs_sonic"]) else "",
            "sep_frac": f"{c['sep_frac']:.4f}",
            "osc_sigma": f"{c['osc_sigma']:.6f}",
            "osc_omega": f"{c['osc_omega']:.6f}",
            "osc_strouhal": f"{c['osc_omega'] / (2.0 * math.pi):.5f}",
            "osc_res_l2": f"{c['osc_res_l2']:.4e}",
            "osc_prop_sigma": f"{c['osc_prop_sigma']:.6f}",
            "osc_prop_omega": f"{c['osc_prop_omega']:.6f}",
            "osc_prop_res": f"{c['osc_prop_res']:.4e}",
            "nearfield_frac": f"{c['osc_nearfield']:.4f}",
        })

    out_csv = EXP_DIR / "naca0012_641x129_hopf_bracket.csv"
    with out_csv.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"  [641x129 Crossing] {interpolate_hopf_crossing(pts)}", flush=True)


# ---------------------------------------------------------------------------
# Sub-stage 4: Multi-Mach Hopf Anchors (M = 0.760 Crouch Bridge, 0.775, 0.800)
# ---------------------------------------------------------------------------
def stage_multi_mach(force: bool = False, only_mach: float | None = None) -> None:
    print("\n=== [Stage 2.4] NACA 0012 Multi-Mach Hopf Anchors (M=0.760, 0.775, 0.800) ===", flush=True)
    grid = ensure_grid_321()
    flags = ["--bl_cwk", "0.25", "--bl_ckleb", "0.30"]

    campaigns = [
        (0.760, [2.50, 3.00, 3.30, 3.50, 3.65, 3.75, 3.85, 3.92, 4.05, 4.20],
                [3.00, 3.30, 3.50, 3.65, 3.75, 3.85, 3.92, 4.05, 4.20], 3.70),
        (0.775, [2.50, 2.90, 3.00, 3.08, 3.16, 3.26],
                [2.50, 2.90, 3.00, 3.08, 3.16, 3.26], 3.03),
        (0.800, [1.40, 1.90, 2.10, 2.20, 2.30, 2.40, 2.50, 2.62, 2.75, 2.85],
                [1.40, 1.90, 2.10, 2.20, 2.30, 2.40, 2.50, 2.62, 2.75, 2.85], 2.25),
    ]

    stab_jobs = []
    for mach, all_a, track_a, sfd_a in campaigns:
        if only_mach is not None and abs(mach - only_mach) > 1e-4:
            continue
        bdir = RUN_DIR / f"M{round(mach*1000):04d}_321x65" / "baseflows"
        converge_baseflow_chain(
            grid, bdir, mach, all_a, flags,
            omp_threads=4, smooth_c1=True, sfd_after_alpha=sfd_a, phys_sfd_steps=300, jfnk_iters=8, force=force,
        )
        for a in track_a:
            sav = bdir / f"a{a:.2f}" / "restart.sav"
            odir = RUN_DIR / f"M{round(mach*1000):04d}_321x65" / f"stab_a{a:.2f}"
            stab_jobs.append((mach, a, sav, odir))

    collected: list[tuple[float, float, dict[str, Any]]] = []
    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = {
            ex.submit(
                run_stability_point, grid, sav, odir, mach, a, flags,
                lin_bl_mode="full", krylov_dim=18, resolvent_dt=0.14, resolvent_steps=6,
                **CONVERGED_INNER, omp_threads=2, force=force,
            ): (mach, a)
            for (mach, a, sav, odir) in stab_jobs
        }
        for fut in as_completed(futs):
            mach, a = futs[fut]
            collected.append((mach, a, fut.result()))

    if only_mach is not None:
        return

    collected.sort(key=lambda t: (t[0], t[1]))
    rows = []
    for mach, a, c in collected:
        rows.append({
            "mach": f"{mach:.3f}",
            "grid": "321x65",
            "alpha_deg": f"{a:.2f}",
            "base_CL": f"{c['base_CL']:.6f}",
            "base_CD": f"{c['base_CD']:.6f}",
            "base_res_l2_vol": f"{c['base_res_l2_vol']:.4e}",
            "xs_sonic": f"{c['xs_sonic']:.4f}" if math.isfinite(c["xs_sonic"]) else "",
            "sep_frac": f"{c['sep_frac']:.4f}",
            "osc_sigma": f"{c['osc_sigma']:.6f}",
            "osc_omega": f"{c['osc_omega']:.6f}",
            "osc_strouhal": f"{c['osc_omega'] / (2.0 * math.pi):.5f}",
            "osc_res_l2": f"{c['osc_res_l2']:.4e}",
            "osc_prop_sigma": f"{c['osc_prop_sigma']:.6f}",
            "osc_prop_omega": f"{c['osc_prop_omega']:.6f}",
            "osc_prop_res": f"{c['osc_prop_res']:.4e}",
            "nearfield_frac": f"{c['osc_nearfield']:.4f}",
        })

    out_csv = EXP_DIR / "naca0012_multi_mach_anchors.csv"
    with out_csv.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    for mach, _, _, _ in campaigns:
        mpts = [c for (m, _, c) in collected if abs(m - mach) < 1e-4]
        print(f"  [M={mach:.3f} Crossing] {interpolate_hopf_crossing(mpts)}", flush=True)


# ---------------------------------------------------------------------------
# Sub-stage 5: Gate 4 Two-Regime Spectral Proof on Archived c7.inp Mesh
# ---------------------------------------------------------------------------
def run_dm_point(
    grid: Path,
    restart_sav: Path,
    out_dir: Path,
    mach: float,
    alpha: float,
    extra_flags: list[str],
    schedule_flags: list[str],
    krylov_dim: int = 16,
    omp_threads: int = 2,
    force: bool = False,
) -> float:
    dm_csv = out_dir / "dm_multipliers.csv"
    if not dm_csv.exists() or force:
        cmd = [
            str(SOLVER),
            "--grid", str(grid),
            "--restart", str(restart_sav),
            "--out_dir", str(out_dir),
            "--mach", f"{mach:.4f}",
            "--alpha", f"{alpha:.4f}",
            "--reynolds", "1.0e7",
            "--farfield_vortex", "false",
            "--smooth_c1", "true",
            "--fmg", "false",
            "--max_cycles", "0",
            "--mode", "dm_multipliers",
            "--krylov_dim", str(krylov_dim),
        ] + extra_flags + schedule_flags
        run_solver(cmd, out_dir / "dm.log", omp_threads)
    drows = list(csv.DictReader(dm_csv.open()))
    return float(drows[0]["abs_mu"]) if drows else math.nan


def stage_two_regime(force: bool = False, only_regime: str | None = None) -> None:
    print("\n=== [Stage 2.5] Gate 4 Two-Regime Spectral Proof on Archived NAL c7.inp Mesh ===", flush=True)
    g_c7 = ensure_grid_c7()

    regimes = [
        ("cwk100_ck052_archival", ["--bl_cwk", "1.00", "--bl_ckleb", "0.52"],
         [3.50, 4.50, 4.80, 5.00, 5.20, 5.40], [4.50, 4.80, 5.00, 5.20, 5.40], 5.60),
        ("cwk025_ck052_physical", ["--bl_cwk", "0.25", "--bl_ckleb", "0.52"],
         [3.50, 4.30, 4.45, 4.55, 4.68, 4.80], [4.30, 4.45, 4.55, 4.68, 4.80], 4.42),
    ]

    dm_schedules = [
        ("1L_SG", ["--mg_levels", "1"]),
        ("2L_V",  ["--mg_levels", "2", "--mg_cycle", "V", "--mg_coarse_cfl", "3.5", "--mg_prolong_relax", "0.75"]),
        ("3L_V_32_16_4", ["--mg_levels", "3", "--mg_cycle", "custom", "--mg_custom_sweeps", "4,16,32"]),
    ]

    rows = []
    for rname, rflags, all_a, track_a, sfd_a in regimes:
        if only_regime is not None and rname != only_regime:
            continue
        bdir = RUN_DIR / "two_regime_c7" / rname / "baseflows"
        converge_baseflow_chain(
            g_c7, bdir, 0.725, all_a, rflags,
            omp_threads=4, smooth_c1=True, sfd_after_alpha=sfd_a, phys_sfd_steps=300, jfnk_iters=8, force=force,
        )
        rpts = []
        for a in track_a:
            sav = bdir / f"a{a:.2f}" / "restart.sav"
            sdir = RUN_DIR / "two_regime_c7" / rname / f"stab_a{a:.2f}"
            c = run_stability_point(
                g_c7, sav, sdir, 0.725, a, rflags,
                lin_bl_mode="full", krylov_dim=18, resolvent_dt=0.14, resolvent_steps=6,
                **CONVERGED_INNER, omp_threads=4, force=force,
            )
            rpts.append(c)

            dm_vals = {}
            for sname, sflags in dm_schedules:
                ddir = RUN_DIR / "two_regime_c7" / rname / f"dm_{sname}_a{a:.2f}"
                dm_vals[sname] = run_dm_point(
                    g_c7, sav, ddir, 0.725, a, rflags, sflags,
                    krylov_dim=16, omp_threads=4, force=force,
                )
            print(
                f"  [TwoRegime {rname}] a={a:.2f}: J_sigma={c['osc_sigma']:+.5f}, J_omega={c['osc_omega']:.4f} | "
                f"|mu|(1L)={dm_vals['1L_SG']:.4f}, |mu|(2LV)={dm_vals['2L_V']:.4f}, |mu|(3LV_32/16/4)={dm_vals['3L_V_32_16_4']:.4f}",
                flush=True,
            )

            rows.append({
                "regime": rname,
                "grid": "c7_nal_321x65",
                "mach": "0.725",
                "bl_cwk": rflags[1],
                "bl_ckleb": rflags[3],
                "alpha_deg": f"{a:.2f}",
                "base_CL": f"{c['base_CL']:.6f}",
                "base_CD": f"{c['base_CD']:.6f}",
                "base_res_l2_vol": f"{c['base_res_l2_vol']:.4e}",
                "xs_sonic": f"{c['xs_sonic']:.4f}" if math.isfinite(c["xs_sonic"]) else "",
                "sep_frac": f"{c['sep_frac']:.4f}",
                "phys_sigma": f"{c['osc_sigma']:.6f}",
                "phys_omega": f"{c['osc_omega']:.6f}",
                "phys_prop_sigma": f"{c['osc_prop_sigma']:.6f}",
                "phys_prop_omega": f"{c['osc_prop_omega']:.6f}",
                "phys_prop_res": f"{c['osc_prop_res']:.4e}",
                "abs_mu_1L_SG": f"{dm_vals['1L_SG']:.6f}",
                "abs_mu_2L_V": f"{dm_vals['2L_V']:.6f}",
                "abs_mu_3L_V_32_16_4": f"{dm_vals['3L_V_32_16_4']:.6f}",
            })
        print(f"  [{rname} Crossing] {interpolate_hopf_crossing(rpts)}", flush=True)

    out_csv = EXP_DIR / "two_regime_c7_hopf_vs_dm.csv"
    with out_csv.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"  Wrote {out_csv}", flush=True)


# ---------------------------------------------------------------------------
# Sub-stage 6: Gate 5 Supercritical Stuart-Landau URANS Limit-Cycle Fit
# ---------------------------------------------------------------------------
def stage_stuart_landau(force: bool = False) -> None:
    print("\n=== [Stage 2.6] Gate 5 Supercritical Stuart-Landau BDF2 URANS Fit at M=0.725 ===", flush=True)
    grid = ensure_grid_321()
    base_dir = RUN_DIR / "m0725_321x65" / "baseflows"
    if not (base_dir / "a4.70" / "restart.sav").exists():
        converge_baseflow_chain(
            grid, base_dir, 0.725, [3.50, 4.50, 4.70, 4.74, 4.76, 4.80, 4.90, 5.00],
            ["--bl_cwk", "0.25", "--bl_ckleb", "0.30"],
            omp_threads=4, smooth_c1=True, sfd_after_alpha=4.71, phys_sfd_steps=500, jfnk_iters=5,
        )

    urans_alphas = [4.70, 4.76, 4.80, 4.84, 4.88, 4.94]
    seed_sav = base_dir / "a4.70" / "restart.sav"

    def run_one_urans(a: float) -> dict[str, Any]:
        udir = RUN_DIR / "stuart_landau_urans" / f"a{a:.2f}"
        ph_csv = udir / "phys_history.csv"
        dt_star = 0.10
        n_steps = 1000  # t* = 100.0 (~4.8 physical buffet periods)
        if not ph_csv.exists() or force:
            t0 = time.time()
            cmd = [
                str(SOLVER),
                "--grid", str(grid),
                "--restart", str(seed_sav),
                "--out_dir", str(udir),
                "--mach", "0.725",
                "--alpha", f"{a:.4f}",
                "--reynolds", "1.0e7",
                "--farfield_vortex", "false",
                "--smooth_c1", "true",
                "--bl_cwk", "0.25",
                "--bl_ckleb", "0.30",
                "--mg_levels", "2",
                "--mg_cycle", "V",
                "--mg_coarse_cfl", "3.5",
                "--mg_prolong_relax", "0.75",
                "--mg_max_rel_change", "0.25",
                "--fmg", "false",
                "--dual_time_dt", f"{dt_star:.4f}",
                "--physical_steps", str(n_steps),
                "--inner_cycles", "16",
                "--inner_res_tol", "2e-4",
                "--print_every", "250",
            ]
            run_solver(cmd, udir / "urans.log", omp_threads=2)
            print(f"  [URANS] alpha={a:.2f} finished in {time.time()-t0:.1f}s", flush=True)

        data = np.loadtxt(ph_csv, delimiter=",", skiprows=1)
        t_arr = data[:, 1]
        cl_arr = data[:, 8]
        cd_arr = data[:, 9]
        p5_arr = data[:, 13] if data.shape[1] > 13 else np.zeros_like(cl_arr)
        p6_arr = data[:, 14] if data.shape[1] > 14 else np.zeros_like(cl_arr)
        p7_arr = data[:, 15] if data.shape[1] > 15 else np.zeros_like(cl_arr)

        stats = compute_urans_cycle_locked_stats(t_arr, cl_arr, cd_arr, p5_arr, p6_arr, p7_arr)
        T_star = float(stats["T_star"])
        omega_lc = float(stats["f_bar_tp2485"])
        dcl_ptp = float(stats["dCL_ptp"])
        dcl_amp = 0.5 * dcl_ptp
        return {
            "mach": "0.725",
            "alpha_deg": a,
            "t_star_end": float(t_arr[-1]),
            "CL_mean": float(stats["CL_mean"]),
            "CD_mean": float(stats["CD_mean"]),
            "dCL_ptp": dcl_ptp,
            "dCL_half_amp": dcl_amp,
            "dCL_half_amp_sq": dcl_amp * dcl_amp,
            "T_star": T_star,
            "omega_lc": omega_lc,
            "strouhal_lc": float(stats["strouhal_fc_U"]),
            "n_periods_win": int(stats["n_periods_win"]),
            "status": "limit_cycle" if (dcl_ptp >= 5.0e-3 and stats["n_periods_win"] >= 1) else "damped",
            "_ts": list(zip(t_arr[::2], cl_arr[::2], cd_arr[::2])),
        }

    u_res = []
    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = {ex.submit(run_one_urans, a): a for a in urans_alphas}
        for fut in as_completed(futs):
            u_res.append(fut.result())
    u_res.sort(key=lambda r: r["alpha_deg"])

    # Fit Stuart-Landau linear law |dCL_half_amp|^2 = A_SL * (alpha - alpha_c_SL) on post-onset points near onset
    lc_pts = [r for r in u_res if r["status"] == "limit_cycle" and r["alpha_deg"] <= 4.95]
    fit_info: dict[str, Any] = {}
    if len(lc_pts) >= 2:
        x_a = np.array([r["alpha_deg"] for r in lc_pts])
        y_r2 = np.array([r["dCL_half_amp_sq"] for r in lc_pts])
        y_om = np.array([r["omega_lc"] for r in lc_pts])

        slope_r2, intercept_r2 = np.polyfit(x_a, y_r2, 1)
        ac_sl = -intercept_r2 / slope_r2 if abs(slope_r2) > 1e-15 else math.nan
        y_pred = slope_r2 * x_a + intercept_r2
        ss_res = float(np.sum((y_r2 - y_pred) ** 2))
        ss_tot = float(np.sum((y_r2 - np.mean(y_r2)) ** 2))
        r2_cod = 1.0 - ss_res / max(ss_tot, 1e-30)

        slope_om, intercept_om = np.polyfit(x_a, y_om, 1)
        om_c_sl = float(slope_om * ac_sl + intercept_om) if math.isfinite(ac_sl) else math.nan

        fit_info = {
            "n_fit_points": len(lc_pts),
            "alpha_c_SL_deg": float(ac_sl),
            "amplitude_sq_slope_per_deg": float(slope_r2),
            "amplitude_R2": float(r2_cod),
            "omega_c_extrapolated": om_c_sl,
            "domega_dalpha_per_deg": float(slope_om),
            "bifurcation_class": "supercritical_hopf" if slope_r2 > 0.0 else "subcritical_or_indeterminate",
        }
        print(f"  [Stuart-Landau Fit] {fit_info}", flush=True)

    out_csv = EXP_DIR / "stuart_landau_urans_m0725.csv"
    with out_csv.open("w", newline="") as f:
        fieldnames = [
            "mach", "alpha_deg", "t_star_end", "CL_mean", "CD_mean",
            "dCL_ptp", "dCL_half_amp", "dCL_half_amp_sq", "T_star",
            "omega_lc", "strouhal_lc", "n_periods_win", "status",
        ]
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in u_res:
            w.writerow({
                "mach": r["mach"],
                "alpha_deg": f"{r['alpha_deg']:.2f}",
                "t_star_end": f"{r['t_star_end']:.2f}",
                "CL_mean": f"{r['CL_mean']:.6f}",
                "CD_mean": f"{r['CD_mean']:.6f}",
                "dCL_ptp": f"{r['dCL_ptp']:.6e}",
                "dCL_half_amp": f"{r['dCL_half_amp']:.6e}",
                "dCL_half_amp_sq": f"{r['dCL_half_amp_sq']:.6e}",
                "T_star": f"{r['T_star']:.4f}",
                "omega_lc": f"{r['omega_lc']:.6f}",
                "strouhal_lc": f"{r['strouhal_lc']:.5f}",
                "n_periods_win": r["n_periods_win"],
                "status": r["status"],
            })

    ts_csv = EXP_DIR / "stuart_landau_urans_timeseries_m0725.csv"
    with ts_csv.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["alpha_deg", "t_star", "CL", "CD"])
        for r in u_res:
            for t_v, cl_v, cd_v in r["_ts"]:
                w.writerow([f"{r['alpha_deg']:.2f}", f"{t_v:.4f}", f"{cl_v:.6f}", f"{cd_v:.6f}"])

    (EXP_DIR / "stuart_landau_fit_m0725.json").write_text(json.dumps(fit_info, indent=2))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--stage",
        default="all",
        choices=["all", "g1_baseflow", "m0725_curve", "fine_641", "multi_mach", "two_regime", "stuart_landau"],
    )
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    EXP_DIR.mkdir(parents=True, exist_ok=True)
    if args.stage in ("all", "g1_baseflow"):
        stage_g1_baseflow(args.force)
    if args.stage in ("all", "m0725_curve"):
        stage_m0725_curve(args.force)
    if args.stage in ("all", "fine_641"):
        stage_fine_641(args.force)
    if args.stage in ("all", "multi_mach"):
        stage_multi_mach(args.force)
    if args.stage in ("all", "two_regime"):
        stage_two_regime(args.force)
    if args.stage in ("all", "stuart_landau"):
        stage_stuart_landau(args.force)


if __name__ == "__main__":
    main()
