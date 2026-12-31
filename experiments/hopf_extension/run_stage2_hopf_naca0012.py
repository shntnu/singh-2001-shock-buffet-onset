#!/usr/bin/env python3
"""Stage 2 Campaign Runner: Direct Hopf Eigenvalue Tracking, Per-Branch Continuation,
Smooth-Width & 641x129 Sensitivity, Two-Regime Proof, and Equilibrium-Seeded URANS
on NACA 0012 (Re_c = 10^7, M_inf in {0.725, 0.760, 0.775, 0.800}).

Post-audit discipline (following independent audit CLAUDE-39175c0a, commit c47ba13):
  1. Every `--mode stability` call uses `CONVERGED_INNER` (`mg_levels=4, prec_cycles=40`,
     4-level W-cycle x 40 per physical step; fallback `2L-V x 80` if `4L-W` exhibits an
     inner-iteration pseudo-time instability).
  2. Strict mode-acceptance gate (`RESOLVED_PROP_RES = 5.0e-2` AND exact-J Rayleigh quotient
     within `RESOLVED_RQ_REL_TOL = 0.10`, plus `base_res_l2_vol <= 1.0e-5`).
  3. Zero `sigma = -0.25` placeholders anywhere: unresolved states have empty eigenvalue
     cells in CSV outputs and `resolved = 0`.
  4. Both propagator (`prop_sigma, prop_omega, prop_res`) and continuous-Jacobian
     (`rq_sigma, rq_omega, rq_res_J`) quantities, plus any resolved real (`omega = 0`) mode,
     are reported explicitly.
  5. Crossings are interpolated ONLY when both bracket endpoints are resolved AND verified
     to lie on the same continuous steady-solution branch.

All binary grids, restarts, logs, and scratch run folders remain strictly inside gitignored `build/`.
Compact reproducible summary CSVs and JSON certificates are written to `experiments/hopf_extension/`.
"""

from __future__ import annotations

import argparse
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


# Converged inner dual-time iteration used by `--mode stability` (`audit_m0725_inner_convergence.csv`).
CONVERGED_INNER = dict(prec_cycles=40, mg_levels=4)
# Strict post-audit acceptance gates matching `run_audit_m0725_branches.py`:
RESOLVED_PROP_RES = 5.0e-2
RESOLVED_RQ_REL_TOL = 0.10
BASE_RES_TOL = 1.0e-5


def make_env(omp_threads: int) -> dict[str, str]:
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(omp_threads)
    return env


def ensure_grid_321() -> Path:
    GRID_DIR.mkdir(parents=True, exist_ok=True)
    for cand in (
        BUILD_DIR / "phase2_grids" / "cgrid_321x65_y5.0e-6_R15_mod_x4_vinokur.x",
        BUILD_DIR / "phase3_grids" / "cgrid_321x65_y5.0e-6_R15_mod_x4_vinokur.x",
    ):
        if cand.exists():
            return cand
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


def read_cached_base_res(adir: Path) -> float | None:
    """Return ||F(W*)||_L2 from jfnk_history.csv if present, else None."""
    jh = adir / "jfnk_history.csv"
    if jh.exists():
        rows = list(csv.DictReader(jh.open()))
        if rows:
            try:
                return float(rows[-1]["res_l2_vol"])
            except (KeyError, ValueError):
                return None
    return None


def read_base_cl(adir: Path) -> float:
    """Return polished steady CL from jfnk_history.csv (preferred) or history.csv."""
    jh = adir / "jfnk_history.csv"
    if jh.exists():
        rows = list(csv.DictReader(jh.open()))
        if rows and "CL" in rows[-1]:
            return float(rows[-1]["CL"])
    hh = adir / "history.csv"
    if hh.exists():
        rows = list(csv.DictReader(hh.open()))
        if rows and "CL" in rows[-1]:
            return float(rows[-1]["CL"])
    raise RuntimeError(f"No CL found in {adir}")


def polish_baseflow_if_needed(
    grid: Path,
    adir: Path,
    mach: float,
    alpha: float,
    extra_flags: list[str],
    reynolds: float = 1.0e7,
    omp_threads: int = 4,
    smooth_c1: bool = True,
    smooth_c1_width: float = 1.0,
    sfd_chi: float = 0.45,
    sfd_delta: float = 8.0,
    phys_sfd_steps: int = 320,
    jfnk_iters: int = 8,
    mg_levels: int = 4,
    target_res: float = 5.0e-6,
) -> float:
    """Ensure `adir / restart.sav` satisfies ||F(W*)||_L2 <= target_res via JFNK / physical-time SFD."""
    sav = adir / "restart.sav"
    if not sav.exists():
        raise FileNotFoundError(f"Missing restart.sav in {adir}")
    if not smooth_c1:
        return 0.0

    cur_res = read_cached_base_res(adir)
    if cur_res is not None and cur_res <= target_res:
        return cur_res

    width_flags = [] if smooth_c1_width == 1.0 else ["--smooth_c1_width", f"{smooth_c1_width:.6g}"]
    # Quick in-place JFNK probe/polish (exits in 0.02s if already <= 1e-6; uses --prec_cycles 3 for fast FGMRES)
    probe_dir = adir / "_polish_jfnk"
    jcmd = [
        str(SOLVER),
        "--grid", str(grid),
        "--restart", str(sav),
        "--out_dir", str(probe_dir),
        "--mach", f"{mach:.4f}",
        "--alpha", f"{alpha:.4f}",
        "--reynolds", f"{reynolds:.6e}",
        "--farfield_vortex", "false",
        "--smooth_c1", "true",
        "--mg_levels", str(mg_levels),
        "--mg_cycle", "W",
        "--fmg", "false",
        "--max_cycles", "0",
        "--prec_cycles", "3",
        "--jfnk_iters", str(jfnk_iters),
        "--fgmres_iters", "20",
        "--jfnk_tol", "1e-6",
    ] + width_flags + extra_flags
    run_solver(jcmd, probe_dir / "jfnk.log", omp_threads)
    res1 = read_cached_base_res(probe_dir)
    if res1 is not None and res1 <= target_res:
        shutil.copyfile(probe_dir / "restart.sav", sav)
        shutil.copyfile(probe_dir / "surface.csv", adir / "surface.csv")
        shutil.copyfile(probe_dir / "jfnk_history.csv", adir / "jfnk_history.csv")
        return res1

    # Physical-time BDF2 SFD + JFNK polish
    sfd_dir = adir / "_polish_sfd"
    seed = (probe_dir / "restart.sav") if (res1 is not None and (cur_res is None or res1 < cur_res)) else sav
    scmd = [
        str(SOLVER),
        "--grid", str(grid),
        "--restart", str(seed),
        "--out_dir", str(sfd_dir),
        "--fmg", "false",
        "--mach", f"{mach:.4f}",
        "--alpha", f"{alpha:.4f}",
        "--reynolds", f"{reynolds:.6e}",
        "--farfield_vortex", "false",
        "--smooth_c1", "true",
        "--mg_levels", str(mg_levels),
        "--mg_cycle", "W",
        "--mg_max_rel_change", "0.25",
        "--print_every", "200",
        "--dual_time_dt", "0.25",
        "--physical_steps", str(phys_sfd_steps),
        "--inner_cycles", "6",
        "--inner_res_tol", "1e-3",
        "--sfd_chi", f"{sfd_chi:.4f}",
        "--sfd_delta", f"{sfd_delta:.4f}",
        "--res_tol", "1e-9",
        "--prec_cycles", "3",
        "--jfnk_iters", str(jfnk_iters),
        "--fgmres_iters", "20",
        "--jfnk_tol", "1e-6",
    ] + width_flags + extra_flags
    t0 = time.time()
    run_solver(scmd, sfd_dir / "sfd_polish.log", omp_threads)
    res2 = read_cached_base_res(sfd_dir)
    if res2 is not None and (cur_res is None or res2 <= cur_res):
        shutil.copyfile(sfd_dir / "restart.sav", sav)
        shutil.copyfile(sfd_dir / "surface.csv", adir / "surface.csv")
        if (sfd_dir / "history.csv").exists() and len((sfd_dir / "history.csv").read_text().splitlines()) >= 2:
            shutil.copyfile(sfd_dir / "history.csv", adir / "history.csv")
        shutil.copyfile(sfd_dir / "jfnk_history.csv", adir / "jfnk_history.csv")
        print(f"  [Polish] M={mach:.3f} a={alpha:.2f}: ||F||_L2 -> {res2:.3e} in {time.time()-t0:.1f}s", flush=True)
        return res2
    return cur_res if cur_res is not None else float("nan")


def converge_baseflow_chain(
    grid: Path,
    chain_dir: Path,
    mach: float,
    alphas: list[float],
    extra_flags: list[str],
    omp_threads: int = 4,
    smooth_c1: bool = True,
    smooth_c1_width: float = 1.0,
    sfd_after_alpha: float = 0.0,
    phys_sfd_steps: int = 340,
    jfnk_iters: int = 8,
    pre_max_cycles: int = 420,
    reynolds: float = 1.0e7,
    mg_levels: int = 4,
    seed_restart: Path | None = None,
    sfd_chi: float = 0.45,
    sfd_delta: float = 8.0,
    force: bool = False,
) -> list[Path]:
    """Converge a continuation chain of steady (and SFD+JFNK unstable) equilibria."""
    chain_dir.mkdir(parents=True, exist_ok=True)
    out_dirs: list[Path] = []
    prev_sav: Path | None = seed_restart
    width_flags = [] if smooth_c1_width == 1.0 else ["--smooth_c1_width", f"{smooth_c1_width:.6g}"]

    for idx, a in enumerate(alphas):
        adir = chain_dir / f"a{a:.2f}"
        sav = adir / "restart.sav"
        if sav.exists() and (adir / "surface.csv").exists() and not force:
            if smooth_c1:
                polish_baseflow_if_needed(
                    grid, adir, mach, a, extra_flags,
                    reynolds=reynolds, omp_threads=omp_threads, smooth_c1=True,
                    smooth_c1_width=smooth_c1_width, sfd_chi=sfd_chi, sfd_delta=sfd_delta,
                    phys_sfd_steps=phys_sfd_steps, jfnk_iters=jfnk_iters, mg_levels=mg_levels,
                )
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
            "--reynolds", f"{reynolds:.6e}",
            "--farfield_vortex", "false",
            "--smooth_c1", "true" if smooth_c1 else "false",
            "--mg_levels", str(mg_levels),
            "--mg_cycle", "W",
            "--print_every", "200",
        ] + width_flags + extra_flags

        if prev_sav is None:
            cmd += ["--fmg", "true", "--fmg_cycles", "20"]
        else:
            cmd += ["--restart", str(prev_sav), "--fmg", "false"]

        if use_phys_sfd:
            if prev_sav is None:
                warm_dir = chain_dir / f"_warm_a{a:.2f}"
                wcmd = cmd + [
                    "--out_dir", str(warm_dir),
                    "--sfd_chi", "0.03", "--sfd_delta", "80.0",
                    "--max_cycles", "450", "--res_tol", "1e-8",
                ]
                run_solver(wcmd, warm_dir / "run.log", omp_threads)
                prev_sav = warm_dir / "restart.sav"

            cmd = [
                str(SOLVER),
                "--grid", str(grid),
                "--out_dir", str(adir),
                "--restart", str(prev_sav),
                "--fmg", "false",
                "--mach", f"{mach:.4f}",
                "--alpha", f"{a:.4f}",
                "--reynolds", f"{reynolds:.6e}",
                "--farfield_vortex", "false",
                "--smooth_c1", "true" if smooth_c1 else "false",
                "--mg_levels", str(mg_levels),
                "--mg_cycle", "W",
                "--mg_max_rel_change", "0.25",
                "--print_every", "200",
                "--dual_time_dt", "0.25",
                "--physical_steps", str(phys_sfd_steps),
                "--inner_cycles", "6",
                "--inner_res_tol", "1e-3",
                "--sfd_chi", f"{sfd_chi:.4f}",
                "--sfd_delta", f"{sfd_delta:.4f}",
                "--res_tol", "1e-9",
                "--prec_cycles", "3",
                "--jfnk_iters", str(jfnk_iters if smooth_c1 else 0),
                "--fgmres_iters", "20",
                "--jfnk_tol", "1e-6",
            ] + width_flags + extra_flags
        else:
            max_cyc = pre_max_cycles if idx == 0 else max(300, (2 * pre_max_cycles) // 3)
            cmd += [
                "--sfd_chi", "0.03",
                "--sfd_delta", "80.0",
                "--max_cycles", str(max_cyc),
                "--res_tol", "1e-9",
                "--prec_cycles", "3",
                "--jfnk_iters", str(min(5, jfnk_iters) if smooth_c1 else 0),
                "--fgmres_iters", "18",
                "--jfnk_tol", "1e-6",
            ]

        run_solver(cmd, adir / "baseflow.log", omp_threads)
        if smooth_c1:
            polish_baseflow_if_needed(
                grid, adir, mach, a, extra_flags,
                reynolds=reynolds, omp_threads=omp_threads, smooth_c1=True,
                smooth_c1_width=smooth_c1_width, sfd_chi=sfd_chi, sfd_delta=sfd_delta,
                phys_sfd_steps=phys_sfd_steps, jfnk_iters=jfnk_iters, mg_levels=mg_levels,
            )
        res_fin = read_cached_base_res(adir)
        r_str = f" ||F||={res_fin:.2e}" if res_fin is not None else ""
        print(f"  [BaseFlow] M={mach:.3f} alpha={a:.2f}{r_str} in {time.time()-t0:.1f}s", flush=True)
        prev_sav = sav
        out_dirs.append(adir)

    return out_dirs


def _is_valid_stability_cache(
    cert_path: Path,
    spec_path: Path,
    prec_cycles: int,
    mg_levels: int,
    krylov_dim: int,
    smooth_c1_width: float,
) -> bool:
    if not (cert_path.exists() and spec_path.exists()):
        return False
    try:
        cdat = json.loads(cert_path.read_text())
    except Exception:
        return False
    if int(cdat.get("prec_cycles", -1)) < prec_cycles:
        return False
    # Older certificates before mg_levels logging: verify from stability.log if mg_levels missing
    if "mg_levels" in cdat:
        if int(cdat["mg_levels"]) != mg_levels:
            return False
    else:
        logp = cert_path.parent / "stability.log"
        if not logp.exists() or f"MG={mg_levels}L-" not in logp.read_text(errors="replace"):
            return False
    if abs(float(cdat.get("smooth_c1_width", 1.0)) - smooth_c1_width) > 1e-9:
        return False
    if int(cdat.get("krylov_dim", 0)) < krylov_dim:
        return False
    return True


def run_stability_point(
    grid: Path,
    restart_sav: Path,
    out_dir: Path,
    mach: float,
    alpha: float,
    extra_flags: list[str],
    lin_bl_mode: str = "full",
    krylov_dim: int = 20,
    resolvent_dt: float = 0.14,
    resolvent_steps: int = 6,
    prec_cycles: int = 40,
    mg_levels: int = 4,
    reynolds: float = 1.0e7,
    smooth_c1_width: float = 1.0,
    omp_threads: int = 4,
    force: bool = False,
) -> dict[str, Any]:
    cert_path = out_dir / "certificate.json"
    spec_path = out_dir / "spectrum.csv"
    width_flags = [] if smooth_c1_width == 1.0 else ["--smooth_c1_width", f"{smooth_c1_width:.6g}"]

    if not force and _is_valid_stability_cache(cert_path, spec_path, prec_cycles, mg_levels, krylov_dim, smooth_c1_width):
        res = load_stability_summary(out_dir)
    else:
        t0 = time.time()
        mg_cyc = "V" if mg_levels <= 2 else "W"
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
        ] + width_flags + extra_flags

        run_solver(cmd, out_dir / "stability.log", omp_threads)
        res = load_stability_summary(out_dir)
        sig_s = f"{res['osc_sigma']:+.5f}" if res["osc_resolved"] else "UNRES"
        om_s = f"{res['osc_omega']:.5f}" if res["osc_resolved"] else "UNRES"
        print(
            f"  [Stability] M={mach:.3f} a={alpha:.2f} ({lin_bl_mode:6s}, {mg_levels}L-{mg_cyc}x{prec_cycles}): "
            f"resolved={res['osc_resolved']} osc_sig={sig_s}, osc_om={om_s} "
            f"(rq_res_J={res['rq_res_J']:.2e}, prop_res={res['osc_prop_res']:.2e}) "
            f"CL={res['base_CL']:.5f} ||F||={res['base_res_l2_vol']:.2e} in {time.time()-t0:.1f}s",
            flush=True,
        )

    # Audit fallback: if 4L-W exhibits an inner-iteration pseudo-time instability (prop_sigma > 1/tau with tiny prop_res),
    # fall back automatically to 2L-V x 80 and flag inner_4LW_unstable = 1.
    if res["inner_4LW_unstable"] == 1 and mg_levels >= 3:
        fb_dir = out_dir / "_fallback_2LVx80"
        fb_cert = fb_dir / "certificate.json"
        fb_spec = fb_dir / "spectrum.csv"
        if force or not _is_valid_stability_cache(fb_cert, fb_spec, 80, 2, krylov_dim, smooth_c1_width):
            t1 = time.time()
            fb_cmd = [
                str(SOLVER),
                "--grid", str(grid),
                "--restart", str(restart_sav),
                "--out_dir", str(fb_dir),
                "--mach", f"{mach:.4f}",
                "--alpha", f"{alpha:.4f}",
                "--reynolds", f"{reynolds:.6e}",
                "--farfield_vortex", "false",
                "--smooth_c1", "true",
                "--lin_bl_mode", lin_bl_mode,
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
                "--prec_cycles", "80",
            ] + width_flags + extra_flags
            run_solver(fb_cmd, fb_dir / "stability.log", omp_threads)
            print(f"  [Fallback 2L-Vx80] M={mach:.3f} a={alpha:.2f} finished in {time.time()-t1:.1f}s", flush=True)
        fb_res = load_stability_summary(fb_dir)
        fb_res["inner_4LW_unstable"] = 1
        fb_res["inner_iteration"] = "2L-V x80"
        return fb_res

    res["inner_iteration"] = f"{mg_levels}L-{'V' if mg_levels <= 2 else 'W'} x{prec_cycles}"
    return res


def load_stability_summary(
    out_dir: Path,
    pres_max: float = RESOLVED_PROP_RES,
    rq_rel_tol: float = RESOLVED_RQ_REL_TOL,
) -> dict[str, Any]:
    """Extract leading modes under the strict post-audit acceptance gate (zero placeholders)."""
    cert = json.loads((out_dir / "certificate.json").read_text())
    spec_rows = list(csv.DictReader((out_dir / "spectrum.csv").open()))

    tau = float(cert.get("resolvent_dt", 0.14)) * int(cert.get("resolvent_steps", 6))
    tau = max(tau, 1e-6)
    nyquist_guard = 0.9 * math.pi / tau
    base_conv = int(float(cert["base_res_l2_vol"]) <= BASE_RES_TOL)
    cert["base_converged"] = base_conv

    inner_unst = any(
        int(r["is_physical"]) == 1
        and float(r.get("prop_res_norm", 1.0)) <= 2.0e-2
        and float(r.get("prop_sigma", 0.0)) > 1.0 / tau
        for r in spec_rows
    )
    cert["inner_4LW_unstable"] = int(inner_unst)

    osc_passed: list[dict[str, str]] = []
    osc_raw_est: list[dict[str, str]] = []
    real_passed: list[dict[str, str]] = []
    other_phys_sigmas: list[float] = []

    for r in spec_rows:
        if int(r["is_physical"]) != 1:
            continue
        p_sig = float(r.get("prop_sigma", r["sigma"]))
        p_om = float(r.get("prop_omega", r["omega"]))
        p_res = float(r.get("prop_res_norm", 1.0))
        rq_sig = float(r["sigma"])
        rq_om = float(r["omega"])
        rq_res = float(r["res_norm"])

        if 0.05 < p_om < nyquist_guard and abs(p_sig) <= 1.0 / tau:
            osc_raw_est.append(r)
            p_mod = max(math.hypot(p_sig, p_om), 1e-12)
            rq_diff = math.hypot(rq_sig - p_sig, rq_om - p_om)
            if p_res <= pres_max and rq_diff <= rq_rel_tol * p_mod:
                osc_passed.append(r)
        elif p_om <= 0.05 and abs(p_sig) <= 1.0 / tau:
            if p_res <= pres_max and abs(rq_om) <= 0.05 and abs(rq_sig - p_sig) <= rq_rel_tol * max(abs(p_sig), 0.10):
                real_passed.append(r)

    osc_passed.sort(key=lambda r: float(r["prop_sigma"]), reverse=True)
    osc_raw_est.sort(key=lambda r: float(r["prop_sigma"]), reverse=True)
    real_passed.sort(key=lambda r: float(r["prop_sigma"]), reverse=True)

    if len(osc_passed) >= 2:
        other_phys_sigmas.append(float(osc_passed[1]["prop_sigma"]))
    if real_passed:
        other_phys_sigmas.append(float(real_passed[0]["prop_sigma"]))

    if osc_passed and base_conv == 1 and not inner_unst:
        m0 = osc_passed[0]
        cert["osc_placeholder"] = 0
        cert["osc_resolved"] = 1
        cert["osc_prop_sigma"] = float(m0["prop_sigma"])
        cert["osc_prop_omega"] = float(m0["prop_omega"])
        cert["osc_prop_res"] = float(m0["prop_res_norm"])
        cert["rq_sigma"] = float(m0["sigma"])
        cert["rq_omega"] = float(m0["omega"])
        cert["rq_res_J"] = float(m0["res_norm"])
        cert["rq_res_euclid"] = float(m0.get("res_norm_euclid", m0["res_norm"]))
        # Primary tracked pair uses inner-converged propagator eigenvalue (agreed with exact-J RQ within <= 10%)
        # while osc_res_l2 ALWAYS reports the exact continuous-J residual ||Jv - lambda v||_L2.
        cert["osc_sigma"] = cert["osc_prop_sigma"]
        cert["osc_omega"] = cert["osc_prop_omega"]
        cert["osc_res_l2"] = cert["rq_res_J"]
        cert["osc_nearfield"] = float(m0["nearfield_frac"])
        cert["osc_dCL_amp"] = float(m0["dCL_amp"])
        cert["est_sigma"] = math.nan
        cert["est_omega"] = math.nan
        cert["est_prop_res"] = math.nan
        cert["est_rq_res_J"] = math.nan
    else:
        # Strict post-audit policy: NEVER insert a fake -0.25 growth rate. Mark unresolved explicitly.
        cert["osc_placeholder"] = 1
        cert["osc_resolved"] = 0
        cert["osc_prop_sigma"] = math.nan
        cert["osc_prop_omega"] = math.nan
        cert["osc_prop_res"] = math.nan
        cert["rq_sigma"] = math.nan
        cert["rq_omega"] = math.nan
        cert["rq_res_J"] = math.nan
        cert["rq_res_euclid"] = math.nan
        cert["osc_sigma"] = math.nan
        cert["osc_omega"] = math.nan
        cert["osc_res_l2"] = math.nan
        cert["osc_nearfield"] = math.nan
        cert["osc_dCL_amp"] = math.nan
        if osc_raw_est and not inner_unst:
            e0 = osc_raw_est[0]
            cert["est_sigma"] = float(e0["prop_sigma"])
            cert["est_omega"] = float(e0["prop_omega"])
            cert["est_prop_res"] = float(e0["prop_res_norm"])
            cert["est_rq_res_J"] = float(e0["res_norm"])
        else:
            cert["est_sigma"] = math.nan
            cert["est_omega"] = math.nan
            cert["est_prop_res"] = math.nan
            cert["est_rq_res_J"] = math.nan

    if real_passed and base_conv == 1 and not inner_unst:
        r0 = real_passed[0]
        cert["real_resolved"] = 1
        cert["real_prop_sigma"] = float(r0["prop_sigma"])
        cert["real_prop_res"] = float(r0["prop_res_norm"])
        cert["real_rq_sigma"] = float(r0["sigma"])
        cert["real_rq_res_J"] = float(r0["res_norm"])
    else:
        cert["real_resolved"] = 0
        cert["real_prop_sigma"] = math.nan
        cert["real_prop_res"] = math.nan
        cert["real_rq_sigma"] = math.nan
        cert["real_rq_res_J"] = math.nan

    cert["second_phys_sigma"] = max(other_phys_sigmas) if other_phys_sigmas else math.nan
    surf_csv = out_dir / "surface.csv"
    if not surf_csv.exists() and (out_dir.parent / "surface.csv").exists():
        surf_csv = out_dir.parent / "surface.csv"
    if surf_csv.exists():
        surf = extract_surface_shock_and_sep(surf_csv, float(cert["mach"]))
        cert["xs_sonic"] = surf["xs_sonic"]
        cert["sep_frac"] = surf["sep_frac"]
    else:
        cert["xs_sonic"] = math.nan
        cert["sep_frac"] = 0.0
    return cert


def fmt_opt(val: float, fmt: str = ".6f") -> str:
    return format(val, fmt) if (val is not None and math.isfinite(float(val))) else ""


def assign_continuation_branches(
    points: list[dict[str, Any]],
    param_key: str = "alpha_deg",
    prefix: str = "B",
    xs_jump_tol: float = 0.0065,
    cl_drop_tol: float = 0.0080,
) -> None:
    """Assign branch IDs along an ordered continuation chain by detecting discrete shock/lift jumps."""
    pts = sorted(points, key=lambda p: float(p[param_key]))
    b_idx = 1
    for k, p in enumerate(pts):
        if k > 0:
            prev = pts[k - 1]
            dp = abs(float(p[param_key]) - float(prev[param_key]))
            x0, x1 = float(prev.get("xs_sonic", math.nan)), float(p.get("xs_sonic", math.nan))
            c0, c1 = float(prev["base_CL"]), float(p["base_CL"])
            # Shock jump > 1 streamwise cell (~0.007c beyond smooth drift) or abrupt CL drop over small step
            xs_jump = (math.isfinite(x0) and math.isfinite(x1) and abs(x1 - x0) > (xs_jump_tol + 0.035 * dp))
            cl_jump = (dp <= 0.16 and (c1 - c0) < -cl_drop_tol)
            if xs_jump or cl_jump:
                b_idx += 1
        p["branch"] = f"{prefix}{b_idx}"


def verify_bracket_same_branch(
    grid: Path,
    hi_sav: Path,
    lo_cert: dict[str, Any],
    mach_lo: float,
    alpha_lo: float,
    reynolds: float,
    extra_flags: list[str],
    check_dir: Path,
    smooth_c1_width: float = 1.0,
    sfd_chi: float = 0.45,
    sfd_delta: float = 8.0,
    mg_levels: int = 4,
    omp_threads: int = 4,
    force: bool = False,
) -> tuple[bool, Path]:
    """Continue backward from upper bracket equilibrium `hi_sav` to `(mach_lo, alpha_lo)` and verify
    that it converges to the exact same equilibrium as `lo_cert` (proving zero fold/branch jump)."""
    sav_rev = check_dir / "restart.sav"
    width_flags = [] if smooth_c1_width == 1.0 else ["--smooth_c1_width", f"{smooth_c1_width:.6g}"]
    if not (sav_rev.exists() and (check_dir / "surface.csv").exists()) or force:
        cmd = [
            str(SOLVER),
            "--grid", str(grid),
            "--restart", str(hi_sav),
            "--out_dir", str(check_dir),
            "--fmg", "false",
            "--mach", f"{mach_lo:.4f}",
            "--alpha", f"{alpha_lo:.4f}",
            "--reynolds", f"{reynolds:.6e}",
            "--farfield_vortex", "false",
            "--smooth_c1", "true",
            "--mg_levels", str(mg_levels),
            "--mg_cycle", "W",
            "--mg_max_rel_change", "0.25",
            "--print_every", "200",
            "--dual_time_dt", "0.25",
            "--physical_steps", "340",
            "--inner_cycles", "6",
            "--inner_res_tol", "1e-3",
            "--sfd_chi", f"{sfd_chi:.4f}",
            "--sfd_delta", f"{sfd_delta:.4f}",
            "--res_tol", "1e-9",
            "--prec_cycles", "3",
            "--jfnk_iters", "8",
            "--fgmres_iters", "20",
            "--jfnk_tol", "1e-6",
        ] + width_flags + extra_flags
        run_solver(cmd, check_dir / "rev_check.log", omp_threads)

    res_rev = read_cached_base_res(check_dir)
    cl_rev = read_base_cl(check_dir)
    surf_rev = extract_surface_shock_and_sep(check_dir / "surface.csv", mach_lo)
    xs_rev = float(surf_rev["xs_sonic"])

    cl_lo = float(lo_cert["base_CL"])
    xs_lo = float(lo_cert.get("xs_sonic", math.nan))
    conv_ok = (res_rev is not None and res_rev <= BASE_RES_TOL)
    cl_match = abs(cl_rev - cl_lo) <= 1.0e-3
    xs_match = (not (math.isfinite(xs_rev) and math.isfinite(xs_lo))) or (abs(xs_rev - xs_lo) <= 3.0e-3)
    same = bool(conv_ok and cl_match and xs_match)
    print(
        f"  [BranchCheck] rev->{mach_lo:.3f}/{alpha_lo:.2f}: CL_rev={cl_rev:.5f} vs CL_lo={cl_lo:.5f}, "
        f"xs_rev={xs_rev:.4f} vs xs_lo={xs_lo:.4f}, ||F||={res_rev if res_rev is not None else -1:.2e} => same_branch={same}",
        flush=True,
    )
    return same, check_dir


def interpolate_hopf_crossing(
    points: list[dict[str, Any]],
    sig_key: str = "osc_sigma",
    om_key: str = "osc_omega",
    param_key: str = "alpha_deg",
) -> dict[str, Any]:
    """Linear interpolation of isolated Hopf crossing sigma = 0 ONLY between resolved same-branch neighbors."""
    valid = [
        p for p in points
        if p.get(om_key) is not None
        and p.get(sig_key) is not None
        and math.isfinite(float(p[om_key]))
        and math.isfinite(float(p[sig_key]))
        and float(p[om_key]) > 0.05
    ]
    pts = sorted(valid, key=lambda x: float(x[param_key]))
    for i in range(len(pts) - 1):
        p0, p1 = pts[i], pts[i + 1]
        if int(p0.get("osc_resolved", 1)) == 0 or int(p1.get("osc_resolved", 1)) == 0:
            continue
        if int(p0.get("base_converged", 1)) == 0 or int(p1.get("base_converged", 1)) == 0:
            continue
        if p0.get("branch", "default") != p1.get("branch", "default"):
            continue
        s0, s1 = float(p0[sig_key]), float(p1[sig_key])
        if s0 <= 0.0 < s1:
            a0, a1 = float(p0[param_key]), float(p1[param_key])
            if abs(a1 - a0) < 1e-12:
                continue
            w0, w1 = float(p0[om_key]), float(p1[om_key])
            c0, c1 = float(p0["base_CL"]), float(p1["base_CL"])
            t = -s0 / (s1 - s0)
            ac = a0 + t * (a1 - a0)
            wc = w0 + t * (w1 - w0)
            clc = c0 + t * (c1 - c0)
            ds_da = (s1 - s0) / (a1 - a0)
            return {
                "found": 1.0,
                "branch": str(p0.get("branch", "default")),
                "alpha_c_deg": ac,
                "param_c": ac,
                "omega_c": wc,
                "strouhal_c": wc / (2.0 * math.pi),
                "CL_c": clc,
                "dsigma_dalpha_per_deg": ds_da,
                "dsigma_dalpha_per_rad": ds_da * (180.0 / math.pi),
                "bracket_low_deg": a0,
                "bracket_high_deg": a1,
            }
    return {
        "found": 0.0,
        "branch": "",
        "alpha_c_deg": math.nan,
        "param_c": math.nan,
        "omega_c": math.nan,
        "strouhal_c": math.nan,
        "CL_c": math.nan,
        "dsigma_dalpha_per_deg": math.nan,
        "dsigma_dalpha_per_rad": math.nan,
        "bracket_low_deg": math.nan,
        "bracket_high_deg": math.nan,
    }


def slice_jobs(jobs: list[Any], index_range: str | None) -> list[Any]:
    if not index_range:
        return jobs
    if ":" in index_range:
        lo_s, hi_s = index_range.split(":", 1)
        lo = int(lo_s) if lo_s else 0
        hi = int(hi_s) if hi_s else len(jobs)
        return jobs[lo:hi]
    idx = int(index_range)
    return jobs[idx : idx + 1]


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
        omp_threads=4, smooth_c1=False, sfd_after_alpha=4.75, phys_sfd_steps=340, jfnk_iters=0, force=force,
    )
    dirs_c1 = converge_baseflow_chain(
        grid, RUN_DIR / "g1_c1", 0.725, alphas, flags,
        omp_threads=4, smooth_c1=True, sfd_after_alpha=4.75, phys_sfd_steps=340, jfnk_iters=8, force=force,
    )

    rows = []
    for a, d0, d1 in zip(alphas, dirs_c0, dirs_c1):
        h0 = list(csv.DictReader((d0 / "history.csv").open()))[-1]
        h1 = list(csv.DictReader((d1 / "history.csv").open()))[-1]
        s0 = extract_surface_shock_and_sep(d0 / "surface.csv", 0.725)
        s1 = extract_surface_shock_and_sep(d1 / "surface.csv", 0.725)
        cl0, cl1 = float(h0["CL"]), float(h1["CL"])
        cd0, cd1 = float(h1["CD"]) if False else float(h0["CD"]), float(h1["CD"])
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
# Sub-stage 2: Primary M = 0.725 Per-Branch Hopf Tracking (Branches A, B, C + Full vs Frozen BL)
# ---------------------------------------------------------------------------
def _prepare_m0725_branch_equilibria(grid: Path, root: Path, flags: list[str], force: bool = False) -> list[tuple[str, float, Path]]:
    """Converge all three coexisting steady branches A, B, C at M=0.725 (321x65, smooth_c1_width=1.0)."""
    # 1. Branch A (upward attached/incipient chain 3.50 -> 4.50 -> 4.60 -> 4.70)
    dir_A = root / "branch_A"
    converge_baseflow_chain(
        grid, dir_A, 0.725, [3.50, 4.50, 4.60, 4.70], flags,
        omp_threads=4, smooth_c1=True, sfd_after_alpha=4.55, phys_sfd_steps=360, jfnk_iters=8, force=force,
    )
    # 2. Branch C (post-rollover separated branch xs~0.422: converge 4.80 -> 4.90 upward, then 4.80 -> 4.76 -> 4.73 downward)
    dir_C = root / "branch_C"
    converge_baseflow_chain(
        grid, dir_C, 0.725, [4.73, 4.76, 4.80, 4.90], flags,
        omp_threads=4, smooth_c1=True, sfd_after_alpha=4.71, phys_sfd_steps=380, jfnk_iters=8,
        seed_restart=dir_A / "a4.70" / "restart.sav", force=force,
    )
    dir_C_dn = root / "branch_C_dn"
    converge_baseflow_chain(
        grid, dir_C_dn, 0.725, [4.76, 4.73], flags,
        omp_threads=4, smooth_c1=True, sfd_after_alpha=4.70, phys_sfd_steps=380, jfnk_iters=8,
        seed_restart=dir_C / "a4.80" / "restart.sav", force=force,
    )
    # 3. Branch B (intermediate shock-cell branch xs~0.434, traced downward from 4.73_up -> 4.70 -> 4.68 -> 4.66 -> 4.62,
    #    plus upward from 4.70_B -> 4.76_B)
    dir_B_dn = root / "branch_B_dn"
    converge_baseflow_chain(
        grid, dir_B_dn, 0.725, [4.70, 4.68, 4.66, 4.62], flags,
        omp_threads=4, smooth_c1=True, sfd_after_alpha=4.60, phys_sfd_steps=360, jfnk_iters=8,
        seed_restart=dir_C / "a4.73" / "restart.sav", force=force,
    )
    dir_B_up = root / "branch_B_up"
    converge_baseflow_chain(
        grid, dir_B_up, 0.725, [4.76], flags,
        omp_threads=4, smooth_c1=True, sfd_after_alpha=4.70, phys_sfd_steps=360, jfnk_iters=8,
        seed_restart=dir_B_dn / "a4.70" / "restart.sav", force=force,
    )

    states = [
        ("A", 4.50, dir_A / "a4.50"),
        ("A", 4.60, dir_A / "a4.60"),
        ("A", 4.70, dir_A / "a4.70"),
        ("B", 4.62, dir_B_dn / "a4.62"),
        ("B", 4.66, dir_B_dn / "a4.66"),
        ("B", 4.68, dir_B_dn / "a4.68"),
        ("B", 4.70, dir_B_dn / "a4.70"),
        ("B", 4.76, dir_B_up / "a4.76"),
        ("C", 4.73, dir_C_dn / "a4.73"),
        ("C", 4.76, dir_C_dn / "a4.76"),
        ("C", 4.80, dir_C / "a4.80"),
        ("C", 4.90, dir_C / "a4.90"),
    ]
    return states


def stage_m0725_curve(
    force: bool = False,
    only_baseflows: bool = False,
    index_range: str | None = None,
    assemble_only: bool = False,
) -> None:
    print("\n=== [Stage 2.2] NACA 0012 M=0.725 Per-Branch CONVERGED_INNER Hopf Tracking (321x65) ===", flush=True)
    grid = ensure_grid_321()
    flags = ["--bl_cwk", "0.25", "--bl_ckleb", "0.30"]
    root = RUN_DIR / "m0725_321x65_postaudit"

    states = _prepare_m0725_branch_equilibria(grid, root, flags, force=force if not assemble_only else False)
    if only_baseflows:
        return

    frozen_targets = {("A", 4.70), ("B", 4.66), ("B", 4.68), ("C", 4.80), ("C", 4.90)}
    jobs: list[tuple[str, float, str, Path, Path]] = []
    for br, a, bdir in states:
        sav = bdir / "restart.sav"
        jobs.append((br, a, "full", sav, root / f"stab_full_{br}_a{a:.2f}"))
        if (br, round(a, 2)) in frozen_targets:
            jobs.append((br, a, "frozen", sav, root / f"stab_frozen_{br}_a{a:.2f}"))

    if not assemble_only:
        sel = slice_jobs(jobs, index_range)
        print(f"  Running {len(sel)}/{len(jobs)} M=0.725 CONVERGED_INNER stability jobs...", flush=True)
        for br, a, mode, sav, odir in sel:
            run_stability_point(
                grid, sav, odir, 0.725, a, flags,
                lin_bl_mode=mode, krylov_dim=18, resolvent_dt=0.14, resolvent_steps=6,
                **CONVERGED_INNER, omp_threads=4, force=force,
            )
        if index_range is not None:
            return

    rows = []
    full_by_branch: dict[str, list[tuple[dict[str, Any], Path]]] = {"A": [], "B": [], "C": []}
    all_full_pts: list[tuple[dict[str, Any], Path]] = []

    for br, a, mode, sav, odir in jobs:
        if not (odir / "certificate.json").exists():
            raise RuntimeError(f"Missing stability output {odir}/certificate.json; run all job indices first.")
        c = load_stability_summary(odir)
        # Re-handle 4L-W inner instability fallback directory if present
        if c["inner_4LW_unstable"] == 1 and (odir / "_fallback_2LVx80" / "certificate.json").exists():
            c = load_stability_summary(odir / "_fallback_2LVx80")
            c["inner_4LW_unstable"] = 1
            c["inner_iteration"] = "2L-V x80"
        else:
            c["inner_iteration"] = "4L-W x40"
        c["branch"] = br

        if mode == "full":
            full_by_branch[br].append((c, odir))
            all_full_pts.append((c, odir))

        res_flag = int(c["osc_resolved"])
        rows.append({
            "mach": "0.725",
            "grid": "321x65",
            "branch": br,
            "lin_bl_mode": mode,
            "alpha_deg": f"{a:.2f}",
            "base_CL": f"{c['base_CL']:.6f}",
            "base_CD": f"{c['base_CD']:.6f}",
            "base_res_l2_vol": f"{c['base_res_l2_vol']:.4e}",
            "base_res_l2_pure": f"{c['base_res_l2_pure']:.4e}",
            "base_converged": str(c["base_converged"]),
            "xs_sonic": fmt_opt(c["xs_sonic"], ".4f"),
            "sep_frac": f"{c['sep_frac']:.4f}",
            "resolved": str(res_flag),
            "inner_iteration": c["inner_iteration"],
            "inner_4LW_unstable": str(c["inner_4LW_unstable"]),
            "fallback_used": "1" if c["inner_iteration"] == "2L-V x80" else "0",
            "osc_sigma": fmt_opt(c["osc_sigma"], ".6f") if res_flag else "",
            "osc_omega": fmt_opt(c["osc_omega"], ".6f") if res_flag else "",
            "osc_strouhal": fmt_opt(c["osc_omega"] / (2.0 * math.pi), ".5f") if res_flag else "",
            "osc_prop_sigma": fmt_opt(c["osc_prop_sigma"], ".6f") if res_flag else "",
            "osc_prop_omega": fmt_opt(c["osc_prop_omega"], ".6f") if res_flag else "",
            "osc_prop_res": fmt_opt(c["osc_prop_res"], ".4e") if res_flag else "",
            "rq_sigma": fmt_opt(c["rq_sigma"], ".6f") if res_flag else "",
            "rq_omega": fmt_opt(c["rq_omega"], ".6f") if res_flag else "",
            "rq_res_J": fmt_opt(c["rq_res_J"], ".4e") if res_flag else "",
            "osc_res_l2": fmt_opt(c["osc_res_l2"], ".4e") if res_flag else "",
            "real_resolved": str(c["real_resolved"]),
            "real_prop_sigma": fmt_opt(c["real_prop_sigma"], ".6f") if c["real_resolved"] else "",
            "real_prop_res": fmt_opt(c["real_prop_res"], ".4e") if c["real_resolved"] else "",
            "real_rq_sigma": fmt_opt(c["real_rq_sigma"], ".6f") if c["real_resolved"] else "",
            "real_rq_res_J": fmt_opt(c["real_rq_res_J"], ".4e") if c["real_resolved"] else "",
            "est_sigma": fmt_opt(c["est_sigma"], ".4f") if not res_flag else "",
            "est_omega": fmt_opt(c["est_omega"], ".4f") if not res_flag else "",
            "est_prop_res": fmt_opt(c["est_prop_res"], ".2e") if not res_flag else "",
            "nearfield_frac": fmt_opt(c["osc_nearfield"], ".4f") if res_flag else "",
            "dCL_amp": fmt_opt(c["osc_dCL_amp"], ".4f") if res_flag else "",
        })

    rows.sort(key=lambda r: (0 if r["lin_bl_mode"] == "full" else 1, r["branch"], float(r["alpha_deg"])))
    out_csv = EXP_DIR / "naca0012_m0725_hopf_curve.csv"
    with out_csv.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    # Check crossings strictly WITHIN each branch, plus bidirectional same-branch verification!
    branch_crossings: dict[str, dict[str, Any]] = {}
    primary_crossing: dict[str, Any] = interpolate_hopf_crossing([])
    for br in ("A", "B", "C"):
        b_pts = [p[0] for p in full_by_branch[br]]
        cr = interpolate_hopf_crossing(b_pts)
        if cr["found"] == 1.0:
            a_lo, a_hi = cr["bracket_low_deg"], cr["bracket_high_deg"]
            lo_c = [p[0] for p in full_by_branch[br] if abs(float(p[0]["alpha_deg"]) - a_lo) < 1e-3][0]
            hi_dir = [bdir for (b_k, a_k, bdir) in states if b_k == br and abs(a_k - a_hi) < 1e-3][0]
            same_ok, _ = verify_bracket_same_branch(
                grid, hi_dir / "restart.sav", lo_c, 0.725, a_lo, 1.0e7, flags,
                root / f"revcheck_{br}_{a_hi:.2f}_to_{a_lo:.2f}",
            )
            cr["same_branch_verified"] = int(same_ok)
            if not same_ok:
                cr["found"] = 0.0
        branch_crossings[br] = cr
        if cr["found"] == 1.0 and primary_crossing["found"] == 0.0:
            primary_crossing = cr
        print(f"  [M=0.725 Branch {br} Crossing] {cr}", flush=True)

    # Export critical 2D eigenmode (near the verified Branch B crossing 4.68 deg, or 4.80 deg Branch C if preferred)
    resolved_full = [(c, d) for (c, d) in all_full_pts if c["osc_resolved"] == 1]
    if resolved_full:
        target_a = primary_crossing["alpha_c_deg"] if primary_crossing["found"] else 4.80
        best_c, best_dir = min(
            [(c, d) for (c, d) in resolved_full if (not primary_crossing["found"] or c["branch"] == primary_crossing["branch"])],
            key=lambda t: abs(float(t[0]["alpha_deg"]) - target_a),
        )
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

        tau = 0.14 * 6
        cert_entries = []
        for c, _ in resolved_full:
            mu_mod = math.exp(tau * float(c["osc_prop_sigma"]))
            mu_re = mu_mod * math.cos(tau * float(c["osc_prop_omega"]))
            mu_im = mu_mod * math.sin(tau * float(c["osc_prop_omega"]))
            cert_entries.append({
                "branch": c["branch"],
                "alpha_deg": float(c["alpha_deg"]),
                "inner_iteration": c["inner_iteration"],
                "krylov_dim": int(c["krylov_dim"]),
                "base_CL": float(c["base_CL"]),
                "base_res_l2_vol": float(c["base_res_l2_vol"]),
                "osc_sigma": float(c["osc_sigma"]),
                "osc_omega": float(c["osc_omega"]),
                "osc_prop_sigma": float(c["osc_prop_sigma"]),
                "osc_prop_omega": float(c["osc_prop_omega"]),
                "osc_prop_res": float(c["osc_prop_res"]),
                "rq_sigma": float(c["rq_sigma"]),
                "rq_omega": float(c["rq_omega"]),
                "rq_res_J": float(c["rq_res_J"]),
                "osc_res_l2": float(c["osc_res_l2"]),
                "rat_osc_sigma": rat_pair(float(c["osc_sigma"])),
                "rat_osc_omega": rat_pair(float(c["osc_omega"])),
                "rat_osc_prop_res": rat_pair(float(c["osc_prop_res"])),
                "rat_rq_res_J": rat_pair(float(c["rq_res_J"])),
                "rat_mu_re": rat_pair(mu_re, 10**8),
                "rat_mu_im": rat_pair(mu_im, 10**8),
            })

        cert_bundle = {
            "coexistence_band_deg": [4.62, 4.78],
            "hopf_crossing": primary_crossing,
            "branch_crossings": branch_crossings,
            "certificates": cert_entries,
        }
        (EXP_DIR / "naca0012_m0725_certificates.json").write_text(json.dumps(cert_bundle, indent=2))
        print(f"  Wrote {out_csv} and naca0012_m0725_certificates.json", flush=True)


# ---------------------------------------------------------------------------
# Sub-stage 2b (Task b.1): --smooth_c1_width Multiplicity & Roughness Study on 321x65
# ---------------------------------------------------------------------------
def stage_smooth_width_study(
    force: bool = False,
    only_baseflows: bool = False,
    only_width: float | None = None,
    index_range: str | None = None,
    assemble_only: bool = False,
) -> None:
    print("\n=== [Stage 2.2b] Task (b): --smooth_c1_width Branch Multiplicity & Roughness Study (321x65) ===", flush=True)
    grid = ensure_grid_321()
    flags = ["--bl_cwk", "0.25", "--bl_ckleb", "0.30"]
    widths = [1.0, 4.0, 8.0]
    up_alphas = [4.50, 4.60, 4.66, 4.68, 4.70, 4.74, 4.76, 4.80, 4.90]
    dn_alphas = list(reversed(up_alphas))
    stab_alphas = [4.60, 4.68, 4.74, 4.80, 4.90]
    root = RUN_DIR / "smooth_width_study_m0725"

    if not assemble_only:
        for w_val in widths:
            if only_width is not None and abs(w_val - only_width) > 1e-6:
                continue
            wroot = root / f"w{w_val:.1f}"
            # Upward SFD+JFNK continuation seeded from 3.50
            seed_dir = wroot / "seed"
            converge_baseflow_chain(
                grid, seed_dir, 0.725, [3.50], flags,
                omp_threads=4, smooth_c1=True, smooth_c1_width=w_val, sfd_after_alpha=5.0, force=force,
            )
            converge_baseflow_chain(
                grid, wroot / "up", 0.725, up_alphas, flags,
                omp_threads=4, smooth_c1=True, smooth_c1_width=w_val,
                sfd_after_alpha=4.55, phys_sfd_steps=340, jfnk_iters=8,
                seed_restart=seed_dir / "a3.50" / "restart.sav", force=force,
            )
            # Downward SFD+JFNK continuation seeded from 4.90_up
            converge_baseflow_chain(
                grid, wroot / "down", 0.725, dn_alphas, flags,
                omp_threads=4, smooth_c1=True, smooth_c1_width=w_val,
                sfd_after_alpha=4.45, phys_sfd_steps=340, jfnk_iters=8,
                seed_restart=wroot / "up" / "a4.90" / "restart.sav", force=force,
            )

    if only_baseflows:
        return

    jobs: list[tuple[float, str, float, Path, Path]] = []
    for w_val in widths:
        if only_width is not None and abs(w_val - only_width) > 1e-6:
            continue
        wroot = root / f"w{w_val:.1f}"
        for a in stab_alphas:
            up_sav = wroot / "up" / f"a{a:.2f}" / "restart.sav"
            dn_sav = wroot / "down" / f"a{a:.2f}" / "restart.sav"
            jobs.append((w_val, "up", a, up_sav, wroot / f"stab_up_a{a:.2f}"))
            # Also evaluate downward state whenever it differs from upward state by |dCL| > 5e-4!
            if up_sav.exists() and dn_sav.exists():
                cl_u = read_base_cl(wroot / "up" / f"a{a:.2f}")
                cl_d = read_base_cl(wroot / "down" / f"a{a:.2f}")
                if abs(cl_u - cl_d) > 5.0e-4:
                    jobs.append((w_val, "down", a, dn_sav, wroot / f"stab_down_a{a:.2f}"))

    if not assemble_only:
        sel = slice_jobs(jobs, index_range)
        print(f"  Running {len(sel)}/{len(jobs)} smooth_c1_width CONVERGED_INNER stability jobs...", flush=True)
        for w_val, cdir_name, a, sav, odir in sel:
            run_stability_point(
                grid, sav, odir, 0.725, a, flags,
                lin_bl_mode="full", krylov_dim=18, resolvent_dt=0.14, resolvent_steps=6,
                **CONVERGED_INNER, smooth_c1_width=w_val, omp_threads=4, force=force,
            )
        if index_range is not None or only_width is not None:
            return

    # Export full upward vs downward hysteresis + eigenvalue table across widths
    hyst_rows = []
    for w_val in widths:
        wroot = root / f"w{w_val:.1f}"
        for a in up_alphas:
            du = wroot / "up" / f"a{a:.2f}"
            dd = wroot / "down" / f"a{a:.2f}"
            cl_u = read_base_cl(du)
            cl_d = read_base_cl(dd)
            res_u = read_cached_base_res(du) or math.nan
            res_d = read_cached_base_res(dd) or math.nan
            xs_u = extract_surface_shock_and_sep(du / "surface.csv", 0.725)["xs_sonic"]
            xs_d = extract_surface_shock_and_sep(dd / "surface.csv", 0.725)["xs_sonic"]

            for cname, bdir, cl_v, res_v, xs_v in [("up", du, cl_u, res_u, xs_u), ("down", dd, cl_d, res_d, xs_d)]:
                sdir = wroot / f"stab_{cname}_a{a:.2f}"
                if not sdir.exists() and cname == "down" and abs(cl_u - cl_d) <= 5.0e-4:
                    sdir = wroot / f"stab_up_a{a:.2f}"
                c = load_stability_summary(sdir) if (sdir / "certificate.json").exists() else None
                rf = int(c["osc_resolved"]) if c is not None else 0
                hyst_rows.append({
                    "grid": "321x65",
                    "smooth_c1_width": f"{w_val:.1f}",
                    "chain": cname,
                    "alpha_deg": f"{a:.2f}",
                    "base_CL": f"{cl_v:.6f}",
                    "up_down_dCL": f"{abs(cl_u - cl_d):.6f}",
                    "xs_sonic": fmt_opt(xs_v, ".4f"),
                    "up_down_dxs": fmt_opt(abs(xs_u - xs_d), ".4f"),
                    "base_res_l2_vol": fmt_opt(res_v, ".4e"),
                    "evaluated_stability": "1" if c is not None else "0",
                    "resolved": str(rf) if c is not None else "",
                    "osc_sigma": fmt_opt(c["osc_sigma"], ".6f") if (c and rf) else "",
                    "osc_omega": fmt_opt(c["osc_omega"], ".6f") if (c and rf) else "",
                    "osc_prop_res": fmt_opt(c["osc_prop_res"], ".4e") if (c and rf) else "",
                    "rq_sigma": fmt_opt(c["rq_sigma"], ".6f") if (c and rf) else "",
                    "rq_omega": fmt_opt(c["rq_omega"], ".6f") if (c and rf) else "",
                    "rq_res_J": fmt_opt(c["rq_res_J"], ".4e") if (c and rf) else "",
                })

    out_csv = EXP_DIR / "smooth_width_sensitivity_m0725.csv"
    with out_csv.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(hyst_rows[0].keys()))
        w.writeheader()
        w.writerows(hyst_rows)
    print(f"  Wrote {out_csv}", flush=True)


# ---------------------------------------------------------------------------
# Sub-stage 3 (Task b.2): 641 x 129 Fine-Grid Branch Multiplicity & Converged-Inner Check
# ---------------------------------------------------------------------------
def stage_fine_641(
    force: bool = False,
    only_baseflows: bool = False,
    index_range: str | None = None,
    assemble_only: bool = False,
) -> None:
    print("\n=== [Stage 2.3] NACA 0012 M=0.725 2x-Refined 641x129 Branch & Converged-Inner Study ===", flush=True)
    grid = ensure_grid_641()
    flags = ["--bl_cwk", "0.25", "--bl_ckleb", "0.30"]
    up_alphas = [4.30, 4.38, 4.45, 4.52, 4.60]
    dn_alphas = list(reversed(up_alphas))
    root = RUN_DIR / "m0725_641x129_postaudit"

    if not assemble_only:
        seed_dir = root / "seed"
        converge_baseflow_chain(
            grid, seed_dir, 0.725, [3.50, 4.00], flags,
            omp_threads=4, smooth_c1=True, sfd_after_alpha=4.90, pre_max_cycles=450, jfnk_iters=6, mg_levels=5, force=force,
        )
        converge_baseflow_chain(
            grid, root / "up", 0.725, up_alphas, flags,
            omp_threads=4, smooth_c1=True, sfd_after_alpha=4.35, phys_sfd_steps=280, jfnk_iters=6, mg_levels=5,
            seed_restart=seed_dir / "a4.00" / "restart.sav", force=force,
        )
        converge_baseflow_chain(
            grid, root / "down", 0.725, dn_alphas, flags,
            omp_threads=4, smooth_c1=True, sfd_after_alpha=4.25, phys_sfd_steps=280, jfnk_iters=6, mg_levels=5,
            seed_restart=root / "up" / "a4.60" / "restart.sav", force=force,
        )

    if only_baseflows:
        return

    # On 641x129 (640x128 interior cells -> 5 multigrid levels down to 40x8 matching 321x65's coarsest 40x8!),
    # 5L-W x 30 with dt*=0.16, K=5 (tau=0.80), m=14 converges inner steps while keeping each solve < 460s.
    fine_inner = dict(mg_levels=5, prec_cycles=30, krylov_dim=14, resolvent_dt=0.16, resolvent_steps=5)
    jobs: list[tuple[str, float, Path, Path]] = []
    for a in [4.38, 4.45, 4.52, 4.60]:
        up_sav = root / "up" / f"a{a:.2f}" / "restart.sav"
        dn_sav = root / "down" / f"a{a:.2f}" / "restart.sav"
        jobs.append(("up", a, up_sav, root / f"stab_up_a{a:.2f}"))
        if up_sav.exists() and dn_sav.exists():
            cl_u = read_base_cl(root / "up" / f"a{a:.2f}")
            cl_d = read_base_cl(root / "down" / f"a{a:.2f}")
            if abs(cl_u - cl_d) > 5.0e-4:
                jobs.append(("down", a, dn_sav, root / f"stab_down_a{a:.2f}"))

    if not assemble_only:
        sel = slice_jobs(jobs, index_range)
        print(f"  Running {len(sel)}/{len(jobs)} 641x129 5L-Wx30 stability jobs...", flush=True)
        for cname, a, sav, odir in sel:
            run_stability_point(
                grid, sav, odir, 0.725, a, flags,
                lin_bl_mode="full", **fine_inner, omp_threads=4, force=force,
            )
        if index_range is not None:
            return

    rows = []
    up_pts = []
    for a in up_alphas:
        du = root / "up" / f"a{a:.2f}"
        dd = root / "down" / f"a{a:.2f}"
        cl_u = read_base_cl(du)
        cl_d = read_base_cl(dd)
        xs_u = extract_surface_shock_and_sep(du / "surface.csv", 0.725)["xs_sonic"]
        xs_d = extract_surface_shock_and_sep(dd / "surface.csv", 0.725)["xs_sonic"]

        for cname, bdir, cl_v, xs_v in [("up", du, cl_u, xs_u), ("down", dd, cl_d, xs_d)]:
            if cname == "down" and abs(cl_u - cl_d) <= 5.0e-4:
                sdir = root / f"stab_up_a{a:.2f}"
            else:
                sdir = root / f"stab_{cname}_a{a:.2f}"
            c = load_stability_summary(sdir) if (sdir / "certificate.json").exists() else None
            if c is not None and cname == "up":
                up_pts.append(c)
            rf = int(c["osc_resolved"]) if c is not None else 0
            res_b = c["base_res_l2_vol"] if c is not None else (read_cached_base_res(bdir) or math.nan)
            rows.append({
                "mach": "0.725",
                "grid": "641x129",
                "chain": cname,
                "branch": "",
                "alpha_deg": f"{a:.2f}",
                "base_CL": f"{cl_v:.6f}",
                "up_down_dCL": f"{abs(cl_u - cl_d):.6f}",
                "base_CD": fmt_opt(c["base_CD"], ".6f") if c else "",
                "base_res_l2_vol": fmt_opt(res_b, ".4e"),
                "base_converged": str(int(res_b <= BASE_RES_TOL)) if math.isfinite(res_b) else "0",
                "xs_sonic": fmt_opt(xs_v, ".4f"),
                "up_down_dxs": fmt_opt(abs(xs_u - xs_d), ".4f"),
                "sep_frac": fmt_opt(c["sep_frac"], ".4f") if c else "",
                "resolved": str(rf) if c is not None else "0",
                "inner_iteration": "5L-W x30" if c is not None else "",
                "osc_sigma": fmt_opt(c["osc_sigma"], ".6f") if (c and rf) else "",
                "osc_omega": fmt_opt(c["osc_omega"], ".6f") if (c and rf) else "",
                "osc_strouhal": fmt_opt(c["osc_omega"] / (2.0 * math.pi), ".5f") if (c and rf) else "",
                "osc_prop_sigma": fmt_opt(c["osc_prop_sigma"], ".6f") if (c and rf) else "",
                "osc_prop_omega": fmt_opt(c["osc_prop_omega"], ".6f") if (c and rf) else "",
                "osc_prop_res": fmt_opt(c["osc_prop_res"], ".4e") if (c and rf) else "",
                "rq_sigma": fmt_opt(c["rq_sigma"], ".6f") if (c and rf) else "",
                "rq_omega": fmt_opt(c["rq_omega"], ".6f") if (c and rf) else "",
                "rq_res_J": fmt_opt(c["rq_res_J"], ".4e") if (c and rf) else "",
                "osc_res_l2": fmt_opt(c["osc_res_l2"], ".4e") if (c and rf) else "",
                "nearfield_frac": fmt_opt(c["osc_nearfield"], ".4f") if (c and rf) else "",
            })

    assign_continuation_branches(up_pts, prefix="F")
    br_by_a = {round(float(c["alpha_deg"]), 2): c["branch"] for c in up_pts}
    for r in rows:
        if r["chain"] == "up":
            r["branch"] = br_by_a.get(round(float(r["alpha_deg"]), 2), "F1")
        else:
            r["branch"] = br_by_a.get(round(float(r["alpha_deg"]), 2), "F1") if float(r["up_down_dCL"]) <= 5.0e-4 else "F_dn"

    out_csv = EXP_DIR / "naca0012_641x129_hopf_bracket.csv"
    with out_csv.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"  [641x129 Crossing] {interpolate_hopf_crossing(up_pts)}", flush=True)


# ---------------------------------------------------------------------------
# Sub-stage 4: Multi-Mach Hopf Anchors (M = 0.760 Crouch Bridge, 0.775, 0.800)
# ---------------------------------------------------------------------------
def stage_multi_mach(
    force: bool = False,
    only_mach: float | None = None,
    only_baseflows: bool = False,
    index_range: str | None = None,
    assemble_only: bool = False,
) -> None:
    print("\n=== [Stage 2.4] NACA 0012 Multi-Mach CONVERGED_INNER Hopf Anchors (M=0.760, 0.775, 0.800) ===", flush=True)
    grid = ensure_grid_321()
    flags = ["--bl_cwk", "0.25", "--bl_ckleb", "0.30"]

    campaigns = [
        (0.760, [2.50, 3.30, 3.65, 3.75, 3.85, 4.00], [3.65, 3.75, 3.85, 4.00], 3.60),
        (0.775, [2.50, 2.95, 3.12, 3.24, 3.36],       [2.95, 3.12, 3.24, 3.36], 3.00),
        (0.800, [1.40, 2.00, 2.20, 2.35, 2.55, 2.75], [2.20, 2.35, 2.55, 2.75], 2.15),
    ]

    stab_jobs = []
    for mach, all_a, track_a, sfd_a in campaigns:
        if only_mach is not None and abs(mach - only_mach) > 1e-4:
            continue
        bdir = RUN_DIR / f"M{round(mach*1000):04d}_321x65_postaudit" / "baseflows"
        if not assemble_only:
            converge_baseflow_chain(
                grid, bdir, mach, all_a, flags,
                omp_threads=4, smooth_c1=True, sfd_after_alpha=sfd_a, phys_sfd_steps=340, jfnk_iters=8, force=force,
            )
        for a in track_a:
            sav = bdir / f"a{a:.2f}" / "restart.sav"
            odir = RUN_DIR / f"M{round(mach*1000):04d}_321x65_postaudit" / f"stab_a{a:.2f}"
            stab_jobs.append((mach, a, sav, odir))

    if only_baseflows:
        return

    if not assemble_only:
        sel = slice_jobs(stab_jobs, index_range)
        print(f"  Running {len(sel)}/{len(stab_jobs)} multi-Mach CONVERGED_INNER stability jobs...", flush=True)
        for mach, a, sav, odir in sel:
            run_stability_point(
                grid, sav, odir, mach, a, flags,
                lin_bl_mode="full", krylov_dim=18, resolvent_dt=0.14, resolvent_steps=6,
                **CONVERGED_INNER, omp_threads=4, force=force,
            )
        if index_range is not None or only_mach is not None:
            return

    rows = []
    for mach, _, track_a, _ in campaigns:
        mroot = RUN_DIR / f"M{round(mach*1000):04d}_321x65_postaudit"
        mpts = []
        for a in track_a:
            odir = mroot / f"stab_a{a:.2f}"
            c = load_stability_summary(odir)
            if c["inner_4LW_unstable"] == 1 and (odir / "_fallback_2LVx80" / "certificate.json").exists():
                c = load_stability_summary(odir / "_fallback_2LVx80")
                c["inner_4LW_unstable"] = 1
                c["inner_iteration"] = "2L-V x80"
            else:
                c["inner_iteration"] = "4L-W x40"
            mpts.append(c)

        assign_continuation_branches(mpts, prefix=f"M{round(mach*1000):03d}_B")
        cr = interpolate_hopf_crossing(mpts)
        if cr["found"] == 1.0:
            a_lo, a_hi = cr["bracket_low_deg"], cr["bracket_high_deg"]
            lo_c = [p for p in mpts if abs(float(p["alpha_deg"]) - a_lo) < 1e-3][0]
            hi_sav = mroot / "baseflows" / f"a{a_hi:.2f}" / "restart.sav"
            same_ok, _ = verify_bracket_same_branch(
                grid, hi_sav, lo_c, mach, a_lo, 1.0e7, flags,
                mroot / f"revcheck_{a_hi:.2f}_to_{a_lo:.2f}",
            )
            if not same_ok:
                # Split branch label at the jump so cross-branch interpolation is forbidden
                for p in mpts:
                    if float(p["alpha_deg"]) >= a_hi - 1e-6:
                        p["branch"] = p["branch"] + "_jump"
                cr = interpolate_hopf_crossing(mpts)
        print(f"  [M={mach:.3f} Crossing] {cr}", flush=True)

        for c in mpts:
            rf = int(c["osc_resolved"])
            rows.append({
                "mach": f"{mach:.3f}",
                "grid": "321x65",
                "branch": c["branch"],
                "alpha_deg": f"{float(c['alpha_deg']):.2f}",
                "base_CL": f"{c['base_CL']:.6f}",
                "base_CD": f"{c['base_CD']:.6f}",
                "base_res_l2_vol": f"{c['base_res_l2_vol']:.4e}",
                "base_converged": str(c["base_converged"]),
                "xs_sonic": fmt_opt(c["xs_sonic"], ".4f"),
                "sep_frac": f"{c['sep_frac']:.4f}",
                "resolved": str(rf),
                "inner_iteration": c["inner_iteration"],
                "osc_sigma": fmt_opt(c["osc_sigma"], ".6f") if rf else "",
                "osc_omega": fmt_opt(c["osc_omega"], ".6f") if rf else "",
                "osc_strouhal": fmt_opt(c["osc_omega"] / (2.0 * math.pi), ".5f") if rf else "",
                "osc_prop_sigma": fmt_opt(c["osc_prop_sigma"], ".6f") if rf else "",
                "osc_prop_omega": fmt_opt(c["osc_prop_omega"], ".6f") if rf else "",
                "osc_prop_res": fmt_opt(c["osc_prop_res"], ".4e") if rf else "",
                "rq_sigma": fmt_opt(c["rq_sigma"], ".6f") if rf else "",
                "rq_omega": fmt_opt(c["rq_omega"], ".6f") if rf else "",
                "rq_res_J": fmt_opt(c["rq_res_J"], ".4e") if rf else "",
                "osc_res_l2": fmt_opt(c["osc_res_l2"], ".4e") if rf else "",
                "est_sigma": fmt_opt(c["est_sigma"], ".4f") if not rf else "",
                "est_omega": fmt_opt(c["est_omega"], ".4f") if not rf else "",
                "est_prop_res": fmt_opt(c["est_prop_res"], ".2e") if not rf else "",
                "nearfield_frac": fmt_opt(c["osc_nearfield"], ".4f") if rf else "",
            })

    out_csv = EXP_DIR / "naca0012_multi_mach_anchors.csv"
    with out_csv.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"  Wrote {out_csv}", flush=True)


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
    omp_threads: int = 4,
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


def stage_two_regime(
    force: bool = False,
    only_regime: str | None = None,
    only_baseflows: bool = False,
    index_range: str | None = None,
    assemble_only: bool = False,
) -> None:
    print("\n=== [Stage 2.5] Gate 4 Two-Regime CONVERGED_INNER Spectral Proof on Archived NAL c7.inp ===", flush=True)
    g_c7 = ensure_grid_c7()

    regimes = [
        ("cwk100_ck052_archival", ["--bl_cwk", "1.00", "--bl_ckleb", "0.52"],
         [3.50, 4.50, 4.80, 5.00, 5.40], [4.50, 4.80, 5.00, 5.40], 4.45),
        ("cwk025_ck052_physical", ["--bl_cwk", "0.25", "--bl_ckleb", "0.52"],
         [3.50, 4.45, 4.60, 4.68, 4.80], [4.45, 4.60, 4.68, 4.80], 4.40),
    ]

    dm_schedules = [
        ("1L_SG", ["--mg_levels", "1"]),
        ("2L_V",  ["--mg_levels", "2", "--mg_cycle", "V", "--mg_coarse_cfl", "3.5", "--mg_prolong_relax", "0.75"]),
        ("3L_V_32_16_4", ["--mg_levels", "3", "--mg_cycle", "custom", "--mg_custom_sweeps", "4,16,32"]),
    ]

    jobs = []
    for rname, rflags, all_a, track_a, sfd_a in regimes:
        if only_regime is not None and rname != only_regime:
            continue
        bdir = RUN_DIR / "two_regime_c7_postaudit" / rname / "baseflows"
        if not assemble_only:
            converge_baseflow_chain(
                g_c7, bdir, 0.725, all_a, rflags,
                omp_threads=4, smooth_c1=True, sfd_after_alpha=sfd_a, phys_sfd_steps=340, jfnk_iters=8, force=force,
            )
        for a in track_a:
            jobs.append((rname, rflags, a, bdir / f"a{a:.2f}" / "restart.sav",
                         RUN_DIR / "two_regime_c7_postaudit" / rname / f"stab_a{a:.2f}"))

    if only_baseflows:
        return

    if not assemble_only:
        sel = slice_jobs(jobs, index_range)
        print(f"  Running {len(sel)}/{len(jobs)} c7.inp CONVERGED_INNER + DM jobs...", flush=True)
        for rname, rflags, a, sav, sdir in sel:
            run_stability_point(
                g_c7, sav, sdir, 0.725, a, rflags,
                lin_bl_mode="full", krylov_dim=18, resolvent_dt=0.14, resolvent_steps=6,
                **CONVERGED_INNER, omp_threads=4, force=force,
            )
            for sname, sflags in dm_schedules:
                ddir = RUN_DIR / "two_regime_c7_postaudit" / rname / f"dm_{sname}_a{a:.2f}"
                run_dm_point(g_c7, sav, ddir, 0.725, a, rflags, sflags, krylov_dim=16, omp_threads=4, force=force)
        if index_range is not None or only_regime is not None:
            return

    rows = []
    for rname, rflags, _, track_a, _ in regimes:
        rroot = RUN_DIR / "two_regime_c7_postaudit" / rname
        rpts = []
        dm_by_a: dict[float, dict[str, float]] = {}
        for a in track_a:
            sdir = rroot / f"stab_a{a:.2f}"
            c = load_stability_summary(sdir)
            if c["inner_4LW_unstable"] == 1 and (sdir / "_fallback_2LVx80" / "certificate.json").exists():
                c = load_stability_summary(sdir / "_fallback_2LVx80")
                c["inner_4LW_unstable"] = 1
                c["inner_iteration"] = "2L-V x80"
            else:
                c["inner_iteration"] = "4L-W x40"
            rpts.append(c)
            dm_by_a[a] = {}
            for sname, sflags in dm_schedules:
                ddir = rroot / f"dm_{sname}_a{a:.2f}"
                dm_by_a[a][sname] = run_dm_point(g_c7, rroot / "baseflows" / f"a{a:.2f}" / "restart.sav",
                                                 ddir, 0.725, a, rflags, sflags, krylov_dim=16, omp_threads=4, force=False)

        assign_continuation_branches(rpts, prefix="C7_B")
        cr = interpolate_hopf_crossing(rpts)
        if cr["found"] == 1.0:
            a_lo, a_hi = cr["bracket_low_deg"], cr["bracket_high_deg"]
            lo_c = [p for p in rpts if abs(float(p["alpha_deg"]) - a_lo) < 1e-3][0]
            hi_sav = rroot / "baseflows" / f"a{a_hi:.2f}" / "restart.sav"
            same_ok, _ = verify_bracket_same_branch(
                g_c7, hi_sav, lo_c, 0.725, a_lo, 1.0e7, rflags,
                rroot / f"revcheck_{a_hi:.2f}_to_{a_lo:.2f}",
            )
            if not same_ok:
                for p in rpts:
                    if float(p["alpha_deg"]) >= a_hi - 1e-6:
                        p["branch"] = p["branch"] + "_jump"
                cr = interpolate_hopf_crossing(rpts)
        print(f"  [{rname} Crossing] {cr}", flush=True)

        for a, c in zip(track_a, rpts):
            rf = int(c["osc_resolved"])
            dm_vals = dm_by_a[a]
            rows.append({
                "regime": rname,
                "grid": "c7_nal_321x65",
                "mach": "0.725",
                "branch": c["branch"],
                "bl_cwk": rflags[1],
                "bl_ckleb": rflags[3],
                "alpha_deg": f"{a:.2f}",
                "base_CL": f"{c['base_CL']:.6f}",
                "base_CD": f"{c['base_CD']:.6f}",
                "base_res_l2_vol": f"{c['base_res_l2_vol']:.4e}",
                "base_converged": str(c["base_converged"]),
                "xs_sonic": fmt_opt(c["xs_sonic"], ".4f"),
                "sep_frac": f"{c['sep_frac']:.4f}",
                "resolved": str(rf),
                "inner_iteration": c["inner_iteration"],
                "fallback_used": "1" if c["inner_iteration"] == "2L-V x80" else "0",
                "phys_sigma": fmt_opt(c["osc_sigma"], ".6f") if rf else "",
                "phys_omega": fmt_opt(c["osc_omega"], ".6f") if rf else "",
                "phys_prop_sigma": fmt_opt(c["osc_prop_sigma"], ".6f") if rf else "",
                "phys_prop_omega": fmt_opt(c["osc_prop_omega"], ".6f") if rf else "",
                "phys_prop_res": fmt_opt(c["osc_prop_res"], ".4e") if rf else "",
                "rq_sigma": fmt_opt(c["rq_sigma"], ".6f") if rf else "",
                "rq_omega": fmt_opt(c["rq_omega"], ".6f") if rf else "",
                "rq_res_J": fmt_opt(c["rq_res_J"], ".4e") if rf else "",
                "real_resolved": str(c["real_resolved"]),
                "real_prop_sigma": fmt_opt(c["real_prop_sigma"], ".6f") if c["real_resolved"] else "",
                "est_sigma": fmt_opt(c["est_sigma"], ".4f") if not rf else "",
                "est_omega": fmt_opt(c["est_omega"], ".4f") if not rf else "",
                "est_prop_res": fmt_opt(c["est_prop_res"], ".2e") if not rf else "",
                "abs_mu_1L_SG": f"{dm_vals['1L_SG']:.6f}",
                "abs_mu_2L_V": f"{dm_vals['2L_V']:.6f}",
                "abs_mu_3L_V_32_16_4": f"{dm_vals['3L_V_32_16_4']:.6f}",
            })

    out_csv = EXP_DIR / "two_regime_c7_hopf_vs_dm.csv"
    with out_csv.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"  Wrote {out_csv}", flush=True)


# ---------------------------------------------------------------------------
# Sub-stage 6: Gate 5 Equilibrium-Seeded, Inner-Converged BDF2 URANS Verification
# ---------------------------------------------------------------------------
def _fit_linear_growth_from_equilibrium(t: np.ndarray, cl: np.ndarray) -> tuple[float, float]:
    """Least-squares fit CL(t) - CL(0) = e^{sigma t}(a cos wt + b sin wt) + c in the small-amplitude linear window."""
    from scipy.optimize import least_squares

    dev = cl - float(cl[0])
    env = np.maximum.accumulate(np.abs(dev))
    idx = np.where((env >= 3.0e-6) & (env <= 1.5e-3))[0]
    if len(idx) < 40:
        return math.nan, math.nan
    i0, i1 = int(idx[0]), int(idx[-1])
    tt, yy = t[i0:i1 + 1], dev[i0:i1 + 1]
    if float(tt[-1] - tt[0]) < 12.0:
        return math.nan, math.nan

    def model(p: np.ndarray) -> np.ndarray:
        s, w, a, b, c = p
        e = np.exp(s * (tt - tt[-1]))
        return e * (a * np.cos(w * (tt - tt[-1])) + b * np.sin(w * (tt - tt[-1]))) + c

    best = None
    hi = 1.5e-3
    for w0 in (0.3, 0.5, 0.7, 0.9):
        for s0 in (0.05, 0.15, 0.3):
            r = least_squares(
                lambda p: model(p) - yy,
                [s0, w0, float(yy[-1]), float(yy[-1]), 0.0],
                x_scale=[0.1, 0.1, hi, hi, hi],
            )
            if best is None or r.cost < best.cost:
                best = r
    assert best is not None
    return float(best.x[0]), abs(float(best.x[1]))


def _load_phys_rows(ph_csv: Path) -> tuple[str, list[list[float]]]:
    lines = ph_csv.read_text().splitlines()
    hdr = lines[0]
    ncol = hdr.count(",")
    rows = [[float(x) for x in ln.split(",")] for ln in lines[1:] if ln.count(",") == ncol]
    return hdr, rows


def stage_stuart_landau(
    force: bool = False,
    index_range: str | None = None,
    assemble_only: bool = False,
) -> None:
    print("\n=== [Stage 2.6] Gate 5 Equilibrium-Seeded Inner-Converged (4L-W x 40) BDF2 URANS at M=0.725 (PROVISIONAL) ===", flush=True)
    grid = ensure_grid_321()
    flags = ["--bl_cwk", "0.25", "--bl_ckleb", "0.30"]
    root = RUN_DIR / "m0725_321x65_postaudit"
    states = _prepare_m0725_branch_equilibria(grid, root, flags, force=False)
    by_ba = {(br, round(a, 2)): bdir for (br, a, bdir) in states}

    # Per Issue #2 16:09Z plan: run 4.66 B, 4.70 A, and 4.68 B directly from their converged equilibria;
    # reuse audit_m0725_urans_* for 4.80 C (skipping re-run of 4.80 C and 4.90 C).
    urans_cases = [
        ("B", 4.66, [250]),        # pre-onset on Branch B (t* = 35.0)
        ("A", 4.70, [250]),        # coexisting stable Branch A at 4.70 (t* = 35.0)
        ("B", 4.68, [400, 450]),   # post-onset on Branch B (t* = 119.0)
    ]

    seg_jobs: list[tuple[str, float, int, int, list[int]]] = []
    for br, a, seg_list in urans_cases:
        for s_idx, s_steps in enumerate(seg_list):
            seg_jobs.append((br, a, s_idx, s_steps, seg_list))

    if not assemble_only:
        sel = slice_jobs(seg_jobs, index_range)
        print(f"  Running {len(sel)}/{len(seg_jobs)} URANS 4L-Wx40 segments...", flush=True)
        for br, a, s_idx, s_steps, seg_list in sel:
            udir = RUN_DIR / "urans_eq_converged_m0725" / f"{br}_a{a:.2f}"
            sdir = udir / f"seg_{s_idx}"
            if s_idx == 0:
                seed_sav = by_ba[(br, round(a, 2))] / "restart.sav"
            else:
                seed_sav = udir / f"seg_{s_idx - 1}" / "restart.sav"
            sph = sdir / "phys_history.csv"
            if not sph.exists() or not (sdir / "restart.sav").exists() or force:
                t0 = time.time()
                cmd = [
                    str(SOLVER),
                    "--grid", str(grid),
                    "--restart", str(seed_sav),
                    "--out_dir", str(sdir),
                    "--mach", "0.7250",
                    "--alpha", f"{a:.4f}",
                    "--reynolds", "1.0e7",
                    "--farfield_vortex", "false",
                    "--smooth_c1", "true",
                    "--bl_cwk", "0.25",
                    "--bl_ckleb", "0.30",
                    "--mg_levels", "4",
                    "--mg_cycle", "W",
                    "--mg_max_rel_change", "0.25",
                    "--fmg", "false",
                    "--dual_time_dt", "0.1400",
                    "--physical_steps", str(s_steps),
                    "--inner_cycles", "40",
                    "--inner_res_tol", "0",
                    "--print_every", "200",
                ]
                run_solver(cmd, sdir / "urans.log", omp_threads=4)
                print(f"  [URANS 4L-Wx40] {br} a={a:.2f} seg={s_idx} ({s_steps} steps) finished in {time.time()-t0:.1f}s", flush=True)

            # Concatenate completed segments whenever the final segment of this case is present
            if all((udir / f"seg_{k}" / "phys_history.csv").exists() for k in range(len(seg_list))):
                t_off = 0.0
                step_off = 0
                hdr_out = ""
                merged: list[list[float]] = []
                for k in range(len(seg_list)):
                    hdr_k, rows_k = _load_phys_rows(udir / f"seg_{k}" / "phys_history.csv")
                    hdr_out = hdr_k
                    add_step = 0 if (rows_k and rows_k[0][0] > step_off) else step_off
                    add_t = 0.0 if (rows_k and rows_k[0][1] > t_off) else t_off
                    for row in rows_k:
                        r_copy = list(row)
                        r_copy[0] = row[0] + add_step
                        r_copy[1] = row[1] + add_t
                        merged.append(r_copy)
                    if rows_k:
                        step_off = int(round(merged[-1][0]))
                        t_off = float(merged[-1][1])
                lines_out = [hdr_out] + [",".join(f"{v:.10g}" if i > 0 else f"{int(round(v))}" for i, v in enumerate(r)) for r in merged]
                (udir / "phys_history.csv").write_text("\n".join(lines_out) + "\n")

        if index_range is not None:
            return

    u_res = []
    for br, a, seg_list in urans_cases:
        udir = RUN_DIR / "urans_eq_converged_m0725" / f"{br}_a{a:.2f}"
        ph_csv = udir / "phys_history.csv"
        _, raw_rows = _load_phys_rows(ph_csv)
        data = np.array(raw_rows)
        t_arr, cl_arr, cd_arr = data[:, 1], data[:, 8], data[:, 9]
        z_arr = np.zeros_like(cl_arr)
        stats = compute_urans_cycle_locked_stats(t_arr, cl_arr, cd_arr, z_arr, z_arr, z_arr)
        lin_sig, lin_om = _fit_linear_growth_from_equilibrium(t_arr, cl_arr)
        dcl_ptp = float(stats["dCL_ptp"])
        dcl_amp = 0.5 * dcl_ptp
        max_dev = float(np.max(np.abs(cl_arr - cl_arr[0])))
        if dcl_ptp >= 5.0e-3 and int(stats["n_periods_win"]) >= 1:
            status = "nonlinear_excursion"
        elif max_dev >= 5.0e-3 or (math.isfinite(lin_sig) and lin_sig > 0.01):
            status = "growing_from_eq"
        else:
            status = "damped_equilibrium"

        u_res.append({
            "mach": "0.725",
            "branch": br,
            "alpha_deg": a,
            "inner_iteration": "4L-W x40 (dt*=0.14)",
            "CL_eq_start": float(cl_arr[0]),
            "t_star_end": float(t_arr[-1]),
            "lin_fit_sigma": lin_sig,
            "lin_fit_omega": lin_om,
            "CL_mean": float(stats["CL_mean"]),
            "CD_mean": float(stats["CD_mean"]),
            "dCL_ptp": dcl_ptp,
            "dCL_half_amp": dcl_amp,
            "dCL_half_amp_sq": dcl_amp * dcl_amp,
            "T_star": float(stats["T_star"]),
            "omega_lc": float(stats["f_bar_tp2485"]),
            "strouhal_lc": float(stats["strouhal_fc_U"]),
            "n_periods_win": int(stats["n_periods_win"]),
            "status": status,
            "_ts": list(zip(t_arr[::2], cl_arr[::2], cd_arr[::2])),
        })

    # Include CLAUDE-39175c0a's already-completed 4.80 C equilibrium-seeded 4L-Wx40 run (dt*=0.10) without re-running
    audit_fit_p = EXP_DIR / "audit_m0725_urans_fit.json"
    audit_ts_p = EXP_DIR / "audit_m0725_urans_timeseries.csv"
    if audit_fit_p.exists() and audit_ts_p.exists():
        afit = json.loads(audit_fit_p.read_text())["eq480"]
        ats = [(float(r["t_star"]), float(r["CL"]), 0.0) for r in csv.DictReader(audit_ts_p.open()) if r["case"] == "eq480"]
        dcl_480 = float(afit["tail_dCL_ptp"])
        om_480 = float(afit["tail_omega_fft"])
        u_res.append({
            "mach": "0.725",
            "branch": "C",
            "alpha_deg": 4.80,
            "inner_iteration": "4L-W x40 (audit eq480, dt*=0.10)",
            "CL_eq_start": float(afit["CL_start"]),
            "t_star_end": float(afit["t_star_end"]),
            "lin_fit_sigma": float(afit["fit_sigma"]),
            "lin_fit_omega": float(afit["fit_omega"]),
            "CL_mean": float(afit["tail_CL_mean"]),
            "CD_mean": 0.0,
            "dCL_ptp": dcl_480,
            "dCL_half_amp": 0.5 * dcl_480,
            "dCL_half_amp_sq": (0.5 * dcl_480) ** 2,
            "T_star": (2.0 * math.pi / om_480) if om_480 > 0 else 0.0,
            "omega_lc": om_480,
            "strouhal_lc": om_480 / (2.0 * math.pi),
            "n_periods_win": 1,
            "status": "nonlinear_excursion",
            "_ts": ats,
        })

    # Assess honestly whether the saturated regime obeys small-amplitude single-harmonic Stuart-Landau scaling
    lc_pts = [r for r in u_res if r["status"] in ("limit_cycle", "nonlinear_excursion")]
    # Check whether saturated frequency stays within 35% of linear Hopf frequency (~0.67) or drops to slow-scale relaxation
    slow_scale = any(r["omega_lc"] > 0.0 and r["omega_lc"] < 0.40 for r in lc_pts)
    fit_info: dict[str, Any] = {
        "provisional": True,
        "protocol": "equilibrium_seeded_4LWx40",
        "n_cases": len(u_res),
        "n_saturated_oscillating": len(lc_pts),
        "stuart_landau_valid": bool(len(lc_pts) >= 3 and not slow_scale),
        "nonlinear_regime": (
            "large_amplitude_slow_scale_relaxation_not_stuart_landau"
            if slow_scale
            else ("small_amplitude_periodic" if lc_pts else "linear_phase_only")
        ),
        "cases": [
            {
                "branch": r["branch"],
                "alpha_deg": r["alpha_deg"],
                "CL_eq_start": r["CL_eq_start"],
                "lin_fit_sigma": r["lin_fit_sigma"] if math.isfinite(r["lin_fit_sigma"]) else None,
                "lin_fit_omega": r["lin_fit_omega"] if math.isfinite(r["lin_fit_omega"]) else None,
                "tail_dCL_ptp": r["dCL_ptp"],
                "tail_omega": r["omega_lc"],
                "status": r["status"],
            }
            for r in u_res
        ],
    }
    print(f"  [Equilibrium-Seeded URANS Summary] {json.dumps(fit_info, indent=2)}", flush=True)

    out_csv = EXP_DIR / "stuart_landau_urans_m0725.csv"
    with out_csv.open("w", newline="") as f:
        fieldnames = [
            "mach", "branch", "alpha_deg", "inner_iteration", "CL_eq_start", "t_star_end",
            "lin_fit_sigma", "lin_fit_omega", "CL_mean", "CD_mean",
            "dCL_ptp", "dCL_half_amp", "dCL_half_amp_sq", "T_star",
            "omega_lc", "strouhal_lc", "n_periods_win", "status",
        ]
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in u_res:
            w.writerow({
                "mach": r["mach"],
                "branch": r["branch"],
                "alpha_deg": f"{r['alpha_deg']:.2f}",
                "inner_iteration": r["inner_iteration"],
                "CL_eq_start": f"{r['CL_eq_start']:.6f}",
                "t_star_end": f"{r['t_star_end']:.2f}",
                "lin_fit_sigma": fmt_opt(r["lin_fit_sigma"], ".6f"),
                "lin_fit_omega": fmt_opt(r["lin_fit_omega"], ".6f"),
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
        w.writerow(["branch", "alpha_deg", "t_star", "CL", "CD"])
        for r in u_res:
            for t_v, cl_v, cd_v in r["_ts"]:
                w.writerow([r["branch"], f"{r['alpha_deg']:.2f}", f"{t_v:.4f}", f"{cl_v:.6f}", f"{cd_v:.6f}"])

    (EXP_DIR / "stuart_landau_fit_m0725.json").write_text(json.dumps(fit_info, indent=2))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument(
        "--stage",
        default="all",
        choices=[
            "all", "g1_baseflow", "m0725_curve", "smooth_width_study",
            "fine_641", "multi_mach", "two_regime", "stuart_landau",
        ],
    )
    ap.add_argument("--mach", type=float, default=None)
    ap.add_argument("--regime", type=str, default=None)
    ap.add_argument("--width", type=float, default=None)
    ap.add_argument("--only-baseflows", action="store_true")
    ap.add_argument("--index-range", type=str, default=None)
    ap.add_argument("--assemble-only", action="store_true")
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    EXP_DIR.mkdir(parents=True, exist_ok=True)
    if args.stage in ("all", "g1_baseflow"):
        stage_g1_baseflow(args.force)
    if args.stage in ("all", "m0725_curve"):
        stage_m0725_curve(args.force, args.only_baseflows, args.index_range, args.assemble_only)
    if args.stage in ("all", "smooth_width_study"):
        stage_smooth_width_study(args.force, args.only_baseflows, args.width, args.index_range, args.assemble_only)
    if args.stage in ("all", "fine_641"):
        stage_fine_641(args.force, args.only_baseflows, args.index_range, args.assemble_only)
    if args.stage in ("all", "multi_mach"):
        stage_multi_mach(args.force, args.mach, args.only_baseflows, args.index_range, args.assemble_only)
    if args.stage in ("all", "two_regime"):
        stage_two_regime(args.force, args.regime, args.only_baseflows, args.index_range, args.assemble_only)
    if args.stage in ("all", "stuart_landau"):
        stage_stuart_landau(args.force, args.index_range, args.assemble_only)


if __name__ == "__main__":
    main()
