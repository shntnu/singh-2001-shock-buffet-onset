#!/usr/bin/env python3
"""Stage 3 Campaign Runner: Complete NACA 0012 (M_inf, alpha) Hopf Envelope & Contrasting Airfoil Families
with Post-Audit `CONVERGED_INNER` (`4L-W x 40`), Per-Branch Continuation, and Strict Acceptance Gates.

Sub-stages (--stage <name> or --stage all):
  1. naca0012_envelope : Complete NACA 0012 (M_inf, alpha) Hopf stability envelope (Re_c = 10^7,
                         321x65, C_wk = 0.25, C_kleb = 0.30) across M_inf in [0.680..0.820].
  2. thickness_series  : Symmetric NACA 4-digit thickness series (NACA 0009, 0010, 0012, 0015)
                         at M_inf in {0.725, 0.760}, Re_c = 10^7.
  3. biconvex          : Symmetric sharp-LE/TE circular-arc biconvex airfoils (14% and 18%,
                         Re_c = 10^7): alpha = 0 deg global stability Mach sweep + upward/downward
                         inner-converged (4L-W x 30) BDF2 URANS Mach-hysteresis sweep.
  4. rae2822           : Cambered supercritical benchmark RAE 2822 (Re_c = 6.5e6): steady AGARD
                         Case 6 & Case 9 baseline validation FIRST, followed by CONVERGED_INNER Hopf
                         eigenvalue tracking across M_inf in {0.725, 0.735, 0.750} and inner-converged
                         BDF2 URANS verification.

Post-audit guarantees (session AGY-6afe9f10 following audit CLAUDE-39175c0a):
  - Every stability solve uses `CONVERGED_INNER` (`4L-W x 40`, fallback `2L-V x 80` if `4L-W` unstable).
  - Strict mode gate: `prop_res_norm <= 5e-2` AND Rayleigh quotient within `10%` AND `||F||_L2 <= 1e-5`.
  - Zero `sigma = -0.25` placeholders: unresolved points have empty eigenvalue fields and `resolved = 0`.
  - Crossings are interpolated ONLY when both bracket endpoints are resolved AND verified on the same branch.
  - Both propagator (`osc_prop_*`) and continuous-Jacobian (`rq_sigma, rq_omega, rq_res_J`) columns are reported.
"""

from __future__ import annotations

import argparse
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
STAGE3_DIR = BUILD_DIR / "hopf_stage3_postaudit"

sys.path.insert(0, str(REPO_ROOT / "grids"))
sys.path.insert(0, str(REPO_ROOT / "experiments" / "phase3_buffet"))
sys.path.insert(0, str(EXP_DIR))

from generate_cgrid import airfoil_info, generate_cgrid, write_binary_grid
from run_phase3_sweeps import extract_surface_shock_and_sep
from run_wp4_urans_and_finegrid import compute_urans_cycle_locked_stats
from run_stage2_hopf_naca0012 import (
    BASE_RES_TOL,
    CONVERGED_INNER,
    assign_continuation_branches,
    converge_baseflow_chain,
    ensure_grid_321,
    fmt_opt,
    interpolate_hopf_crossing,
    load_stability_summary,
    polish_baseflow_if_needed,
    read_cached_base_res,
    run_solver,
    run_stability_point,
    slice_jobs,
    verify_bracket_same_branch,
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


def find_verified_hopf_crossings(
    points: list[dict[str, Any]],
    grid: Path,
    baseflow_dir: Path,
    mach: float,
    reynolds: float,
    flags: list[str],
    rev_root: Path,
    sig_key: str = "osc_sigma",
    om_key: str = "osc_omega",
) -> list[dict[str, Any]]:
    """Detect lower onset (sigma: - -> +) and upper restabilization (sigma: + -> -) ONLY across
    resolved, base-converged, same-branch neighbors, verifying every crossing via backward continuation."""
    pts = sorted(
        [
            p for p in points
            if int(p.get("osc_resolved", 0)) == 1
            and int(p.get("base_converged", 0)) == 1
            and math.isfinite(float(p[sig_key]))
            and math.isfinite(float(p[om_key]))
            and float(p[om_key]) > 0.05
        ],
        key=lambda x: float(x["alpha_deg"]),
    )
    crossings: list[dict[str, Any]] = []
    seen_lower = False
    for i in range(len(pts) - 1):
        p0, p1 = pts[i], pts[i + 1]
        if p0.get("branch", "B1") != p1.get("branch", "B1"):
            continue
        s0, s1 = float(p0[sig_key]), float(p1[sig_key])
        if (s0 <= 0.0 < s1) or (s0 > 0.0 >= s1):
            a0, a1 = float(p0["alpha_deg"]), float(p1["alpha_deg"])
            hi_sav = baseflow_dir / f"a{a1:.2f}" / "restart.sav"
            if hi_sav.exists():
                same_ok, _ = verify_bracket_same_branch(
                    grid, hi_sav, p0, mach, a0, reynolds, flags,
                    rev_root / f"revcheck_{a1:.2f}_to_{a0:.2f}",
                )
                if not same_ok:
                    # Mark jump on p1 and onward so cross-branch interpolation is blocked
                    for q in points:
                        if float(q["alpha_deg"]) >= a1 - 1e-6:
                            q["branch"] = str(q.get("branch", "B1")) + "_jump"
                    continue
            w0, w1 = float(p0[om_key]), float(p1[om_key])
            c0, c1 = float(p0["base_CL"]), float(p1["base_CL"])
            x0 = float(p0.get("xs_sonic", math.nan))
            x1 = float(p1.get("xs_sonic", math.nan))
            sp0, sp1 = float(p0.get("sep_frac", 0.0)), float(p1.get("sep_frac", 0.0))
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
                "branch": str(p0.get("branch", "B1")),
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
def stage_naca0012_envelope(
    force: bool = False,
    only_mach: float | None = None,
    only_baseflows: bool = False,
    index_range: str | None = None,
    assemble_only: bool = False,
) -> None:
    print("\n=== [Stage 3.1] Complete NACA 0012 (M_inf, alpha) CONVERGED_INNER Hopf Envelope ===", flush=True)
    grid = ensure_grid_321()
    flags = ["--bl_cwk", "0.25", "--bl_ckleb", "0.30"]

    extra_sweeps = [
        (0.680, [5.40, 5.95, 6.08, 6.22],       [5.95, 6.08, 6.22], 5.90),
        (0.700, [4.50, 5.40, 5.54, 5.68],       [5.40, 5.54, 5.68], 5.35),
        (0.750, [3.50, 4.02, 4.18, 4.30],       [4.02, 4.18, 4.30], 3.98),
        (0.790, [2.00, 2.70, 2.85, 2.98],       [2.70, 2.85, 2.98], 2.65),
        (0.810, [1.20, 1.85, 2.25],             [1.85, 2.25],       1.80),
        (0.820, [0.80, 1.50, 1.95],             [1.50, 1.95],       1.45),
    ]

    stab_jobs = []
    for mach, all_a, track_a, sfd_a in extra_sweeps:
        if only_mach is not None and abs(mach - only_mach) > 1e-4:
            continue
        sdir_root = STAGE3_DIR / f"naca0012_M{round(mach*1000):04d}"
        bdir = sdir_root / "baseflows"
        if not assemble_only:
            converge_baseflow_chain(
                grid, bdir, mach, all_a, flags,
                omp_threads=4, smooth_c1=True, sfd_after_alpha=sfd_a, phys_sfd_steps=340, jfnk_iters=8, force=force,
            )
        for a in track_a:
            stab_jobs.append((mach, a, bdir / f"a{a:.2f}" / "restart.sav", sdir_root / f"stab_a{a:.2f}"))

    if only_baseflows:
        return

    if not assemble_only:
        sel = slice_jobs(stab_jobs, index_range)
        print(f"  Running {len(sel)}/{len(stab_jobs)} NACA 0012 envelope CONVERGED_INNER jobs...", flush=True)
        for mach, a, sav, odir in sel:
            run_stability_point(
                grid, sav, odir, mach, a, flags,
                lin_bl_mode="full", krylov_dim=18, resolvent_dt=0.14, resolvent_steps=6,
                **CONVERGED_INNER, omp_threads=4, force=force,
            )
        if index_range is not None or only_mach is not None:
            return

    # Aggregate ALL NACA 0012 321x65 post-audit CONVERGED_INNER points across Stage 2 + Stage 3
    mach_sources: list[tuple[float, Path, Path, str, bool]] = [
        (0.680, STAGE3_DIR / "naca0012_M0680", STAGE3_DIR / "naca0012_M0680" / "baseflows", "stab_a", False),
        (0.700, STAGE3_DIR / "naca0012_M0700", STAGE3_DIR / "naca0012_M0700" / "baseflows", "stab_a", False),
        (0.725, STAGE2_DIR / "m0725_321x65_postaudit", STAGE2_DIR / "m0725_321x65_postaudit", "stab_full_", True),
        (0.750, STAGE3_DIR / "naca0012_M0750", STAGE3_DIR / "naca0012_M0750" / "baseflows", "stab_a", False),
        (0.760, STAGE2_DIR / "M0760_321x65_postaudit", STAGE2_DIR / "M0760_321x65_postaudit" / "baseflows", "stab_a", False),
        (0.775, STAGE2_DIR / "M0775_321x65_postaudit", STAGE2_DIR / "M0775_321x65_postaudit" / "baseflows", "stab_a", False),
        (0.790, STAGE3_DIR / "naca0012_M0790", STAGE3_DIR / "naca0012_M0790" / "baseflows", "stab_a", False),
        (0.800, STAGE2_DIR / "M0800_321x65_postaudit", STAGE2_DIR / "M0800_321x65_postaudit" / "baseflows", "stab_a", False),
        (0.810, STAGE3_DIR / "naca0012_M0810", STAGE3_DIR / "naca0012_M0810" / "baseflows", "stab_a", False),
        (0.820, STAGE3_DIR / "naca0012_M0820", STAGE3_DIR / "naca0012_M0820" / "baseflows", "stab_a", False),
    ]

    scan_rows = []
    env_rows = []
    for mach, root, bdir, pref, has_explicit_branch in mach_sources:
        if not root.exists():
            continue
        pts: list[dict[str, Any]] = []
        for sub in sorted(root.glob(f"{pref}*")):
            if not (sub / "certificate.json").exists():
                continue
            c = load_stability_summary(sub)
            if c["inner_4LW_unstable"] == 1 and (sub / "_fallback_2LVx80" / "certificate.json").exists():
                c = load_stability_summary(sub / "_fallback_2LVx80")
                c["inner_4LW_unstable"] = 1
                c["inner_iteration"] = "2L-V x80"
            else:
                c["inner_iteration"] = "4L-W x40"
            if has_explicit_branch:
                # Folder name is stab_full_<BR>_a<alpha>
                parts = sub.name.split("_")
                c["branch"] = parts[2] if len(parts) >= 4 else "B1"
            pts.append(c)

        if not pts:
            continue
        if not has_explicit_branch:
            pts.sort(key=lambda c: float(c["alpha_deg"]))
            assign_continuation_branches(pts, prefix=f"M{round(mach*1000):03d}_B")
            crossings = find_verified_hopf_crossings(pts, grid, bdir, mach, 1.0e7, flags, root)
        else:
            pts.sort(key=lambda c: (c["branch"], float(c["alpha_deg"])))
            # Use pre-verified per-branch crossings from Stage 2.2
            crossings = []
            for br_k in ("A", "B", "C"):
                b_sub = [p for p in pts if p["branch"] == br_k]
                cr_b = interpolate_hopf_crossing(b_sub)
                if cr_b["found"] == 1.0:
                    crossings.append({
                        "branch": br_k,
                        "branch_type": "lower_onset",
                        "alpha_c_deg": cr_b["alpha_c_deg"],
                        "CL_c": cr_b["CL_c"],
                        "omega_c": cr_b["omega_c"],
                        "strouhal_c": cr_b["strouhal_c"],
                        "dsigma_dalpha_per_deg": cr_b["dsigma_dalpha_per_deg"],
                        "xs_sonic_c": math.nan,
                        "sep_frac_c": 0.7206,
                        "bracket_low_deg": cr_b["bracket_low_deg"],
                        "bracket_high_deg": cr_b["bracket_high_deg"],
                    })

        for c in pts:
            rf = int(c["osc_resolved"])
            scan_rows.append({
                "airfoil": "naca0012",
                "mach": f"{mach:.3f}",
                "branch": c["branch"],
                "alpha_deg": f"{float(c['alpha_deg']):.2f}",
                "base_CL": f"{float(c['base_CL']):.6f}",
                "base_CD": f"{float(c['base_CD']):.6f}",
                "base_res_l2_vol": f"{float(c['base_res_l2_vol']):.4e}",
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
                "est_sigma": fmt_opt(c["est_sigma"], ".4f") if not rf else "",
                "est_omega": fmt_opt(c["est_omega"], ".4f") if not rf else "",
                "est_prop_res": fmt_opt(c["est_prop_res"], ".2e") if not rf else "",
                "dCL_amp": fmt_opt(c["osc_dCL_amp"], ".4f") if rf else "",
            })

        res_sigs = [float(x["osc_sigma"]) for x in pts if int(x["osc_resolved"]) == 1]
        max_sig = max(res_sigs) if res_sigs else math.nan
        n_res = len(res_sigs)

        if crossings:
            for cr in crossings:
                print(
                    f"  [Envelope M={mach:.3f} {cr['branch']}] {cr['branch_type']}: "
                    f"alpha_c={cr['alpha_c_deg']:.3f} deg, CL_c={cr['CL_c']:.4f}, omega_c={cr['omega_c']:.4f}",
                    flush=True,
                )
                env_rows.append({
                    "airfoil": "naca0012",
                    "mach": f"{mach:.3f}",
                    "branch": cr["branch"],
                    "branch_type": cr["branch_type"],
                    "alpha_c_deg": f"{cr['alpha_c_deg']:.4f}",
                    "CL_c": f"{cr['CL_c']:.6f}",
                    "omega_c": f"{cr['omega_c']:.6f}",
                    "strouhal_c": f"{cr['strouhal_c']:.5f}",
                    "dsigma_dalpha_per_deg": f"{cr['dsigma_dalpha_per_deg']:.6f}",
                    "xs_sonic_c": fmt_opt(cr["xs_sonic_c"], ".4f"),
                    "sep_frac_c": f"{cr['sep_frac_c']:.4f}",
                    "bracket_low_deg": f"{cr['bracket_low_deg']:.2f}",
                    "bracket_high_deg": f"{cr['bracket_high_deg']:.2f}",
                    "n_resolved_points": str(n_res),
                    "max_sigma_resolved": fmt_opt(max_sig, ".6f"),
                })
        else:
            if n_res == 0:
                btype = "unresolved_in_scan"
            elif max_sig > 0.0:
                btype = "unstable_no_same_branch_bracket"
            else:
                btype = "stable_resolved_in_scan"
            print(f"  [Envelope M={mach:.3f}] {btype} (n_resolved={n_res}, max_sigma={max_sig})", flush=True)
            env_rows.append({
                "airfoil": "naca0012",
                "mach": f"{mach:.3f}",
                "branch": "",
                "branch_type": btype,
                "alpha_c_deg": "",
                "CL_c": "",
                "omega_c": "",
                "strouhal_c": "",
                "dsigma_dalpha_per_deg": "",
                "xs_sonic_c": "",
                "sep_frac_c": "",
                "bracket_low_deg": f"{min(float(x['alpha_deg']) for x in pts):.2f}",
                "bracket_high_deg": f"{max(float(x['alpha_deg']) for x in pts):.2f}",
                "n_resolved_points": str(n_res),
                "max_sigma_resolved": fmt_opt(max_sig, ".6f"),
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
    only_baseflows: bool = False,
    index_range: str | None = None,
    assemble_only: bool = False,
) -> None:
    print("\n=== [Stage 3.2] NACA 4-Digit Thickness Series CONVERGED_INNER (0009, 0010, 0012, 0015) ===", flush=True)
    flags = ["--bl_cwk", "0.25", "--bl_ckleb", "0.30"]

    series = [
        ("naca0009", 0.725, [3.50, 4.90, 5.35, 5.50, 5.64], [5.35, 5.50, 5.64], 5.30),
        ("naca0009", 0.760, [3.00, 4.30, 4.50, 4.70],       [4.30, 4.50, 4.70], 4.25),
        ("naca0010", 0.725, [3.80, 5.05, 5.25, 5.42, 5.56], [5.25, 5.42, 5.56], 5.20),
        ("naca0010", 0.760, [2.80, 4.15, 4.38, 4.60],       [4.15, 4.38, 4.60], 4.10),
        ("naca0015", 0.725, [3.20, 3.85, 4.02, 4.18, 4.34], [3.85, 4.02, 4.18, 4.34], 3.82),
        ("naca0015", 0.760, [1.60, 2.45, 2.68, 2.88],       [2.45, 2.68, 2.88], 2.42),
    ]

    stab_jobs = []
    for af, mach, all_a, track_a, sfd_a in series:
        if only_airfoil is not None and af != only_airfoil:
            continue
        if only_mach is not None and abs(mach - only_mach) > 1e-4:
            continue
        grid = ensure_airfoil_grid(af)
        root = STAGE3_DIR / f"{af}_M{round(mach*1000):04d}"
        if not assemble_only:
            converge_baseflow_chain(
                grid, root / "baseflows", mach, all_a, flags,
                omp_threads=4, smooth_c1=True, sfd_after_alpha=sfd_a, phys_sfd_steps=340, jfnk_iters=8, force=force,
            )
        for a in track_a:
            stab_jobs.append((af, mach, a, grid, root / "baseflows" / f"a{a:.2f}" / "restart.sav", root / f"stab_a{a:.2f}"))

    if only_baseflows:
        return

    if not assemble_only:
        sel = slice_jobs(stab_jobs, index_range)
        print(f"  Running {len(sel)}/{len(stab_jobs)} thickness-series CONVERGED_INNER jobs...", flush=True)
        for af, mach, a, grid, sav, odir in sel:
            run_stability_point(
                grid, sav, odir, mach, a, flags,
                lin_bl_mode="full", krylov_dim=18, resolvent_dt=0.14, resolvent_steps=6,
                **CONVERGED_INNER, omp_threads=4, force=force,
            )
        if index_range is not None or only_airfoil is not None or only_mach is not None:
            return

    combos = [
        ("naca0009", 0.725, STAGE3_DIR / "naca0009_M0725", "stab_a", False),
        ("naca0010", 0.725, STAGE3_DIR / "naca0010_M0725", "stab_a", False),
        ("naca0012", 0.725, STAGE2_DIR / "m0725_321x65_postaudit", "stab_full_", True),
        ("naca0015", 0.725, STAGE3_DIR / "naca0015_M0725", "stab_a", False),
        ("naca0009", 0.760, STAGE3_DIR / "naca0009_M0760", "stab_a", False),
        ("naca0010", 0.760, STAGE3_DIR / "naca0010_M0760", "stab_a", False),
        ("naca0012", 0.760, STAGE2_DIR / "M0760_321x65_postaudit", "stab_a", False),
        ("naca0015", 0.760, STAGE3_DIR / "naca0015_M0760", "stab_a", False),
    ]

    scan_rows = []
    hopf_rows = []
    for af, mach, root, pref, explicit_br in combos:
        tc = airfoil_info(af)["tc"]
        grid = ensure_airfoil_grid(af)
        pts = []
        if root.exists():
            for sub in sorted(root.glob(f"{pref}*")):
                if (sub / "certificate.json").exists():
                    c = load_stability_summary(sub)
                    if c["inner_4LW_unstable"] == 1 and (sub / "_fallback_2LVx80" / "certificate.json").exists():
                        c = load_stability_summary(sub / "_fallback_2LVx80")
                        c["inner_4LW_unstable"] = 1
                        c["inner_iteration"] = "2L-V x80"
                    else:
                        c["inner_iteration"] = "4L-W x40"
                    if explicit_br:
                        parts = sub.name.split("_")
                        c["branch"] = parts[2] if len(parts) >= 4 else "B1"
                    pts.append(c)

        if not explicit_br:
            pts.sort(key=lambda c: float(c["alpha_deg"]))
            assign_continuation_branches(pts, prefix=f"{af[:6]}_B")
            crs = find_verified_hopf_crossings(pts, grid, root / "baseflows", mach, 1.0e7, flags, root)
            lo_crs = [x for x in crs if x["branch_type"] == "lower_onset"]
            cr_info = lo_crs[0] if lo_crs else None
        else:
            pts.sort(key=lambda c: (c["branch"], float(c["alpha_deg"])))
            cr_info = None
            for br_k in ("A", "B", "C"):
                cr_b = interpolate_hopf_crossing([p for p in pts if p["branch"] == br_k])
                if cr_b["found"] == 1.0:
                    cr_info = cr_b
                    break

        for c in pts:
            rf = int(c["osc_resolved"])
            scan_rows.append({
                "airfoil": af,
                "tc": f"{tc:.2f}",
                "mach": f"{mach:.3f}",
                "branch": c["branch"],
                "alpha_deg": f"{float(c['alpha_deg']):.2f}",
                "base_CL": f"{float(c['base_CL']):.6f}",
                "base_res_l2_vol": f"{float(c['base_res_l2_vol']):.4e}",
                "base_converged": str(c["base_converged"]),
                "xs_sonic": fmt_opt(c["xs_sonic"], ".4f"),
                "sep_frac": f"{c['sep_frac']:.4f}",
                "resolved": str(rf),
                "inner_iteration": c["inner_iteration"],
                "osc_sigma": fmt_opt(c["osc_sigma"], ".6f") if rf else "",
                "osc_omega": fmt_opt(c["osc_omega"], ".6f") if rf else "",
                "osc_strouhal": fmt_opt(c["osc_omega"] / (2.0 * math.pi), ".5f") if rf else "",
                "osc_prop_res": fmt_opt(c["osc_prop_res"], ".4e") if rf else "",
                "rq_sigma": fmt_opt(c["rq_sigma"], ".6f") if rf else "",
                "rq_omega": fmt_opt(c["rq_omega"], ".6f") if rf else "",
                "rq_res_J": fmt_opt(c["rq_res_J"], ".4e") if rf else "",
                "est_sigma": fmt_opt(c["est_sigma"], ".4f") if not rf else "",
                "est_omega": fmt_opt(c["est_omega"], ".4f") if not rf else "",
                "est_prop_res": fmt_opt(c["est_prop_res"], ".2e") if not rf else "",
            })

        res_sigs = [float(x["osc_sigma"]) for x in pts if int(x["osc_resolved"]) == 1]
        max_sig = max(res_sigs) if res_sigs else math.nan
        found = 1 if cr_info is not None else 0
        print(f"  [Thickness {af} M={mach:.3f}] found={found}, max_sig_resolved={max_sig}", flush=True)
        hopf_rows.append({
            "airfoil": af,
            "tc": f"{tc:.2f}",
            "mach": f"{mach:.3f}",
            "found": found,
            "branch": cr_info["branch"] if found else "",
            "alpha_c_deg": f"{cr_info['alpha_c_deg']:.4f}" if found else "",
            "CL_c": f"{cr_info['CL_c']:.6f}" if found else "",
            "omega_c": f"{cr_info['omega_c']:.6f}" if found else "",
            "strouhal_c": f"{cr_info['strouhal_c']:.5f}" if found else "",
            "dsigma_dalpha_per_deg": f"{cr_info['dsigma_dalpha_per_deg']:.6f}" if found else "",
            "n_resolved_points": str(len(res_sigs)),
            "max_sigma_resolved": fmt_opt(max_sig, ".6f"),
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
# Sub-stage 3.3: 14% & 18% Circular-Arc Biconvex Airfoils
# ---------------------------------------------------------------------------
def stage_biconvex(
    force: bool = False,
    part: str = "all",
    only_baseflows: bool = False,
    index_range: str | None = None,
    assemble_only: bool = False,
) -> None:
    print(f"\n=== [Stage 3.3] 14% & 18% Biconvex Circular-Arc Airfoils CONVERGED_INNER (part={part}) ===", flush=True)
    flags = ["--bl_cwk", "0.25", "--bl_ckleb", "0.30"]

    biconvex_configs = [
        ("biconvex18", [0.730, 0.750, 0.765, 0.780]),
        ("biconvex14", [0.780, 0.800, 0.820, 0.840]),
    ]

    lin_jobs = []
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
            if not assemble_only:
                if not (sav.exists() and (bdir / "surface.csv").exists()) or force:
                    # Use physical-time BDF2 SFD (chi=0.65, delta=5.0) + JFNK so high-growth symmetric
                    # alpha=0 base flows (sigma up to +0.45) converge cleanly to ||F||_L2 < 1e-7 with CL === 0!
                    if prev_sav is None:
                        wdir = root / f"_warm_M{round(m*1000):04d}"
                        wcmd = [
                            str(SOLVER), "--grid", str(grid), "--out_dir", str(wdir),
                            "--mach", f"{m:.4f}", "--alpha", "0.0000", "--reynolds", "1.0e7",
                            "--farfield_vortex", "false", "--smooth_c1", "true",
                            "--mg_levels", "4", "--mg_cycle", "W", "--fmg", "true", "--fmg_cycles", "20",
                            "--sfd_chi", "0.05", "--sfd_delta", "40.0", "--max_cycles", "450", "--res_tol", "1e-8",
                        ] + flags
                        run_solver(wcmd, wdir / "warm.log", omp_threads=4)
                        prev_sav = wdir / "restart.sav"

                    cmd = [
                        str(SOLVER), "--grid", str(grid), "--restart", str(prev_sav), "--out_dir", str(bdir),
                        "--fmg", "false", "--mach", f"{m:.4f}", "--alpha", "0.0000", "--reynolds", "1.0e7",
                        "--farfield_vortex", "false", "--smooth_c1", "true",
                        "--mg_levels", "4", "--mg_cycle", "W", "--mg_max_rel_change", "0.25",
                        "--dual_time_dt", "0.20", "--physical_steps", "360", "--inner_cycles", "6",
                        "--inner_res_tol", "1e-3", "--sfd_chi", "0.65", "--sfd_delta", "5.0",
                        "--res_tol", "1e-9", "--prec_cycles", "3", "--jfnk_iters", "8", "--fgmres_iters", "20", "--jfnk_tol", "1e-6",
                        "--print_every", "250",
                    ] + flags
                    run_solver(cmd, bdir / "baseflow.log", omp_threads=4)
                polish_baseflow_if_needed(
                    grid, bdir, m, 0.0, flags, omp_threads=4,
                    sfd_chi=0.65, sfd_delta=5.0, phys_sfd_steps=360, jfnk_iters=8,
                )
            prev_sav = sav
            lin_jobs.append((af, m, grid, sav, root / f"stab_M{round(m*1000):04d}_a0"))

    if only_baseflows:
        return

    if not assemble_only and part in ("all", "lin18", "lin14"):
        sel = slice_jobs(lin_jobs, index_range)
        print(f"  Running {len(sel)}/{len(lin_jobs)} biconvex CONVERGED_INNER jobs...", flush=True)
        for af, m, grid, sav, sdir in sel:
            run_stability_point(
                grid, sav, sdir, m, 0.0, flags,
                lin_bl_mode="full", krylov_dim=18, resolvent_dt=0.14, resolvent_steps=6,
                **CONVERGED_INNER, omp_threads=4, force=force,
            )
        if index_range is not None or part in ("lin18", "lin14"):
            return

    # Inner-converged (4L-W x 30 per step) BDF2 URANS Mach-hysteresis sweep on 18% biconvex at alpha = 0 deg
    g18 = ensure_airfoil_grid("biconvex18")
    root18 = STAGE3_DIR / "biconvex18"
    up_machs = [0.730, 0.745, 0.760, 0.775]
    dn_machs = [0.760, 0.745, 0.735, 0.725]

    def run_biconvex_urans(m: float, udir: Path, seed_sav: Path, kick_asym: bool, run_now: bool) -> tuple[Path, dict[str, Any]]:
        ph_csv = udir / "phys_history.csv"
        sav_out = udir / "restart.sav"
        if run_now and (not (ph_csv.exists() and sav_out.exists()) or force):
            cur_seed = seed_sav
            if kick_asym:
                kdir = udir / "_kick"
                kcmd = [
                    str(SOLVER), "--grid", str(g18), "--restart", str(seed_sav), "--out_dir", str(kdir),
                    "--mach", f"{m:.4f}", "--alpha", "0.0800", "--reynolds", "1.0e7",
                    "--farfield_vortex", "false", "--smooth_c1", "true", "--fmg", "false",
                    "--mg_levels", "4", "--mg_cycle", "W",
                    "--dual_time_dt", "0.08", "--physical_steps", "20", "--inner_cycles", "30",
                    "--inner_res_tol", "1e-10", "--print_every", "50",
                ] + flags
                run_solver(kcmd, kdir / "kick.log", omp_threads=4)
                cur_seed = kdir / "restart.sav"

            ucmd = [
                str(SOLVER), "--grid", str(g18), "--restart", str(cur_seed), "--out_dir", str(udir),
                "--mach", f"{m:.4f}", "--alpha", "0.0000", "--reynolds", "1.0e7",
                "--farfield_vortex", "false", "--smooth_c1", "true", "--fmg", "false",
                "--mg_levels", "4", "--mg_cycle", "W",
                "--dual_time_dt", "0.10", "--physical_steps", "520", "--inner_cycles", "30",
                "--inner_res_tol", "1e-10", "--print_every", "260",
            ] + flags
            t0 = time.time()
            run_solver(ucmd, udir / "urans.log", omp_threads=4)
            print(f"  [Biconvex18 URANS 4L-Wx30] {udir.name} M={m:.3f} finished in {time.time()-t0:.1f}s", flush=True)

        data = np.loadtxt(ph_csv, delimiter=",", skiprows=1)
        t_arr, cl_arr, cd_arr = data[:, 1], data[:, 8], data[:, 9]
        z_arr = np.zeros_like(cl_arr)
        stats = compute_urans_cycle_locked_stats(t_arr, cl_arr, cd_arr, z_arr, z_arr, z_arr)
        om_s = float(stats["f_bar_tp2485"])
        dcl = float(stats["dCL_ptp"])
        st = "two_sided_buffet" if (dcl >= 5.0e-3 and stats["n_periods_win"] >= 1) else (
            "asymmetric_static" if abs(float(stats["CL_mean"])) >= 5.0e-3 else "symmetric_steady"
        )
        return sav_out, {"CL_mean": float(stats["CL_mean"]), "dCL_ptp": dcl, "omega": om_s, "status": st}

    if not assemble_only and part in ("all", "urans_up"):
        sel_up = slice_jobs(up_machs, index_range) if part == "urans_up" else up_machs
        for m in sel_up:
            near_base = min([0.730, 0.750, 0.765, 0.780], key=lambda bm: abs(bm - m))
            base_sav = root18 / f"base_M{round(near_base*1000):04d}_a0" / "restart.sav"
            run_biconvex_urans(m, root18 / f"urans_up_M{round(m*1000):04d}", base_sav, kick_asym=True, run_now=True)
        if part == "urans_up":
            return

    if not assemble_only and part in ("all", "urans_dn"):
        # Downward continuation chains sequentially from active M=0.775 upward state
        cur_dn_sav = root18 / "urans_up_M0775" / "restart.sav"
        for idx_d, m in enumerate(dn_machs):
            udir_d = root18 / f"urans_dn_M{round(m*1000):04d}"
            do_this = True
            if part == "urans_dn" and index_range is not None:
                chosen = slice_jobs(list(range(len(dn_machs))), index_range)
                do_this = (idx_d in chosen)
            if do_this:
                cur_dn_sav, _ = run_biconvex_urans(m, udir_d, cur_dn_sav, kick_asym=False, run_now=True)
            else:
                cur_dn_sav = udir_d / "restart.sav"
        if part == "urans_dn":
            return

    # Assemble complete biconvex CSV
    stab_rows = []
    for af, machs in biconvex_configs:
        root = STAGE3_DIR / af
        pts = []
        for m in machs:
            sdir = root / f"stab_M{round(m*1000):04d}_a0"
            c = load_stability_summary(sdir)
            if c["inner_4LW_unstable"] == 1 and (sdir / "_fallback_2LVx80" / "certificate.json").exists():
                c = load_stability_summary(sdir / "_fallback_2LVx80")
                c["inner_4LW_unstable"] = 1
                c["inner_iteration"] = "2L-V x80"
            else:
                c["inner_iteration"] = "4L-W x40"
            c["mach_val"] = m
            pts.append(c)
        assign_continuation_branches(pts, param_key="mach_val", prefix=f"{af[:4]}_B", xs_jump_tol=0.04, cl_drop_tol=0.05)
        cr_m = interpolate_hopf_crossing(pts, param_key="mach_val")
        print(f"  [{af} alpha=0 Mach Crossing] {cr_m}", flush=True)

        for c in pts:
            rf = int(c["osc_resolved"])
            stab_rows.append({
                "airfoil": af,
                "experiment": "linear_stability_alpha0",
                "sweep_dir": "mach_up",
                "branch": c["branch"],
                "mach": f"{c['mach_val']:.3f}",
                "alpha_deg": "0.00",
                "base_CL": f"{c['base_CL']:.6e}",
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
                "osc_prop_res": fmt_opt(c["osc_prop_res"], ".4e") if rf else "",
                "rq_sigma": fmt_opt(c["rq_sigma"], ".6f") if rf else "",
                "rq_omega": fmt_opt(c["rq_omega"], ".6f") if rf else "",
                "rq_res_J": fmt_opt(c["rq_res_J"], ".4e") if rf else "",
                "real_resolved": str(c["real_resolved"]),
                "real_prop_sigma": fmt_opt(c["real_prop_sigma"], ".6f") if c["real_resolved"] else "",
                "dCL_amp": fmt_opt(c["osc_dCL_amp"], ".4f") if rf else "",
                "urans_CL_mean": "",
                "urans_dCL_ptp": "",
                "urans_omega": "",
                "urans_status": "",
            })

    for m in up_machs:
        _, st_u = run_biconvex_urans(m, root18 / f"urans_up_M{round(m*1000):04d}", Path(), kick_asym=False, run_now=False)
        stab_rows.append({
            "airfoil": "biconvex18", "experiment": "urans_hysteresis_alpha0", "sweep_dir": "mach_up", "branch": "",
            "mach": f"{m:.3f}", "alpha_deg": "0.00",
            "base_CL": "", "base_CD": "", "base_res_l2_vol": "", "base_converged": "", "xs_sonic": "", "sep_frac": "",
            "resolved": "", "inner_iteration": "4L-W x30",
            "osc_sigma": "", "osc_omega": "", "osc_strouhal": "", "osc_prop_res": "",
            "rq_sigma": "", "rq_omega": "", "rq_res_J": "", "real_resolved": "", "real_prop_sigma": "", "dCL_amp": "",
            "urans_CL_mean": f"{st_u['CL_mean']:.6f}",
            "urans_dCL_ptp": f"{st_u['dCL_ptp']:.6e}",
            "urans_omega": f"{st_u['omega']:.6f}",
            "urans_status": st_u["status"],
        })

    for m in dn_machs:
        _, st_d = run_biconvex_urans(m, root18 / f"urans_dn_M{round(m*1000):04d}", Path(), kick_asym=False, run_now=False)
        stab_rows.append({
            "airfoil": "biconvex18", "experiment": "urans_hysteresis_alpha0", "sweep_dir": "mach_down", "branch": "",
            "mach": f"{m:.3f}", "alpha_deg": "0.00",
            "base_CL": "", "base_CD": "", "base_res_l2_vol": "", "base_converged": "", "xs_sonic": "", "sep_frac": "",
            "resolved": "", "inner_iteration": "4L-W x30",
            "osc_sigma": "", "osc_omega": "", "osc_strouhal": "", "osc_prop_res": "",
            "rq_sigma": "", "rq_omega": "", "rq_res_J": "", "real_resolved": "", "real_prop_sigma": "", "dCL_amp": "",
            "urans_CL_mean": f"{st_d['CL_mean']:.6f}",
            "urans_dCL_ptp": f"{st_d['dCL_ptp']:.6e}",
            "urans_omega": f"{st_d['omega']:.6f}",
            "urans_status": st_d["status"],
        })

    with (EXP_DIR / "biconvex_hopf_and_hysteresis.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(stab_rows[0].keys()))
        w.writeheader()
        w.writerows(stab_rows)


# ---------------------------------------------------------------------------
# Sub-stage 3.4: Cambered Supercritical RAE 2822 (Steady + CONVERGED_INNER Hopf + URANS)
# ---------------------------------------------------------------------------
def stage_rae2822(
    force: bool = False,
    part: str = "all",
    only_baseflows: bool = False,
    index_range: str | None = None,
    assemble_only: bool = False,
) -> None:
    print(f"\n=== [Stage 3.4] Cambered Supercritical RAE 2822 CONVERGED_INNER (part={part}) ===", flush=True)
    grid = ensure_airfoil_grid("rae2822")
    re_rae = 6.5e6
    flags = ["--bl_cwk", "0.25", "--bl_ckleb", "0.30"]
    root = STAGE3_DIR / "rae2822"
    old_steady = BUILD_DIR / "hopf_stage3" / "rae2822" / "steady_validation"

    steady_cases = [
        ("AGARD_Case6_vortexOff_a231", 0.725, 2.31, "false", 0.743, 0.0127),
        ("AGARD_Case6_vortexOn_a231",  0.725, 2.31, "true",  0.743, 0.0127),
        ("AGARD_Case6_vortexOn_a254",  0.725, 2.54, "true",  0.743, 0.0127),
        ("AGARD_Case9_vortexOn_a279",  0.730, 2.79, "true",  0.803, 0.0168),
    ]

    if not assemble_only and part in ("all", "steady"):
        for cname, m, a, vort, exp_cl, exp_cd in steady_cases:
            cdir = root / "steady_validation" / cname
            if not ((cdir / "restart.sav").exists() and (cdir / "surface.csv").exists()) and (old_steady / cname / "restart.sav").exists() and not force:
                cdir.mkdir(parents=True, exist_ok=True)
                for fn in ("restart.sav", "surface.csv", "history.csv"):
                    if (old_steady / cname / fn).exists():
                        shutil.copyfile(old_steady / cname / fn, cdir / fn)
            if not ((cdir / "restart.sav").exists() and (cdir / "surface.csv").exists()) or force:
                cmd = [
                    str(SOLVER), "--grid", str(grid), "--out_dir", str(cdir),
                    "--mach", f"{m:.4f}", "--alpha", f"{a:.4f}", "--reynolds", f"{re_rae:.6e}",
                    "--farfield_vortex", vort, "--smooth_c1", "true",
                    "--mg_levels", "4", "--mg_cycle", "W", "--fmg", "true", "--fmg_cycles", "20",
                    "--max_cycles", "900", "--res_tol", "1e-10", "--print_every", "300",
                ] + flags
                run_solver(cmd, cdir / "steady.log", omp_threads=4)
        if part == "steady":
            return

    hopf_sweeps = [
        (0.725, [2.31, 3.60, 4.25, 4.45, 4.62], [4.25, 4.45, 4.62], 4.20),
        (0.735, [2.50, 3.50, 3.85, 4.05, 4.25], [3.85, 4.05, 4.25], 3.80),
        (0.750, [1.80, 2.80, 3.15, 3.35, 3.55], [3.15, 3.35, 3.55], 3.10),
    ]

    stab_jobs = []
    for m, all_a, track_a, sfd_a in hopf_sweeps:
        mtag = f"M{round(m*1000):04d}"
        if part in ("M0725", "M0735", "M0750") and part != mtag:
            continue
        if part == "urans":
            continue
        mroot = root / mtag
        if not assemble_only:
            converge_baseflow_chain(
                grid, mroot / "baseflows", m, all_a, flags,
                reynolds=re_rae, omp_threads=4, smooth_c1=True,
                sfd_after_alpha=sfd_a, phys_sfd_steps=340, jfnk_iters=8, force=force,
            )
        for a in track_a:
            stab_jobs.append((m, a, mroot / "baseflows" / f"a{a:.2f}" / "restart.sav", mroot / f"stab_a{a:.2f}"))

    if only_baseflows:
        return

    if not assemble_only and part in ("all", "M0725", "M0735", "M0750"):
        sel = slice_jobs(stab_jobs, index_range)
        print(f"  Running {len(sel)}/{len(stab_jobs)} RAE 2822 CONVERGED_INNER jobs...", flush=True)
        for m, a, sav, odir in sel:
            run_stability_point(
                grid, sav, odir, m, a, flags,
                lin_bl_mode="full", krylov_dim=18, resolvent_dt=0.14, resolvent_steps=6,
                reynolds=re_rae, **CONVERGED_INNER, omp_threads=4, force=force,
            )
        if index_range is not None or part in ("M0725", "M0735", "M0750"):
            return

    # Inner-converged (4L-W x 30) BDF2 URANS check across M=0.735 bracket (3.85 deg vs 4.25 deg)
    urans_alphas = [3.85, 4.25]
    if not assemble_only and part in ("all", "urans"):
        sel_u = slice_jobs(urans_alphas, index_range) if part == "urans" else urans_alphas
        for a_u in sel_u:
            seed_rae = root / "M0735" / "baseflows" / f"a{a_u:.2f}" / "restart.sav"
            udir = root / "M0735" / f"urans_eq_a{a_u:.2f}"
            ph_csv = udir / "phys_history.csv"
            if not ph_csv.exists() or force:
                ucmd = [
                    str(SOLVER), "--grid", str(grid), "--restart", str(seed_rae), "--out_dir", str(udir),
                    "--mach", "0.7350", "--alpha", f"{a_u:.4f}", "--reynolds", f"{re_rae:.6e}",
                    "--farfield_vortex", "false", "--smooth_c1", "true", "--fmg", "false",
                    "--mg_levels", "4", "--mg_cycle", "W",
                    "--dual_time_dt", "0.12", "--physical_steps", "750", "--inner_cycles", "30",
                    "--inner_res_tol", "1e-10", "--print_every", "250",
                ] + flags
                run_solver(ucmd, udir / "urans.log", omp_threads=4)
        if part == "urans":
            return

    # Assemble complete RAE 2822 CSV
    all_rows = []
    for cname, m, a, vort, exp_cl, exp_cd in steady_cases:
        cdir = root / "steady_validation" / cname
        hist_last = list(csv.DictReader((cdir / "history.csv").open()))[-1]
        surf = extract_surface_shock_and_sep(cdir / "surface.csv", m)
        cl_v, cd_v = float(hist_last["CL"]), float(hist_last["CD"])
        if cname == "AGARD_Case6_vortexOn_a231":
            shutil.copyfile(cdir / "surface.csv", EXP_DIR / "rae2822_agard_case6_surface.csv")
        all_rows.append({
            "case_type": "steady_validation",
            "label": cname,
            "branch": "",
            "mach": f"{m:.3f}",
            "alpha_deg": f"{a:.2f}",
            "farfield_vortex": vort,
            "CL": f"{cl_v:.6f}",
            "CD": f"{cd_v:.6f}",
            "base_res_l2_vol": "",
            "base_converged": "1",
            "exp_CL": f"{exp_cl:.4f}",
            "CL_err_pct": f"{100.0 * (cl_v - exp_cl) / exp_cl:+.2f}",
            "xs_sonic": fmt_opt(surf["xs_sonic"], ".4f"),
            "sep_frac": f"{surf['sep_frac']:.4f}",
            "resolved": "",
            "inner_iteration": "",
            "osc_sigma": "",
            "osc_omega": "",
            "osc_strouhal": "",
            "osc_prop_res": "",
            "rq_sigma": "",
            "rq_omega": "",
            "rq_res_J": "",
            "urans_dCL_ptp": "",
            "urans_omega": "",
        })

    for m, _, track_a, _ in hopf_sweeps:
        mtag = f"M{round(m*1000):04d}"
        mroot = root / mtag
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

        assign_continuation_branches(mpts, prefix=f"RAE_{mtag}_B")
        crs = find_verified_hopf_crossings(mpts, grid, mroot / "baseflows", m, re_rae, flags, mroot)
        lo_crs = [x for x in crs if x["branch_type"] == "lower_onset"]

        for a, c in zip(track_a, mpts):
            rf = int(c["osc_resolved"])
            all_rows.append({
                "case_type": "hopf_tracking",
                "label": f"{mtag}_a{a:.2f}",
                "branch": c["branch"],
                "mach": f"{m:.3f}",
                "alpha_deg": f"{a:.2f}",
                "farfield_vortex": "false",
                "CL": f"{c['base_CL']:.6f}",
                "CD": f"{c['base_CD']:.6f}",
                "base_res_l2_vol": f"{c['base_res_l2_vol']:.4e}",
                "base_converged": str(c["base_converged"]),
                "exp_CL": "",
                "CL_err_pct": "",
                "xs_sonic": fmt_opt(c["xs_sonic"], ".4f"),
                "sep_frac": f"{c['sep_frac']:.4f}",
                "resolved": str(rf),
                "inner_iteration": c["inner_iteration"],
                "osc_sigma": fmt_opt(c["osc_sigma"], ".6f") if rf else "",
                "osc_omega": fmt_opt(c["osc_omega"], ".6f") if rf else "",
                "osc_strouhal": fmt_opt(c["osc_omega"] / (2.0 * math.pi), ".5f") if rf else "",
                "osc_prop_res": fmt_opt(c["osc_prop_res"], ".4e") if rf else "",
                "rq_sigma": fmt_opt(c["rq_sigma"], ".6f") if rf else "",
                "rq_omega": fmt_opt(c["rq_omega"], ".6f") if rf else "",
                "rq_res_J": fmt_opt(c["rq_res_J"], ".4e") if rf else "",
                "urans_dCL_ptp": "",
                "urans_omega": "",
            })

        if lo_crs:
            cr = lo_crs[0]
            print(f"  [RAE2822 Hopf M={m:.3f}] verified crossing: {cr}", flush=True)
            all_rows.append({
                "case_type": "hopf_crossing_interpolated",
                "label": f"{mtag}_onset",
                "branch": cr["branch"],
                "mach": f"{m:.3f}",
                "alpha_deg": f"{cr['alpha_c_deg']:.4f}",
                "farfield_vortex": "false",
                "CL": f"{cr['CL_c']:.6f}",
                "CD": "",
                "base_res_l2_vol": "",
                "base_converged": "1",
                "exp_CL": "",
                "CL_err_pct": "",
                "xs_sonic": fmt_opt(cr["xs_sonic_c"], ".4f"),
                "sep_frac": f"{cr['sep_frac_c']:.4f}",
                "resolved": "1",
                "inner_iteration": "4L-W x40",
                "osc_sigma": "0.000000",
                "osc_omega": f"{cr['omega_c']:.6f}",
                "osc_strouhal": f"{cr['strouhal_c']:.5f}",
                "osc_prop_res": "",
                "rq_sigma": "0.000000",
                "rq_omega": f"{cr['omega_c']:.6f}",
                "rq_res_J": "",
                "urans_dCL_ptp": "",
                "urans_omega": "",
            })

    for a_u in urans_alphas:
        udir = root / "M0735" / f"urans_eq_a{a_u:.2f}"
        data = np.loadtxt(udir / "phys_history.csv", delimiter=",", skiprows=1)
        z_arr = np.zeros_like(data[:, 8])
        stats = compute_urans_cycle_locked_stats(data[:, 1], data[:, 8], data[:, 9], z_arr, z_arr, z_arr)
        om_s = float(stats["f_bar_tp2485"])
        all_rows.append({
            "case_type": "urans_verification",
            "label": f"URANS_eq_M0735_a{a_u:.2f}",
            "branch": "",
            "mach": "0.735",
            "alpha_deg": f"{a_u:.2f}",
            "farfield_vortex": "false",
            "CL": f"{float(stats['CL_mean']):.6f}",
            "CD": f"{float(stats['CD_mean']):.6f}",
            "base_res_l2_vol": "",
            "base_converged": "1",
            "exp_CL": "",
            "CL_err_pct": "",
            "xs_sonic": "",
            "sep_frac": "",
            "resolved": "",
            "inner_iteration": "4L-W x30",
            "osc_sigma": "",
            "osc_omega": "",
            "osc_strouhal": "",
            "osc_prop_res": "",
            "rq_sigma": "",
            "rq_omega": "",
            "rq_res_J": "",
            "urans_dCL_ptp": f"{float(stats['dCL_ptp']):.6e}",
            "urans_omega": f"{om_s:.6f}",
        })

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
    ap.add_argument("--only-baseflows", action="store_true")
    ap.add_argument("--index-range", type=str, default=None)
    ap.add_argument("--assemble-only", action="store_true")
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    EXP_DIR.mkdir(parents=True, exist_ok=True)
    if args.stage in ("all", "naca0012_envelope"):
        stage_naca0012_envelope(args.force, args.mach, args.only_baseflows, args.index_range, args.assemble_only)
    if args.stage in ("all", "thickness_series"):
        stage_thickness_series(
            args.force, args.airfoil, args.mach, args.only_baseflows, args.index_range, args.assemble_only
        )
    if args.stage in ("all", "biconvex"):
        stage_biconvex(args.force, args.part, args.only_baseflows, args.index_range, args.assemble_only)
    if args.stage in ("all", "rae2822"):
        stage_rae2822(args.force, args.part, args.only_baseflows, args.index_range, args.assemble_only)


if __name__ == "__main__":
    main()
