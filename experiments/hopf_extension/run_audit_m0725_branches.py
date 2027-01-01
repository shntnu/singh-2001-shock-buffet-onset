#!/usr/bin/env python3
"""Independent audit (session CLAUDE-39175c0a) of the M = 0.725 NACA 0012 Hopf tracking on 321x65.

Three questions the Stage 2 campaign left open are answered here with live runs:

1. *Is the "linearized BDF2 propagator" eigenvalue converged in its inner dual-time iteration?*
   `--mode stability` finite-differences nonlinear dual-time trajectories that run a FIXED number
   of multigrid cycles per physical step (`--prec_cycles`).  Stage `convergence` sweeps that count,
   the multigrid depth, the physical step and the Krylov dimension at alpha = 4.80 deg.
2. *Is sigma(alpha) one continuous branch?*  Stage `branches` continues the steady solution upward
   (pseudo-time) and downward (physical-time SFD) and shows several coexisting steady states at the
   same alpha; stage `tracking` evaluates the leading mode on every converged state with the
   converged setting found in (1).
3. *Does a time-accurate run reproduce the eigenvalue?*  Stage `urans` starts from the converged
   unstable equilibrium (no alpha step) with a tightly converged inner iteration and fits the
   exponential growth rate and frequency of the linear phase.

All heavy output goes to gitignored `build/audit_runs/`; compact CSV/JSON summaries are written next
to this script (`audit_m0725_*.csv|json`).  No tuning constants are introduced: every solver flag is
one the Stage 2 campaign already used, only iteration counts are raised.

Usage:
    uv run python experiments/hopf_extension/run_audit_m0725_branches.py --stage all      # ~3 h on 2 cores
    uv run python experiments/hopf_extension/run_audit_m0725_branches.py --stage collect  # rebuild CSVs only
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

EXP_DIR = Path(__file__).resolve().parent
REPO_ROOT = EXP_DIR.parents[1]
sys.path.insert(0, str(EXP_DIR))
import run_stage2_hopf_naca0012 as s2  # noqa: E402

RUN_DIR = REPO_ROOT / "build" / "audit_runs"
s2.RUN_DIR = RUN_DIR
MACH = 0.725
FLAGS = ["--bl_cwk", "0.25", "--bl_ckleb", "0.30"]
CHAINS = RUN_DIR / "m0725_321x65"
OMP = 2

# Converged production setting from stage `convergence` (4-level W inner cycles, 40 per physical step).
PROD = dict(mg_levels=4, prec_cycles=40, krylov_dim=18, resolvent_dt=0.14, resolvent_steps=6)

# Acceptance gate for a tracked mode: Arnoldi residual of the propagator Ritz pair, and relative agreement
# between that propagator eigenvalue and the exact-Jacobian Rayleigh quotient on the same vector.
TRACK_PROP_RES = 5.0e-2
TRACK_RQ_REL_TOL = 0.10

# (tag, overrides) for the alpha = 4.80 convergence study.  "committed" is the Stage 2 setting.
CONVERGENCE_CASES: list[tuple[str, dict]] = [
    ("base", dict(mg_levels=2, prec_cycles=10, krylov_dim=18)),
    ("m36", dict(mg_levels=2, prec_cycles=10, krylov_dim=36)),
    ("m60", dict(mg_levels=2, prec_cycles=10, krylov_dim=60)),
    ("dt007", dict(mg_levels=2, prec_cycles=10, krylov_dim=18, resolvent_dt=0.07, resolvent_steps=12)),
    ("ic30", dict(mg_levels=2, prec_cycles=30, krylov_dim=18)),
    ("ic80", dict(mg_levels=2, prec_cycles=80, krylov_dim=18)),
    ("ic160m14", dict(mg_levels=2, prec_cycles=160, krylov_dim=14)),
    ("mg4ic30", dict(mg_levels=4, prec_cycles=30, krylov_dim=14)),
    ("mg4ic60", dict(mg_levels=4, prec_cycles=60, krylov_dim=14)),
    ("mg4ic30dt007", dict(mg_levels=4, prec_cycles=30, krylov_dim=14, resolvent_dt=0.07, resolvent_steps=12)),
    ("prod", dict(mg_levels=4, prec_cycles=40, krylov_dim=18)),
    ("prodm36", dict(mg_levels=4, prec_cycles=40, krylov_dim=36)),
]

PRIMARY_ALPHAS = [3.50, 4.30, 4.50, 4.60, 4.70, 4.73, 4.76, 4.80, 4.90]
LOWER_DOWN = [4.73, 4.70, 4.66, 4.62, 4.58, 4.54, 4.50]   # physical-time SFD, stepping alpha down from 4.73
UPPER_UP = [4.70, 4.72, 4.74, 4.76, 4.78, 4.80]           # pseudo-time steady, stepping alpha up from 4.70

# (chain, alpha) states evaluated in stage `tracking`.
TRACK_POINTS: list[tuple[str, float]] = (
    [("baseflows", a) for a in (4.60, 4.70, 4.73, 4.76, 4.80, 4.90)]
    + [("lower_down", a) for a in (4.70, 4.66, 4.62, 4.58, 4.50)]   # 4.58-4.50 rejoin branch A
    + [("b_up", 4.68)]                                  # extra state between lower_down 4.66 and 4.70
    + [("upper_up", a) for a in (4.72, 4.76, 4.78)]     # 4.74 and 4.80 did not converge (branch ends)
)
BASE_ONLY_POINTS: list[tuple[str, float]] = (
    [("lower_down", 4.54)] + [("upper_up", a) for a in (4.74, 4.80)]
)


def _seed_chain(chain: Path, alpha: float) -> None:
    d = chain / f"a{alpha:.2f}"
    d.mkdir(parents=True, exist_ok=True)
    for f in ("restart.sav", "surface.csv"):
        if not (d / f).exists():
            shutil.copy(CHAINS / "baseflows" / f"a{alpha:.2f}" / f, d / f)


def stage_branches() -> None:
    grid = s2.ensure_grid_321()
    s2.converge_baseflow_chain(grid, CHAINS / "baseflows", MACH, PRIMARY_ALPHAS, FLAGS, omp_threads=OMP,
                               smooth_c1=True, sfd_after_alpha=4.71, phys_sfd_steps=720, jfnk_iters=8)
    _seed_chain(CHAINS / "lower_down", LOWER_DOWN[0])
    s2.converge_baseflow_chain(grid, CHAINS / "lower_down", MACH, LOWER_DOWN, FLAGS, omp_threads=OMP,
                               smooth_c1=True, sfd_after_alpha=0.0, phys_sfd_steps=720, jfnk_iters=8)
    d = CHAINS / "b_up" / "a4.66"
    d.mkdir(parents=True, exist_ok=True)
    for f in ("restart.sav", "surface.csv"):
        if not (d / f).exists():
            shutil.copy(CHAINS / "lower_down" / "a4.66" / f, d / f)
    s2.converge_baseflow_chain(grid, CHAINS / "b_up", MACH, [4.66, 4.68], FLAGS, omp_threads=OMP,
                               smooth_c1=True, sfd_after_alpha=0.0, phys_sfd_steps=720, jfnk_iters=8)
    _seed_chain(CHAINS / "upper_up", UPPER_UP[0])
    s2.converge_baseflow_chain(grid, CHAINS / "upper_up", MACH, UPPER_UP, FLAGS, omp_threads=OMP,
                               smooth_c1=True, sfd_after_alpha=99.0, jfnk_iters=8)


def _stab_dir(chain: str, alpha: float, tag: str) -> Path:
    return RUN_DIR / "stab" / f"{chain}_a{alpha:.2f}_{tag}"


def _run_stab(chain: str, alpha: float, tag: str, **kw) -> None:
    grid = s2.ensure_grid_321()
    args = dict(lin_bl_mode="full", krylov_dim=18, resolvent_dt=0.14, resolvent_steps=6,
                prec_cycles=10, mg_levels=2, omp_threads=OMP)
    args.update(kw)
    s2.run_stability_point(grid, CHAINS / chain / f"a{alpha:.2f}" / "restart.sav",
                           _stab_dir(chain, alpha, tag), MACH, alpha, FLAGS, **args)


def stage_convergence() -> None:
    for tag, kw in CONVERGENCE_CASES:
        _run_stab("baseflows", 4.80, tag, **kw)


def stage_tracking() -> None:
    for chain, a in TRACK_POINTS:
        _run_stab(chain, a, "prod", **PROD)


URANS_CASES = [
    # name, restart chain/alpha, run alpha, physical steps (dt* = 0.10)
    ("eq480", ("baseflows", 4.80), 4.80, 1300),
]


def stage_urans() -> None:
    grid = s2.ensure_grid_321()
    for name, (chain, a0), alpha, steps in URANS_CASES:
        out = RUN_DIR / "urans" / name
        if (out / "phys_history.csv").exists():
            continue
        cmd = [
            str(s2.SOLVER), "--grid", str(grid), "--restart", str(CHAINS / chain / f"a{a0:.2f}" / "restart.sav"),
            "--out_dir", str(out), "--mach", f"{MACH:.4f}", "--alpha", f"{alpha:.4f}", "--reynolds", "1.0e7",
            "--farfield_vortex", "false", "--smooth_c1", "true", *FLAGS,
            "--mg_levels", "4", "--mg_cycle", "W", "--mg_max_rel_change", "0.25", "--fmg", "false",
            "--dual_time_dt", "0.10", "--physical_steps", str(steps),
            "--inner_cycles", "40", "--inner_res_tol", "0", "--print_every", "200",
        ]
        t0 = time.time()
        s2.run_solver(cmd, out / "urans.log", OMP)
        print(f"  [URANS] {name} in {time.time() - t0:.0f}s", flush=True)


# ---------------------------------------------------------------------------
# Collection: everything below only reads build/audit_runs and writes compact summaries.
# ---------------------------------------------------------------------------

def _leading_converged_mode(out_dir: Path, pres_max: float = 2.0e-2, tau: float = 0.84,
                            rq_rel_tol: float | None = None, omega_max: float | None = None) -> dict | None:
    """Rightmost oscillatory Ritz pair of the propagator whose Arnoldi residual is below `pres_max`.

    Gates: (a) Arnoldi residual, (b) 0.05 < omega < 0.9 pi/tau (below the propagator Nyquist limit), and,
    when `rq_rel_tol` is given, (c) the Rayleigh quotient of the exact Jacobian on the same Ritz vector
    agrees with the propagator eigenvalue to that relative tolerance.  (c) is what separates an
    eigenpair of J from an eigenpair of the inner-iteration map: with converged inner iterations the two
    agree to a few percent, and when the inner multigrid iteration is itself unstable they differ by
    orders of magnitude.  No near-field, amplitude or tier thresholds are used.  Returns None when no
    pair qualifies; the state is then reported as unresolved, never filled with a placeholder.
    """
    best = None
    for r in csv.DictReader((out_dir / "spectrum.csv").open()):
        ps, po, pr = float(r["prop_sigma"]), float(r["prop_omega"]), float(r["prop_res_norm"])
        if pr > pres_max or po <= 0.05 or po >= 0.9 * math.pi / tau:
            continue
        if omega_max is not None and po > omega_max:
            continue
        if rq_rel_tol is not None:
            if math.hypot(float(r["sigma"]) - ps, float(r["omega"]) - po) > rq_rel_tol * math.hypot(ps, po):
                continue
        if best is None or ps > best["sigma"]:
            best = dict(sigma=ps, omega=po, prop_res=pr, rq_sigma=float(r["sigma"]), rq_omega=float(r["omega"]),
                        rq_res=float(r["res_norm"]))
    return best


def _inner_iteration_unstable(out_dir: Path, tau: float = 0.84) -> bool:
    """True when the finite-differenced map has a resolved Ritz value with |mu| > e (sigma > 1/tau):
    far outside anything the slow physical spectrum can produce, i.e. the inner iteration diverges."""
    for r in csv.DictReader((out_dir / "spectrum.csv").open()):
        if float(r["prop_res_norm"]) <= 2.0e-2 and float(r["prop_sigma"]) > 1.0 / tau:
            return True
    return False


def _base_info(out_dir: Path) -> dict:
    cert = json.loads((out_dir / "certificate.json").read_text())
    surf = s2.extract_surface_shock_and_sep(out_dir / "surface.csv", MACH)
    return dict(CL=float(cert["base_CL"]), CD=float(cert["base_CD"]), res=float(cert["base_res_l2_vol"]),
                xs=float(surf["xs_sonic"]), sep=float(surf["sep_frac"]))


def _baseflow_log_info(adir: Path) -> dict | None:
    """C_L and ||F||_L2 after the last Newton step of a base-flow run that has no stability output."""
    log = adir / "baseflow.log"
    if not log.exists():
        return None
    last = [ln for ln in log.read_text(errors="replace").splitlines() if "[JFNK] iter=" in ln]
    if not last:
        return None
    ln = last[-1]
    res = float(ln.split("||F||_L2=")[1].split()[0])
    cl = float(ln.split("CL=")[1].split()[0])
    surf = s2.extract_surface_shock_and_sep(adir / "surface.csv", MACH)
    return dict(CL=cl, res=res, xs=float(surf["xs_sonic"]), sep=float(surf["sep_frac"]))


def _wall_time(out_dir: Path) -> float:
    for line in reversed((out_dir / "stability.log").read_text(errors="replace").splitlines()):
        if " in " in line and line.rstrip().endswith(" s"):
            try:
                return float(line.rsplit(" in ", 1)[1].split()[0])
            except ValueError:
                pass
    return math.nan


def classify_branch(alpha: float, cl: float) -> str:
    """Label the steady state by its lift level relative to the attached-flow (A) continuation.

    The labels are bookkeeping for the table/figure only; they are assigned from the measured C_L gaps
    between coexisting states (0.012-0.020), not from any model.
    """
    cl_a = 0.6733 + 0.045 * (alpha - 4.70)       # secant through the converged A states at 4.60/4.70/4.72
    gap = cl_a - cl
    if gap < 0.006:
        return "A"
    if gap < 0.020:
        return "B"
    return "C"


def collect() -> None:
    # 1. Inner-iteration / Krylov / time-step convergence at alpha = 4.80
    rows = []
    for tag, kw in CONVERGENCE_CASES:
        d = _stab_dir("baseflows", 4.80, tag)
        if not (d / "spectrum.csv").exists():
            continue
        b = _base_info(d)
        cfg = dict(mg_levels=2, prec_cycles=10, krylov_dim=18, resolvent_dt=0.14, resolvent_steps=6)
        cfg.update(kw)
        m = _leading_converged_mode(d, tau=cfg["resolvent_dt"] * cfg["resolvent_steps"])
        rows.append({
            "case": tag, "alpha_deg": "4.80", "inner_mg_levels": cfg["mg_levels"], "inner_cycles": cfg["prec_cycles"],
            "dt_star": f"{cfg['resolvent_dt']:.2f}", "steps_K": cfg["resolvent_steps"], "krylov_dim": cfg["krylov_dim"],
            "base_CL": f"{b['CL']:.6f}", "base_res_l2_vol": f"{b['res']:.3e}",
            "prop_sigma": f"{m['sigma']:.6f}" if m else "", "prop_omega": f"{m['omega']:.6f}" if m else "",
            "prop_res": f"{m['prop_res']:.3e}" if m else "",
            "rq_sigma": f"{m['rq_sigma']:.6f}" if m else "", "rq_omega": f"{m['rq_omega']:.6f}" if m else "",
            "rq_res_J": f"{m['rq_res']:.3e}" if m else "", "wall_s": f"{_wall_time(d):.0f}",
        })
    if rows:
        with (EXP_DIR / "audit_m0725_inner_convergence.csv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"wrote audit_m0725_inner_convergence.csv ({len(rows)} rows)")

    # 1b. Rationalised certificate for formal/SinghHopfFormal/Certificates.lean (Audit section)
    d = _stab_dir("baseflows", 4.80, "prodm36")
    if (d / "spectrum.csv").exists():
        m = _leading_converged_mode(d, pres_max=1.0e-3, rq_rel_tol=TRACK_RQ_REL_TOL)
        b = _base_info(d)
        tau = 0.84
        mag = math.exp(tau * m["sigma"])
        res_up = math.ceil(m["prop_res"] * 1.0e7)          # round the residual UP to 1e-7
        cert = {
            "mach": MACH, "alpha_deg": 4.80, "base_CL": b["CL"], "base_res_l2_vol": b["res"],
            "inner_iteration": "40 four-level W-cycles per physical step", "krylov_dim": 36, "tau": tau,
            "prop_sigma": m["sigma"], "prop_omega": m["omega"], "prop_res": m["prop_res"],
            "rq_sigma": m["rq_sigma"], "rq_omega": m["rq_omega"], "rq_res_J": m["rq_res"],
            "rat_mu_re": [round(mag * math.cos(tau * m["omega"]) * 1e8), 100000000],
            "rat_mu_im": [round(mag * math.sin(tau * m["omega"]) * 1e8), 100000000],
            "rat_prop_res_upper": [res_up, 10000000],
            "rat_sigma": [round(m["sigma"] * 1e6), 1000000],
            "rat_omega": [round(m["omega"] * 1e6), 1000000],
            "kappa_bound": 100000,
        }
        (EXP_DIR / "audit_m0725_certificates.json").write_text(json.dumps(cert, indent=2) + "\n")
        print("wrote audit_m0725_certificates.json")

    # 2. Branch-resolved tracking with the converged setting
    rows = []
    for chain, a in TRACK_POINTS:
        # Preferred inner iteration: 40 four-level W-cycles ("prod").  Where that inner iteration is itself
        # unstable on the given state, fall back to 80 two-level V-cycles ("ic80") if that run exists.
        m, used, inner_unstable, d_used = None, "", 0, None
        for tag, label in (("prod", "4L-W x40"), ("ic80", "2L-V x80")):
            d = _stab_dir(chain, a, tag)
            if not (d / "spectrum.csv").exists():
                continue
            d_used = d_used or d
            if tag == "prod":
                inner_unstable = int(_inner_iteration_unstable(d))
            mm = _leading_converged_mode(d, pres_max=TRACK_PROP_RES, rq_rel_tol=TRACK_RQ_REL_TOL)
            if mm is not None:
                m, used, d_used = mm, label, d
                break
        if d_used is None:
            continue
        # Least-damped low-frequency Ritz pair under a loose gate, reported as an ESTIMATE only when the
        # strict gate above rejects everything (typically a damped mode an m = 18 Krylov space cannot resolve).
        est = None if m is not None else _leading_converged_mode(d_used, pres_max=0.25, rq_rel_tol=0.25, omega_max=1.5)
        b = _base_info(d_used)
        rows.append({
            "chain": chain, "alpha_deg": f"{a:.2f}", "branch": classify_branch(a, b["CL"]),
            "base_CL": f"{b['CL']:.6f}", "base_CD": f"{b['CD']:.6f}", "base_res_l2_vol": f"{b['res']:.3e}",
            "base_converged": int(b["res"] <= 1.0e-5), "xs_sonic": f"{b['xs']:.4f}", "sep_frac": f"{b['sep']:.4f}",
            "osc_sigma": f"{m['sigma']:.6f}" if m else "", "osc_omega": f"{m['omega']:.6f}" if m else "",
            "osc_prop_res": f"{m['prop_res']:.3e}" if m else "",
            "rq_sigma": f"{m['rq_sigma']:.6f}" if m else "", "rq_omega": f"{m['rq_omega']:.6f}" if m else "",
            "rq_res_J": f"{m['rq_res']:.3e}" if m else "",
            "resolved": int(m is not None), "inner_iteration": used,
            "inner_4LW_unstable": inner_unstable,
            "est_sigma": f"{est['sigma']:.4f}" if est else "", "est_omega": f"{est['omega']:.4f}" if est else "",
            "est_prop_res": f"{est['prop_res']:.2e}" if est else "",
        })
    for chain, a in BASE_ONLY_POINTS:
        b = _baseflow_log_info(CHAINS / chain / f"a{a:.2f}")
        if b is None:
            continue
        rows.append({
            "chain": chain, "alpha_deg": f"{a:.2f}", "branch": classify_branch(a, b["CL"]),
            "base_CL": f"{b['CL']:.6f}", "base_CD": "", "base_res_l2_vol": f"{b['res']:.3e}",
            "base_converged": int(b["res"] <= 1.0e-5), "xs_sonic": f"{b['xs']:.4f}", "sep_frac": f"{b['sep']:.4f}",
            "osc_sigma": "", "osc_omega": "", "osc_prop_res": "", "rq_sigma": "", "rq_omega": "", "rq_res_J": "",
            "resolved": 0, "inner_iteration": "", "inner_4LW_unstable": "",
            "est_sigma": "", "est_omega": "", "est_prop_res": "",
        })
    rows.sort(key=lambda r: (r["branch"], float(r["alpha_deg"]), r["chain"]))
    if rows:
        with (EXP_DIR / "audit_m0725_branch_tracking.csv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"wrote audit_m0725_branch_tracking.csv ({len(rows)} rows)")

    # 3. Time-domain check from the equilibrium
    summary = {}
    ts_rows = []
    for name, (chain, a0), alpha, steps in URANS_CASES:
        ph = RUN_DIR / "urans" / name / "phys_history.csv"
        if not ph.exists():
            continue
        lines = ph.read_text().splitlines()
        ncol = lines[0].count(",")
        data = np.array([[float(x) for x in ln.split(",")] for ln in lines[1:] if ln.count(",") == ncol])
        t, cl = data[:, 1], data[:, 8]
        inner_drop = float(np.median(data[:, 5]))
        for ti, ci in zip(t[::2], cl[::2]):
            ts_rows.append({"case": name, "t_star": f"{ti:.2f}", "CL": f"{ci:.8f}"})
        entry = dict(alpha_deg=alpha, restart_from_alpha_deg=a0, t_star_end=float(t[-1]),
                     median_inner_log10_drop=inner_drop, CL_start=float(cl[0]))
        entry.update(fit_linear_phase(t, cl))
        entry.update(limit_cycle_stats(t, cl))
        summary[name] = entry
    if ts_rows:
        with (EXP_DIR / "audit_m0725_urans_timeseries.csv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["case", "t_star", "CL"])
            w.writeheader()
            w.writerows(ts_rows)
        (EXP_DIR / "audit_m0725_urans_fit.json").write_text(json.dumps(summary, indent=2) + "\n")
        print(f"wrote audit_m0725_urans_timeseries.csv ({len(ts_rows)} rows) and audit_m0725_urans_fit.json")


def fit_linear_phase(t: np.ndarray, cl: np.ndarray, lo: float = 3.0e-6, hi: float = 1.5e-3) -> dict:
    """Least-squares fit CL(t) - CL0 = e^{sigma t} (a cos wt + b sin wt) + c over the window in which the
    oscillation envelope lies between `lo` and `hi` (small enough to be linear, large enough to be above
    the equilibrium residual).  Returns NaNs when no such window of at least 1.5 periods exists."""
    from scipy.optimize import least_squares

    dev = cl - cl[0]
    env = np.maximum.accumulate(np.abs(dev))
    idx = np.where((env >= lo) & (env <= hi))[0]
    nan = dict(fit_sigma=math.nan, fit_omega=math.nan, fit_t0=math.nan, fit_t1=math.nan, fit_rel_rms=math.nan)
    if len(idx) < 40:
        return nan
    i0, i1 = idx[0], idx[-1]
    tt, yy = t[i0:i1 + 1], dev[i0:i1 + 1]
    if tt[-1] - tt[0] < 12.0:
        return nan

    def model(p):
        s, w, a, b, c = p
        e = np.exp(s * (tt - tt[-1]))
        return e * (a * np.cos(w * (tt - tt[-1])) + b * np.sin(w * (tt - tt[-1]))) + c

    best = None
    for w0 in (0.3, 0.5, 0.7, 0.9):
        for s0 in (0.05, 0.15, 0.3):
            r = least_squares(lambda p: model(p) - yy, [s0, w0, yy[-1], yy[-1], 0.0], x_scale=[0.1, 0.1, hi, hi, hi])
            if best is None or r.cost < best.cost:
                best = r
    s, w = float(best.x[0]), abs(float(best.x[1]))
    rel = float(np.sqrt(np.mean(best.fun ** 2)) / max(np.sqrt(np.mean(yy ** 2)), 1e-300))
    return dict(fit_sigma=s, fit_omega=w, fit_t0=float(tt[0]), fit_t1=float(tt[-1]), fit_rel_rms=rel)


def limit_cycle_stats(t: np.ndarray, cl: np.ndarray, tail: float = 40.0) -> dict:
    m = t >= t[-1] - tail
    tt, yy = t[m], cl[m]
    ptp = float(np.ptp(yy))
    out = dict(tail_window=tail, tail_dCL_ptp=ptp, tail_CL_mean=float(yy.mean()), tail_omega_fft=math.nan)
    if ptp > 1.0e-4 and len(tt) > 64:
        y0 = yy - yy.mean()
        dt = float(tt[1] - tt[0])
        nfft = 16 * len(y0)
        spec = np.abs(np.fft.rfft(y0 * np.hanning(len(y0)), nfft))
        freqs = np.fft.rfftfreq(nfft, dt)
        k = int(np.argmax(spec[1:])) + 1
        out["tail_omega_fft"] = float(2.0 * math.pi * freqs[k])
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stage", default="collect",
                    choices=["branches", "convergence", "tracking", "urans", "collect", "all"])
    args = ap.parse_args()
    if args.stage in ("branches", "all"):
        stage_branches()
    if args.stage in ("convergence", "all"):
        stage_convergence()
    if args.stage in ("tracking", "all"):
        stage_tracking()
    if args.stage in ("urans", "all"):
        stage_urans()
    collect()


if __name__ == "__main__":
    main()
