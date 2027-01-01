#!/usr/bin/env python3
"""Generate the 5 Stage 2 M_inf = 0.725 Hopf-extension figures from tracked CSV/JSON/NPZ data.

Outputs (written to `figures/extension-hopf/` by default, or `--fig-dir`):
  1. hopf_fig1_eps_and_sfd.png           : Gate G1 FD epsilon-invariance & C^0 vs C^1 coexisting steady branches
  2. hopf_fig2_m0725_hopf_crossing.png   : M=0.725 complex spectrum, per-branch sigma(alpha), 641x129, and omega(alpha)
  3. hopf_fig3_critical_eigenmode_2d.png : 2D global eigenmode Re(dp), Im(dp), Re(du) & surface |dp|/phase
  4. hopf_fig4_two_regime_c7.png         : Two-regime comparison on archived NAL c7.inp: sigma(J) vs |mu(DM)|
  5. hopf_fig5_eq_seeded_urans.png       : Equilibrium-seeded 4L-W x 40 BDF2 URANS waveforms & linear growth verification

100% self-contained from committed CSV/JSON/NPZ files in `experiments/` (no `build/` access required).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
HOPF_DIR = REPO_ROOT / "experiments" / "hopf_extension"
DEFAULT_FIG_DIR = REPO_ROOT / "figures" / "extension-hopf"

# Primary-PDF-checked McDevitt & Okuno (1985, NASA TP-2485) Re_c = 10^7 experimental reference arrays
# (Fig. 25f onset alpha_B ranges at M = [0.725, 0.750, 0.775, 0.800] and Table 4 in-buffet f_bar = 2 pi f c / U_inf
# at M = [0.72, 0.75, 0.77, 0.80], alpha = [6, 4, 4, 4] deg; verified in docs/extension-hopf/stage2-3-independent-audit.md Sec. 5).
m_exp = np.array([0.725, 0.750, 0.775, 0.800])
a_exp_lo = np.array([4.0, 3.3, 2.2, 0.6])
a_exp_hi = np.array([4.1, 3.6, 2.4, 1.2])
TP2485_TABLE4_FBAR = [0.55, 0.47, 0.44, 0.38]


def read_csv(path: Path) -> list[dict[str, str]]:
    with open(path) as f:
        return list(csv.DictReader(f))


def setup_rc() -> None:
    plt.rcParams.update(
        {
            "font.size": 9.5,
            "axes.titlesize": 10.5,
            "axes.labelsize": 9.5,
            "legend.fontsize": 8.0,
            "xtick.labelsize": 8.5,
            "ytick.labelsize": 8.5,
        }
    )


def _load_m0725_full_branch_rows() -> list[dict[str, str]]:
    """Load 321x65 M=0.725 full-BL rows, supplementing Branch B with w=1.0 alpha=4.64 deg from m0725_smoothing_stability.csv."""
    rows = [r for r in read_csv(HOPF_DIR / "naca0012_m0725_hopf_curve.csv") if r["lin_bl_mode"] == "full"]
    have_b464 = any(r.get("branch") == "B" and abs(float(r["alpha_deg"]) - 4.64) < 1e-3 for r in rows)
    sm_path = HOPF_DIR / "m0725_smoothing_stability.csv"
    if not have_b464 and sm_path.exists():
        for sr in read_csv(sm_path):
            if sr.get("smooth_c1_width") == "1.0" and abs(float(sr["alpha_deg"]) - 4.64) < 1e-3:
                rows.append(
                    {
                        "mach": "0.725",
                        "grid": "321x65",
                        "branch": "B",
                        "lin_bl_mode": "full",
                        "alpha_deg": sr["alpha_deg"],
                        "base_CL": sr["base_CL"],
                        "xs_sonic": sr["xs_sonic"],
                        "base_res_l2_vol": sr["base_res_l2_vol"],
                        "base_converged": sr["base_converged"],
                        "resolved": sr["resolved"],
                        "inner_iteration": sr["inner_iteration"],
                        "fallback_used": sr["fallback_used"],
                        "osc_sigma": sr["osc_prop_sigma"],
                        "osc_omega": sr["osc_prop_omega"],
                        "osc_prop_sigma": sr["osc_prop_sigma"],
                        "osc_prop_omega": sr["osc_prop_omega"],
                        "osc_prop_res": sr["osc_prop_res"],
                        "rq_sigma": sr["rq_sigma"],
                        "rq_omega": sr["rq_omega"],
                        "rq_res_J": sr["rq_res_J"],
                    }
                )
                break
    return sorted(rows, key=lambda r: (r.get("branch", ""), float(r["alpha_deg"])))


def plot_fig1_eps_and_sfd(fig_dir: Path) -> Path:
    rows_470 = read_csv(HOPF_DIR / "epsilon_invariance_m0725_a470.csv")
    rows_480 = read_csv(HOPF_DIR / "epsilon_invariance_m0725_a480.csv")
    audit_rows = read_csv(HOPF_DIR / "smooth_c1_baseflow_audit.csv")
    curve_rows = _load_m0725_full_branch_rows()

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.2), dpi=200)

    for rows, a_lbl, ls in [(rows_470, "4.70^\\circ", "-"), (rows_480, "4.80^\\circ", "--")]:
        c0 = [
            r for r in rows
            if r["smooth_c1"].lower() in ("0", "false")
            and r["lin_bl_mode"] == "full"
            and r["direction"] == "global_smooth"
            and r["fd_type"] == "central"
        ]
        c1 = [
            r for r in rows
            if r["smooth_c1"].lower() in ("1", "true")
            and r["lin_bl_mode"] == "full"
            and r["direction"] == "global_smooth"
            and r["fd_type"] == "central"
        ]
        if c0:
            eps0 = [float(r["eps"]) for r in c0]
            rel0 = [max(float(r["rel_diff_vs_ref1e6"]), 1e-10) for r in c0]
            ax1.loglog(eps0, rel0, ls=ls, marker="s", color="#d95f02", lw=1.6, ms=4.5,
                       label=f"Piecewise-$C^0$ ($\\alpha={a_lbl}$)")
        if c1:
            eps1 = [float(r["eps"]) for r in c1]
            rel1 = [max(float(r["rel_diff_vs_ref1e6"]), 1e-10) for r in c1]
            ax1.loglog(eps1, rel1, ls=ls, marker="o", color="#1f77b4", lw=1.9, ms=4.8,
                       label=f"Smooth-$C^1$ (--smooth_c1, $\\alpha={a_lbl}$)")

    ax1.axvspan(1e-8, 1e-5, color="#e8f4f8", alpha=0.5, label="Target FD window $[10^{-8}, 10^{-5}]$")
    ax1.axhline(1e-5, color="#2ca02c", ls=":", lw=1.2, label="Gate G1 tolerance ($10^{-5}$)")
    ax1.set_xlabel("Central-difference step $\\varepsilon$")
    ax1.set_ylabel("Relative $\\mathbf{J}\\mathbf{v}$ deviation $\\|\\mathbf{J}_{\\varepsilon}\\mathbf{v} - \\mathbf{J}_{\\mathrm{ref}}\\mathbf{v}\\|_2 / \\|\\mathbf{J}_{\\mathrm{ref}}\\mathbf{v}\\|_2$")
    ax1.set_title("(a) Gate G1: Matrix-Free $\\mathbf{J}\\mathbf{v}$ Differentiability Plateau ($M_\\infty=0.725$)")
    ax1.grid(True, which="both", alpha=0.28)
    ax1.legend(loc="lower left", ncol=1)

    a_c0 = [float(r["alpha_deg"]) for r in audit_rows]
    cl_c0 = [float(r["CL_c0"]) for r in audit_rows]

    br_colors = {"A": "#1f77b4", "B": "#ff7f0e", "C": "#d62728"}
    for br_k in ("A", "B", "C"):
        sub_b = [r for r in curve_rows if r.get("branch", "A") == br_k]
        if sub_b:
            ax2.plot([float(r["alpha_deg"]) for r in sub_b], [float(r["base_CL"]) for r in sub_b],
                     "-", color=br_colors[br_k], lw=1.6, alpha=0.75, label=f"$C^1$ Branch {br_k} equilibria")

    res_curve = [r for r in curve_rows if r.get("resolved", "1") == "1" and r["osc_sigma"] != ""]
    unres_curve = [r for r in curve_rows if r.get("resolved", "1") != "1" or r["osc_sigma"] == ""]
    stable_r = [r for r in res_curve if float(r["osc_sigma"]) <= 0.0]
    unst_r = [r for r in res_curve if float(r["osc_sigma"]) > 0.0]

    if stable_r:
        ax2.scatter([float(r["alpha_deg"]) for r in stable_r], [float(r["base_CL"]) for r in stable_r],
                    marker="o", s=45, color="#1f77b4", zorder=5, label="Resolved stable ($\\sigma \\leq 0$)")
    if unst_r:
        ax2.scatter([float(r["alpha_deg"]) for r in unst_r], [float(r["base_CL"]) for r in unst_r],
                    marker="D", s=42, color="#d62728", zorder=5, label="Resolved unstable ($\\sigma > 0$)")
    if unres_curve:
        ax2.scatter([float(r["alpha_deg"]) for r in unres_curve], [float(r["base_CL"]) for r in unres_curve],
                    marker="o", s=38, facecolor="none", edgecolor="#666666", zorder=4, label="Unresolved ($\\eta_P > 5\\times 10^{-2}$)")
    ax2.scatter(a_c0, cl_c0, marker="x", s=55, color="#2ca02c", linewidths=1.8, zorder=6, label="Baseline $C^0$ (--smooth_c1 false)")

    urans_path = HOPF_DIR / "eq_seeded_urans_m0725.csv"
    if urans_path.exists():
        urows = [r for r in read_csv(urans_path) if r["status"] in ("limit_cycle", "nonlinear_excursion")]
        if urows:
            ua = [float(r["alpha_deg"]) for r in urows]
            ucl = [float(r["CL_mean"]) for r in urows]
            uhalf = [float(r["dCL_half_amp"]) for r in urows]
            ax2.errorbar(ua, ucl, yerr=uhalf, fmt="s", color="#9467bd", ms=4.5, capsize=3, lw=1.2,
                         label="Eq.-seeded URANS tail $\\overline{C_L} \\pm \\Delta C_L/2$")

    ax2.set_xlabel("Angle of attack $\\alpha$ (deg)")
    ax2.set_ylabel("Lift coefficient $C_L$")
    ax2.set_title("(b) Coexisting Steady Branches A/B/C ($M_\\infty=0.725$, $321\\times 65$)")
    ax2.grid(True, alpha=0.3)
    ax2.legend(loc="lower left", fontsize=7.3)

    fig.tight_layout()
    out = fig_dir / "hopf_fig1_eps_and_sfd.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def plot_fig2_m0725_hopf_crossing(fig_dir: Path) -> Path:
    all_rows = read_csv(HOPF_DIR / "naca0012_m0725_hopf_curve.csv")
    full_all = _load_m0725_full_branch_rows()
    fine_rows = [r for r in read_csv(HOPF_DIR / "naca0012_641x129_hopf_bracket.csv") if r.get("resolved", "1") == "1" and r["osc_sigma"] != ""]
    spec_rows = read_csv(HOPF_DIR / "naca0012_m0725_spectrum_critical.csv")

    full_r = [r for r in full_all if r.get("resolved", "1") == "1" and r["osc_sigma"] != ""]
    froz_r = [r for r in all_rows if r["lin_bl_mode"] == "frozen"]

    fig, axes = plt.subplots(1, 3, figsize=(16.2, 5.2), dpi=200)
    ax_a, ax_b, ax_c = axes

    # (a) Critical complex plane spectrum + per-branch resolved eigenvalue locus
    phys_spec = [r for r in spec_rows if int(r.get("is_physical", "1")) == 1]
    sp_sig = [float(r["sigma"]) for r in phys_spec]
    sp_om = [float(r["omega"]) for r in phys_spec]
    ax_a.axvline(0.0, color="black", ls="--", lw=1.1)
    ax_a.scatter(sp_sig, sp_om, c="#7f7f7f", s=34, alpha=0.75, label="Arnoldi Ritz pairs ($\\pm\\omega$)")
    ax_a.scatter(sp_sig, [-w for w in sp_om], c="#7f7f7f", s=34, alpha=0.75)

    loc_sig = [float(r["osc_sigma"]) for r in full_r]
    loc_om = [float(r["osc_omega"]) for r in full_r]
    loc_al = [float(r["alpha_deg"]) for r in full_r]
    sc = ax_a.scatter(loc_sig, loc_om, c=loc_al, cmap="coolwarm", s=62, edgecolor="black", linewidth=0.6, zorder=5,
                      label="Resolved oscillatory modes $+\\omega(\\alpha)$")
    ax_a.scatter(loc_sig, [-w for w in loc_om], c=loc_al, cmap="coolwarm", s=50, edgecolor="black", linewidth=0.5, zorder=5)
    cb = fig.colorbar(sc, ax=ax_a, pad=0.02)
    cb.set_label("$\\alpha$ (deg)")
    ax_a.set_xlabel("Growth rate $\\sigma = \\mathrm{Re}(\\lambda)$ ($U_\\infty / c$)")
    ax_a.set_ylabel("Angular frequency $\\omega = \\mathrm{Im}(\\lambda)$ ($U_\\infty / c$)")
    ax_a.set_title("(a) Resolved Spectrum ($4\\mathrm{L}\\text{-W}\\times 40$, $321\\times 65$)")
    ax_a.grid(True, alpha=0.3)
    ax_a.legend(loc="upper left", fontsize=7.5)

    # (b) Per-branch growth rate sigma(alpha): Branches A, B (including 4.64 deg), C & 641x129 F_A/F_B/F_C
    ax_b.axhline(0.0, color="black", ls="--", lw=1.1)
    ax_b.axvspan(4.62, 4.78, color="#ffe8cc", alpha=0.50, label="$321\\times 65$ coexistence ($4.62^\\circ\\text{–}4.78^\\circ$)")
    ax_b.axvspan(4.66, 4.68, color="#ffd8a8", alpha=0.85, label="Branch B sign change $[4.66^\\circ, 4.68^\\circ]$")
    br_styles = {"A": ("#1f77b4", "o"), "B": ("#ff7f0e", "s"), "C": ("#d62728", "D")}
    for br_k, (col_b, mk_b) in br_styles.items():
        sub_b = sorted([r for r in full_r if r.get("branch", "B") == br_k], key=lambda x: float(x["alpha_deg"]))
        if sub_b:
            ax_b.plot([float(r["alpha_deg"]) for r in sub_b], [float(r["osc_sigma"]) for r in sub_b],
                      f"-{mk_b}", color=col_b, lw=1.9, ms=5.0, label=f"Full BL Branch {br_k} ($321\\times 65$)")
    froz_osc = [r for r in froz_r if r.get("resolved", "0") == "1" and r["osc_sigma"] != ""]
    if froz_osc:
        ax_b.plot([float(r["alpha_deg"]) for r in froz_osc], [float(r["osc_sigma"]) for r in froz_osc],
                  "--v", color="#17becf", lw=1.6, ms=5.0, label="Frozen-$\\mu_t$ resolved osc.")
    if fine_rows:
        f_styles = {"F_A": ("^", "#2ca02c"), "F_B": ("v", "#1b7837"), "F_C": ("P", "#00441b")}
        for fbr_k, (fmk, fcol) in f_styles.items():
            sub_f = sorted(
                [r for r in fine_rows if r.get("branch", "F_B") == fbr_k],
                key=lambda x: float(x["alpha_deg"]),
            )
            if sub_f:
                ax_b.plot(
                    [float(r["alpha_deg"]) for r in sub_f],
                    [float(r["osc_sigma"]) for r in sub_f],
                    f"-.{fmk}", color=fcol, lw=1.5, ms=5.0,
                    label=f"$641\\times 129$ ${fbr_k}$ ($5\\mathrm{{L}}\\text{{-W}}\\times 30$)",
                )
    # Keep bottom band [-0.215, -0.075] clear of all data (min sigma = -0.0669) so the legend never covers F_C or A/B
    ax_b.set_ylim(-0.215, 0.250)
    ax_b.set_xlabel("Angle of attack $\\alpha$ (deg)")
    ax_b.set_ylabel("Resolved oscillatory growth rate $\\sigma_P$ ($U_\\infty / c$)")
    ax_b.set_title("(b) Per-Branch $\\sigma(\\alpha)$ (TP-2485 exp. onset $4.0^\\circ\\text{–}4.1^\\circ$)")
    ax_b.grid(True, alpha=0.3)
    ax_b.legend(loc="lower left", ncol=2, fontsize=6.6, framealpha=0.93)

    # (c) Per-branch reduced frequency omega(alpha) vs equilibrium-seeded URANS & TP-2485 in-buffet reference
    for br_k, (col_b, mk_b) in br_styles.items():
        sub_b = sorted([r for r in full_r if r.get("branch", "B") == br_k], key=lambda x: float(x["alpha_deg"]))
        if sub_b:
            ax_c.plot([float(r["alpha_deg"]) for r in sub_b], [float(r["osc_omega"]) for r in sub_b],
                      f"-{mk_b}", color=col_b, lw=1.9, ms=5.0, label=f"Eigenvalue $\\omega$ Branch {br_k}")
    urans_p = HOPF_DIR / "eq_seeded_urans_m0725.csv"
    if urans_p.exists():
        ur_lin = [
            r for r in read_csv(urans_p)
            if r["status"] != "damped_equilibrium"
            and r.get("lin_fit_omega", "") != ""
            and float(r["lin_fit_omega"]) > 0.2
        ]
        if ur_lin:
            ax_c.scatter([float(r["alpha_deg"]) for r in ur_lin], [float(r["lin_fit_omega"]) for r in ur_lin],
                         marker="*", s=110, color="black", zorder=6, label="Eq.-URANS linear-phase $\\omega_{\\mathrm{fit}}$")
        ur_nl = [r for r in read_csv(urans_p) if r["status"] in ("limit_cycle", "nonlinear_excursion") and float(r["omega_lc"]) > 0.0]
        if ur_nl:
            ax_c.plot([float(r["alpha_deg"]) for r in ur_nl], [float(r["omega_lc"]) for r in ur_nl],
                      "s", color="#9467bd", ms=6.0, label="Eq.-URANS nonlinear tail $\\omega$")
    ax_c.axhline(TP2485_TABLE4_FBAR[0], color="#444444", ls=":", lw=1.2,
                 label=f"TP-2485 Table 4 in-buffet ($M=0.72, 6^\\circ$: $\\bar{{f}}={TP2485_TABLE4_FBAR[0]:.2f}$)")
    ax_c.axhspan(0.28, 0.35, color="#e6f5d0", alpha=0.6,
                 label="WP4.2 URANS band ($0.28\\text{–}0.35$; inner iterations unconverged)")
    ax_c.set_xlabel("Angle of attack $\\alpha$ (deg)")
    ax_c.set_ylabel("Reduced frequency $\\bar{f} = \\omega c / U_\\infty$ (rad)")
    ax_c.set_title("(c) Linear $\\omega(\\alpha)$ vs. Nonlinear Slow-Scale Response")
    ax_c.grid(True, alpha=0.3)
    ax_c.legend(loc="lower left", fontsize=6.9)

    fig.tight_layout()
    out = fig_dir / "hopf_fig2_m0725_hopf_crossing.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def plot_fig3_critical_eigenmode_2d(fig_dir: Path) -> Path:
    npz = np.load(HOPF_DIR / "naca0012_m0725_eigenmode_nearfield.npz")
    surf_eig = read_csv(HOPF_DIR / "naca0012_m0725_eigenmode_surface_critical.csv")
    meta = npz["meta"]  # [mach, alpha_deg, sigma, omega]
    xc = npz["xc"].astype(np.float64)
    yc = npz["yc"].astype(np.float64)
    dp_r = npz["dp_r"].astype(np.float64)
    dp_i = npz["dp_i"].astype(np.float64)
    du_r = npz["du_r"].astype(np.float64)

    scale = max(float(np.percentile(np.hypot(dp_r, dp_i), 99.8)), 1e-12)
    dp_r /= scale
    dp_i /= scale
    du_scale = max(float(np.percentile(np.abs(du_r), 99.8)), 1e-12)
    du_rn = du_r / du_scale

    xf = xc.ravel()
    yf = yc.ravel()
    mask_pts = (xf >= -0.45) & (xf <= 1.75) & (yf >= -0.65) & (yf <= 0.95)
    xf_m, yf_m = xf[mask_pts], yf[mask_pts]
    tri = mtri.Triangulation(xf_m, yf_m)
    xt = xf_m[tri.triangles].mean(axis=1)
    yt = yf_m[tri.triangles].mean(axis=1)
    af_y = 0.6 * (0.2969 * np.sqrt(np.clip(xt, 0.0, 1.0)) - 0.1260 * np.clip(xt, 0.0, 1.0)
                  - 0.3516 * np.clip(xt, 0.0, 1.0) ** 2 + 0.2843 * np.clip(xt, 0.0, 1.0) ** 3
                  - 0.1036 * np.clip(xt, 0.0, 1.0) ** 4)
    inside_af = (xt > 0.002) & (xt < 0.998) & (np.abs(yt) < 0.92 * af_y)
    x_tri = xf_m[tri.triangles]
    y_tri = yf_m[tri.triangles]
    max_edge = np.maximum.reduce([
        np.hypot(x_tri[:, 1] - x_tri[:, 0], y_tri[:, 1] - y_tri[:, 0]),
        np.hypot(x_tri[:, 2] - x_tri[:, 1], y_tri[:, 2] - y_tri[:, 1]),
        np.hypot(x_tri[:, 0] - x_tri[:, 2], y_tri[:, 0] - y_tri[:, 2]),
    ])
    tri.set_mask(inside_af | (max_edge > 0.28))

    x_foil = np.linspace(0.0, 1.0, 201)
    y_foil = 0.6 * (0.2969 * np.sqrt(x_foil) - 0.1260 * x_foil - 0.3516 * x_foil ** 2
                    + 0.2843 * x_foil ** 3 - 0.1036 * x_foil ** 4)

    fig, axes = plt.subplots(2, 2, figsize=(13.8, 9.6), dpi=200)
    levels = np.linspace(-1.0, 1.0, 41)

    panels = [
        (axes[0, 0], np.clip(dp_r.ravel()[mask_pts], -1.0, 1.0),
         f"(a) Oscillatory Buffet Mode $\\mathrm{{Re}}(\\hat{{p}})$ ($M={meta[0]:.3f}, \\alpha={meta[1]:.2f}^\\circ$)"),
        (axes[0, 1], np.clip(dp_i.ravel()[mask_pts], -1.0, 1.0),
         f"(b) Quadrature Pressure Phase $\\mathrm{{Im}}(\\hat{{p}})$ ($\\sigma={meta[2]:+.3f}, \\omega={meta[3]:.3f}$)"),
        (axes[1, 0], np.clip(du_rn.ravel()[mask_pts], -1.0, 1.0),
         "(c) Streamwise Velocity Mode $\\mathrm{Re}(\\hat{u})$ (Shock-Foot & Separated Shear Layer)"),
    ]
    for ax, fld, title in panels:
        cf = ax.tricontourf(tri, fld, levels=levels, cmap="RdBu_r", extend="both")
        ax.fill(np.concatenate([x_foil, x_foil[::-1]]), np.concatenate([y_foil, -y_foil[::-1]]),
                color="#dddddd", edgecolor="black", lw=1.0, zorder=6)
        fig.colorbar(cf, ax=ax, shrink=0.88, pad=0.02)
        ax.set_xlim(-0.35, 1.60)
        ax.set_ylim(-0.55, 0.85)
        ax.set_aspect("equal")
        ax.set_xlabel("$x / c$")
        ax.set_ylabel("$y / c$")
        ax.set_title(title)

    ax_d = axes[1, 1]
    up = sorted([r for r in surf_eig if r["side"] == "upper"], key=lambda r: float(r["x"]))
    lo = sorted([r for r in surf_eig if r["side"] == "lower"], key=lambda r: float(r["x"]))
    s_max = max((float(r["dp_amp"]) for r in surf_eig), default=1.0)
    ax_d.plot([float(r["x"]) for r in up], [float(r["dp_amp"]) / s_max for r in up],
              "-", color="#d62728", lw=2.1, label="Upper surface $|\\hat{p}| / |\\hat{p}|_{\\max}$")
    ax_d.plot([float(r["x"]) for r in lo], [float(r["dp_amp"]) / s_max for r in lo],
              "--", color="#1f77b4", lw=1.7, label="Lower surface $|\\hat{p}| / |\\hat{p}|_{\\max}$")
    ax_d2 = ax_d.twinx()
    ax_d2.plot([float(r["x"]) for r in up], [math.degrees(float(r["dp_phase_rad"])) for r in up],
               ":", color="#2ca02c", lw=1.5, label="Upper phase $\\arg(\\hat{p})$ (deg)")
    ax_d.set_xlabel("Chordwise station $x / c$")
    ax_d.set_ylabel("Normalized surface pressure mode $|\\hat{p}| / |\\hat{p}|_{\\max}$")
    ax_d2.set_ylabel("Upper-surface phase $\\arg(\\hat{p})$ (deg)", color="#2ca02c")
    ax_d.set_title("(d) One-Sided Upper-Shock Surface Mode Localization & Phase Propagation")
    ax_d.grid(True, alpha=0.3)
    h1, l1 = ax_d.get_legend_handles_labels()
    h2, l2 = ax_d2.get_legend_handles_labels()
    ax_d.legend(h1 + h2, l1 + l2, loc="upper right")

    fig.tight_layout()
    out = fig_dir / "hopf_fig3_critical_eigenmode_2d.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def plot_fig4_two_regime_c7(fig_dir: Path) -> Path:
    rows = read_csv(HOPF_DIR / "two_regime_c7_hopf_vs_dm.csv")
    arch = [r for r in rows if "cwk100" in r["regime"]]
    phys = [r for r in rows if "cwk025" in r["regime"]]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.3), dpi=200)

    ax1.axhline(0.0, color="black", ls="--", lw=1.1)
    arch_res = [r for r in arch if r.get("resolved", "1") == "1" and r["phys_sigma"] != ""]
    arch_est = [r for r in arch if r.get("resolved", "1") != "1" and r.get("est_sigma", "") != ""]
    if arch_res:
        ax1.plot([float(r["alpha_deg"]) for r in arch_res], [float(r["phys_sigma"]) for r in arch_res],
                 "s", color="#1f77b4", ms=6.0, label="Archival ($C_{wk}=1.00$): resolved")
    if arch_est:
        ax1.scatter([float(r["alpha_deg"]) for r in arch_est], [float(r["est_sigma"]) for r in arch_est],
                    marker="s", s=45, facecolor="none", edgecolor="#1f77b4", lw=1.5,
                    label="Archival ($C_{wk}=1.00$): unresolved est. ($\\eta_P > 0.05$)")

    # Group physical c7.inp resolved points by branch so branch jumps are not joined by lines
    phys_res = [r for r in phys if r.get("resolved", "1") == "1" and r["phys_sigma"] != ""]
    branches_p = sorted({r.get("branch", "C7_B1") for r in phys_res})
    for br_p in branches_p:
        sub_p = [r for r in phys_res if r.get("branch", "C7_B1") == br_p]
        ax1.plot([float(r["alpha_deg"]) for r in sub_p], [float(r["phys_sigma"]) for r in sub_p],
                 "-o" if len(sub_p) > 1 else "D", color="#d62728", lw=1.9, ms=5.8,
                 label=f"Physical ($C_{{wk}}=0.25$) {br_p}: resolved")

    ax1.set_ylim(-0.93, 0.08)
    ax1.set_xlabel("Angle of attack $\\alpha$ (deg) on archived NAL c7.inp mesh")
    ax1.set_ylabel("Physical Jacobian growth rate $\\sigma_P$ ($U_\\infty / c$)")
    ax1.set_title("(a) Propagator Eigenvalues on c7.inp ($M_\\infty=0.725$, $4\\mathrm{L}\\text{-W}\\times 40$)")
    ax1.grid(True, alpha=0.3)
    ax1.legend(loc="lower right", fontsize=7.6)

    ax2.axhline(1.0, color="black", ls="--", lw=1.1, label="Discrete stability circle $|\\mu(D\\mathcal{M})| = 1$")
    for sub, pfx, col_base, ls in [
        (arch, "Archival $C_{wk}=1.00$", "#1f77b4", "--"),
        (phys, "Physical $C_{wk}=0.25$", "#d62728", "-"),
    ]:
        al = [float(r["alpha_deg"]) for r in sub]
        ax2.plot(al, [float(r["abs_mu_1L_SG"]) for r in sub], ls=ls, marker="o", color=col_base, lw=1.6, ms=4.5,
                 label=f"{pfx}: 1L-SG")
        ax2.plot(al, [float(r["abs_mu_2L_V"]) for r in sub], ls=ls, marker="^",
                 color=("#2ca02c" if "1.00" in pfx else "#ff7f0e"), lw=1.6, ms=4.8,
                 label=f"{pfx}: 2L-V")
        ax2.plot(al, [float(r["abs_mu_3L_V_32_16_4"]) for r in sub], ls=ls, marker="D",
                 color=("#17becf" if "1.00" in pfx else "#9467bd"), lw=1.7, ms=4.8,
                 label=f"{pfx}: 3L-V 32/16/4")

    ax2.set_ylim(0.84, 2.55)
    ax2.set_xlabel("Angle of attack $\\alpha$ (deg) on archived NAL c7.inp mesh")
    ax2.set_ylabel("Leading pseudo-time multiplier modulus $|\\mu(D\\mathcal{M})|$")
    ax2.set_title("(b) Discrete Iteration-Map Multipliers $D\\mathcal{M}$ Across Schedules")
    ax2.grid(True, alpha=0.3)
    ax2.legend(loc="upper right", fontsize=7.4, ncol=2)

    fig.tight_layout()
    out = fig_dir / "hopf_fig4_two_regime_c7.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def plot_fig5_eq_seeded_urans(fig_dir: Path) -> Path:
    urows = read_csv(HOPF_DIR / "eq_seeded_urans_m0725.csv")
    ts_rows = read_csv(HOPF_DIR / "eq_seeded_urans_timeseries_m0725.csv")
    curve_rows = _load_m0725_full_branch_rows()

    fig, axes = plt.subplots(1, 3, figsize=(16.0, 5.0), dpi=200)
    ax_a, ax_b, ax_c = axes

    by_a: dict[str, tuple[list[float], list[float]]] = {}
    for r in ts_rows:
        lbl = f"{r.get('branch', '')} {r['alpha_deg']}".strip()
        t_l, cl_l = by_a.setdefault(lbl, ([], []))
        t_l.append(float(r["t_star"]))
        cl_l.append(float(r["CL"]))
    palette = ["#1f77b4", "#2ca02c", "#ff7f0e", "#d62728", "#9467bd", "#8c564b"]
    for idx, k in enumerate(by_a):
        ax_a.plot(by_a[k][0], by_a[k][1], lw=1.35, color=palette[idx % len(palette)], label=f"{k}$^\\circ$")
    ax_a.set_xlabel("Physical convective time $t^* = t U_\\infty / c$")
    ax_a.set_ylabel("Lift coefficient $C_L(t^*)$")
    ax_a.set_title("(a) Equilibrium-Seeded $4\\mathrm{L}\\text{-W}\\times 40$ BDF2 URANS ($M_\\infty=0.725$)")
    ax_a.grid(True, alpha=0.3)
    ax_a.legend(loc="lower left", ncol=1, fontsize=7.6)

    # (b) Linear-phase growth rate fit vs eigenvalue ONLY for genuinely growing oscillatory runs
    # (4.66 deg B and 4.70 deg A show no growth by t* = 35, dCL_ptp < 1e-6, and do not measure a decay rate)
    fit_r = [
        r for r in urows
        if r["status"] != "damped_equilibrium"
        and r.get("lin_fit_sigma", "") != ""
        and r.get("lin_fit_omega", "") != ""
        and float(r["lin_fit_omega"]) > 0.2
    ]
    eig_lookup = {
        (r["branch"], round(float(r["alpha_deg"]), 2)): r
        for r in curve_rows
        if r.get("resolved", "0") == "1" and r["osc_prop_sigma"] != ""
    }
    ax_b.axhline(0.0, color="black", ls="--", lw=1.0)
    ax_b.axvspan(4.66, 4.68, color="#ffd8a8", alpha=0.65, label="Branch B sign change $[4.66^\\circ, 4.68^\\circ]$")
    if fit_r:
        al_fit = [float(r["alpha_deg"]) for r in fit_r]
        sg_fit = [float(r["lin_fit_sigma"]) for r in fit_r]
        ax_b.scatter(al_fit, sg_fit, marker="*", s=125, color="#d62728", edgecolor="black", zorder=6,
                     label="URANS linear-phase $\\sigma_{\\mathrm{fit}}$")
        eig_al, eig_p, eig_rq = [], [], []
        for r in fit_r:
            key = (r["branch"], round(float(r["alpha_deg"]), 2))
            if key in eig_lookup:
                eig_al.append(float(r["alpha_deg"]))
                eig_p.append(float(eig_lookup[key]["osc_prop_sigma"]))
                eig_rq.append(float(eig_lookup[key]["rq_sigma"]))
        if eig_al:
            ax_b.scatter(eig_al, eig_p, marker="o", s=60, facecolor="none", edgecolor="#1f77b4", lw=1.8, zorder=5,
                         label="Eigenvalue $\\sigma_P$ ($4\\mathrm{L}\\text{-W}\\times 40$)")
            ax_b.scatter(eig_al, eig_rq, marker="s", s=55, facecolor="none", edgecolor="#2ca02c", lw=1.6, zorder=5,
                         label="Exact-$\\mathbf{J}$ Rayleigh quotient $\\sigma_{\\mathrm{RQ}}$")
    ax_b.set_xlim(4.64, 4.83)
    ax_b.set_ylim(-0.02, 0.20)
    ax_b.set_xlabel("Angle of attack $\\alpha$ (deg)")
    ax_b.set_ylabel("Linear growth rate $\\sigma$ ($U_\\infty / c$)")
    ax_b.set_title("(b) Post-Onset Linear Growth Rate Verification ($4.68^\\circ$ B & $4.80^\\circ$ C)")
    ax_b.grid(True, alpha=0.3)
    ax_b.legend(loc="upper left", fontsize=7.3)

    # (c) Linear-phase frequency vs nonlinear excursion frequency
    om_lin = [
        r for r in urows
        if r["status"] != "damped_equilibrium"
        and r.get("lin_fit_omega", "") != ""
        and float(r["lin_fit_omega"]) > 0.2
    ]
    om_nl = [r for r in urows if r["status"] in ("limit_cycle", "nonlinear_excursion") and float(r["omega_lc"]) > 0.0]
    if om_lin:
        ax_c.scatter([float(r["alpha_deg"]) for r in om_lin], [float(r["lin_fit_omega"]) for r in om_lin],
                     marker="*", s=125, color="#d62728", edgecolor="black", zorder=6,
                     label="URANS linear-phase $\\omega_{\\mathrm{fit}}$ ($0.67\\text{–}0.69$)")
        eig_al_w, eig_om_w = [], []
        for r in om_lin:
            key = (r["branch"], round(float(r["alpha_deg"]), 2))
            if key in eig_lookup:
                eig_al_w.append(float(r["alpha_deg"]))
                eig_om_w.append(float(eig_lookup[key]["osc_prop_omega"]))
        if eig_al_w:
            ax_c.scatter(eig_al_w, eig_om_w, marker="o", s=60, facecolor="none", edgecolor="#1f77b4", lw=1.8, zorder=5,
                         label="Eigenvalue $\\omega_P$ ($4\\mathrm{L}\\text{-W}\\times 40$)")
    if om_nl:
        ax_c.scatter([float(r["alpha_deg"]) for r in om_nl], [float(r["omega_lc"]) for r in om_nl],
                     marker="s", s=65, color="#9467bd", zorder=5,
                     label="URANS large-amplitude excursion $\\omega$ ($\\approx 0.28$)")
    ax_c.set_xlim(4.64, 4.83)
    ax_c.set_ylim(0.20, 0.78)
    ax_c.set_xlabel("Angle of attack $\\alpha$ (deg)")
    ax_c.set_ylabel("Angular reduced frequency $\\omega c / U_\\infty$ (rad)")
    ax_c.set_title("(c) Linear Eigenfrequency vs. Large-Amplitude Excursion")
    ax_c.grid(True, alpha=0.3)
    ax_c.legend(loc="lower left", fontsize=7.3)

    fig.tight_layout()
    out = fig_dir / "hopf_fig5_eq_seeded_urans.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def generate_all_hopf_figures(fig_dir: Path) -> list[Path]:
    fig_dir.mkdir(parents=True, exist_ok=True)
    setup_rc()
    outs = [
        plot_fig1_eps_and_sfd(fig_dir),
        plot_fig2_m0725_hopf_crossing(fig_dir),
        plot_fig3_critical_eigenmode_2d(fig_dir),
        plot_fig4_two_regime_c7(fig_dir),
        plot_fig5_eq_seeded_urans(fig_dir),
    ]
    for p in outs:
        print(f"  Generated {p}", flush=True)
    return outs


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fig-dir", type=Path, default=DEFAULT_FIG_DIR)
    args = ap.parse_args()
    generate_all_hopf_figures(args.fig_dir)


if __name__ == "__main__":
    main()
