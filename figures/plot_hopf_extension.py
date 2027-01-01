#!/usr/bin/env python3
"""Generate all 8 publication-quality figures for the Stage 2–3 Hopf Bifurcation Research Extension.

Outputs (written to `figures/` by default, or `--fig-dir`):
  1. hopf_fig1_eps_and_sfd.png               : Gate G1 FD epsilon-invariance & C^0 vs C^1 SFD+JFNK base-flow polar
  2. hopf_fig2_m0725_hopf_crossing.png       : M=0.725 complex spectrum, sigma(alpha), full vs frozen BL, 641x129
  3. hopf_fig3_critical_eigenmode_2d.png     : 2D global eigenmode Re(dp), Im(dp), Re(du) & surface |dp|/phase
  4. hopf_fig4_two_regime_c7_proof.png       : Two-regime proof on archived NAL c7.inp: sigma(J) vs |mu(DM)|
  5. hopf_fig5_stuart_landau_urans.png       : BDF2 URANS waveforms & supercritical Stuart-Landau scaling fit
  6. hopf_fig6_naca0012_mach_alpha_envelope.png : Complete NACA 0012 (M_inf, alpha) Hopf envelope & omega_c(M_inf)
  7. hopf_fig7_thickness_and_biconvex.png    : NACA 0009-0015 thickness series & 14%/18% biconvex Mach hysteresis
  8. hopf_fig8_rae2822_and_synthesis.png     : RAE 2822 AGARD Case 6 steady Cp + Hopf curves + multi-airfoil synthesis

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

REPO_ROOT = Path(__file__).resolve().parents[1]
HOPF_DIR = REPO_ROOT / "experiments" / "hopf_extension"
P3_DIR = REPO_ROOT / "experiments" / "phase3_buffet"
DEFAULT_FIG_DIR = REPO_ROOT / "figures"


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


def plot_fig1_eps_and_sfd(fig_dir: Path) -> Path:
    rows_470 = read_csv(HOPF_DIR / "epsilon_invariance_m0725_a470.csv")
    rows_480 = read_csv(HOPF_DIR / "epsilon_invariance_m0725_a480.csv")
    audit_rows = read_csv(HOPF_DIR / "smooth_c1_baseflow_audit.csv")
    curve_rows = [r for r in read_csv(HOPF_DIR / "naca0012_m0725_hopf_curve.csv") if r["lin_bl_mode"] == "full"]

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

    urans_path = HOPF_DIR / "stuart_landau_urans_m0725.csv"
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
    ax2.set_title("(b) Coexisting Steady Branches A/B/C ($M_\\infty=0.725$, PROVISIONAL)")
    ax2.grid(True, alpha=0.3)
    ax2.legend(loc="lower left", fontsize=7.3)

    fig.tight_layout()
    out = fig_dir / "hopf_fig1_eps_and_sfd.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def plot_fig2_m0725_hopf_crossing(fig_dir: Path) -> Path:
    rows = read_csv(HOPF_DIR / "naca0012_m0725_hopf_curve.csv")
    cert = json.loads((HOPF_DIR / "naca0012_m0725_certificates.json").read_text())
    fine_rows = [r for r in read_csv(HOPF_DIR / "naca0012_641x129_hopf_bracket.csv") if r.get("resolved", "1") == "1" and r["osc_sigma"] != ""]
    spec_rows = read_csv(HOPF_DIR / "naca0012_m0725_spectrum_critical.csv")

    full_r = [r for r in rows if r["lin_bl_mode"] == "full" and r.get("resolved", "1") == "1" and r["osc_sigma"] != ""]
    froz_r = [r for r in rows if r["lin_bl_mode"] == "frozen"]
    hc = cert["hopf_crossing"]

    fig, axes = plt.subplots(1, 3, figsize=(16.0, 5.1), dpi=200)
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
    ax_a.set_title("(a) Resolved Spectrum ($4\\mathrm{L}\\text{-W}\\times 40$, PROVISIONAL)")
    ax_a.grid(True, alpha=0.3)
    ax_a.legend(loc="upper left", fontsize=7.5)

    # (b) Per-branch growth rate sigma(alpha): Branches A, B, C (no cross-branch lines!)
    ax_b.axhline(0.0, color="black", ls="--", lw=1.1)
    ax_b.axvspan(4.62, 4.78, color="#ffe8cc", alpha=0.55, label="Coexistence band ($4.62^\\circ\\text{–}4.78^\\circ$)")
    br_styles = {"A": ("#1f77b4", "o"), "B": ("#ff7f0e", "s"), "C": ("#d62728", "D")}
    for br_k, (col_b, mk_b) in br_styles.items():
        sub_b = [r for r in full_r if r.get("branch", "B") == br_k]
        if sub_b:
            ax_b.plot([float(r["alpha_deg"]) for r in sub_b], [float(r["osc_sigma"]) for r in sub_b],
                      f"-{mk_b}", color=col_b, lw=1.9, ms=5.2, label=f"Full BL Branch {br_k} ($321\\times 65$)")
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
                fbr_tex = fbr_k.replace("F_", "F_")
                ax_b.plot(
                    [float(r["alpha_deg"]) for r in sub_f],
                    [float(r["osc_sigma"]) for r in sub_f],
                    f"-.{fmk}", color=fcol, lw=1.5, ms=5.0,
                    label=f"$641\\times 129$ ${fbr_tex}$ ($5\\mathrm{{L}}\\text{{-W}}\\times 30$)",
                )
    if hc.get("found"):
        ax_b.axvline(hc["alpha_c_deg"], color="#ff7f0e", ls=":", lw=1.4)
        ax_b.text(hc["alpha_c_deg"] + 0.01, -0.055,
                  f"Branch B crossing\n$\\alpha_c \\approx {hc['alpha_c_deg']:.3f}^\\circ$",
                  color="#b05000", fontsize=7.8)
    ax_b.set_xlabel("Angle of attack $\\alpha$ (deg)")
    ax_b.set_ylabel("Resolved oscillatory growth rate $\\sigma$ ($U_\\infty / c$)")
    ax_b.set_title("(b) Per-Branch $\\sigma(\\alpha)$ (Frozen-$\\mu_t$: no osc. resolved, real $\\sigma\\approx +1.0$)")
    ax_b.grid(True, alpha=0.3)
    ax_b.legend(loc="upper left", fontsize=7.2)

    # (c) Per-branch reduced frequency omega(alpha) vs equilibrium-seeded URANS
    for br_k, (col_b, mk_b) in br_styles.items():
        sub_b = [r for r in full_r if r.get("branch", "B") == br_k]
        if sub_b:
            ax_c.plot([float(r["alpha_deg"]) for r in sub_b], [float(r["osc_omega"]) for r in sub_b],
                      f"-{mk_b}", color=col_b, lw=1.9, ms=5.0, label=f"Eigenvalue $\\omega$ Branch {br_k}")
    urans_p = HOPF_DIR / "stuart_landau_urans_m0725.csv"
    if urans_p.exists():
        ur_lin = [r for r in read_csv(urans_p) if r.get("lin_fit_omega", "") != "" and float(r["lin_fit_omega"]) > 0.2]
        if ur_lin:
            ax_c.scatter([float(r["alpha_deg"]) for r in ur_lin], [float(r["lin_fit_omega"]) for r in ur_lin],
                         marker="*", s=110, color="black", zorder=6, label="Eq.-URANS linear-phase $\\omega_{\\mathrm{fit}}$")
        ur_nl = [r for r in read_csv(urans_p) if r["status"] in ("limit_cycle", "nonlinear_excursion") and float(r["omega_lc"]) > 0.0]
        if ur_nl:
            ax_c.plot([float(r["alpha_deg"]) for r in ur_nl], [float(r["omega_lc"]) for r in ur_nl],
                      "s", color="#9467bd", ms=6.0, label="Eq.-URANS nonlinear tail $\\omega$")
    ax_c.axhspan(0.28, 0.35, color="#e6f5d0", alpha=0.6,
                 label="WP4.2 URANS band ($0.28\\text{–}0.35$; inner iterations unconverged, see audit)")
    ax_c.set_xlabel("Angle of attack $\\alpha$ (deg)")
    ax_c.set_ylabel("Reduced frequency $\\bar{f} = \\omega c / U_\\infty$ (rad)")
    ax_c.set_title("(c) Linear $\\omega(\\alpha)$ vs. Nonlinear Slow-Scale Response")
    ax_c.grid(True, alpha=0.3)
    ax_c.legend(loc="lower left", fontsize=7.2)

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

    # Normalize by peak pressure perturbation amplitude for clean dimensionless display
    scale = max(float(np.percentile(np.hypot(dp_r, dp_i), 99.8)), 1e-12)
    dp_r /= scale
    dp_i /= scale
    du_scale = max(float(np.percentile(np.abs(du_r), 99.8)), 1e-12)
    du_rn = du_r / du_scale

    # Build unstructured quad-center triangulation masking cells far outside near-field window
    xf = xc.ravel()
    yf = yc.ravel()
    mask_pts = (xf >= -0.45) & (xf <= 1.75) & (yf >= -0.65) & (yf <= 0.95)
    xf_m, yf_m = xf[mask_pts], yf[mask_pts]
    tri = mtri.Triangulation(xf_m, yf_m)
    # Mask triangles spanning across the airfoil interior thickness
    xt = xf_m[tri.triangles].mean(axis=1)
    yt = yf_m[tri.triangles].mean(axis=1)
    af_y = 0.6 * (0.2969 * np.sqrt(np.clip(xt, 0.0, 1.0)) - 0.1260 * np.clip(xt, 0.0, 1.0)
                  - 0.3516 * np.clip(xt, 0.0, 1.0) ** 2 + 0.2843 * np.clip(xt, 0.0, 1.0) ** 3
                  - 0.1036 * np.clip(xt, 0.0, 1.0) ** 4)
    inside_af = (xt > 0.002) & (xt < 0.998) & (np.abs(yt) < 0.92 * af_y)
    # Also mask overly long stretched boundary triangles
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
         f"(a) Critical Buffet Mode $\\mathrm{{Re}}(\\hat{{p}})$ ($M={meta[0]:.3f}, \\alpha={meta[1]:.2f}^\\circ$)"),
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
    for idx_b, br_p in enumerate(branches_p):
        sub_p = [r for r in phys_res if r.get("branch", "C7_B1") == br_p]
        ax1.plot([float(r["alpha_deg"]) for r in sub_p], [float(r["phys_sigma"]) for r in sub_p],
                 "-o" if len(sub_p) > 1 else "D", color="#d62728", lw=1.9, ms=5.8,
                 label=f"Physical ($C_{{wk}}=0.25$) {br_p}: resolved")

    ax1.set_xlabel("Angle of attack $\\alpha$ (deg) on archived NAL c7.inp mesh")
    ax1.set_ylabel("Physical Jacobian growth rate $\\sigma(\\mathbf{J})$ ($U_\\infty / c$)")
    ax1.set_title("(a) Continuous Spectrum $\\lambda(\\mathbf{J})$ on c7.inp ($M_\\infty=0.725$, PROVISIONAL)")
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

    ax2.set_xlabel("Angle of attack $\\alpha$ (deg) on archived NAL c7.inp mesh")
    ax2.set_ylabel("Leading pseudo-time multiplier modulus $|\\mu(D\\mathcal{M})|$")
    ax2.set_title("(b) Discrete Iteration-Map Multipliers $D\\mathcal{M}$ Across Schedules")
    ax2.grid(True, alpha=0.3)
    ax2.legend(loc="best", fontsize=7.4, ncol=2)

    fig.tight_layout()
    out = fig_dir / "hopf_fig4_two_regime_c7_proof.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def plot_fig5_stuart_landau(fig_dir: Path) -> Path:
    urows = read_csv(HOPF_DIR / "stuart_landau_urans_m0725.csv")
    ts_rows = read_csv(HOPF_DIR / "stuart_landau_urans_timeseries_m0725.csv")
    fit = json.loads((HOPF_DIR / "stuart_landau_fit_m0725.json").read_text())
    cert = json.loads((HOPF_DIR / "naca0012_m0725_certificates.json").read_text())
    hc = cert["hopf_crossing"]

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

    # (b) Linear-phase growth rate fit vs eigenvalue
    fit_r = [r for r in urows if r.get("lin_fit_sigma", "") != ""]
    ax_b.axhline(0.0, color="black", ls="--", lw=1.0)
    if fit_r:
        ax_b.scatter([float(r["alpha_deg"]) for r in fit_r], [float(r["lin_fit_sigma"]) for r in fit_r],
                     s=65, color="#d62728", edgecolor="black", zorder=5, label="URANS linear-phase $\\sigma_{\\mathrm{fit}}$")
    if hc.get("found"):
        ax_b.axvline(hc["alpha_c_deg"], color="#2ca02c", ls=":", lw=1.6,
                     label=f"Branch B crossing $\\alpha_c \\approx {hc['alpha_c_deg']:.3f}^\\circ$")
    ax_b.set_xlabel("Angle of attack $\\alpha$ (deg)")
    ax_b.set_ylabel("Linear growth rate $\\sigma_{\\mathrm{fit}}$ ($U_\\infty / c$)")
    ax_b.set_title("(b) Equilibrium-Seeded Linear Growth Rate Verification (PROVISIONAL)")
    ax_b.grid(True, alpha=0.3)
    ax_b.legend(loc="upper left", fontsize=7.6)

    # (c) Linear-phase frequency vs nonlinear excursion frequency
    om_lin = [r for r in urows if r.get("lin_fit_omega", "") != "" and float(r["lin_fit_omega"]) > 0.1]
    om_nl = [r for r in urows if r["status"] in ("limit_cycle", "nonlinear_excursion") and float(r["omega_lc"]) > 0.0]
    if om_lin:
        ax_c.scatter([float(r["alpha_deg"]) for r in om_lin], [float(r["lin_fit_omega"]) for r in om_lin],
                     marker="*", s=120, color="#1f77b4", edgecolor="black", zorder=6,
                     label="URANS linear-phase $\\omega_{\\mathrm{fit}}$ ($0.67\\text{–}0.69$)")
    if om_nl:
        ax_c.scatter([float(r["alpha_deg"]) for r in om_nl], [float(r["omega_lc"]) for r in om_nl],
                     marker="s", s=65, color="#9467bd", zorder=5,
                     label="URANS large-amplitude tail $\\omega$ ($\\approx 0.28$, non-SL)")
    if hc.get("found"):
        ax_c.scatter([hc["alpha_c_deg"]], [hc["omega_c"]], marker="D", s=70, color="#2ca02c", edgecolor="black",
                     zorder=6, label=f"Linear Branch B $\\omega_c \\approx {hc['omega_c']:.3f}$")
    ax_c.set_xlabel("Angle of attack $\\alpha$ (deg)")
    ax_c.set_ylabel("Angular reduced frequency $\\omega c / U_\\infty$ (rad)")
    ax_c.set_title("(c) Linear Eigenfrequency vs. Slow-Scale Nonlinear Excursion")
    ax_c.grid(True, alpha=0.3)
    ax_c.legend(loc="best", fontsize=7.4)

    fig.tight_layout()
    out = fig_dir / "hopf_fig5_stuart_landau_urans.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def plot_fig6_naca0012_envelope(fig_dir: Path) -> Path:
    env_rows = read_csv(HOPF_DIR / "naca0012_mach_alpha_envelope.csv")
    scan_rows = read_csv(HOPF_DIR / "naca0012_mach_alpha_scans.csv")
    p3_bound = read_csv(P3_DIR / "buffet_onset_boundary.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.4), dpi=200)

    # McDevitt & Okuno (1985, NASA TP-2485) Fig. 25(f): buffet-onset angle alpha_B at Re_c = 10^7, read off
    # the plot (same values as docs/repro-targets.md; checked against the primary PDF in the audit of
    # 2026-12-31).  The report gives an onset boundary only: there is no measured upper edge of a buffet
    # "zone" and no data at M = 0.70, so none is drawn.
    m_exp = np.array([0.725, 0.750, 0.775, 0.800])
    a_exp_lo = np.array([4.0, 3.3, 2.2, 0.6])
    a_exp_hi = np.array([4.1, 3.6, 2.4, 1.2])
    ax1.errorbar(m_exp, 0.5 * (a_exp_lo + a_exp_hi), yerr=0.5 * (a_exp_hi - a_exp_lo), fmt="D", color="black",
                 ms=5.5, capsize=4, lw=1.4, zorder=7,
                 label="McDevitt & Okuno (1985) onset $\\alpha_B$, Fig. 25f, $Re_c=10^7$")

    lower = [r for r in env_rows if r["branch_type"] == "lower_onset" and r["alpha_c_deg"]]
    upper = [r for r in env_rows if r["branch_type"] == "upper_restabilization" and r["alpha_c_deg"]]
    tip_st = [r for r in env_rows if "always_stable" in r["branch_type"]]

    if lower:
        ax1.plot([float(r["mach"]) for r in lower], [float(r["alpha_c_deg"]) for r in lower],
                 "-o", color="#d62728", lw=2.3, ms=6.0, label="Direct Hopf onset $\\sigma(\\alpha_c)=0$ ($C^1$ RANS+BL)")
    if upper:
        ax1.plot([float(r["mach"]) for r in upper], [float(r["alpha_c_deg"]) for r in upper],
                 "--D", color="#ff7f0e", lw=2.0, ms=5.5, label="Upper Hopf restabilization branch")
    if tip_st:
        for idx_t, r in enumerate(tip_st):
            ax1.axvline(
                float(r["mach"]),
                color="#2ca02c",
                ls=":",
                lw=1.3,
                label="Stable above high-$M_\\infty$ tip ($M=0.80\\text{–}0.82$)" if idx_t == 0 else None,
            )

    # Overlay Phase 3 2L-V and Singh (2001) and Crouch et al. (2007)
    p3_2lv = [r for r in p3_bound if "2LV" in r.get("series", r.get("protocol", "2LV")) or r.get("operator", "") == "2L-V"]
    if not p3_2lv:
        p3_2lv = p3_bound[:5]
    if p3_2lv and "alpha_onset_deg" in p3_2lv[0]:
        ax1.plot([float(r["mach"]) for r in p3_2lv], [float(r["alpha_onset_deg"]) for r in p3_2lv],
                 "s", color="#1f77b4", ms=6.0, fillstyle="none", mew=1.6, label="Phase 3 2L-V onset ($0.1^\\circ$ steps)")
    ax1.plot([0.725, 0.775, 0.800], [4.80, 2.90, 1.60], "^", color="#9467bd", ms=6.5, label="Singh (2001) reported onset")
    # Crouch, Garbaruk, Magidov & Travin (2009, JFM 628) Sec. 4: alpha_c ~ 3.02 deg at M = 0.76 (N_SC = 80).
    ax1.scatter([0.760], [3.02], marker="*", s=130, color="#2ca02c", edgecolor="black", zorder=6,
                label="Crouch et al. (2009) SA ($M=0.76, \\alpha_c \\approx 3.02^\\circ$)")

    # Also scatter scanned unstable vs stable points lightly to show full 2D tongue
    st_pts = [(float(r["mach"]), float(r["alpha_deg"])) for r in scan_rows if float(r["osc_sigma"]) <= 0.0]
    un_pts = [(float(r["mach"]), float(r["alpha_deg"])) for r in scan_rows if float(r["osc_sigma"]) > 0.0]
    if st_pts:
        ax1.scatter([p[0] for p in st_pts], [p[1] for p in st_pts], marker=".", s=20, color="#1f77b4", alpha=0.45)
    if un_pts:
        ax1.scatter([p[0] for p in un_pts], [p[1] for p in un_pts], marker="+", s=34, color="#d62728", alpha=0.65,
                    label="Scanned unstable equilibria ($\\sigma > 0$)")

    ax1.set_xlabel("Freestream Mach number $M_\\infty$")
    ax1.set_ylabel("Angle of attack $\\alpha$ (deg)")
    ax1.set_title("(a) NACA 0012 $(M_\\infty, \\alpha)$ Global Hopf Stability Envelope ($Re_c=10^7$)")
    ax1.grid(True, alpha=0.3)
    ax1.legend(loc="upper right", fontsize=7.4)

    # TP-2485 Table 4, f_bar = 2 pi f c / U_inf at Re_c = 10^7, measured INSIDE the buffet region
    # (alpha = 6, 4, 4, 4 deg), not at onset.
    ax2.scatter([0.72, 0.75, 0.77, 0.80], [0.55, 0.47, 0.44, 0.38], marker="D", s=42, color="black", zorder=7,
                label="McDevitt & Okuno (1985) Table 4, in buffet ($\\alpha=6^\\circ,4^\\circ,4^\\circ,4^\\circ$)")
    if lower:
        m_lo = [float(r["mach"]) for r in lower]
        om_lo = [float(r["omega_c"]) for r in lower]
        ax2.plot(m_lo, om_lo, "-o", color="#d62728", lw=2.1, ms=5.8,
                 label="Critical Hopf $\\omega_c(M_\\infty)$ ($321\\times 65$, BL)")
    ax2.scatter([0.725], [0.3175], marker="^", s=70, color="#1f77b4", zorder=6,
                label="Present $641\\times 129$ Hopf ($M=0.725, \\omega_c=0.318$)")
    ax2.scatter([0.760], [0.280], marker="*", s=130, color="#2ca02c", edgecolor="black", zorder=6,
                label="Crouch et al. SA ($M=0.76, \\omega_c = 0.28$; not verified against source)")
    ax2.scatter([0.725], [0.2824], marker="s", s=55, color="#9467bd", zorder=5,
                label="WP4.2 BDF2 URANS ($M=0.725, 4.80^\\circ, \\bar{f}=0.282$)")
    ax2.set_xlabel("Freestream Mach number $M_\\infty$")
    ax2.set_ylabel("Critical reduced frequency $\\omega_c = 2\\pi f_c c / U_\\infty$ (rad)")
    ax2.set_title("(b) Critical Hopf Frequency $\\omega_c(M_\\infty)$ vs. Experiment & SA")
    ax2.grid(True, alpha=0.3)
    ax2.legend(loc="best", fontsize=7.5)

    fig.tight_layout()
    out = fig_dir / "hopf_fig6_naca0012_mach_alpha_envelope.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def plot_fig7_thickness_and_biconvex(fig_dir: Path) -> Path:
    t_scans = read_csv(HOPF_DIR / "thickness_series_scans.csv")
    t_hopf = read_csv(HOPF_DIR / "thickness_series_hopf.csv")
    bi_rows = read_csv(HOPF_DIR / "biconvex_hopf_and_hysteresis.csv")

    fig, axes = plt.subplots(1, 3, figsize=(16.2, 5.1), dpi=200)
    ax_a, ax_b, ax_c = axes

    colors_af = {"naca0009": "#1f77b4", "naca0010": "#2ca02c", "naca0012": "#d62728", "naca0015": "#9467bd"}
    ax_a.axhline(0.0, color="black", ls="--", lw=1.1)
    for af, col in colors_af.items():
        sub725 = [r for r in t_scans if r["airfoil"] == af and abs(float(r["mach"]) - 0.725) < 1e-3]
        sub760 = [r for r in t_scans if r["airfoil"] == af and abs(float(r["mach"]) - 0.760) < 1e-3]
        if sub725:
            ax_a.plot([float(r["alpha_deg"]) for r in sub725], [float(r["osc_sigma"]) for r in sub725],
                      "-o", color=col, lw=1.8, ms=4.5, label=f"{af.upper()} ($M=0.725$)")
        if sub760:
            ax_a.plot([float(r["alpha_deg"]) for r in sub760], [float(r["osc_sigma"]) for r in sub760],
                      "--s", color=col, lw=1.4, ms=4.0, alpha=0.8, label=f"{af.upper()} ($M=0.760$)")
    ax_a.set_xlabel("Angle of attack $\\alpha$ (deg)")
    ax_a.set_ylabel("Oscillatory growth rate $\\sigma$ ($U_\\infty / c$)")
    ax_a.set_title("(a) NACA 0009–0015 Thickness Series $\\sigma(\\alpha)$")
    ax_a.grid(True, alpha=0.3)
    ax_a.legend(loc="best", fontsize=7.0, ncol=2)

    for m_str, col, mk in [("0.725", "#d62728", "o"), ("0.760", "#1f77b4", "s")]:
        sub = [r for r in t_hopf if r["mach"] == m_str and int(r["found"]) == 1]
        if sub:
            ax_b.plot([100.0 * float(r["tc"]) for r in sub], [float(r["alpha_c_deg"]) for r in sub],
                      f"-{mk}", color=col, lw=2.0, ms=5.8, label=f"$\\alpha_c(t/c)$ at $M_\\infty={m_str}$")
    ax_b.set_xlabel("Maximum thickness-to-chord ratio $t / c$ (%)")
    ax_b.set_ylabel("Critical Hopf onset angle $\\alpha_c$ (deg)")
    ax_b.set_title("(b) Thickness Scaling of Hopf Onset ($9\\% \\to 15\\%$)")
    ax_b.grid(True, alpha=0.3)
    ax_b.legend(loc="best")

    # (c) Biconvex 14% & 18% alpha=0 linear stability + 18% URANS Mach hysteresis
    bi18_lin = [r for r in bi_rows if r["airfoil"] == "biconvex18" and r["experiment"] == "linear_stability_alpha0"]
    bi14_lin = [r for r in bi_rows if r["airfoil"] == "biconvex14" and r["experiment"] == "linear_stability_alpha0"]
    bi18_up = [r for r in bi_rows if r["airfoil"] == "biconvex18" and r["experiment"] == "urans_hysteresis_alpha0" and r["sweep_dir"] == "mach_up"]
    bi18_dn = [r for r in bi_rows if r["airfoil"] == "biconvex18" and r["experiment"] == "urans_hysteresis_alpha0" and r["sweep_dir"] == "mach_down"]

    ax_c.axhline(0.0, color="black", ls="--", lw=1.0)
    if bi18_lin:
        ax_c.plot([float(r["mach"]) for r in bi18_lin], [float(r["osc_sigma"]) for r in bi18_lin],
                  "-o", color="#d62728", lw=1.9, ms=5.0, label="18% biconvex $\\sigma(M_\\infty)$ ($\\alpha=0^\\circ$)")
    if bi14_lin:
        ax_c.plot([float(r["mach"]) for r in bi14_lin], [float(r["osc_sigma"]) for r in bi14_lin],
                  "--^", color="#2ca02c", lw=1.7, ms=4.8, label="14% biconvex $\\sigma(M_\\infty)$ ($\\alpha=0^\\circ$)")
    ax_c2 = ax_c.twinx()
    if bi18_up:
        ax_c2.plot([float(r["mach"]) for r in bi18_up], [float(r["urans_dCL_ptp"]) for r in bi18_up],
                   "-s", color="#1f77b4", lw=1.7, ms=4.8, label="18% URANS $\\Delta C_L$ ($M_\\infty \\uparrow$)")
    if bi18_dn:
        ax_c2.plot([float(r["mach"]) for r in bi18_dn], [float(r["urans_dCL_ptp"]) for r in bi18_dn],
                   ":D", color="#9467bd", lw=1.8, ms=4.8, label="18% URANS $\\Delta C_L$ ($M_\\infty \\downarrow$)")
    ax_c.axvspan(0.73, 0.78, color="#fff2cc", alpha=0.55, label="McDevitt et al. (1976) 18% exp. band")
    ax_c.set_xlabel("Freestream Mach number $M_\\infty$ ($\\alpha = 0^\\circ$)")
    ax_c.set_ylabel("Leading linear growth rate $\\sigma$ ($U_\\infty / c$)")
    ax_c2.set_ylabel("BDF2 URANS $\\Delta C_L$ (peak-to-peak)", color="#1f77b4")
    ax_c.set_title("(c) Circular-Arc Biconvex $\\alpha=0^\\circ$ Instability & Mach Sweep")
    ax_c.grid(True, alpha=0.3)
    h1, l1 = ax_c.get_legend_handles_labels()
    h2, l2 = ax_c2.get_legend_handles_labels()
    ax_c.legend(h1 + h2, l1 + l2, loc="upper left", fontsize=7.0)

    fig.tight_layout()
    out = fig_dir / "hopf_fig7_thickness_and_biconvex.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    return out


def plot_fig8_rae2822_and_synthesis(fig_dir: Path) -> Path:
    rae_rows = read_csv(HOPF_DIR / "rae2822_steady_and_hopf.csv")
    rae_surf = read_csv(HOPF_DIR / "rae2822_agard_case6_surface.csv")
    env_0012 = read_csv(HOPF_DIR / "naca0012_mach_alpha_envelope.csv")
    t_hopf = read_csv(HOPF_DIR / "thickness_series_hopf.csv")

    fig, axes = plt.subplots(1, 3, figsize=(16.2, 5.2), dpi=200)
    ax_a, ax_b, ax_c = axes

    # (a) RAE 2822 AGARD Case 6 steady Cp validation
    up_s = sorted([r for r in rae_surf if r["side"] == "upper"], key=lambda r: float(r["x"]))
    lo_s = sorted([r for r in rae_surf if r["side"] == "lower"], key=lambda r: float(r["x"]))
    ax_a.plot([float(r["x"]) for r in up_s], [-float(r["Cp"]) for r in up_s], "-", color="#d62728", lw=2.0,
              label="Present C++20 upper $-C_p$ ($M=0.725, \\alpha=2.31^\\circ$)")
    ax_a.plot([float(r["x"]) for r in lo_s], [-float(r["Cp"]) for r in lo_s], "--", color="#1f77b4", lw=1.7,
              label="Present C++20 lower $-C_p$")
    # APPROXIMATE anchor values only: these twelve rounded points are NOT the tabulated AGARD-AR-138
    # Case 6 pressures (the report is not in the project Drive `references/` folder and could not be
    # checked in the audit of 2026-12-31).  Replace with the tabulated data before publication.
    exp_x_up = [0.02, 0.10, 0.20, 0.30, 0.40, 0.50, 0.55, 0.60, 0.70, 0.80, 0.90, 0.98]
    exp_mcp_up = [0.62, 0.89, 0.97, 1.04, 1.09, 1.13, 0.68, 0.46, 0.29, 0.14, -0.02, -0.18]
    ax_a.scatter(exp_x_up, exp_mcp_up, marker="o", s=38, facecolor="none", edgecolor="black", zorder=5,
                 label="Approximate Case 6 upper-surface anchors (not tabulated data; unverified)")
    ax_a.set_xlabel("Chordwise station $x / c$")
    ax_a.set_ylabel("Negative pressure coefficient $-C_p$")
    ax_a.set_title("(a) RAE 2822 AGARD-AR-138 Case 6 Steady Validation ($Re_c=6.5\\times 10^6$)")
    ax_a.grid(True, alpha=0.3)
    ax_a.legend(loc="upper right", fontsize=7.5)

    # (b) RAE 2822 Hopf curves across M = 0.725, 0.735, 0.750
    ax_b.axhline(0.0, color="black", ls="--", lw=1.1)
    for m_s, col, mk in [("0.725", "#1f77b4", "o"), ("0.735", "#d62728", "s"), ("0.750", "#2ca02c", "^")]:
        sub = [r for r in rae_rows if r["case_type"] == "hopf_tracking" and r["mach"] == m_s]
        if sub:
            ax_b.plot([float(r["alpha_deg"]) for r in sub], [float(r["osc_sigma"]) for r in sub],
                      f"-{mk}", color=col, lw=1.9, ms=5.0, label=f"RAE 2822 $M_\\infty={m_s}$")
    ax_b.set_xlabel("Angle of attack $\\alpha$ (deg)")
    ax_b.set_ylabel("Oscillatory growth rate $\\sigma$ ($U_\\infty / c$)")
    ax_b.set_title("(b) Supercritical Cambered RAE 2822 Hopf Eigenvalue Tracking")
    ax_b.grid(True, alpha=0.3)
    ax_b.legend(loc="upper left")

    # (c) Multi-airfoil critical lift CL_c(M_inf) synthesis
    n12_lo = [r for r in env_0012 if r["branch_type"] == "lower_onset" and r["CL_c"]]
    if n12_lo:
        ax_c.plot([float(r["mach"]) for r in n12_lo], [float(r["CL_c"]) for r in n12_lo],
                  "-o", color="#d62728", lw=2.2, ms=5.5, label="NACA 0012 ($12\\%$ sym.)")
    for af, col, mk in [("naca0009", "#1f77b4", "v"), ("naca0010", "#2ca02c", "^"), ("naca0015", "#9467bd", "D")]:
        sub = [r for r in t_hopf if r["airfoil"] == af and int(r["found"]) == 1]
        if sub:
            ax_c.plot([float(r["mach"]) for r in sub], [float(r["CL_c"]) for r in sub],
                      f"--{mk}", color=col, lw=1.6, ms=5.5, label=f"{af.upper()}")
    rae_on = [r for r in rae_rows if r["case_type"] == "hopf_crossing_interpolated"]
    if rae_on:
        ax_c.plot([float(r["mach"]) for r in rae_on], [float(r["CL"]) for r in rae_on],
                  "-.s", color="#ff7f0e", lw=2.1, ms=6.0, label="RAE 2822 ($12.1\\%$ supercritical cambered)")
    ax_c.scatter([0.7563, 0.7898], [0.0, 0.0], marker="*", s=140, color="black", zorder=6,
                 label="18% & 14% Biconvex ($\\alpha_c=0^\\circ, C_{L,c}=0$)")
    ax_c.set_xlabel("Freestream Mach number $M_\\infty$")
    ax_c.set_ylabel("Critical Hopf onset lift coefficient $C_{L,c}$")
    ax_c.set_title("(c) Multi-Airfoil Critical Lift Envelope $C_{L,c}(M_\\infty)$")
    ax_c.grid(True, alpha=0.3)
    ax_c.legend(loc="best", fontsize=7.4)

    fig.tight_layout()
    out = fig_dir / "hopf_fig8_rae2822_and_synthesis.png"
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
        plot_fig5_stuart_landau(fig_dir),
        plot_fig6_naca0012_envelope(fig_dir),
        plot_fig7_thickness_and_biconvex(fig_dir),
        plot_fig8_rae2822_and_synthesis(fig_dir),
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
