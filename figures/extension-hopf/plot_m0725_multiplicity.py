#!/usr/bin/env python3
"""Generate Figure 10: M_inf = 0.725 Branch-Multiplicity, Smoothing-Width, 641x129 Shock-Spacing & Frozen Real-Mode Diagnostic.

100% self-contained from committed CSV/JSON/NPZ files in `experiments/hopf_extension/` (no `build/` access required).
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
HOPF_DIR = REPO_ROOT / "experiments" / "hopf_extension"
DEFAULT_FIG_DIR = REPO_ROOT / "figures" / "extension-hopf"


def _read_csv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open() as f:
        return list(csv.DictReader(f))


def generate_multiplicity_figure(fig_dir: Path = DEFAULT_FIG_DIR) -> Path:
    fig_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update(
        {
            "font.size": 9.0,
            "axes.titlesize": 10.0,
            "axes.labelsize": 9.0,
            "legend.fontsize": 7.4,
            "xtick.labelsize": 8.2,
            "ytick.labelsize": 8.2,
        }
    )

    sm_mult = _read_csv(HOPF_DIR / "m0725_smoothing_multiplicity.csv")
    sm_stab = _read_csv(HOPF_DIR / "m0725_smoothing_stability.csv")
    f_mult = _read_csv(HOPF_DIR / "m0725_641x129_multiplicity.csv")
    f_stab = _read_csv(HOPF_DIR / "m0725_641x129_stability.csv")
    summary = json.loads((HOPF_DIR / "m0725_multiplicity_summary.json").read_text())
    npz = np.load(HOPF_DIR / "m0725_frozen_real_eigenmode_nearfield.npz")

    fig, axes = plt.subplots(2, 2, figsize=(15.0, 10.4), dpi=200)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    w_colors = {"1.0": "#1f77b4", "2.0": "#ff7f0e", "4.0": "#2ca02c", "8.0": "#d62728"}

    # (a) 321x65 CL(alpha) across model-preserving smooth_c1_width in {1, 2, 4} (+ w=8 breakdown callout)
    for wkey in ["1.0", "2.0", "4.0"]:
        col = w_colors[wkey]
        up = [r for r in sm_mult if r["smooth_c1_width"] == wkey and r["protocol"] == "sweep_up" and r["converged"] == "1"]
        dn = [r for r in sm_mult if r["smooth_c1_width"] == wkey and r["protocol"] == "sweep_down" and r["converged"] == "1"]
        seeds = [r for r in sm_mult if r["smooth_c1_width"] == wkey and r["protocol"].startswith("seed_") and float(r["alpha_deg"]) > 4.55 and r["converged"] == "1"]
        mshift = summary.get("model_shifts_vs_w1_at_a450", {}).get(wkey, {}).get("dCL_vs_w1_at_a450", 0.0)
        if up:
            ax_a.plot([float(r["alpha_deg"]) for r in up], [float(r["CL"]) for r in up],
                      "-", color=col, lw=1.9, label=f"$w={wkey}$ up ($\\Delta C_{{L,4.5^\\circ}}={mshift:+.4f}$)")
        if dn:
            ax_a.plot([float(r["alpha_deg"]) for r in dn], [float(r["CL"]) for r in dn],
                      "--", color=col, lw=1.5, alpha=0.85, label=f"$w={wkey}$ down")
        if seeds:
            ax_a.scatter([float(r["alpha_deg"]) for r in seeds], [float(r["CL"]) for r in seeds],
                         marker="o", s=26, facecolor="none", edgecolor=col, lw=1.1, zorder=5)
    w8_shift = summary.get("model_shifts_vs_w1_at_a450", {}).get("8.0", {}).get("dCL_vs_w1_at_a450", -0.154)
    ax_a.text(
        0.02, 0.04,
        f"Note: $w=8.0$ leaks sublayer/shock sigmoids\n"
        f"($C_L(4.50^\\circ)=0.5064,\\ \\Delta C_L={w8_shift:+.4f}$ [-23.3%];\n"
        f"converged $4.68^\\circ$ B at $C_L=0.4975$, off-scale)",
        transform=ax_a.transAxes, fontsize=7.3,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#fff5f5", edgecolor="#d62728", alpha=0.92),
    )
    ax_a.set_ylim(0.639, 0.677)
    ax_a.set_xlabel("Angle of attack $\\alpha$ (deg)")
    ax_a.set_ylabel("Steady lift coefficient $C_L$ ($\\|\\mathbf{F}\\|_{L^2} \\leq 10^{-5}$)")
    ax_a.set_title("(a) $321\\times 65$ Branch Multiplicity vs. --smooth_c1_width ($\\Delta\\alpha=0.02^\\circ$)")
    ax_a.grid(True, alpha=0.3)
    ax_a.legend(loc="upper right", ncol=2, fontsize=6.9)

    # (b) 321x65 CONVERGED_INNER sigma(alpha) & omega(alpha) vs smooth_c1_width (Branch B + 4.80 C)
    ax_b.axhline(0.0, color="black", ls="--", lw=1.0)
    ax_b2 = ax_b.twinx()
    for wkey, col in w_colors.items():
        sub_b = sorted(
            [r for r in sm_stab if r["smooth_c1_width"] == wkey and r["resolved"] == "1" and "branchC" not in r["chain"]],
            key=lambda x: float(x["alpha_deg"]),
        )
        sub_c = [r for r in sm_stab if r["smooth_c1_width"] == wkey and r["resolved"] == "1" and "branchC" in r["chain"]]
        if sub_b:
            al = [float(r["alpha_deg"]) for r in sub_b]
            sg = [float(r["osc_prop_sigma"]) for r in sub_b]
            om = [float(r["osc_prop_omega"]) for r in sub_b]
            lbl = f"$\\sigma_P$ Branch B, $w={wkey}$" if wkey != "8.0" else "$\\sigma_P$ $w=8.0$ (shifted model)"
            ax_b.plot(al, sg, "-o", color=col, lw=1.8, ms=4.8, label=lbl)
            ax_b2.plot(al, om, ":s", color=col, lw=1.2, ms=3.6, alpha=0.72)
        if sub_c:
            ax_b.scatter([float(r["alpha_deg"]) for r in sub_c], [float(r["osc_prop_sigma"]) for r in sub_c],
                         marker="^", s=46, color=col, zorder=6)
            ax_b2.scatter([float(r["alpha_deg"]) for r in sub_c], [float(r["osc_prop_omega"]) for r in sub_c],
                          marker="s", s=24, facecolor="none", edgecolor=col, lw=1.1, zorder=5)
    ax_b.set_xlabel("Angle of attack $\\alpha$ (deg)")
    ax_b.set_ylabel("Propagator growth rate $\\sigma_P$ ($U_\\infty / c$, circles=B, triangles=C)")
    ax_b2.set_ylabel("Frequency $\\omega_P$ ($U_\\infty / c$, dotted)", color="#555555")
    ax_b.set_title("(b) $321\\times 65$ $\\sigma(\\alpha), \\omega(\\alpha)$ vs. Width ($4\\mathrm{L}\\text{-W}\\times 40$)")
    ax_b.grid(True, alpha=0.3)
    ax_b.legend(loc="lower right", fontsize=7.2)

    # (c) 641x129 vs 321x65 shock position xs/c & cell-width comparison + 641x129 per-branch stability
    dx321 = float(summary["upper_shock_cell_dx_321x65"])
    dx641 = float(summary["upper_shock_cell_dx_641x129"])
    w1_up = [r for r in sm_mult if r["smooth_c1_width"] == "1.0" and r["protocol"] == "sweep_up" and r["converged"] == "1"]
    w1_dn = [r for r in sm_mult if r["smooth_c1_width"] == "1.0" and r["protocol"] == "sweep_down" and r["converged"] == "1"]
    f_up = sorted([r for r in f_mult if r["protocol"] == "sweep_up" and r["converged"] == "1"], key=lambda x: float(x["alpha_deg"]))
    f_dn = sorted([r for r in f_mult if r["protocol"] == "sweep_dn" and r["converged"] == "1"], key=lambda x: float(x["alpha_deg"]))

    if w1_up:
        ax_c.plot([float(r["alpha_deg"]) for r in w1_up], [float(r["xs_sonic"]) for r in w1_up],
                  "-o", color="#1f77b4", lw=1.6, ms=3.6, label=f"$321\\times 65$ up ($\\Delta x_{{\\mathrm{{cell}}}}={dx321:.4f}$)")
    if w1_dn:
        ax_c.plot([float(r["alpha_deg"]) for r in w1_dn], [float(r["xs_sonic"]) for r in w1_dn],
                  "--s", color="#1f77b4", lw=1.3, ms=3.4, alpha=0.8, label="$321\\times 65$ down")
    if f_up:
        ax_c.plot([float(r["alpha_deg"]) for r in f_up], [float(r["xs_sonic"]) for r in f_up],
                  "-^", color="#d62728", lw=1.8, ms=4.5, label=f"$641\\times 129$ up ($\\Delta x_{{\\mathrm{{cell}}}}={dx641:.4f}$)")
    if f_dn:
        ax_c.plot([float(r["alpha_deg"]) for r in f_dn], [float(r["xs_sonic"]) for r in f_dn],
                  "--v", color="#2ca02c", lw=1.6, ms=4.3, label="$641\\times 129$ down")

    ax_c2 = ax_c.twinx()
    ax_c2.axhline(0.0, color="#7b3294", ls=":", lw=0.9)
    br_styles = {"F_A": ("o", "#7b3294"), "F_B": ("D", "#9467bd"), "F_C": ("P", "#c51b7d")}
    for fbr, (mk, bcol) in br_styles.items():
        pts = sorted(
            [r for r in f_stab if r["resolved"] == "1" and r.get("branch") == fbr and "5L-W x30" in r["inner_iteration"]],
            key=lambda x: float(x["alpha_deg"]),
        )
        if pts:
            ax_c2.plot(
                [float(r["alpha_deg"]) for r in pts],
                [float(r["osc_prop_sigma"]) for r in pts],
                ls="-.", marker=mk, color=bcol, lw=1.5, ms=5.0,
                label=f"$641\\times 129$ $\\sigma_P$ (${fbr}$, $5\\mathrm{{L}}\\text{{-W}}\\times 30$)",
            )
    ic45 = [r for r in f_stab if r["resolved"] == "1" and "5L-W x45" in r["inner_iteration"]]
    if ic45:
        ax_c2.scatter(
            [float(r["alpha_deg"]) for r in ic45],
            [float(r["osc_prop_sigma"]) for r in ic45],
            marker="*", s=95, facecolor="none", edgecolor="black", lw=1.2, zorder=8,
            label="$641\\times 129$ $\\sigma_P$ ($5\\mathrm{L}\\text{-W}\\times 45$ check)",
        )
    ax_c.set_ylim(0.4205, 0.4438)
    ax_c2.set_ylim(-0.11, 0.245)
    ax_c.set_xlabel("Angle of attack $\\alpha$ (deg)")
    ax_c.set_ylabel("Sonic shock location $x_s / c$")
    ax_c2.set_ylabel("$641\\times 129$ growth rate $\\sigma_P$ ($U_\\infty / c$)", color="#7b3294")
    ax_c.set_title("(c) $641\\times 129$ vs. $321\\times 65$ Shock Position $x_s/c$ & Fine-Grid $\\sigma(\\alpha)$")
    ax_c.grid(True, alpha=0.3)
    h1, l1 = ax_c.get_legend_handles_labels()
    h2, l2 = ax_c2.get_legend_handles_labels()
    ax_c.legend(h1 + h2, l1 + l2, loc="lower left", fontsize=6.4)

    # (d) 2D spatial structure of the frozen-mu_t real (omega = 0, sigma ~ +1.03) eigenmode
    meta = npz["meta"]  # [mach, alpha, prop_sigma, prop_omega, rq_sigma]
    xc = npz["xc"].astype(np.float64).ravel()
    yc = npz["yc"].astype(np.float64).ravel()
    du_r = npz["du_r"].astype(np.float64).ravel()
    scale = max(float(np.percentile(np.abs(du_r), 99.7)), 1e-12)
    du_n = np.clip(du_r / scale, -1.0, 1.0)

    mask = (xc >= -0.20) & (xc <= 1.55) & (yc >= -0.35) & (yc <= 0.55)
    xm, ym, fld = xc[mask], yc[mask], du_n[mask]
    tri = mtri.Triangulation(xm, ym)
    xt = xm[tri.triangles].mean(axis=1)
    yt = ym[tri.triangles].mean(axis=1)
    af_y = 0.6 * (
        0.2969 * np.sqrt(np.clip(xt, 0.0, 1.0))
        - 0.1260 * np.clip(xt, 0.0, 1.0)
        - 0.3516 * np.clip(xt, 0.0, 1.0) ** 2
        + 0.2843 * np.clip(xt, 0.0, 1.0) ** 3
        - 0.1036 * np.clip(xt, 0.0, 1.0) ** 4
    )
    x_tri, y_tri = xm[tri.triangles], ym[tri.triangles]
    max_edge = np.maximum.reduce(
        [
            np.hypot(x_tri[:, 1] - x_tri[:, 0], y_tri[:, 1] - y_tri[:, 0]),
            np.hypot(x_tri[:, 2] - x_tri[:, 1], y_tri[:, 2] - y_tri[:, 1]),
            np.hypot(x_tri[:, 0] - x_tri[:, 2], y_tri[:, 0] - y_tri[:, 2]),
        ]
    )
    tri.set_mask(((xt > 0.002) & (xt < 0.998) & (np.abs(yt) < 0.92 * af_y)) | (max_edge > 0.22))

    cf = ax_d.tricontourf(tri, fld, levels=np.linspace(-1.0, 1.0, 41), cmap="RdBu_r", extend="both")
    xf = np.linspace(0.0, 1.0, 201)
    yf = 0.6 * (0.2969 * np.sqrt(xf) - 0.1260 * xf - 0.3516 * xf ** 2 + 0.2843 * xf ** 3 - 0.1036 * xf ** 4)
    ax_d.fill(np.concatenate([xf, xf[::-1]]), np.concatenate([yf, -yf[::-1]]), color="#dddddd", edgecolor="black", lw=1.0, zorder=6)
    fig.colorbar(cf, ax=ax_d, shrink=0.88, pad=0.02, label="Normalized $\\hat{u}_{\\mathrm{real}}(\\mathbf{x})$")
    ax_d.set_xlim(-0.15, 1.45)
    ax_d.set_ylim(-0.30, 0.50)
    ax_d.set_aspect("equal")
    ax_d.set_xlabel("$x / c$")
    ax_d.set_ylabel("$y / c$")
    ax_d.set_title(
        f"(d) Frozen-$\\mu_t$ Real Mode $\\hat{{u}}$ ($\\alpha={meta[1]:.2f}^\\circ$ B: "
        f"$\\sigma_P={meta[2]:+.3f}, \\omega_P={meta[3]:.2f}, \\sigma_{{RQ}}={meta[4]:+.3f}$)"
    )

    fig.tight_layout()
    out = fig_dir / "hopf_fig10_m0725_multiplicity_and_frozen_mode.png"
    fig.savefig(out, dpi=200)
    plt.close(fig)
    print(f"  Generated {out}", flush=True)
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fig-dir", type=Path, default=DEFAULT_FIG_DIR)
    args = ap.parse_args()
    generate_multiplicity_figure(args.fig_dir)


if __name__ == "__main__":
    main()
