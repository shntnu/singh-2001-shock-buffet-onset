"""Plot WP5 archival-ingredient ablation synthesis figure.

Reads compact tracked CSVs only (clean-checkout safe, zero build/ dependency):
  - experiments/phase3_buffet/wp5_steady_ablation.csv
  - experiments/phase3_buffet/wp5_cod1f_causal_ablation.csv
  - experiments/phase3_buffet/wp5_buffet_ablation.csv
  - experiments/nal_reference/summary.csv

Writes:
  - figures/phase4_wp5_archival_ablation.png

Usage:
    uv run python figures/plot_wp5_archival_ablation.py
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

REPO = Path(__file__).resolve().parents[1]
P3_DIR = REPO / "experiments" / "phase3_buffet"
NAL_SUMMARY = REPO / "experiments" / "nal_reference" / "summary.csv"
DEFAULT_FIG_DIR = REPO / "figures"


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot WP5 archival-ingredient ablation synthesis figure.")
    parser.add_argument("--fig-dir", type=Path, default=DEFAULT_FIG_DIR, help="Output directory for PNG figure")
    args = parser.parse_args()
    args.fig_dir.mkdir(parents=True, exist_ok=True)
    out_png = args.fig_dir / "phase4_wp5_archival_ablation.png"

    steady = list(csv.DictReader((P3_DIR / "wp5_steady_ablation.csv").open()))
    f77 = list(csv.DictReader((P3_DIR / "wp5_cod1f_causal_ablation.csv").open()))
    buffet = list(csv.DictReader((P3_DIR / "wp5_buffet_ablation.csv").open()))
    nal = list(csv.DictReader(NAL_SUMMARY.open()))

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(16.0, 5.2), dpi=180)

    # --- Panel A: Steady CL error vs Singh (2001) across V0..V4 + NAL cod1.f ---
    var_order = [
        ("V0_repo_cwk100_ck030", "Repo 321×65\n(baseline)"),
        ("V1_c7_cwk100_ck030", "c7.inp\nonly"),
        ("V2_c7_cwk100_ck052", "c7.inp +\nC_kleb=0.52"),
        ("V3_c7_archBL_cwk100", "c7.inp +\narchival BL"),
        ("V4_c7_archBL_sig067_rhoE", "V3 +\nσ=0.67, ρE"),
    ]
    cases = [("S1", "M0725_a3.50", 0.543, "#1f77b4", "S1 (M=0.725, 3.5°)"),
             ("S4", "M0775_a2.50", 0.431, "#2ca02c", "S4 (M=0.775, 2.5°)"),
             ("S5", "M0800_a1.40", 0.264, "#d62728", "S5 (M=0.800, 1.4°)")]

    x_idx = np.arange(len(var_order) + 1)
    width = 0.25
    nal_map = {r["case"]: float(r["CL_mean_2nd_half"]) for r in nal}

    for ci, (cid, nal_case, ref, col, lbl) in enumerate(cases):
        errs = []
        for vn, _ in var_order:
            match = [r for r in steady if r["variant"] == vn and r["case_id"] == cid]
            errs.append(float(match[0]["CL_err_vs_singh_pct"]) if match else np.nan)
        errs.append(100.0 * (nal_map[nal_case] - ref) / ref)
        ax1.bar(x_idx + (ci - 1) * width, errs, width=width, color=col, alpha=0.85, label=lbl)

    ax1.axhline(0.0, color="0.2", lw=0.9)
    ax1.set_xticks(x_idx)
    ax1.set_xticklabels([lbl for _, lbl in var_order] + ["NAL cod1.f\n(verbatim)"], fontsize=7.8)
    ax1.set_ylabel(r"Steady $C_L$ error vs. Singh (2001) (%)", fontsize=9.5)
    ax1.set_title("(a) Steady Lift Ablation in C++ vs. NAL cod1.f", fontsize=10, fontweight="bold")
    ax1.grid(True, axis="y", ls=":", lw=0.6, alpha=0.7)
    ax1.legend(fontsize=7.8, loc="upper right")

    # --- Panel B: Controlled causal ablation on scratch cod1.f at S1 ---
    f77_sub = [r for r in f77 if r["mutation"] != "M0_cod1f_verbatim"]
    labels_map = {
        "M1_cod1f_real8": "Double precision\n(REAL*8)",
        "M2_cod1f_wake_std": "Std wake\n(no cap/0.7-0.3)",
        "M3_cod1f_farf_1st": "1st-order\nfar-field BC",
        "M4_cod1f_ck030_notr": "C_kleb=0.30,\nno forced x_tr",
        "M5_cod1f_sigma05": "Martinelli\nσ = 0.50",
        "M6_cod1f_wall_B1": "Wall stencil B1\n(E_0=0 at k=2)",
        "M7_cod1f_half_diss": "Half JST diss.\n(k2/2, k4/2)",
    }
    y_pos = np.arange(len(f77_sub))
    dcls = [float(r["dCL_vs_M0"]) for r in f77_sub]
    bar_cols = ["#d62728" if v > 0.003 else ("#1f77b4" if v < 0 else "#7f7f7f") for v in dcls]
    ax2.barh(y_pos, dcls, color=bar_cols, alpha=0.85)
    ax2.axvline(0.0, color="0.2", lw=0.9)
    for yp, val in zip(y_pos, dcls):
        ha = "left" if val >= 0 else "right"
        off = 0.00025 if val >= 0 else -0.00025
        ax2.text(val + off, yp, f"{val:+.4f}", va="center", ha=ha, fontsize=7.8)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([labels_map.get(r["mutation"], r["mutation"]) for r in f77_sub], fontsize=8.0)
    ax2.set_xlabel(r"$\Delta C_L$ vs. verbatim cod1.f ($C_L = 0.5431$ at S1)", fontsize=9.2)
    ax2.set_xlim(-0.0038, 0.0112)
    ax2.set_title("(b) Causal Decomposition on cod1.f (c7.inp, S1)", fontsize=10, fontweight="bold")
    ax2.grid(True, axis="x", ls=":", lw=0.6, alpha=0.7)

    # --- Panel C: Buffet onset amplitude on c7.inp (C++ WP5_C1..C4 vs NAL cod1.f) ---
    style = {
        "WP5_C1_c7_cwk100_ck030": ("C++ C_wk=1.0, C_kleb=0.30", ":o", "#7f7f7f"),
        "WP5_C2_c7_cwk100_ck052": ("C++ C_wk=1.0, C_kleb=0.52", "--s", "#ff7f0e"),
        "WP5_C3_c7_archBL_cwk100": ("C++ C_wk=1.0, archival BL/JST", "-.^", "#9467bd"),
        "WP5_C4_c7_cwk025_ck052": ("C++ C_wk=0.25, C_kleb=0.52", "-D", "#d62728"),
    }
    for m, m_ls_alpha, m_lbl in [(0.725, 1.0, "M=0.725"), (0.800, 0.85, "M=0.800")]:
        # NAL cod1.f reference
        nsub = sorted([r for r in nal if abs(float(r["mach"]) - m) < 1e-4], key=lambda x: float(x["alpha_deg"]))
        ax3.semilogy(
            [float(r["alpha_deg"]) for r in nsub],
            [float(r["dCL_pp_2nd_half"]) for r in nsub],
            "-*", color="#1f77b4", ms=7.0, lw=1.4,
            label="NAL cod1.f (verbatim)" if m == 0.725 else None,
        )
        for sn, (lbl, fmt, col) in style.items():
            sub = sorted(
                [r for r in buffet if r["series"] == sn and abs(float(r["mach"]) - m) < 1e-4 and r["dCL_Q4_ptp"]],
                key=lambda x: float(x["alpha_deg"]),
            )
            if not sub:
                continue
            ax3.semilogy(
                [float(r["alpha_deg"]) for r in sub],
                [float(r["dCL_Q4_ptp"]) for r in sub],
                fmt, color=col, ms=5.0, lw=1.3, alpha=m_ls_alpha,
                label=lbl if m == 0.725 else None,
            )

    ax3.annotate(r"$M_\infty = 0.800$", xy=(1.85, 2.2e-2), fontsize=8.5, fontweight="bold", color="0.25")
    ax3.annotate(r"$M_\infty = 0.725$", xy=(4.75, 2.2e-2), fontsize=8.5, fontweight="bold", color="0.25")
    ax3.set_xlabel(r"Angle of attack $\alpha$ (deg)", fontsize=9.5)
    ax3.set_ylabel(r"Late-window $\Delta C_{L,\mathrm{p\text{-}p}}$", fontsize=9.5)
    ax3.set_ylim(2e-5, 1.2)
    ax3.set_title("(c) Buffet Amplitude on c7.inp: C++ vs. NAL cod1.f", fontsize=10, fontweight="bold")
    ax3.grid(True, which="both", ls=":", lw=0.6, alpha=0.7)
    ax3.legend(fontsize=7.3, loc="lower left", framealpha=0.9)

    fig.suptitle(
        "Phase 4 / WP5: Archival-Ingredient Ablation in C++20 Solver vs. Original NAL Fortran 77 Code",
        fontsize=11.5, fontweight="bold", y=0.99,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.955))
    fig.savefig(out_png, dpi=180)
    plt.close(fig)
    print(f"Wrote {out_png}")


if __name__ == "__main__":
    main()
