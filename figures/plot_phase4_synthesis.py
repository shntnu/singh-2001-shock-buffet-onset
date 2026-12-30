#!/usr/bin/env python3
"""Generate 4-panel Phase 4 (WP2-WP4) Synthesis Figure from compact tracked CSVs.

Output:
  figures/phase4_wp2_wp4_synthesis.png

Panels:
  (a) WP2.3: O(1/R_far) circulation-deficit scaling on S1 (0.725, 3.5 deg), S4 (0.775, 2.5 deg),
             and S5 (0.800, 1.4 deg) connecting NASA TP-2485 free-air Cn (1/R_far -> 0) to Singh (2001).
  (b) WP2.2 & WP4.1: M=0.725 upward vs. downward zero-hysteresis bifurcation (2L-V & 1L-SG)
             overlaid with 641x129 (2x refined) fine-grid verification.
  (c) WP3:   NAL/DLR mechanism matrix at M=0.725 (Euler coarse FAS + K=20 BL lag on 4L-W, and
             mu_t under-relaxation omega in {1.0, 0.05, 0.02} demonstrating amplitude damping vs. mean-CL rollover).
  (d) WP4.2: Physical BDF2 dual-time URANS CL(t*) waveforms at M=0.725 (alpha = 4.7, 4.8, 5.0 deg,
             dt* = 0.10 vs. dt* = 0.05 convergence check, C_wk = 1.0 control, and TP-2485 reduced frequency f_bar).

Supports `--fig-dir` and `--runs-dir` for clean-checkout verification without `build/`.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
P2_DIR = REPO_ROOT / "experiments" / "phase2_steady"
P3_DIR = REPO_ROOT / "experiments" / "phase3_buffet"
DEFAULT_FIG_DIR = REPO_ROOT / "figures"


def read_csv(path: Path) -> list[dict[str, str]]:
    with open(path) as f:
        return list(csv.DictReader(f))


def plot_phase4_synthesis(fig_dir: Path) -> Path:
    fig_dir.mkdir(parents=True, exist_ok=True)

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

    fig, axes = plt.subplots(2, 2, figsize=(14.2, 10.2), dpi=200)
    ax_a, ax_b = axes[0, 0], axes[0, 1]
    ax_c, ax_d = axes[1, 0], axes[1, 1]

    # ------------------------------------------------------------------
    # Panel (a): WP2.3 Compact R_far O(1/R_far) Circulation-Deficit Bound
    # ------------------------------------------------------------------
    rfar_rows = read_csv(P2_DIR / "rfar_compact_bound.csv")
    case_styles = [
        ("S1", "S1 ($M=0.725, 3.5^\\circ$)", "#1f77b4", 0.543, 0.579),
        ("S4", "S4 ($M=0.775, 2.5^\\circ$)", "#d95f02", 0.431, 0.488),
        ("S5", "S5 ($M=0.800, 1.4^\\circ$)", "#2ca02c", 0.264, 0.301),
    ]
    for cid, label, col, cl_singh, cl_tp in case_styles:
        sub05 = sorted(
            [r for r in rfar_rows if r["case_id"] == cid and abs(float(r["sigma"]) - 0.5) < 1e-3],
            key=lambda r: 1.0 / float(r["r_far_c"]),
        )
        sub23 = sorted(
            [r for r in rfar_rows if r["case_id"] == cid and abs(float(r["sigma"]) - 0.6667) < 1e-2],
            key=lambda r: 1.0 / float(r["r_far_c"]),
        )
        inv_r05 = [1.0 / float(r["r_far_c"]) for r in sub05]
        cl05 = [float(r["CL"]) for r in sub05]
        inv_r23 = [1.0 / float(r["r_far_c"]) for r in sub23]
        cl23 = [float(r["CL"]) for r in sub23]

        ax_a.plot(inv_r05, cl05, "-o", color=col, lw=1.8, ms=4.5, label=f"{label} ($\\sigma=1/2$)")
        ax_a.plot(inv_r23, cl23, "--s", color=col, lw=1.2, ms=3.8, alpha=0.8, label=f"{cid} ($\\sigma=2/3$)")
        ax_a.scatter([0.0], [cl_tp], marker="*", s=95, color=col, edgecolor="black", linewidth=0.5, zorder=5)
        ax_a.axhline(cl_singh, color=col, ls=":", lw=1.1, alpha=0.75)
        ax_a.text(0.010, cl_singh + 0.004, f"Singh {cl_singh:.3f}", color=col, fontsize=7.8, ha="left")

    ax_a.scatter([], [], marker="*", s=85, color="gray", edgecolor="black", linewidth=0.5, label="TP-2485 free-air $C_n$ ($R_{\\mathrm{far}}\\to\\infty$)")
    ax_a.axvline(1.0 / 15.0, color="#555555", ls="-.", lw=0.9, alpha=0.6)
    ax_a.text(1.0 / 15.0 + 0.002, 0.232, "$R_{\\mathrm{far}}=15c$ (primary)", fontsize=7.8, color="#444444")
    ax_a.axvline(1.0 / 6.0, color="#888888", ls="-.", lw=0.9, alpha=0.5)
    ax_a.text(1.0 / 6.0 - 0.003, 0.232, "$6c$", fontsize=7.8, color="#555555", ha="right")
    ax_a.set_xlim(-0.008, 0.178)
    ax_a.set_ylim(0.225, 0.615)
    ax_a.set_xlabel("Inverse Far-Field Radius $c / R_{\\mathrm{far}}$ (vortex BC off)")
    ax_a.set_ylabel("Steady Lift Coefficient $C_L$")
    ax_a.set_title("(a) WP2.3: $O(1/R_{\\mathrm{far}})$ Circulation-Deficit Scaling vs. Singh & TP-2485")
    ax_a.grid(True, alpha=0.28)
    ax_a.legend(loc="center left", bbox_to_anchor=(0.01, 0.37), ncol=2, framealpha=0.93, fontsize=7.2)

    # ------------------------------------------------------------------
    # Panel (b): WP2.2 Zero-Hysteresis & WP4.1 641x129 Fine-Grid Audit
    # ------------------------------------------------------------------
    hyst_rows = read_csv(P3_DIR / "hysteresis_m0725.csv")
    fine_rows = read_csv(P3_DIR / "fine_grid_641x129_m0725.csv")

    def extract_series(rows: list[dict[str, str]], filt) -> tuple[list[float], list[float], list[float]]:
        sub = sorted([r for r in rows if filt(r)], key=lambda r: float(r["alpha_deg"]))
        al = [float(r["alpha_deg"]) for r in sub]
        clm = [float(r["CL_mean"]) for r in sub]
        dcl = [max(float(r["dCL_ptp"]), 1e-6) for r in sub]
        return al, clm, dcl

    al_u2, _, dcl_u2 = extract_series(hyst_rows, lambda r: "2L-V" in r["protocol"] and r["direction"] == "upward")
    al_d2, _, dcl_d2 = extract_series(hyst_rows, lambda r: "2L-V" in r["protocol"] and r["direction"] == "downward")
    al_us, _, dcl_us = extract_series(hyst_rows, lambda r: "1L-SG" in r["protocol"] and r["direction"] == "upward")
    sg_dn_map = {float(r["alpha_deg"]): r for r in hyst_rows if "1L-SG" in r["protocol"] and r["direction"] == "downward"}
    for r in hyst_rows:
        if "1L-SG" in r["protocol"] and r["direction"] == "downward_9000WU":
            sg_dn_map[float(r["alpha_deg"])] = r
    al_ds = sorted(sg_dn_map.keys())
    dcl_ds = [max(float(sg_dn_map[a]["dCL_ptp"]), 1e-6) for a in al_ds]

    fg_sub = [r for r in fine_rows if float(r["alpha_deg"]) >= 4.3]
    al_fg = [float(r["alpha_deg"]) for r in fg_sub]
    dcl_fg = [
        max(float(r["dCL_ptp"]) if r["status"] == "buffet" else float(r["dCL_Q4_raw_ptp"]), 1e-6)
        for r in fg_sub
    ]

    ax_b.semilogy(al_u2, dcl_u2, "-o", color="#1f77b4", lw=1.9, ms=5.0, label="321×65 2L-V upward ($4.5^\\circ\\to 5.0^\\circ$)")
    ax_b.semilogy(al_d2, dcl_d2, "--s", color="#ff7f0e", lw=1.7, ms=4.8, label="321×65 2L-V downward ($5.0^\\circ\\to 4.5^\\circ$)")
    ax_b.semilogy(al_us, dcl_us, "-^", color="#2ca02c", lw=1.5, ms=4.8, label="321×65 1L-SG upward")
    ax_b.semilogy(al_ds, dcl_ds, ":v", color="#9467bd", lw=1.6, ms=4.8, label="321×65 1L-SG downward (9k WU @ $4.7^\\circ$)")
    if al_fg:
        ax_b.semilogy(al_fg, dcl_fg, "-D", color="#d62728", lw=2.0, ms=5.2, label="641×129 fine grid (3L-V Euler-coarse)")

    ax_b.axhline(5.0e-3, color="#666666", ls="--", lw=1.0, alpha=0.75)
    ax_b.text(4.29, 2.7e-3, "Buffet threshold ($5\\times 10^{-3}$)", fontsize=7.6, color="#444444")
    ax_b.axvspan(4.75, 5.05, color="#ffe6e6", alpha=0.32, label="321×65 post-onset ($\\alpha \\geq 4.8^\\circ$)")
    ax_b.set_xlim(4.27, 5.03)
    ax_b.set_ylim(1e-5, 1.0)
    ax_b.set_xlabel("Angle of Attack $\\alpha$ (deg) at $M_\\infty = 0.725, Re_c = 10^7$")
    ax_b.set_ylabel("Settled Peak-to-Peak $\\Delta C_L$ (log scale)")
    ax_b.set_title("(b) WP2.2 & WP4.1: Supercritical Zero-Hysteresis & $641\\times 129$ Grid Check")
    ax_b.grid(True, which="both", alpha=0.28)
    ax_b.legend(loc="lower right", framealpha=0.92, fontsize=7.4)

    # ------------------------------------------------------------------
    # Panel (c): WP3 NAL/DLR Mechanism Audit (Mean CL & Amplitude vs alpha)
    # ------------------------------------------------------------------
    wp3_rows = read_csv(P3_DIR / "wp3_nal_dlr_mechanism_m0725.csv")

    def plot_wp3_curve(series_name: str, label: str, col: str, marker: str, ls: str = "-") -> None:
        sub = sorted(
            [r for r in wp3_rows if r["series"] == series_name and r["status"] != "diverged"],
            key=lambda r: float(r["alpha_deg"]),
        )
        if not sub:
            return
        al = np.array([float(r["alpha_deg"]) for r in sub])
        clm = np.array([float(r["CL_mean_Q4"]) for r in sub])
        half_amp = 0.5 * np.array([float(r["dCL_Q4_ptp"]) for r in sub])
        ax_c.errorbar(
            al, clm, yerr=half_amp, fmt=f"{ls}{marker}", color=col, lw=1.6, ms=4.6,
            capsize=2.5, elinewidth=1.0, alpha=0.9, label=label,
        )

    plot_wp3_curve("WP3_A4_2LV_euler_coarse_posguard", "2L-V Euler-coarse ($\\omega=1.0, C_{wk}=0.25$)", "#1f77b4", "o", "-")
    plot_wp3_curve("WP3_B4_4LW_euler_lag_K20", "4L-W Euler-coarse + BL lag $K=20$", "#2ca02c", "^", "--")
    plot_wp3_curve("WP3_C2_2LV_relax_w010", "2L-V $\\mu_t$ relax $\\omega=0.10$", "#ff7f0e", "s", "-.")
    plot_wp3_curve("WP3_C4_2LV_relax_w002", "2L-V $\\mu_t$ relax $\\omega=0.02$ ($\\Delta C_L\\sim 5\\times 10^{-3}$)", "#d62728", "D", "-")

    # Overlay Singh (2001) reported mean CL trajectory and C_wk=1.0 attached branch
    singh_al = [4.5, 4.7, 4.8, 5.0, 5.4]
    singh_cl = [0.660, 0.680, 0.692, 0.7095, 0.729]
    ax_c.plot(singh_al, singh_cl, "-*", color="black", lw=1.8, ms=7.0, label="Singh (2001) Figs. 1–3 $\\overline{C_L}$")

    pilot_rows = read_csv(P3_DIR / "mechanism_audit_m0725.csv")
    cwk1_sub = sorted(
        [r for r in pilot_rows if r["series"] == "A1_cwk1.0_4LW_nointerp_ds" and 4.5 <= float(r["alpha_deg"]) <= 5.5],
        key=lambda r: float(r["alpha_deg"]),
    )
    if cwk1_sub:
        ax_c.plot(
            [float(r["alpha_deg"]) for r in cwk1_sub],
            [float(r["CL_mean_Q4"]) for r in cwk1_sub],
            ":P", color="#7f7f7f", lw=1.5, ms=4.5, label="$C_{wk}=1.0$ attached branch",
        )

    ax_c.axvline(4.75, color="#888888", ls="--", lw=0.9, alpha=0.7)
    ax_c.set_xlim(4.45, 5.46)
    ax_c.set_ylim(0.32, 0.79)
    ax_c.set_xlabel("Angle of Attack $\\alpha$ (deg) at $M_\\infty = 0.725$")
    ax_c.set_ylabel("Cycle-Locked Mean $\\overline{C_L} \\pm \\frac{1}{2}\\Delta C_L$")
    ax_c.set_title("(c) WP3: Euler Coarse FAS & $\\mu_t$ Under-Relaxation ($[S1]$ Resolution)")
    ax_c.grid(True, alpha=0.28)
    ax_c.legend(loc="lower left", framealpha=0.93, fontsize=7.3)

    # ------------------------------------------------------------------
    # Panel (d): WP4.2 Physical BDF2 Dual-Time URANS Waveforms & f_bar
    # ------------------------------------------------------------------
    urans_sum = {r["case_id"]: r for r in read_csv(P3_DIR / "urans_dual_time_m0725.csv")}
    urans_ts = read_csv(P3_DIR / "urans_m0725_timeseries.csv")

    ts_by_case: dict[str, tuple[np.ndarray, np.ndarray]] = {}
    for cid in urans_sum:
        sub = [r for r in urans_ts if r["case_id"] == cid]
        if sub:
            t_arr = np.array([float(r["t_star"]) for r in sub])
            cl_arr = np.array([float(r["CL"]) for r in sub])
            ts_by_case[cid] = (t_arr, cl_arr)

    plot_specs = [
        ("URANS_cwk025_a4.70_dt0.10", "$\\alpha=4.7^\\circ, C_{wk}=0.25$ ($\\Delta t^*=0.10$, pre-onset)", "#2ca02c", "-", 1.5),
        ("URANS_cwk025_a4.80_dt0.10", "$\\alpha=4.8^\\circ, C_{wk}=0.25$ ($\\Delta t^*=0.10$, onset)", "#1f77b4", "-", 1.6),
        ("URANS_cwk025_a5.00_dt0.10", "$\\alpha=5.0^\\circ, C_{wk}=0.25$ ($\\Delta t^*=0.10$)", "#d62728", "-", 1.8),
        ("URANS_cwk025_a5.00_dt0.05", "$\\alpha=5.0^\\circ, C_{wk}=0.25$ ($\\Delta t^*=0.05$ check)", "#111111", "--", 1.3),
        ("URANS_cwk100_a5.00_dt0.10", "$\\alpha=5.0^\\circ, C_{wk}=1.00$ ($\\Delta t^*=0.10$, control)", "#7f7f7f", "-.", 1.5),
    ]
    for cid, lbl, col, ls, lw in plot_specs:
        if cid not in ts_by_case:
            continue
        t_arr, cl_arr = ts_by_case[cid]
        r_info = urans_sum[cid]
        f_bar = float(r_info["f_bar_tp2485"])
        t_per = float(r_info["T_star"])
        extra = f" [$T^*={t_per:.1f}, \\bar{{f}}={f_bar:.3f}$]" if f_bar > 0.0 else " [steady/damped]"
        ax_d.plot(t_arr, cl_arr, ls=ls, color=col, lw=lw, label=lbl + extra)

    ax_d.set_ylim(0.205, 0.785)
    ax_d.set_xlabel("Dimensionless Physical Convective Time $t^* = t U_\\infty / c$")
    ax_d.set_ylabel("Physical Lift Coefficient $C_L(t^*)$")
    ax_d.set_title("(d) WP4.2: Physical BDF2 Dual-Time URANS ($M_\\infty = 0.725, Re_c = 10^7$)")
    ax_d.grid(True, alpha=0.28)
    ax_d.legend(loc="lower right", framealpha=0.94, fontsize=7.1)

    fig.suptitle(
        "Phase 4 Follow-Up Audit (WP2–WP4): Far-Field Bound, Zero-Hysteresis, Fine-Grid $641\\times 129$, NAL/DLR Mechanism & BDF2 URANS",
        fontsize=11.5,
        fontweight="bold",
        y=0.992,
    )
    fig.tight_layout(rect=(0.0, 0.0, 1.0, 0.975))

    out_path = fig_dir / "phase4_wp2_wp4_synthesis.png"
    fig.savefig(out_path, dpi=200)
    plt.close(fig)
    print(f"[PLOT] Saved {out_path} ({out_path.stat().st_size} bytes)")
    return out_path


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot Phase 4 (WP2-WP4) 4-panel synthesis figure.")
    parser.add_argument("--fig-dir", type=Path, default=DEFAULT_FIG_DIR)
    parser.add_argument("--runs-dir", type=Path, default=None, help="Accepted for clean-checkout CLI compatibility")
    args = parser.parse_args()
    plot_phase4_synthesis(args.fig_dir)


if __name__ == "__main__":
    main()
