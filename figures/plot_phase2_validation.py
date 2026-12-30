#!/usr/bin/env python3
"""Generate Phase 2 verification and sensitivity comparison figures.

Reads compact CSV summaries from `experiments/phase2_steady/` (and convergence
histories from `build/phase2_runs/` when available) and writes publication-grade
figures to `figures/`:
  1. figures/phase2_martinelli_jameson_1988.png
  2. figures/phase2_mcdevitt_okuno_cp.png
  3. figures/phase2_singh_s1_s5_steady.png
  4. figures/phase2_ofat_sensitivity.png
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
EXP_DIR = REPO_ROOT / "experiments" / "phase2_steady"
FIG_DIR = REPO_ROOT / "figures"
RUNS_DIR = REPO_ROOT / "build" / "phase2_runs"


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    with open(path) as f:
        return list(csv.DictReader(f))


def critical_cp(mach: float, gamma: float = 1.4) -> float:
    ratio = (2.0 + (gamma - 1.0) * mach * mach) / (gamma + 1.0)
    return (2.0 / (gamma * mach * mach)) * (ratio ** (gamma / (gamma - 1.0)) - 1.0)


def plot_martinelli_jameson() -> None:
    rows = read_csv_rows(EXP_DIR / "martinelli_jameson_1988.csv")
    base025 = [r for r in rows if r["variant"] == "default_321x65_R15_sig0.5_Cwk0.25"]
    base100 = [r for r in rows if r["variant"] == "default_321x65_R15_sig0.5_Cwk1.0"]
    mjg100 = [r for r in rows if r["variant"] == "mj88_321x65_R20_y4e-6_sig0.67_Cwk1.0"]

    alphas = [float(r["alpha_deg"]) for r in mjg100]
    cl_tab1 = [float(r["CL_mj88_tab1"]) for r in mjg100]
    cl_fig74 = [float(r["CL_mj88_fig74_ccsb"]) for r in mjg100]
    cl_b025 = [float(r["CL_computed"]) for r in base025]
    cl_mjg1 = [float(r["CL_computed"]) for r in mjg100]

    err_tab1_mjg = [float(r["CL_err_tab1_pct"]) for r in mjg100]
    err_fig74_mjg = [float(r["CL_err_fig74_pct"]) for r in mjg100]
    err_fig74_b025 = [float(r["CL_err_fig74_pct"]) for r in base025]

    cd_ref = [float(r["CD_mj88"]) * 1e4 for r in mjg100]
    cdp_ref = [float(r["CDp_mj88"]) * 1e4 for r in mjg100]
    cdv_ref = [float(r["CDv_mj88"]) * 1e4 for r in mjg100]

    cd_mjg = [float(r["CD_computed"]) * 1e4 for r in mjg100]
    cdp_mjg = [float(r["CDp_computed"]) * 1e4 for r in mjg100]
    cdv_mjg = [float(r["CDv_computed"]) * 1e4 for r in mjg100]

    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.5), dpi=180)

    # Panel 1: CL vs alpha
    ax = axes[0]
    ax.plot(alphas, cl_tab1, "ks--", lw=1.5, ms=6.0, label="M&J 1988 Table 1 (CCS-A upwind)")
    ax.plot(alphas, cl_fig74, "ko:", lw=1.4, ms=6.0, mfc="none", label="M&J 1988 Fig. 7.4 (CCS-B central)")
    ax.plot([1.49, 3.00, 5.00], [0.255, 0.504, 0.766], "P", color="#9467bd", ms=6.5, label="Coakley (1987)")
    ax.plot([3.00, 5.00], [0.503, 0.763], "X", color="#8c564b", ms=6.5, label="Pulliam ARC2D (1987)")
    ax.plot(alphas, cl_mjg1, "^-", color="#ff7f0e", lw=1.8, ms=5.8, label="Present (Cwk=1.0, M&J grid)")
    ax.plot(alphas, cl_b025, "o-", color="#1f77b4", lw=1.5, ms=5.0, label="Present (Cwk=0.25, default grid)")
    ax.plot([1.49], [0.241], "d", color="#2ca02c", ms=7.0, label="Harris (1981) Exp.")
    ax.set_xlabel(r"Angle of attack $\alpha$ (deg)")
    ax.set_ylabel(r"Lift coefficient $C_L$")
    ax.set_title(r"NACA 0012 ($M_\infty=0.70, Re=9\times 10^6, x_{\mathrm{tr}}=0.05$)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.6, loc="upper left")

    # Panel 2: Relative CL error (%)
    ax = axes[1]
    x = np.arange(len(alphas))
    w = 0.27
    ax.axhspan(-2.0, 2.0, color="#2ca02c", alpha=0.12, label=r"Phase 2 gate ($\pm 2\%$)")
    ax.axhline(0.0, color="k", lw=0.8)
    ax.bar(x - w, err_fig74_b025, width=w, color="#1f77b4", label="Cwk=0.25 vs M&J Fig. 7.4 (central)")
    ax.bar(x, err_fig74_mjg, width=w, color="#ff7f0e", label="Cwk=1.0 vs M&J Fig. 7.4 (central)")
    ax.bar(x + w, err_tab1_mjg, width=w, color="#7f7f7f", label="Cwk=1.0 vs M&J Table 1 (upwind)")
    ax.set_xticks(x)
    ax.set_xticklabels([f"{a:.2f}°" for a in alphas])
    ax.set_ylabel(r"$C_L$ relative difference (%)")
    ax.set_title("Lift Agreement vs. M&J (1988)")
    ax.set_ylim(-5.0, 6.2)
    ax.grid(True, axis="y", alpha=0.3)
    ax.legend(fontsize=7.6, loc="upper right")

    # Panel 3: Drag breakdown (counts)
    ax = axes[2]
    ax.plot(alphas, cd_ref, "ks--", lw=1.5, ms=6, label=r"$C_D$ total (M&J 1988)")
    ax.plot(alphas, cd_mjg, "o-", color="#1f77b4", lw=1.8, ms=5.5, label=r"$C_D$ total (Present, Cwk=1.0)")
    ax.plot(alphas, cdp_ref, "k^:", lw=1.2, ms=5, label=r"$C_{Dp}$ pressure (M&J 1988)")
    ax.plot(alphas, cdp_mjg, "^-", color="#d62728", lw=1.5, ms=5, label=r"$C_{Dp}$ pressure (Present)")
    ax.plot(alphas, cdv_ref, "kv:", lw=1.2, ms=5, label=r"$C_{Dv}$ friction (M&J 1988)")
    ax.plot(alphas, cdv_mjg, "v-", color="#2ca02c", lw=1.5, ms=5, label=r"$C_{Dv}$ friction (Present)")
    ax.set_xlabel(r"Angle of attack $\alpha$ (deg)")
    ax.set_ylabel("Drag coefficient (counts, $10^{-4}$)")
    ax.set_title("Pressure & Skin-Friction Drag Breakdown")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.8, ncol=1, loc="upper left")

    fig.tight_layout()
    out = FIG_DIR / "phase2_martinelli_jameson_1988.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


def plot_mcdevitt_okuno_cp() -> None:
    exp_rows = read_csv_rows(EXP_DIR / "mcdevitt_okuno_tp2485_cp.csv")
    cfd_rows = read_csv_rows(EXP_DIR / "surface_cp_mcdevitt_cfd.csv")
    comp_rows = read_csv_rows(EXP_DIR / "mcdevitt_okuno_comparison.csv")

    panels = [
        ("Set6_Fig18f", r"(a) Data Set 6 (Fig. 18f): $M_\infty=0.726, \alpha=3.91^\circ, Re=9.3\times 10^6$"),
        ("Set5_Fig17f", r"(b) Data Set 5 (Fig. 17f): $M_\infty=0.775, \alpha=2.05^\circ, Re=9.9\times 10^6$"),
        ("Set4_Fig16f", r"(c) Data Set 4 (Fig. 16f): $M_\infty=0.793, \alpha=1.00^\circ, Re=10.3\times 10^6$"),
        ("Set4_Fig16e", r"(d) Data Set 4 (Fig. 16e): $M_\infty=0.805, \alpha=1.00^\circ, Re=8.3\times 10^6$"),
    ]

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.6), dpi=180)
    for ax, (dkey, title) in zip(axes.ravel(), panels):
        e_up = [r for r in exp_rows if r["dataset_key"] == dkey and r["side"] == "upper"]
        e_lo = [r for r in exp_rows if r["dataset_key"] == dkey and r["side"] == "lower"]
        mach = float(e_up[0]["mach"])
        cp_star = critical_cp(mach)

        c_von_up = [r for r in cfd_rows if r["dataset_key"] == dkey and r["farfield_vortex"] == "True" and r["side"] == "upper"]
        c_von_lo = [r for r in cfd_rows if r["dataset_key"] == dkey and r["farfield_vortex"] == "True" and r["side"] == "lower"]
        c_vof_up = [r for r in cfd_rows if r["dataset_key"] == dkey and r["farfield_vortex"] == "False" and r["side"] == "upper"]
        c_vof_lo = [r for r in cfd_rows if r["dataset_key"] == dkey and r["farfield_vortex"] == "False" and r["side"] == "lower"]

        meta_von = next(r for r in comp_rows if r["dataset_key"] == dkey and r["farfield_vortex"] == "True")
        meta_vof = next(r for r in comp_rows if r["dataset_key"] == dkey and r["farfield_vortex"] == "False")

        # CFD curves
        ax.plot([float(r["x_c"]) for r in c_von_up], [float(r["Cp"]) for r in c_von_up],
                "-", color="#1f77b4", lw=1.9,
                label=f"CFD vortex=ON (CL={float(meta_von['CL_cfd']):.3f}, xs={float(meta_von['xs_sonic_cfd']):.2f})")
        ax.plot([float(r["x_c"]) for r in c_von_lo], [float(r["Cp"]) for r in c_von_lo],
                "--", color="#1f77b4", lw=1.3)

        ax.plot([float(r["x_c"]) for r in c_vof_up], [float(r["Cp"]) for r in c_vof_up],
                "-", color="#d62728", lw=1.7,
                label=f"CFD vortex=OFF (CL={float(meta_vof['CL_cfd']):.3f}, xs={float(meta_vof['xs_sonic_cfd']):.2f})")
        ax.plot([float(r["x_c"]) for r in c_vof_lo], [float(r["Cp"]) for r in c_vof_lo],
                "--", color="#d62728", lw=1.2)

        # Experimental taps
        ax.plot([float(r["x_c"]) for r in e_up], [float(r["Cp"]) for r in e_up],
                "ko", ms=5.0, mfc="none", mew=1.3, label="McDevitt & Okuno (1985) Upper")
        ax.plot([float(r["x_c"]) for r in e_lo], [float(r["Cp"]) for r in e_lo],
                "ks", ms=4.5, mfc="k", alpha=0.75, label="McDevitt & Okuno (1985) Lower")

        ax.axhline(cp_star, color="0.45", ls=":", lw=1.1, label=f"Sonic $C_p^* = {cp_star:.3f}$")
        ax.invert_yaxis()
        ax.set_xlim(-0.02, 1.02)
        ax.set_xlabel(r"$x / c$")
        ax.set_ylabel(r"$C_p$ (negative upward)")
        ax.set_title(title, fontsize=10.5)
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8.0, loc="lower right")

    fig.tight_layout()
    out = FIG_DIR / "phase2_mcdevitt_okuno_cp.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


def load_or_cache_singh_histories(runs_dir: Path) -> dict[tuple[str, str], list[dict[str, str]]]:
    """Export/read compact S1-S5 convergence histories (`singh_s1_s5_histories.csv`).

    Schema (`[P4-AGY-f69b18c2]`): case_id,variant,cycle,wu,CL,p_x0.524,p_x0.748
    covering `cold_cwk1.0` (S1-S5) and `baseline_cold_cwk0.25` (S1-S5).
    """
    cache_csv = EXP_DIR / "singh_s1_s5_histories.csv"
    raw_specs = []
    for cid in ("S1", "S2", "S3", "S4", "S5"):
        raw_specs.append((cid, "cold_cwk1.0", runs_dir / f"singh_{cid}_cold_cwk1" / "history.csv"))
        raw_specs.append((cid, "baseline_cold_cwk0.25", runs_dir / f"singh_{cid}_cold_nofmg" / "history.csv"))

    have_all_raw = all(hp.exists() for _, _, hp in raw_specs)
    if have_all_raw:
        out_rows = []
        grouped: dict[tuple[str, str], list[dict[str, str]]] = {}
        for cid, variant, hp in raw_specs:
            h = read_csv_rows(hp)
            n = len(h)
            # Uniformly downsample every 3 cycles while preserving cycle 1 and final cycle
            idxs = sorted(set(list(range(0, n, 3)) + [n - 1]))
            sub_rows = []
            for idx in idxs:
                r = h[idx]
                row = {
                    "case_id": cid,
                    "variant": variant,
                    "cycle": str(int(float(r["cycle"]))),
                    "wu": f"{float(r['wu']):.4f}",
                    "CL": f"{float(r['CL']):.6f}",
                    "p_x0.524": f"{float(r['p_x0.524']):.6f}",
                    "p_x0.748": f"{float(r['p_x0.748']):.6f}",
                }
                out_rows.append(row)
                sub_rows.append(row)
            grouped[(cid, variant)] = sub_rows
        with open(cache_csv, "w", newline="") as f:
            w = csv.DictWriter(
                f,
                fieldnames=["case_id", "variant", "cycle", "wu", "CL", "p_x0.524", "p_x0.748"],
            )
            w.writeheader()
            w.writerows(out_rows)
        return grouped

    if not cache_csv.exists():
        raise FileNotFoundError(f"Neither {runs_dir} nor cached {cache_csv} found.")
    grouped = {}
    for r in read_csv_rows(cache_csv):
        grouped.setdefault((r["case_id"], r["variant"]), []).append(r)
    return grouped


def plot_singh_s1_s5(fig_dir: Path, runs_dir: Path) -> None:
    surf_rows = read_csv_rows(EXP_DIR / "surface_cp_singh_s1_s5.csv")
    sum_rows = read_csv_rows(EXP_DIR / "singh_steady_targets.csv")
    hist_map = load_or_cache_singh_histories(runs_dir)

    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.7), dpi=180)

    # Panel 1: Cold-start CL(WU) convergence histories for S1-S5 (solid = Cwk=1.0 steady, thin = Cwk=0.25)
    ax = axes[0]
    colors = {"S1": "#1f77b4", "S2": "#ff7f0e", "S3": "#d62728", "S4": "#2ca02c", "S5": "#9467bd"}
    targets = {"S1": 0.543, "S2": 0.660, "S3": 0.680, "S4": 0.431, "S5": 0.264}
    for cid in ("S1", "S2", "S3", "S4", "S5"):
        h = hist_map.get((cid, "cold_cwk1.0"), [])
        if h:
            ax.plot([float(r["wu"]) for r in h], [float(r["CL"]) for r in h],
                    "-", color=colors[cid], lw=1.7, label=f"{cid} (Cwk=1.0)")
        h0 = hist_map.get((cid, "baseline_cold_cwk0.25"), [])
        if h0 and cid in ("S2", "S3"):
            ax.plot([float(r["wu"]) for r in h0], [float(r["CL"]) for r in h0],
                    "-", color=colors[cid], lw=0.8, alpha=0.42, label=f"{cid} (Cwk=0.25)")
        ax.axhline(targets[cid], color=colors[cid], ls="--", lw=1.1, alpha=0.85)

    ax.set_xlim(0, 1500)
    ax.set_xlabel("Work Units (Jameson fine-step WU)")
    ax.set_ylabel(r"Lift coefficient $C_L$")
    ax.set_title("Cold-Start Convergence S1–S5 (Dashed = Singh 2001)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.6, ncol=2, loc="lower right")

    # Panel 2: Local pressure histories p*(WU) on S4 (x=0.524) and S5 (x=0.748)
    ax = axes[1]
    for cid, col_name, targ, lbl in [
        ("S4", "p_x0.524", 0.695, "S4 (M=0.775, α=2.5°, x=0.524)"),
        ("S5", "p_x0.748", 1.100, "S5 (M=0.800, α=1.4°, x=0.748)"),
    ]:
        h1 = hist_map.get((cid, "cold_cwk1.0"), [])
        if h1:
            ax.plot(
                [float(r["wu"]) for r in h1],
                [float(r[col_name]) for r in h1],
                "-",
                color=colors[cid],
                lw=1.8,
                label=f"{lbl} (Cwk=1.0)",
            )
        h0 = hist_map.get((cid, "baseline_cold_cwk0.25"), [])
        if h0:
            ax.plot(
                [float(r["wu"]) for r in h0],
                [float(r[col_name]) for r in h0],
                ":",
                color=colors[cid],
                lw=1.3,
                alpha=0.85,
                label=f"{lbl} (Cwk=0.25)",
            )
        ax.axhline(targ, color=colors[cid], ls="--", lw=1.2, alpha=0.85, label=f"{cid} Singh target ({targ:.3f})")

    ax.set_xlim(0, 1500)
    ax.set_xlabel("Work Units (Jameson fine-step WU)")
    ax.set_ylabel(r"Nondimensional local pressure $p^* = p / (\rho_\infty U_\infty^2)$")
    ax.set_title("Local Pressure Probes (Figs. 4b & 5b Verification)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.3, loc="center right")

    # Panel 3: Upper-surface Cp(x) across S1-S5 (vortex=off, Cwk=1.0)
    ax = axes[2]
    for cid in ("S1", "S2", "S3", "S4", "S5"):
        up = [r for r in surf_rows if r["case_id"] == cid and r["variant"] == "fmg_cwk1.0" and r["side"] == "upper"]
        meta = next(r for r in sum_rows if r["case_id"] == cid and r["variant"] == "fmg_cwk1.0")
        ax.plot(
            [float(r["x_c"]) for r in up],
            [float(r["Cp"]) for r in up],
            "-",
            color=colors[cid],
            lw=1.7,
            label=f"{cid} (M={meta['mach']}, α={meta['alpha_deg']}°, xs={float(meta['xs_sonic']):.2f})",
        )
    for px in (0.524, 0.630, 0.748):
        ax.axvline(px, color="0.5", ls=":", lw=1.0)
    ax.invert_yaxis()
    ax.set_xlabel(r"$x / c$ (dotted lines: probes $0.524, 0.630, 0.748$)")
    ax.set_ylabel(r"Upper-surface $C_p$")
    ax.set_title("Steady Pre-Onset Upper-Surface $C_p(x)$ (S1–S5)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.8, loc="lower right")

    fig.tight_layout()
    out = fig_dir / "phase2_singh_s1_s5_steady.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


def plot_ofat_sensitivity(fig_dir: Path) -> None:
    rows = read_csv_rows(EXP_DIR / "ofat_sensitivity_matrix.csv")
    # Exclude baseline row from bar list
    s1_rows = [r for r in rows if r["case_id"] == "S1" and r["variant_id"] != "baseline"]
    vids = [r["variant_id"] for r in s1_rows]
    short_labels = [
        r["description"]
        .replace("farfield_vortex=", "vortex=")
        .replace("Transition: ", "tr: ")
        .replace("4-level ", "4L ")
        .replace("1-level single-grid fixed-point check (1000 steps from 4L-W)", "1L Single-Grid (1000 steps)")
        .replace("Fine mesh 641x129 (n_af=192, n_wake=128, n_eta=128, y1=2.5e-6)", "641x129 Fine Mesh (y1=2.5e-6)")
        for r in s1_rows
    ]

    by_case = {
        cid: {r["variant_id"]: r for r in rows if r["case_id"] == cid}
        for cid in ("S1", "S4", "S5")
    }

    group_colors = {
        "1_Farfield_Domain": "#1f77b4",
        "2_Geometry_Clustering": "#17becf",
        "3_WallSpacing_Refinement": "#2ca02c",
        "4_Baldwin_Lomax": "#ff7f0e",
        "5_JST_Dissipation": "#9467bd",
        "6_Multigrid_Invariance": "#7f7f7f",
    }

    fig, axes = plt.subplots(1, 3, figsize=(16.5, 9.2), dpi=180, sharey=True)
    y_pos = np.arange(len(vids))

    titles = {
        "S1": "S1: M=0.725, α=3.5° (Target CL=0.543)",
        "S4": "S4: M=0.775, α=2.5° (Target CL=0.431)",
        "S5": "S5: M=0.800, α=1.4° (Target CL=0.264)",
    }

    for ax, cid in zip(axes, ("S1", "S4", "S5")):
        base_r = by_case[cid]["baseline"]
        base_cl = float(base_r["CL"])
        singh_cl = float(base_r["CL_singh"])
        singh_delta_pct = 100.0 * (singh_cl - base_cl) / base_cl

        vals = [float(by_case[cid][v]["dCL_vs_base_pct"]) for v in vids]
        cols = [group_colors.get(by_case[cid][v]["group"], "#333333") for v in vids]

        ax.barh(y_pos, vals, color=cols, alpha=0.88, height=0.72)
        ax.axvline(0.0, color="k", lw=0.9)
        ax.axvline(singh_delta_pct, color="#d62728", ls="--", lw=1.4,
                   label=f"Singh CL gap ({singh_delta_pct:+.1f}%)")
        ax.set_xlabel(r"$\Delta C_L / C_{L,\mathrm{base}}$ (%)")
        ax.set_title(f"{titles[cid]}\nBaseline $C_L = {base_cl:.4f}$", fontsize=10.5)
        ax.grid(True, axis="x", alpha=0.3)
        ax.legend(fontsize=8.5, loc="lower right")

    axes[0].set_yticks(y_pos)
    axes[0].set_yticklabels(short_labels, fontsize=8.4)
    axes[0].invert_yaxis()

    fig.tight_layout()
    out = fig_dir / "phase2_ofat_sensitivity.png"
    fig.savefig(out)
    plt.close(fig)
    print(f"Saved {out}")


def main() -> None:
    global FIG_DIR
    parser = argparse.ArgumentParser()
    parser.add_argument("--fig-dir", type=Path, default=FIG_DIR)
    parser.add_argument("--runs-dir", type=Path, default=RUNS_DIR)
    args = parser.parse_args()

    FIG_DIR = args.fig_dir
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    if (EXP_DIR / "martinelli_jameson_1988.csv").exists():
        plot_martinelli_jameson()
    if (EXP_DIR / "mcdevitt_okuno_comparison.csv").exists():
        plot_mcdevitt_okuno_cp()
    if (EXP_DIR / "singh_steady_targets.csv").exists():
        plot_singh_s1_s5(FIG_DIR, args.runs_dir)
    if (EXP_DIR / "ofat_sensitivity_matrix.csv").exists():
        plot_ofat_sensitivity(FIG_DIR)


if __name__ == "__main__":
    main()
