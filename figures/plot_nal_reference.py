"""Plot original NAL Fortran solver reference runs vs. Singh (2001) and C++ repo.

Reads compact CSVs in `experiments/nal_reference/` and `experiments/phase3_buffet/`
and writes verification figures into `figures/`:
  - figures/nal_reference_cl_histories.png
  - figures/nal_reference_onset_and_amplitude.png

Usage:
    uv run python figures/plot_nal_reference.py
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO = Path(__file__).resolve().parents[1]
NAL_DIR = REPO / "experiments" / "nal_reference"
P3_SWEEP = REPO / "experiments" / "phase3_buffet" / "multi_mach_buffet_sweeps.csv"
DEFAULT_OUT_DIR = REPO / "figures"

# Reference readings from Singh (2001) Figs. 1-7 (mean CL and approx peak-to-peak band)
SINGH_REF = {
    (0.725, 3.5): (0.543, 0.000),
    (0.725, 4.5): (0.660, 0.000),
    (0.725, 4.7): (0.680, 0.000),
    (0.725, 4.8): (0.6922, 0.0025),
    (0.725, 5.0): (0.7096, 0.0018),
    (0.725, 5.4): (0.7285, 0.0055),
    (0.775, 2.5): (0.431, 0.000),
    (0.775, 2.9): (0.4882, 0.0025),
    (0.775, 3.5): (0.5593, 0.0030),
    (0.800, 1.4): (0.264, 0.000),
    (0.800, 1.6): (0.2987, 0.0011),
    (0.800, 2.0): (0.3638, 0.0017),
    (0.800, 3.0): (np.nan, np.nan),  # Fig. 7e plots local pressure only
}


def load_history(case: str) -> tuple[np.ndarray, np.ndarray]:
    with (NAL_DIR / "histories" / f"{case}.csv").open() as f:
        rows = list(csv.DictReader(f))
    wu = np.array([float(r["work_units"]) for r in rows])
    cl = np.array([float(r["CL"]) for r in rows])
    return wu, cl


def plot_cl_histories(out_dir: Path) -> Path:
    panels = [
        ("M0725_a3.50", "M = 0.725, pre-onset (Fig. 1)", [("M0725_a3.50", r"$\alpha=3.5^\circ$"),
                                                          ("M0725_a4.50", r"$\alpha=4.5^\circ$"),
                                                          ("M0725_a4.70", r"$\alpha=4.7^\circ$")], (0.50, 0.70)),
        ("M0725_a4.80", r"M = 0.725, $\alpha = 4.8^\circ$ (Fig. 2)", [("M0725_a4.80", "NAL cod1.f")], (0.688, 0.695)),
        ("M0725_a5.40", r"M = 0.725, $\alpha = 5.4^\circ$ (Fig. 3c)", [("M0725_a5.40", "NAL cod1.f")], (0.723, 0.735)),
        ("M0775_a2.50", r"M = 0.775, $\alpha = 2.5^\circ$ (Fig. 4a)", [("M0775_a2.50", "NAL cod1.f")], (0.425, 0.439)),
        ("M0775_a2.90", r"M = 0.775, $\alpha = 2.9^\circ$ (Fig. 6a)", [("M0775_a2.90", "NAL cod1.f")], (0.482, 0.492)),
        ("M0775_a3.50", r"M = 0.775, $\alpha = 3.5^\circ$ (Fig. 6c)", [("M0775_a3.50", "NAL cod1.f")], (0.555, 0.564)),
        ("M0800_a1.40", r"M = 0.800, $\alpha = 1.4^\circ$ (Fig. 5a)", [("M0800_a1.40", "NAL cod1.f")], (0.260, 0.270)),
        ("M0800_a1.60", r"M = 0.800, $\alpha = 1.6^\circ$ (Fig. 7a)", [("M0800_a1.60", "NAL cod1.f")], (0.297, 0.301)),
        ("M0800_a2.00", r"M = 0.800, $\alpha = 2.0^\circ$ (Fig. 7c)", [("M0800_a2.00", "NAL cod1.f")], (0.362, 0.367)),
    ]

    fig, axes = plt.subplots(3, 3, figsize=(13.5, 9.5), dpi=180)
    colors = ["#1f77b4", "#d62728", "#2ca02c"]
    for ax, (key, title, curves, ylim) in zip(axes.flat, panels):
        for idx, (cname, label) in enumerate(curves):
            wu, cl = load_history(cname)
            mask = (wu >= 100.0) & (wu <= 4100.0)
            ax.plot(wu[mask], cl[mask], lw=1.0, color=colors[idx % len(colors)], label=label)
            # Overlay Singh reference band
            m = int(cname[1:5]) / 1000.0
            a = float(cname.split("_a")[1])
            ref_mean, ref_pp = SINGH_REF[(m, a)]
            if np.isfinite(ref_mean):
                if ref_pp > 0:
                    ax.axhspan(ref_mean - 0.5 * ref_pp, ref_mean + 0.5 * ref_pp,
                               color="#ff7f0e", alpha=0.18,
                               label="Singh (2001) band" if idx == 0 else None)
                else:
                    ax.axhline(ref_mean, ls="--", lw=0.9, color="#ff7f0e", alpha=0.85,
                               label="Singh (2001) target" if idx == 0 else None)
        ax.axvline(2000.0, ls=":", lw=0.8, color="0.55")
        ax.set_title(title, fontsize=9.5, pad=4)
        ax.set_xlim(0, 4100)
        ax.set_ylim(*ylim)
        ax.grid(True, ls=":", lw=0.5, alpha=0.6)
        ax.tick_params(labelsize=8)
        if len(curves) > 1 or key in ("M0725_a4.80", "M0775_a2.50"):
            ax.legend(fontsize=7.5, loc="lower right", framealpha=0.85)

    for ax in axes[-1, :]:
        ax.set_xlabel("Work Units (WU; dotted line = 2000 WU Singh window)", fontsize=8.5)
    for ax in axes[:, 0]:
        ax.set_ylabel(r"$C_L$", fontsize=9.5)

    fig.suptitle(
        "Original NAL Fortran Code (cod1.f, archived 321×65 NACA 0012 grid) vs. Singh (2001) Figs. 1–7",
        fontsize=11.5, fontweight="bold", y=0.99,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.965))
    out = out_dir / "nal_reference_cl_histories.png"
    fig.savefig(out, dpi=180)
    plt.close(fig)
    return out


def plot_onset_and_amplitude(out_dir: Path) -> Path:
    # Load NAL summary
    with (NAL_DIR / "summary.csv").open() as f:
        nal_rows = list(csv.DictReader(f))
    # Load Phase 3 C++ 2L-V C_wk=0.25 rows
    p3_rows = []
    if P3_SWEEP.exists():
        with P3_SWEEP.open() as f:
            for r in csv.DictReader(f):
                if r["group"] == "primary_2LV_cwk025":
                    p3_rows.append(r)

    machs = [0.725, 0.775, 0.800]
    m_colors = {0.725: "#1f77b4", 0.775: "#2ca02c", 0.800: "#d62728"}

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.9), dpi=180)

    for m in machs:
        col = m_colors[m]
        # NAL Fortran
        sub = sorted([r for r in nal_rows if abs(float(r["mach"]) - m) < 1e-4],
                     key=lambda x: float(x["alpha_deg"]))
        a_nal = [float(r["alpha_deg"]) for r in sub]
        cl_nal = [float(r["CL_mean_2nd_half"]) for r in sub]
        pp_nal = [float(r["dCL_pp_2nd_half"]) for r in sub]

        ax1.plot(a_nal, cl_nal, "-o", color=col, ms=5.5, lw=1.6, label=f"NAL cod1.f  M={m:.3f}")
        ax2.semilogy(a_nal, pp_nal, "-o", color=col, ms=5.5, lw=1.6, label=f"NAL cod1.f  M={m:.3f}")

        # Singh (2001) targets
        s_pts = sorted([(a, v[0], v[1]) for (mm, a), v in SINGH_REF.items()
                        if abs(mm - m) < 1e-4 and np.isfinite(v[0])])
        ax1.plot([x[0] for x in s_pts], [x[1] for x in s_pts], "s", color="none",
                 mec=col, mew=1.4, ms=7.5, label=f"Singh (2001) M={m:.3f}")
        s_osc = [(a, pp) for a, _, pp in s_pts if pp > 0]
        if s_osc:
            ax2.semilogy([x[0] for x in s_osc], [x[1] for x in s_osc], "s", color="none",
                         mec=col, mew=1.5, ms=7.5)

        # C++ Phase 3 2L-V C_wk=0.25
        c_sub = sorted([r for r in p3_rows if abs(float(r["mach"]) - m) < 1e-4],
                       key=lambda x: float(x["alpha_deg"]))
        if c_sub:
            a_c = [float(r["alpha_deg"]) for r in c_sub]
            cl_c = [float(r["CL_mean_Q4"]) for r in c_sub]
            pp_c = [float(r["dCL_Q4_ptp"]) for r in c_sub]
            ax1.plot(a_c, cl_c, "--^", color=col, ms=4.2, lw=1.0, alpha=0.65)
            ax2.semilogy(a_c, pp_c, "--^", color=col, ms=4.2, lw=1.0, alpha=0.65)

    # Dummy legend entries for marker styles
    ax1.plot([], [], "--^", color="0.35", ms=4.5, lw=1.0, label="C++ repo (2L-V, C_wk=0.25)")
    ax2.plot([], [], "s", color="none", mec="0.25", mew=1.4, ms=7.0, label="Singh (2001) Figs. 2–7 bands")
    ax2.plot([], [], "--^", color="0.35", ms=4.5, lw=1.0, label="C++ repo (2L-V, C_wk=0.25)")

    ax1.set_xlabel(r"Angle of attack $\alpha$ (deg)", fontsize=9.5)
    ax1.set_ylabel(r"Mean lift coefficient $\overline{C}_L$", fontsize=9.5)
    ax1.set_title("Mean Lift Polar: NAL Archive Code vs. Singh (2001) vs. C++ Repo", fontsize=10)
    ax1.grid(True, ls=":", lw=0.6, alpha=0.7)
    ax1.legend(fontsize=7.5, ncol=2, loc="lower right")

    ax2.set_xlabel(r"Angle of attack $\alpha$ (deg)", fontsize=9.5)
    ax2.set_ylabel(r"Peak-to-peak lift amplitude $\Delta C_{L,\mathrm{p\text{-}p}}$", fontsize=9.5)
    ax2.set_title(r"Amplitude Gap: NAL Code ($\sim 10^{-3}$) vs. C++ Repo ($\sim 10^{-1}$)", fontsize=10)
    ax2.set_ylim(2e-5, 3e-1)
    ax2.grid(True, which="both", ls=":", lw=0.6, alpha=0.7)
    ax2.legend(fontsize=7.8, loc="lower right")

    fig.tight_layout()
    out = out_dir / "nal_reference_onset_and_amplitude.png"
    fig.savefig(out, dpi=180)
    plt.close(fig)
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot NAL Fortran 77 archival reference figures.")
    parser.add_argument("--fig-dir", type=Path, default=DEFAULT_OUT_DIR, help="Output directory for PNG figures")
    parser.add_argument("--runs-dir", type=Path, default=None, help="Accepted for clean-checkout CLI compatibility")
    args = parser.parse_args()
    args.fig_dir.mkdir(parents=True, exist_ok=True)
    p1 = plot_cl_histories(args.fig_dir)
    p2 = plot_onset_and_amplitude(args.fig_dir)
    print(f"Wrote {p1}")
    print(f"Wrote {p2}")


if __name__ == "__main__":
    main()
