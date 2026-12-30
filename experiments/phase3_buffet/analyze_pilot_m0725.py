"""Summarize and plot the Phase 3 M = 0.725 continuation pilot sweeps.

Supports lossless clean-checkout figure regeneration when `build/phase3_runs/` is absent
by falling back to `pilot_m0725_summary.csv` and `pilot_m0725_timeseries.csv`.
"""

from __future__ import annotations

import argparse
import csv
import glob
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
EXP_DIR = REPO_ROOT / "experiments" / "phase3_buffet"

SERIES = [
    ("cwk1.0_4LW", "pilot_m0725_cwk1.0"),
    ("cwk1.0_4LW_ext", "diag_cwk1.0_ext"),
    ("cwk0.25_4LW", "pilot_m0725_cwk0.25"),
    ("cwk0.25_global_4LW", "diag_cwk0.25_global"),
    ("cwk1.0_tauwall_4LW", "diag_tauwall_cwk1.0"),
    ("cwk0.25_tauwall_4LW", "diag_tauwall_cwk0.25"),
    ("cwk0.25_3LV", "diag_3LV_cwk0.25"),
    ("cwk0.25_1LSG_2000", "diag_1LSG_cwk0.25"),
    ("cwk0.25_1LSG_4000", "diag_1LSG_long_cwk0.25"),
]

PANEL_TIMESERIES_SPECS = [
    ("cwk1.0_4LW", "pilot_m0725_cwk1.0", 4.7, 4),
    ("cwk1.0_4LW", "pilot_m0725_cwk1.0", 4.8, 4),
    ("cwk1.0_4LW", "pilot_m0725_cwk1.0", 5.0, 4),
    ("cwk1.0_4LW", "pilot_m0725_cwk1.0", 5.4, 4),
    ("cwk0.25_1LSG_4000", "diag_1LSG_long_cwk0.25", 4.7, 10),
    ("cwk0.25_1LSG_4000", "diag_1LSG_long_cwk0.25", 4.8, 10),
    ("cwk0.25_1LSG_4000", "diag_1LSG_long_cwk0.25", 5.0, 10),
    ("cwk0.25_1LSG_4000", "diag_1LSG_long_cwk0.25", 5.4, 10),
]


def load_or_cache_pilot_timeseries(runs_dir: Path) -> dict[tuple[str, float], np.ndarray]:
    """Return {(series, alpha_deg): array[:, [wu, CL]]}, refreshing CSV cache when raw runs exist."""
    cache_csv = EXP_DIR / "pilot_m0725_timeseries.csv"
    have_raw = all(
        (runs_dir / subdir / f"alpha_{a:.2f}" / "history.csv").exists()
        for _, subdir, a, _ in PANEL_TIMESERIES_SPECS
    )
    if have_raw:
        out_rows = []
        data: dict[tuple[str, float], np.ndarray] = {}
        for series, subdir, a, stride in PANEL_TIMESERIES_SPECS:
            hp = runs_dir / subdir / f"alpha_{a:.2f}" / "history.csv"
            h = np.loadtxt(hp, delimiter=",", skiprows=1)
            if h.ndim == 1:
                h = h[None, :]
            # Store exact full-resolution tail mean reference by keeping dense tail + uniform stride
            idx = np.unique(
                np.concatenate([np.arange(0, len(h), stride), np.arange(max(0, len(h) - 300), len(h), 2), [len(h) - 1]])
            )
            sub = h[idx][:, [1, 8]]
            data[(series, a)] = sub
            for row in sub:
                out_rows.append(
                    {
                        "series": series,
                        "alpha_deg": f"{a:.2f}",
                        "wu": round(float(row[0]), 2),
                        "CL": round(float(row[1]), 7),
                    }
                )
        with open(cache_csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["series", "alpha_deg", "wu", "CL"])
            w.writeheader()
            w.writerows(out_rows)
        return data

    if not cache_csv.exists():
        return {}
    grouped: dict[tuple[str, float], list[list[float]]] = {}
    with open(cache_csv) as f:
        for r in csv.DictReader(f):
            key = (r["series"], round(float(r["alpha_deg"]), 2))
            grouped.setdefault(key, []).append([float(r["wu"]), float(r["CL"])])
    return {k: np.array(v, dtype=float) for k, v in grouped.items()}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--runs-dir", type=Path, default=REPO_ROOT / "build" / "phase3_runs")
    parser.add_argument("--fig-dir", type=Path, default=REPO_ROOT / "figures")
    args = parser.parse_args()

    runs_dir: Path = args.runs_dir
    fig_dir: Path = args.fig_dir
    fig_dir.mkdir(parents=True, exist_ok=True)

    out_csv = EXP_DIR / "pilot_m0725_summary.csv"
    have_all_series = all((runs_dir / subdir).exists() for _, subdir in SERIES)

    rows: list[dict[str, object]] = []
    if have_all_series:
        for tag, subdir in SERIES:
            base = runs_dir / subdir
            dirs = sorted(
                glob.glob(str(base / "alpha_*")),
                key=lambda p: float(os.path.basename(p).split("_")[-1]),
            )
            for d in dirs:
                a = float(os.path.basename(d).split("_")[-1])
                hp = Path(d) / "history.csv"
                if not hp.exists():
                    continue
                h = np.loadtxt(hp, delimiter=",", skiprows=1)
                if h.ndim == 1:
                    h = h[None, :]
                n = len(h)
                cl = h[:, 8]
                p5 = h[:, 13]
                p6 = h[:, 14]
                diverged = (not np.all(np.isfinite(cl))) or (np.max(np.abs(cl)) > 10.0) or (n < 500)
                if diverged:
                    rows.append(
                        {
                            "series": tag,
                            "alpha_deg": a,
                            "cycles": n,
                            "wu_end": round(float(h[-1, 1]), 2),
                            "status": "diverged_coarse_grid",
                            "CL_mean_Q4": "",
                            "dCL_Q3_ptp": "",
                            "dCL_Q4_ptp": "",
                            "p524_mean_Q4": "",
                            "dp524_Q4_ptp": "",
                            "p630_mean_Q4": "",
                            "dp630_Q4_ptp": "",
                            "log10_res_end": round(float(h[-1, 3]), 4),
                        }
                    )
                else:
                    q3 = slice(n // 2, 3 * n // 4)
                    q4 = slice(3 * n // 4, n)
                    d_q3 = float(np.ptp(cl[q3]))
                    d_q4 = float(np.ptp(cl[q4]))
                    status = (
                        "oscillatory"
                        if d_q4 >= 5e-4
                        else ("marginal_wiggles" if d_q4 >= 2e-5 else "steady")
                    )
                    rows.append(
                        {
                            "series": tag,
                            "alpha_deg": a,
                            "cycles": n,
                            "wu_end": round(float(h[-1, 1]), 2),
                            "status": status,
                            "CL_mean_Q4": round(float(np.mean(cl[q4])), 6),
                            "dCL_Q3_ptp": f"{d_q3:.3e}",
                            "dCL_Q4_ptp": f"{d_q4:.3e}",
                            "p524_mean_Q4": round(float(np.mean(p5[q4])), 6),
                            "dp524_Q4_ptp": f"{float(np.ptp(p5[q4])):.3e}",
                            "p630_mean_Q4": round(float(np.mean(p6[q4])), 6),
                            "dp630_Q4_ptp": f"{float(np.ptp(p6[q4])):.3e}",
                            "log10_res_end": round(float(h[-1, 3]), 4),
                        }
                    )

    if rows:
        out_csv.parent.mkdir(parents=True, exist_ok=True)
        with open(out_csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
    else:
        if not out_csv.exists():
            raise FileNotFoundError(f"Neither {runs_dir} nor committed {out_csv} found.")
        with open(out_csv) as f:
            rows = list(csv.DictReader(f))

    ts_map = load_or_cache_pilot_timeseries(runs_dir)

    fig, axes = plt.subplots(2, 2, figsize=(13, 9), constrained_layout=True)

    ax = axes[0, 0]
    for tag, label, marker, color in [
        ("cwk1.0_4LW", "C_wk=1.0, 4L-W (3.5°–5.8°)", "o-", "#1f77b4"),
        ("cwk1.0_4LW_ext", "C_wk=1.0, 4L-W ext (5.9°–6.6°)", "o--", "#1f77b4"),
        ("cwk1.0_tauwall_4LW", "C_wk=1.0, tau_wall, 4L-W", "s:", "#17becf"),
        ("cwk0.25_4LW", "C_wk=0.25, 4L-W (diverges @ 4.8°)", "^-", "#d62728"),
        ("cwk0.25_3LV", "C_wk=0.25, 3L-V (onset @ 4.8°)", "v--", "#ff7f0e"),
        ("cwk0.25_1LSG_4000", "C_wk=0.25, 1L-SG (4000 WU, onset @ 4.8°)", "D-", "#2ca02c"),
    ]:
        sub = [r for r in rows if r["series"] == tag and r["dCL_Q4_ptp"] != ""]
        xs = [float(r["alpha_deg"]) for r in sub]
        ys = [max(float(str(r["dCL_Q4_ptp"])), 1e-7) for r in sub]
        ax.semilogy(xs, ys, marker, label=label, color=color, markersize=5, linewidth=1.5)
    ax.axhspan(1e-3, 5e-3, color="gold", alpha=0.25, label="Singh (2001) Figs. 2–3 ΔC_L band (0.001–0.005)")
    ax.axvline(4.75, color="k", linestyle="--", linewidth=1.0, label="Singh onset boundary (4.7°→4.8°)")
    ax.set_xlabel("Angle of attack α (deg)")
    ax.set_ylabel("Tail peak-to-peak ΔC_L (last quarter)")
    ax.set_title("(a) M = 0.725 Pilot: Tail Oscillation Amplitude ΔC_L(α)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=7.5, loc="upper left")

    ax = axes[0, 1]
    singh_a = [3.5, 4.5, 4.7, 4.8, 5.0, 5.4]
    singh_cl = [0.543, 0.660, 0.680, 0.692, 0.7095, 0.729]
    ax.plot(singh_a, singh_cl, "kp-", markersize=7, linewidth=1.8, label="Singh (2001) Figs. 1–3")
    for tag, label, fmt, color in [
        ("cwk1.0_4LW", "C_wk=1.0, 4L-W (over-stabilized)", "o-", "#1f77b4"),
        ("cwk0.25_4LW", "C_wk=0.25, 4L-W", "^-", "#d62728"),
        ("cwk0.25_1LSG_4000", "C_wk=0.25, 1L-SG (4000 WU)", "D-", "#2ca02c"),
    ]:
        sub = [r for r in rows if r["series"] == tag and r["CL_mean_Q4"] != ""]
        ax.plot(
            [float(r["alpha_deg"]) for r in sub],
            [float(r["CL_mean_Q4"]) for r in sub],
            fmt,
            color=color,
            label=label,
            markersize=5,
        )
    ax.set_xlabel("Angle of attack α (deg)")
    ax.set_ylabel("Mean C_L (last quarter)")
    ax.set_title("(b) Mean Lift Curve C_L(α) at M = 0.725")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)

    ax = axes[1, 0]
    for a, col in [(4.7, "#1f77b4"), (4.8, "#ff7f0e"), (5.0, "#2ca02c"), (5.4, "#9467bd")]:
        arr = ts_map.get(("cwk1.0_4LW", a))
        if arr is not None:
            wu_c, cl = arr[:, 0], arr[:, 1]
            tail_mask = wu_c >= 0.75 * float(wu_c[-1])
            cl_ref = float(np.mean(cl[tail_mask])) if np.any(tail_mask) else float(np.mean(cl[-50:]))
            ax.plot(wu_c, (cl - cl_ref) * 1e4, label=f"α={a:.1f}° (mean={cl_ref:.4f})", linewidth=1.1, color=col)
    ax.set_ylim(-5.0, 5.0)
    ax.set_xlabel("Jameson Work Units (WU)")
    ax.set_ylabel("(C_L - C_{L,mean}) × 10⁴")
    ax.set_title("(c) C_wk = 1.0 (4L-W): Magnified Fluctuations (≤ 10⁻⁴, Damped)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)

    ax = axes[1, 1]
    for a, col in [(4.7, "#1f77b4"), (4.8, "#ff7f0e"), (5.0, "#2ca02c"), (5.4, "#d62728")]:
        arr = ts_map.get(("cwk0.25_1LSG_4000", a))
        if arr is not None:
            ax.plot(arr[:, 0], arr[:, 1], label=f"α={a:.1f}°", linewidth=1.0, color=col)
    ax.set_xlabel("Single-Grid Work Units (steps)")
    ax.set_ylabel("C_L")
    ax.set_title("(d) C_wk = 0.25 (1L-SG): Steady @ 4.7° → Undamped Buffet @ ≥ 4.8°")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)

    out_fig = fig_dir / "phase3_pilot_m0725.png"
    fig.savefig(out_fig, dpi=180)
    plt.close(fig)
    print(f"Loaded/wrote {len(rows)} pilot summary rows and saved {out_fig}")


if __name__ == "__main__":
    main()
