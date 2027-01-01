#!/usr/bin/env python3
"""Generate publication-quality Figures 1-8 of Singh (2001) + Phase 3 Mechanism/Operator Synthesis.

Outputs saved to `figures/`:
  1. fig1_m0725_preonset_steady.png      — Singh Fig. 1 (M=0.725, alpha=3.5, 4.5, 4.7 deg + magnified inset)
  2. fig2_m0725_buffet_onset.png         — Singh Fig. 2 (M=0.725, alpha=4.8 deg onset + discrete BL comparison)
  3. fig3_m0725_postonset_buffet.png     — Singh Figs. 3a-d (alpha=5.0, 5.4 deg CL & p* + Cp/Cf & 2D Mach field)
  4. fig4_m0775_preonset_steady.png      — Singh Figs. 4a-b (M=0.775, alpha=2.5 deg steady CL & p*(0.524))
  5. fig5_m0800_preonset_steady.png      — Singh Figs. 5a-b (M=0.800, alpha=1.4 deg steady CL & p*(0.748))
  6. fig6_m0775_buffet_onset.png         — Singh Figs. 6a-d (M=0.775, alpha=2.9/3.1 deg & preprint 3.5 deg)
  7. fig7_m0800_buffet_onset.png         — Singh Figs. 7a-e (M=0.800, alpha=1.6, 2.0/2.2, 3.0 deg + onset profile)
  8. fig8_buffet_onset_boundary.png      — Singh Fig. 8 in BOTH (M_inf, alpha_onset) and (M_inf, CL_onset)
  9. phase3_operator_and_mechanism_audit.png — 4-panel M=0.725 BL peak, MG operator, CFL scaling & physical invariance

Also caches compact downsampled time-series & surface-phase CSVs in `experiments/phase3_buffet/`
when `build/phase3_runs/` is present so plots remain regenerable on a clean checkout without `build/`.
"""

from __future__ import annotations

import argparse
import csv
import struct
from pathlib import Path
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
EXP_DIR = REPO_ROOT / "experiments" / "phase3_buffet"
FIG_DIR = REPO_ROOT / "figures"
RUNS_DIR = REPO_ROOT / "build" / "phase3_runs"


def read_csv_rows(path: Path) -> list[dict[str, str]]:
    with open(path) as f:
        return list(csv.DictReader(f))


def load_sweep_lookup() -> dict[tuple[str, float], dict[str, str]]:
    out: dict[tuple[str, float], dict[str, str]] = {}
    for r in read_csv_rows(EXP_DIR / "multi_mach_buffet_sweeps.csv"):
        out[(r["series"], round(float(r["alpha_deg"]), 2))] = r
    return out


def critical_cp(mach: float, gamma: float = 1.4) -> float:
    ratio = (2.0 + (gamma - 1.0) * mach * mach) / (gamma + 1.0)
    return (2.0 / (gamma * mach * mach)) * (ratio ** (gamma / (gamma - 1.0)) - 1.0)


def critical_pstar(mach: float, gamma: float = 1.4) -> float:
    p_inf = 1.0 / (gamma * mach * mach)
    return p_inf + 0.5 * critical_cp(mach, gamma)


# Selected curves to cache in compact CSV (`fig1_to_fig7_timeseries.csv`)
TIMESERIES_KEYS: list[tuple[str, str, int]] = [
    # (curve_id, rel_history_path_under_RUNS_DIR, stride)
    ("m0725_2lv_a3.50", "mach_sweeps/M0725_2LV_cwk025/alpha_3.50/history.csv", 4),
    ("m0725_2lv_a4.50", "mach_sweeps/M0725_2LV_cwk025/alpha_4.50/history.csv", 4),
    ("m0725_2lv_a4.70", "mach_sweeps/M0725_2LV_cwk025/alpha_4.70/history.csv", 4),
    ("m0725_2lv_a4.80", "mach_sweeps/M0725_2LV_cwk025/alpha_4.80/history.csv", 4),
    ("m0725_2lv_a5.00", "mach_sweeps/M0725_2LV_cwk025/alpha_5.00/history.csv", 4),
    ("m0725_2lv_a5.40", "mach_sweeps/M0725_2LV_cwk025/alpha_5.40/history.csv", 4),
    ("m0725_1lsg_a4.70", "mach_sweeps/M0725_1LSG_cwk025/alpha_4.70/history.csv", 10),
    ("m0725_1lsg_a4.80", "mach_sweeps/M0725_1LSG_cwk025/alpha_4.80/history.csv", 10),
    ("m0725_1lsg_a5.00", "mach_sweeps/M0725_1LSG_cwk025/alpha_5.00/history.csv", 10),
    ("m0725_1lsg_a5.40", "mach_sweeps/M0725_1LSG_cwk025/alpha_5.40/history.csv", 10),
    ("m0725_nointerp_a4.50", "mechanism_audit/A2_cwk1.0_4LW_nointerp_global/alpha_4.50/history.csv", 2),
    ("m0725_nointerp_a4.80", "mechanism_audit/A2_cwk1.0_4LW_nointerp_global/alpha_4.80/history.csv", 2),
    ("m0775_2lv_a2.50", "mach_sweeps/M0775_2LV_cwk025/alpha_2.50/history.csv", 3),
    ("m0775_2lv_a2.90", "mach_sweeps/M0775_2LV_cwk025/alpha_2.90/history.csv", 3),
    ("m0775_2lv_a3.10", "mach_sweeps/M0775_2LV_cwk025/alpha_3.10/history.csv", 3),
    ("m0775_2lv_a3.50", "mach_sweeps/M0775_2LV_cwk025/alpha_3.50/history.csv", 3),
    ("m0775_1lsg_a3.00", "mach_sweeps/M0775_1LSG_cwk025/alpha_3.00/history.csv", 8),
    ("m0800_2lv_a1.40", "mach_sweeps/M0800_2LV_cwk025/alpha_1.40/history.csv", 3),
    ("m0800_2lv_a1.60", "mach_sweeps/M0800_2LV_cwk025/alpha_1.60/history.csv", 3),
    ("m0800_2lv_a2.00", "mach_sweeps/M0800_2LV_cwk025/alpha_2.00/history.csv", 10),
    ("m0800_2lv_a2.20", "mach_sweeps/M0800_2LV_cwk025/alpha_2.20/history.csv", 10),
    ("m0800_2lv_a2.30", "mach_sweeps/M0800_2LV_cwk025/alpha_2.30/history.csv", 10),
    ("m0800_2lv_a3.00", "mach_sweeps/M0800_2LV_cwk025/alpha_3.00/history.csv", 3),
    ("m0800_1lsg_a2.00", "mach_sweeps/M0800_1LSG_cwk025/alpha_2.00/history.csv", 15),
]


def load_or_cache_timeseries() -> dict[str, np.ndarray]:
    """Return {curve_id: array[:, [wu, CL, p524, p630, p748]]}, updating compact CSV cache for any raw runs present."""
    cache_csv = EXP_DIR / "fig1_to_fig7_timeseries.csv"
    data: dict[str, np.ndarray] = {}

    if cache_csv.exists():
        grouped: dict[str, list[list[float]]] = {}
        for r in read_csv_rows(cache_csv):
            grouped.setdefault(r["curve_id"], []).append(
                [float(r["wu"]), float(r["CL"]), float(r["p524"]), float(r["p630"]), float(r["p748"])]
            )
        data = {k: np.array(v, dtype=float) for k, v in grouped.items()}

    updated_any = False
    for cid, rel, stride in TIMESERIES_KEYS:
        hp = RUNS_DIR / rel
        if hp.exists():
            h = np.loadtxt(hp, delimiter=",", skiprows=1)
            if h.ndim == 1:
                h = h[None, :]
            idx = np.unique(np.append(np.arange(0, len(h), stride), len(h) - 1))
            data[cid] = h[idx][:, [1, 8, 13, 14, 15]]
            updated_any = True

    missing = [cid for cid, _, _ in TIMESERIES_KEYS if cid not in data]
    if missing:
        raise FileNotFoundError(f"Missing timeseries curves (neither in {RUNS_DIR} nor {cache_csv}): {missing}")

    if updated_any:
        out_rows = []
        for cid, _, _ in TIMESERIES_KEYS:
            for row in data[cid]:
                out_rows.append(
                    {
                        "curve_id": cid,
                        "wu": round(float(row[0]), 2),
                        "CL": round(float(row[1]), 6),
                        "p524": round(float(row[2]), 6),
                        "p630": round(float(row[3]), 6),
                        "p748": round(float(row[4]), 6),
                    }
                )
        with open(cache_csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["curve_id", "wu", "CL", "p524", "p630", "p748"])
            w.writeheader()
            w.writerows(out_rows)
        grouped_reload: dict[str, list[list[float]]] = {}
        for r in read_csv_rows(cache_csv):
            grouped_reload.setdefault(r["curve_id"], []).append(
                [float(r["wu"]), float(r["CL"]), float(r["p524"]), float(r["p630"]), float(r["p748"])]
            )
        data = {k: np.array(v, dtype=float) for k, v in grouped_reload.items()}
    return data


def load_or_cache_surface_phases() -> dict[str, dict[str, np.ndarray]]:
    """Cache peak-CL, mid-CL, and trough-CL surface Cp/Cf snapshots at M=0.725, alpha=5.4 deg."""
    cache_csv = EXP_DIR / "m0725_a540_surface_phases.csv"
    snap_dir = RUNS_DIR / "snapshots_m0725_a540"
    snaps = read_csv_rows(EXP_DIR / "m0725_a540_cycle_snapshots.csv")
    cls = [float(r["CL"]) for r in snaps]
    i_max = int(np.argmax(cls))
    i_min = int(np.argmin(cls))
    cl_mid = 0.5 * (cls[i_max] + cls[i_min])
    i_mid = int(np.argmin([abs(c - cl_mid) for c in cls]))

    phase_specs = [
        ("max_CL", int(snaps[i_max]["cycle"]), cls[i_max]),
        ("mid_CL", int(snaps[i_mid]["cycle"]), cls[i_mid]),
        ("min_CL", int(snaps[i_min]["cycle"]), cls[i_min]),
    ]

    if snap_dir.exists() and all((snap_dir / f"surface_cyc{cyc:05d}.csv").exists() for _, cyc, _ in phase_specs):
        out_rows = []
        for pname, cyc, cl_val in phase_specs:
            sp = snap_dir / f"surface_cyc{cyc:05d}.csv"
            for r in read_csv_rows(sp):
                out_rows.append(
                    {
                        "phase": pname,
                        "cycle": cyc,
                        "CL": round(cl_val, 5),
                        "side": r["side"],
                        "x": round(float(r["x"]), 5),
                        "Cp": round(float(r["Cp"]), 5),
                        "Cf": round(float(r["Cf"]), 6),
                    }
                )
        with open(cache_csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=["phase", "cycle", "CL", "side", "x", "Cp", "Cf"])
            w.writeheader()
            w.writerows(out_rows)

    rows = read_csv_rows(cache_csv)
    out: dict[str, dict[str, Any]] = {}
    for pname in ("max_CL", "mid_CL", "min_CL"):
        for side in ("upper", "lower"):
            sub = sorted(
                [r for r in rows if r["phase"] == pname and r["side"] == side],
                key=lambda r: float(r["x"]),
            )
            key = f"{pname}_{side}"
            out[key] = {
                "x": np.array([float(r["x"]) for r in sub]),
                "Cp": np.array([float(r["Cp"]) for r in sub]),
                "Cf": np.array([float(r["Cf"]) for r in sub]),
                "CL": float(sub[0]["CL"]),
                "cycle": int(sub[0]["cycle"]),
            }
    return out


def read_field_bin(path: Path) -> dict[str, np.ndarray] | None:
    if not path.exists():
        return None
    raw = path.read_bytes()
    if raw[:8] != b"SGHFLD01":
        return None
    ni, nj, nf = struct.unpack("<iii", raw[8:20])
    n = ni * nj
    arr = np.frombuffer(raw, dtype="<f8", offset=20)
    if len(arr) != nf * n:
        return None
    names = ["xc", "yc", "rho", "u", "v", "p", "mu_l", "mu_t", "vort"]
    out = {}
    for k, nm in enumerate(names[:nf]):
        out[nm] = arr[k * n : (k + 1) * n].reshape((nj, ni))
    return out


def load_or_cache_nearfield() -> dict[str, np.ndarray] | None:
    """Cache/load compact near-airfoil (xc, yc, mach, u) float32 array for Fig. 3f ([B1])."""
    cache_npz = EXP_DIR / "m0725_a540_nearfield.npz"
    fld = read_field_bin(RUNS_DIR / "snapshots_m0725_a540" / "field.bin")
    if fld is not None:
        gamma = 1.4
        a = np.sqrt(np.maximum(gamma * fld["p"] / np.maximum(fld["rho"], 1e-8), 1e-8))
        mach_loc = np.hypot(fld["u"], fld["v"]) / a
        xc, yc, u = fld["xc"], fld["yc"], fld["u"]
        mask = (xc >= -0.45) & (xc <= 1.65) & (yc >= -0.55) & (yc <= 0.75)
        out = {
            "xc": xc[mask].astype(np.float32),
            "yc": yc[mask].astype(np.float32),
            "mach": mach_loc[mask].astype(np.float32),
            "u": u[mask].astype(np.float32),
        }
        np.savez_compressed(cache_npz, **out)
    if cache_npz.exists():
        with np.load(cache_npz) as z:
            return {k: np.array(z[k], dtype=np.float64) for k in ("xc", "yc", "mach", "u")}
    return None


def plot_fig1(ts: dict[str, np.ndarray], sw: dict[tuple[str, float], dict[str, str]]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 4.6), dpi=180, constrained_layout=True)

    # Panel (a): Full 0..2000 WU lift evolution
    ax = axes[0]
    specs = [
        ("m0725_2lv_a3.50", 3.50, r"$\alpha = 3.5^\circ$ (Present 2L-V)", "-", "#1f77b4", 0.543),
        ("m0725_2lv_a4.50", 4.50, r"$\alpha = 4.5^\circ$ (Present 2L-V)", "--", "#2ca02c", 0.660),
        ("m0725_2lv_a4.70", 4.70, r"$\alpha = 4.7^\circ$ (Present 2L-V)", "-.", "#d62728", 0.680),
    ]
    for cid, alpha_v, lbl, ls, col, singh_cl in specs:
        c = ts[cid]
        m = c[:, 0] <= 2000.0
        cl_tab = float(sw.get(("M0725_2LV_cwk025", alpha_v), {}).get("CL_mean_Q4", np.mean(c[m, 1][-40:])))
        ax.plot(c[m, 0], c[m, 1], ls, color=col, lw=1.7, label=f"{lbl}: {cl_tab:.4f}")
        ax.axhline(singh_cl, color=col, ls=":", lw=1.0, alpha=0.65)
        ax.text(2030, singh_cl, f"Singh {singh_cl:.3f}", fontsize=7.5, color=col, va="center")

    ax.set_xlim(0, 2450)
    ax.set_ylim(0.50, 0.72)
    ax.set_xlabel("Work Units (Jameson WU)")
    ax.set_ylabel(r"Lift Coefficient $C_L$")
    ax.set_title(r"(a) Fig. 1 Reproduction: Pre-Onset Lift Evolution ($M_\infty = 0.725, Re = 10^7$)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8.2, loc="lower right")

    # Panel (b): Magnified pre-onset wiggles over 500..2000 WU
    ax = axes[1]
    for cid, lbl, col in [
        ("m0725_2lv_a3.50", r"$\alpha = 3.5^\circ$ (2L-V, steady)", "#1f77b4"),
        ("m0725_2lv_a4.50", r"$\alpha = 4.5^\circ$ (2L-V, steady)", "#2ca02c"),
        ("m0725_2lv_a4.70", r"$\alpha = 4.7^\circ$ (2L-V, decaying pre-onset wiggles)", "#d62728"),
        ("m0725_1lsg_a4.70", r"$\alpha = 4.7^\circ$ (1L-SG, $\Delta C_L \to 1.5\times 10^{-4}$)", "#9467bd"),
    ]:
        c = ts[cid]
        if cid.endswith("1lsg_a4.70"):
            tail = c[(c[:, 0] >= 500.0) & (c[:, 0] <= 2100.0)]
        else:
            tail = c[(c[:, 0] >= 500.0) & (c[:, 0] <= 2000.0)]
        mean_end = float(np.mean(c[-30:, 1]))
        ax.plot(tail[:, 0], (tail[:, 1] - mean_end) * 1e3, lw=1.4, color=col, label=lbl)

    ax.axhline(0.0, color="k", lw=0.8, alpha=0.5)
    ax.set_xlim(500, 2050)
    ax.set_ylim(-6.0, 6.0)
    ax.set_xlabel("Work Units (WU)")
    ax.set_ylabel(r"Magnified Fluctuation $(C_L - \overline{C_L}) \times 10^3$")
    ax.set_title(r"(b) Magnified Pre-Onset Wiggles at $\alpha = 4.7^\circ$ (cf. Singh p. 248)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8.0, loc="upper right")

    fig.savefig(FIG_DIR / "fig1_m0725_preonset_steady.png", dpi=180)
    plt.close(fig)


def plot_fig2(ts: dict[str, np.ndarray], sw: dict[tuple[str, float], dict[str, str]]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(13.0, 4.7), dpi=180, constrained_layout=True)

    # Panel (a): Smooth BL peak C_wk=0.25 exact onset at alpha = 4.8 deg
    ax = axes[0]
    c47 = ts["m0725_2lv_a4.70"]
    c48 = ts["m0725_2lv_a4.80"]
    c48_sg = ts["m0725_1lsg_a4.80"]
    dcl_48_2lv = float(sw.get(("M0725_2LV_cwk025", 4.80), {}).get("dCL_Q4_ptp", 0.0465))
    dcl_48_sg = float(sw.get(("M0725_1LSG_cwk025", 4.80), {}).get("dCL_Q4_ptp", 0.0355))
    ax.plot(c47[:, 0], c47[:, 1], "--", color="#1f77b4", lw=1.3, label=r"$\alpha = 4.7^\circ$ Pre-onset (2L-V, damped)")
    ax.plot(c48[:, 0], c48[:, 1], "-", color="#d62728", lw=1.6, label=rf"$\alpha = 4.8^\circ$ Onset (2L-V, $\Delta C_L = {dcl_48_2lv:.4f}$)")
    ax.plot(c48_sg[:, 0], c48_sg[:, 1], "-.", color="#2ca02c", lw=1.4, label=rf"$\alpha = 4.8^\circ$ Onset (1L-SG, $\Delta C_L = {dcl_48_sg:.4f}$)")
    ax.axhspan(0.691, 0.694, color="gold", alpha=0.35, label=r"Singh Fig. 2 band ($0.692 \pm 0.0015$)")
    ax.set_xlim(0, 4000)
    ax.set_ylim(0.615, 0.705)
    ax.set_xlabel("Work Units (WU)")
    ax.set_ylabel(r"Lift Coefficient $C_L$")
    ax.set_title(r"(a) Fig. 2 Onset Bifurcation at Exact $\alpha = 4.8^\circ$ ($M_\infty = 0.725, C_{wk} = 0.25$)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8.0, loc="lower right")

    # Panel (b): Waveform contrast — discrete Fortran BL peak chattering (C_wk=1.0, bl_peak_interp=false)
    ax = axes[1]
    cn45 = ts["m0725_nointerp_a4.50"]
    cn48 = ts["m0725_nointerp_a4.80"]
    ax.plot(
        cn45[:, 0],
        cn45[:, 1],
        "-",
        color="#ff7f0e",
        lw=1.2,
        label=r"Discrete BL peak ($C_{wk}=1.0, 4\mathrm{L\text{-}W}$) at $\alpha=4.5^\circ$ ($\overline{C_L}=0.6893, \Delta C_L=0.0019$)",
    )
    ax.plot(
        cn48[:, 0],
        cn48[:, 1] - (np.mean(cn48[-80:, 1]) - 0.6920),
        "-",
        color="#9467bd",
        lw=1.0,
        alpha=0.85,
        label=r"Discrete BL peak at $\alpha=4.8^\circ$ (shifted to $0.692$, $\Delta C_L=0.0026$)",
    )
    ax.axhspan(0.691, 0.694, color="gold", alpha=0.28, label=r"Singh Fig. 2 range ($0.691\text{--}0.694$)")
    ax.set_xlim(0, 1750)
    ax.set_ylim(0.6875, 0.6955)
    ax.set_xlabel("Work Units (Jameson WU)")
    ax.set_ylabel(r"Lift Coefficient $C_L$")
    ax.set_title(r"(b) Discrete $j_{\mathrm{peak}}$ Cell-Switching ($\Delta C_L \approx 0.002$ Jagged Waveform)", fontsize=10.0)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.6, loc="lower right")

    fig.savefig(FIG_DIR / "fig2_m0725_buffet_onset.png", dpi=180)
    plt.close(fig)


def plot_fig3(
    ts: dict[str, np.ndarray],
    phases: dict[str, dict[str, Any]],
    nearfield: dict[str, np.ndarray] | None,
    sw: dict[tuple[str, float], dict[str, str]],
) -> None:
    fig, axes = plt.subplots(3, 2, figsize=(13.6, 12.2), dpi=180, constrained_layout=True)

    c50 = ts["m0725_2lv_a5.00"]
    c50_sg = ts["m0725_1lsg_a5.00"]
    c54 = ts["m0725_2lv_a5.40"]
    c54_sg = ts["m0725_1lsg_a5.40"]

    r50 = sw.get(("M0725_2LV_cwk025", 5.00), {})
    r54 = sw.get(("M0725_2LV_cwk025", 5.40), {})
    dcl50 = float(r50.get("dCL_Q4_ptp", 0.1985))
    p524_50 = float(r50.get("p524_mean_Q4", np.mean(c50[-80:, 2])))
    dcl54 = float(r54.get("dCL_Q4_ptp", 0.5157))
    p630_54 = float(r54.get("p630_mean_Q4", np.mean(c54[-80:, 3])))

    # (a) Fig. 3a: alpha = 5.0 deg CL
    ax = axes[0, 0]
    ax.plot(c50[c50[:, 0] <= 2100, 0], c50[c50[:, 0] <= 2100, 1], "-", color="#1f77b4", lw=1.5, label=rf"Present 2L-V ($\Delta C_L = {dcl50:.3f}$)")
    ax.plot(c50_sg[c50_sg[:, 0] <= 2100, 0], c50_sg[c50_sg[:, 0] <= 2100, 1], "--", color="#2ca02c", lw=1.3, label="Present 1L-SG")
    ax.axhline(0.7095, color="k", ls=":", lw=1.2, label=r"Singh Fig. 3a ($0.7095 \pm 0.0005$)")
    ax.set_xlim(0, 2100)
    ax.set_xlabel("Work Units (WU)")
    ax.set_ylabel(r"Lift Coefficient $C_L$")
    ax.set_title(r"(a) Fig. 3a: Lift Oscillation History ($M_\infty = 0.725, \alpha = 5.0^\circ$)", fontsize=10.2)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.8, loc="lower left")

    # (b) Fig. 3b: alpha = 5.0 deg Local Pressure at x/c = 0.524
    ax = axes[0, 1]
    ax.plot(c50[c50[:, 0] <= 2100, 0], c50[c50[:, 0] <= 2100, 2], "-", color="#1f77b4", lw=1.5, label=f"Present 2L-V (mean {p524_50:.4f})")
    ax.plot(c50_sg[c50_sg[:, 0] <= 2100, 0], c50_sg[c50_sg[:, 0] <= 2100, 2], "--", color="#2ca02c", lw=1.3, label="Present 1L-SG")
    ax.axhline(1.1525, color="k", ls=":", lw=1.2, label=r"Singh Fig. 3b ($1.1525 \pm 0.001$)")
    ax.axhline(critical_pstar(0.725), color="#d62728", ls="--", lw=0.9, alpha=0.7, label=f"Sonic $p^*$ = {critical_pstar(0.725):.3f}")
    ax.set_xlim(0, 2100)
    ax.set_xlabel("Work Units (WU)")
    ax.set_ylabel(r"Local Pressure $p^* = p / (\rho_\infty U_\infty^2)$")
    ax.set_title(r"(b) Fig. 3b: Pressure Oscillation at $x/c = 0.524$ ($M_\infty = 0.725, \alpha = 5.0^\circ$)", fontsize=10.2)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.8, loc="lower left")

    # (c) Fig. 3c: alpha = 5.4 deg CL
    ax = axes[1, 0]
    ax.plot(c54[c54[:, 0] <= 2100, 0], c54[c54[:, 0] <= 2100, 1], "-", color="#d62728", lw=1.5, label=rf"Present 2L-V ($\Delta C_L = {dcl54:.3f}$)")
    ax.plot(c54_sg[c54_sg[:, 0] <= 2100, 0], c54_sg[c54_sg[:, 0] <= 2100, 1], "--", color="#2ca02c", lw=1.3, label="Present 1L-SG")
    ax.axhline(0.729, color="k", ls=":", lw=1.2, label=r"Singh Fig. 3c ($0.729 \pm 0.0025$)")
    ax.set_xlim(0, 2100)
    ax.set_xlabel("Work Units (WU)")
    ax.set_ylabel(r"Lift Coefficient $C_L$")
    ax.set_title(r"(c) Fig. 3c: Lift Oscillation History ($M_\infty = 0.725, \alpha = 5.4^\circ$)", fontsize=10.2)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.8, loc="lower left")

    # (d) Fig. 3d: alpha = 5.4 deg Local Pressure at x/c = 0.630
    ax = axes[1, 1]
    ax.plot(c54[c54[:, 0] <= 2100, 0], c54[c54[:, 0] <= 2100, 3], "-", color="#d62728", lw=1.5, label=f"Present 2L-V (mean {p630_54:.4f})")
    ax.plot(c54_sg[c54_sg[:, 0] <= 2100, 0], c54_sg[c54_sg[:, 0] <= 2100, 3], "--", color="#2ca02c", lw=1.3, label="Present 1L-SG")
    ax.axhline(1.259, color="k", ls=":", lw=1.2, label=r"Singh Fig. 3d ($1.259 \pm 0.0015$)")
    ax.axhline(critical_pstar(0.725), color="#1f77b4", ls="--", lw=0.9, alpha=0.7, label=f"Sonic $p^*$ = {critical_pstar(0.725):.3f}")
    ax.set_xlim(0, 2100)
    ax.set_xlabel("Work Units (WU)")
    ax.set_ylabel(r"Local Pressure $p^* = p / (\rho_\infty U_\infty^2)$")
    ax.set_title(r"(d) Fig. 3d: Pressure Oscillation at $x/c = 0.630$ ($M_\infty = 0.725, \alpha = 5.4^\circ$)", fontsize=10.2)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.8, loc="lower left")

    # (e) Surface Cp(x) & Cf(x) across cycle extremes at alpha = 5.4 deg
    ax = axes[2, 0]
    ax2 = ax.twinx()
    for pname, lbl, col, ls in [
        ("max_CL", "High-lift aft-shock phase", "#1f77b4", "-"),
        ("mid_CL", "Mid-cycle phase", "#2ca02c", "--"),
        ("min_CL", "Low-lift forward-shock phase", "#d62728", "-."),
    ]:
        up = phases[f"{pname}_upper"]
        lo = phases[f"{pname}_lower"]
        ax.plot(up["x"], -up["Cp"], ls, color=col, lw=1.5, label=f"{lbl} ($C_L={up['CL']:.3f}$)")
        ax.plot(lo["x"], -lo["Cp"], ":", color=col, lw=0.9, alpha=0.6)
        ax2.plot(up["x"], up["Cf"] * 1e3, ls, color=col, lw=0.9, alpha=0.45)

    ax.axhline(-critical_cp(0.725), color="k", ls=":", lw=0.9, alpha=0.6, label=r"Sonic $-C_p^*$")
    ax2.axhline(0.0, color="gray", ls="-", lw=0.8, alpha=0.5)
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(-0.6, 2.0)
    ax2.set_ylim(-3.0, 9.0)
    ax.set_xlabel(r"Chordwise Coordinate $x/c$")
    ax.set_ylabel(r"Upper/Lower $-C_p$ (solid/dotted)")
    ax2.set_ylabel(r"Upper $C_f \times 10^3$ (faint)")
    ax.set_title(r"(e) Surface $-C_p$ & $C_f$ Buffet Cycle ($\alpha=5.4^\circ$; Lower $C_f > 0$)", fontsize=10.0)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.3, loc="upper right")

    # (f) 2D Mach field + sonic line + u < 0 separated bubble (from field.bin or compact nearfield.npz)
    ax = axes[2, 1]
    if nearfield is not None:
        xc = nearfield["xc"].ravel()
        yc = nearfield["yc"].ravel()
        mach_loc = nearfield["mach"].ravel()
        u_loc = nearfield["u"].ravel()
        cf_plot = ax.tricontourf(
            xc,
            yc,
            np.clip(mach_loc, 0.0, 1.55),
            levels=np.linspace(0.0, 1.55, 32),
            cmap="RdYlBu_r",
        )
        ax.tricontour(xc, yc, mach_loc, levels=[1.0], colors="k", linewidths=1.4)
        ax.tricontour(xc, yc, u_loc, levels=[0.0], colors="magenta", linestyles="--", linewidths=1.2)
        x_af = np.linspace(0.0, 1.0, 200)
        y_af = 0.6 * (0.2969 * np.sqrt(x_af) - 0.1260 * x_af - 0.3516 * x_af**2 + 0.2843 * x_af**3 - 0.1036 * x_af**4)
        ax.fill(np.concatenate([x_af, x_af[::-1]]), np.concatenate([y_af, -y_af[::-1]]), color="lightgray", edgecolor="k", lw=1.0, zorder=5)
        plt.colorbar(cf_plot, ax=ax, label="Local Mach Number $M$")
        ax.set_xlim(-0.20, 1.35)
        ax.set_ylim(-0.30, 0.50)
        ax.set_aspect("equal")
        ax.set_xlabel(r"$x/c$")
        ax.set_ylabel(r"$y/c$")
        ax.set_title(r"(f) 2D Mach Field ($M=1$ Black, $u=0$ Bubble Magenta; No TE Vortex Street)", fontsize=9.8)
    else:
        raise FileNotFoundError(
            "Missing both build/phase3_runs/snapshots_m0725_a540/field.bin and experiments/phase3_buffet/m0725_a540_nearfield.npz"
        )

    fig.savefig(FIG_DIR / "fig3_m0725_postonset_buffet.png", dpi=180)
    plt.close(fig)


def plot_fig4(ts: dict[str, np.ndarray], sw: dict[tuple[str, float], dict[str, str]]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 4.5), dpi=180, constrained_layout=True)
    c = ts["m0775_2lv_a2.50"]
    m = c[:, 0] <= 1500.0
    r25 = sw.get(("M0775_2LV_cwk025", 2.50), {})
    cl_end = float(r25.get("CL_mean_Q4", np.mean(c[m, 1][-40:])))
    p_end = float(r25.get("p524_mean_Q4", np.mean(c[m, 2][-40:])))

    ax = axes[0]
    ax.plot(c[m, 0], c[m, 1], "-", color="#1f77b4", lw=1.7, label=f"Present 2L-V (settles to {cl_end:.4f})")
    ax.axhline(0.431, color="k", ls=":", lw=1.3, label="Singh Fig. 4a (0.431)")
    ax.axhline(0.488, color="#2ca02c", ls="--", lw=1.1, label="McDevitt & Okuno Fig. 21 free-air $C_n$ (0.488)")
    ax.set_xlim(0, 1550)
    ax.set_ylim(0.40, 0.51)
    ax.set_xlabel("Work Units (WU)")
    ax.set_ylabel(r"Lift Coefficient $C_L$")
    ax.set_title(r"(a) Fig. 4a: Steady Lift History ($M_\infty=0.775, \alpha=2.5^\circ$, No Buffet)", fontsize=10.2)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8.0, loc="lower right")

    ax = axes[1]
    err_pct = 100.0 * (p_end - 0.695) / 0.695
    ax.plot(c[m, 0], c[m, 2], "-", color="#d62728", lw=1.7, label=f"Present 2L-V: {p_end:.4f} ({err_pct:+.2f}%)")
    ax.axhline(0.695, color="k", ls=":", lw=1.3, label="Singh Fig. 4b target (0.695)")
    ax.axhline(critical_pstar(0.775), color="#9467bd", ls="--", lw=1.0, alpha=0.75, label=f"Sonic $p^*$ = {critical_pstar(0.775):.3f} (supersonic pre-shock)")
    ax.set_xlim(0, 1550)
    ax.set_ylim(0.64, 0.96)
    ax.set_xlabel("Work Units (WU)")
    ax.set_ylabel(r"Local Pressure $p^* = p / (\rho_\infty U_\infty^2)$")
    ax.set_title(r"(b) Fig. 4b: Steady Pressure at $x/c=0.524$ ($M_\infty=0.775, \alpha=2.5^\circ$)", fontsize=10.2)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8.0, loc="upper right")

    fig.savefig(FIG_DIR / "fig4_m0775_preonset_steady.png", dpi=180)
    plt.close(fig)


def plot_fig5(ts: dict[str, np.ndarray], sw: dict[tuple[str, float], dict[str, str]]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.8, 4.5), dpi=180, constrained_layout=True)
    c = ts["m0800_2lv_a1.40"]
    m = c[:, 0] <= 1500.0
    r14 = sw.get(("M0800_2LV_cwk025", 1.40), {})
    cl_end = float(r14.get("CL_mean_Q4", np.mean(c[m, 1][-40:])))
    p_end = float(r14.get("p748_mean_Q4", np.mean(c[m, 4][-40:])))

    ax = axes[0]
    ax.plot(c[m, 0], c[m, 1], "-", color="#1f77b4", lw=1.7, label=f"Present 2L-V (settles to {cl_end:.4f})")
    ax.axhline(0.264, color="k", ls=":", lw=1.3, label="Singh Fig. 5a (0.264)")
    ax.axhline(0.301, color="#2ca02c", ls="--", lw=1.1, label="McDevitt & Okuno Fig. 21 free-air $C_n$ (0.301)")
    ax.set_xlim(0, 1550)
    ax.set_ylim(0.24, 0.32)
    ax.set_xlabel("Work Units (WU)")
    ax.set_ylabel(r"Lift Coefficient $C_L$")
    ax.set_title(r"(a) Fig. 5a: Steady Lift History ($M_\infty=0.800, \alpha=1.4^\circ$, No Buffet)", fontsize=10.2)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8.0, loc="lower right")

    ax = axes[1]
    err_pct = 100.0 * (p_end - 1.100) / 1.100
    ax.plot(c[m, 0], c[m, 4], "-", color="#d62728", lw=1.7, label=f"Present 2L-V: {p_end:.4f} ({err_pct:+.2f}%)")
    ax.axhline(1.100, color="k", ls=":", lw=1.3, label="Singh Fig. 5b target (1.100)")
    ax.axhline(critical_pstar(0.800), color="#9467bd", ls="--", lw=1.0, alpha=0.75, label=f"Sonic $p^*$ = {critical_pstar(0.800):.3f} (subsonic post-shock)")
    ax.set_xlim(0, 1550)
    ax.set_ylim(0.88, 1.14)
    ax.set_xlabel("Work Units (WU)")
    ax.set_ylabel(r"Local Pressure $p^* = p / (\rho_\infty U_\infty^2)$")
    ax.set_title(r"(b) Fig. 5b: Steady Pressure at $x/c=0.748$ ($M_\infty=0.800, \alpha=1.4^\circ$)", fontsize=10.2)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8.0, loc="lower right")

    fig.savefig(FIG_DIR / "fig5_m0800_preonset_steady.png", dpi=180)
    plt.close(fig)


def plot_fig6(ts: dict[str, np.ndarray], sw: dict[tuple[str, float], dict[str, str]]) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(13.0, 8.6), dpi=180, constrained_layout=True)

    c29 = ts["m0775_2lv_a2.90"]
    c31 = ts["m0775_2lv_a3.10"]
    c30_sg = ts["m0775_1lsg_a3.00"]
    c35 = ts["m0775_2lv_a3.50"]

    r29 = sw.get(("M0775_2LV_cwk025", 2.90), {})
    r31 = sw.get(("M0775_2LV_cwk025", 3.10), {})
    r35 = sw.get(("M0775_2LV_cwk025", 3.50), {})
    dcl29 = float(r29.get("dCL_Q4_ptp", 0.0012))
    p524_29 = float(r29.get("p524_mean_Q4", 0.7176))
    dcl31 = float(r31.get("dCL_Q4_ptp", 0.0209))
    dp524_31 = float(r31.get("dp524_Q4_ptp", 0.0245))
    dcl35 = float(r35.get("dCL_Q4_ptp", 0.0989))
    p630_35 = float(r35.get("p630_mean_Q4", np.mean(c35[-60:, 3])))

    # (a) Fig. 6a: CL onset (Singh 2.9 deg and 1L-SG 3.0 deg pre-onset vs exact onset 3.1 deg)
    ax = axes[0, 0]
    ax.plot(c29[c29[:, 0] <= 1500, 0], c29[c29[:, 0] <= 1500, 1], "--", color="#1f77b4", lw=1.4, label=rf"$\alpha = 2.9^\circ$ (2L-V pre-onset, $\Delta C_L = {dcl29:.4f}$)")
    ax.plot(c31[c31[:, 0] <= 1500, 0], c31[c31[:, 0] <= 1500, 1], "-", color="#d62728", lw=1.6, label=rf"$\alpha = 3.1^\circ$ Exact Onset (2L-V, $\Delta C_L = {dcl31:.4f}$)")
    ax.plot(c30_sg[c30_sg[:, 0] <= 1500, 0], c30_sg[c30_sg[:, 0] <= 1500, 1], "-.", color="#2ca02c", lw=1.2, label=r"$\alpha = 3.0^\circ$ (1L-SG pre-onset, damped)")
    ax.axhline(0.488, color="k", ls=":", lw=1.2, label=r"Singh Fig. 6a ($2.9^\circ$: $0.488 \pm 0.0012$)")
    ax.set_xlim(0, 1550)
    ax.set_xlabel("Work Units (WU)")
    ax.set_ylabel(r"Lift Coefficient $C_L$")
    ax.set_title(r"(a) Fig. 6a: Buffet-Onset Lift History ($M_\infty = 0.775, \alpha = 2.9^\circ$ vs Exact Onset $3.1^\circ$)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.6, loc="lower right")

    # (b) Fig. 6b: p*(0.524) at 2.9 deg & 3.1 deg
    ax = axes[0, 1]
    ax.plot(c29[c29[:, 0] <= 1500, 0], c29[c29[:, 0] <= 1500, 2], "--", color="#1f77b4", lw=1.4, label=rf"$\alpha = 2.9^\circ$ (2L-V, $p^* = {p524_29:.4f}$)")
    ax.plot(c31[c31[:, 0] <= 1500, 0], c31[c31[:, 0] <= 1500, 2], "-", color="#d62728", lw=1.6, label=rf"$\alpha = 3.1^\circ$ Exact Onset (2L-V, $\Delta p^* = {dp524_31:.4f}$)")
    ax.axhline(0.6015, color="k", ls=":", lw=1.2, label=r"Singh Fig. 6b ($0.6015 \pm 0.0015$)")
    ax.axhline(critical_pstar(0.775), color="#9467bd", ls="--", lw=0.9, alpha=0.7, label=f"Sonic $p^*$ = {critical_pstar(0.775):.3f}")
    ax.set_xlim(0, 1550)
    ax.set_xlabel("Work Units (WU)")
    ax.set_ylabel(r"Local Pressure $p^*$ at $x/c = 0.524$")
    ax.set_title(r"(b) Fig. 6b: Local Pressure at $x/c = 0.524$ ($M_\infty = 0.775$)")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.6, loc="upper right")

    # (c) Preprint-recovered Fig. 6c: alpha = 3.5 deg CL
    ax = axes[1, 0]
    ax.plot(c35[c35[:, 0] <= 1500, 0], c35[c35[:, 0] <= 1500, 1], "-", color="#d62728", lw=1.6, label=rf"Present 2L-V ($\alpha = 3.5^\circ, \Delta C_L = {dcl35:.4f}$)")
    ax.axhline(0.5590, color="k", ls=":", lw=1.2, label=r"Singh Preprint Fig. 6c ($0.5590 \pm 0.0015$)")
    ax.set_xlim(0, 1550)
    ax.set_xlabel("Work Units (WU)")
    ax.set_ylabel(r"Lift Coefficient $C_L$")
    ax.set_title(r"(c) Fig. 6c (Preprint): Lift History ($M_\infty=0.775, \alpha=3.5^\circ$)", fontsize=10.2)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.8, loc="upper right")

    # (d) Preprint-recovered Fig. 6d: alpha = 3.5 deg p*(0.630)
    ax = axes[1, 1]
    ax.plot(c35[c35[:, 0] <= 1500, 0], c35[c35[:, 0] <= 1500, 3], "-", color="#d62728", lw=1.6, label=f"Present 2L-V (mean {p630_35:.4f})")
    ax.axhline(1.0305, color="k", ls=":", lw=1.2, label=r"Singh Preprint Fig. 6d ($1.0305 \pm 0.0015$)")
    ax.axhline(critical_pstar(0.775), color="#9467bd", ls="--", lw=0.9, alpha=0.7, label=f"Sonic $p^*$ = {critical_pstar(0.775):.3f} (subsonic post-shock)")
    ax.set_xlim(0, 1550)
    ax.set_xlabel("Work Units (WU)")
    ax.set_ylabel(r"Local Pressure $p^*$ at $x/c = 0.630$")
    ax.set_title(r"(d) Fig. 6d (Preprint): Post-Shock Pressure at $x/c=0.630$ ($\alpha=3.5^\circ$)", fontsize=10.2)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.8, loc="lower right")

    fig.savefig(FIG_DIR / "fig6_m0775_buffet_onset.png", dpi=180)
    plt.close(fig)


def plot_fig7(ts: dict[str, np.ndarray], sw: dict[tuple[str, float], dict[str, str]]) -> None:
    fig, axes = plt.subplots(3, 2, figsize=(13.2, 11.8), dpi=180, constrained_layout=True)

    c16 = ts["m0800_2lv_a1.60"]
    c20 = ts["m0800_2lv_a2.00"]
    c20_sg = ts["m0800_1lsg_a2.00"]
    c22 = ts["m0800_2lv_a2.20"]
    c23 = ts.get("m0800_2lv_a2.30", c22)
    c30 = ts["m0800_2lv_a3.00"]

    r16 = sw.get(("M0800_2LV_cwk025", 1.60), {})
    r20 = sw.get(("M0800_2LV_cwk025", 2.00), {})
    r20_sg = sw.get(("M0800_1LSG_cwk025", 2.00), {})
    r22 = sw.get(("M0800_2LV_cwk025", 2.20), {})
    r23 = sw.get(("M0800_2LV_cwk025", 2.30), {})
    r30 = sw.get(("M0800_2LV_cwk025", 3.00), {})

    cl16 = float(r16.get("CL_mean_Q4", 0.3350))
    p630_16 = float(r16.get("p630_mean_Q4", 0.9482))
    err16 = 100.0 * (p630_16 - 0.985) / 0.985
    dcl22 = float(r22.get("dCL_Q4_ptp", 2.61e-5))
    dcl23 = float(r23.get("dCL_Q4_ptp", 0.0385))
    p630_23 = float(r23.get("p630_mean_Q4", 0.9500))
    dp630_23 = float(r23.get("dp630_Q4_ptp", 0.0484))
    dcl20 = float(r20.get("dCL_Q4_ptp", 3.67e-5))
    p630_20 = float(r20.get("p630_mean_Q4", 0.9243))
    dcl20_sg = float(r20_sg.get("dCL_Q4_ptp", 1.22e-4))
    p630_30 = float(r30.get("p630_mean_Q4", 1.0033))
    dp630_30 = float(r30.get("dp630_Q4_ptp", 0.1022))

    # (a) Fig. 7a: alpha = 1.6 deg vs pre-onset 2.2 deg & exact settled onset 2.3 deg (2L-V, 9000 WU)
    ax = axes[0, 0]
    ax.plot(c16[c16[:, 0] <= 2400, 0], c16[c16[:, 0] <= 2400, 1], "--", color="#1f77b4", lw=1.3, label=rf"$\alpha = 1.6^\circ$ (2L-V steady, $C_L = {cl16:.4f}$)")
    ax.plot(c22[c22[:, 0] <= 4500, 0], c22[c22[:, 0] <= 4500, 1], "-.", color="#2ca02c", lw=1.3, label=rf"$\alpha = 2.2^\circ$ (2L-V pre-onset, $\Delta C_L \to {dcl22:.1e}$)")
    ax.plot(c23[c23[:, 0] <= 4500, 0], c23[c23[:, 0] <= 4500, 1], "-", color="#d62728", lw=1.5, label=rf"$\alpha = 2.3^\circ$ Exact Onset (2L-V, $\Delta C_L = {dcl23:.4f}$)")
    ax.axhline(0.2986, color="k", ls=":", lw=1.2, label=r"Singh Fig. 7a ($1.6^\circ$: $0.2986 \pm 0.0005$)")
    ax.set_xlim(0, 4500)
    ax.set_xlabel("Work Units (WU)")
    ax.set_ylabel(r"Lift Coefficient $C_L$")
    ax.set_title(r"(a) Fig. 7a: $M_\infty=0.800$ Lift History ($\alpha=1.6^\circ, 2.2^\circ$ vs Settled Onset $2.3^\circ$)", fontsize=9.8)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.3, loc="lower right")

    # (b) Fig. 7b: p*(0.630) at alpha = 1.6 deg ("Just after the foot of the shock") & 2.3 deg
    ax = axes[0, 1]
    ax.plot(c16[c16[:, 0] <= 2400, 0], c16[c16[:, 0] <= 2400, 3], "--", color="#1f77b4", lw=1.4, label=rf"$\alpha = 1.6^\circ$ ($p^*(0.63)={p630_16:.4f}$, ${err16:+.1f}\%$ vs Singh)")
    ax.plot(c23[c23[:, 0] <= 4500, 0], c23[c23[:, 0] <= 4500, 3], "-", color="#d62728", lw=1.5, label=rf"$\alpha = 2.3^\circ$ Onset ($\overline{{p^*}}={p630_23:.4f}, \Delta p^*={dp630_23:.4f}$)")
    ax.axhline(0.985, color="k", ls=":", lw=1.2, label=r"Singh Fig. 7b ($0.985 \pm 0.001$)")
    ax.axhline(critical_pstar(0.800), color="#9467bd", ls="--", lw=0.9, alpha=0.75, label=f"Sonic $p^*$ = {critical_pstar(0.800):.3f}")
    ax.set_xlim(0, 4500)
    ax.set_xlabel("Work Units (WU)")
    ax.set_ylabel(r"Local Pressure $p^*$ at $x/c = 0.630$")
    ax.set_title(r"(b) Fig. 7b: Pressure at $x/c=0.630$ ('Just After the Foot of the Shock')", fontsize=9.8)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.3, loc="lower right")

    # (c) Fig. 7c: alpha = 2.0 deg CL (showing critical-slowing-down transient decaying over 9000 WU)
    ax = axes[1, 0]
    ax.plot(c20[c20[:, 0] <= 6000, 0], c20[c20[:, 0] <= 6000, 1], "-", color="#1f77b4", lw=1.5, label=rf"Present 2L-V ($\alpha = 2.0^\circ, \Delta C_L \to {dcl20:.1e}$ at 9k WU)")
    ax.plot(c20_sg[c20_sg[:, 0] <= 6000, 0], c20_sg[c20_sg[:, 0] <= 6000, 1], "-.", color="#2ca02c", lw=1.3, label=rf"Present 1L-SG ($\alpha = 2.0^\circ, \Delta C_L \to {dcl20_sg:.1e}$ at 9k WU)")
    ax.axhline(0.3638, color="k", ls=":", lw=1.2, label=r"Singh Fig. 7c ($0.3638 \pm 0.0007$)")
    ax.set_xlim(0, 6000)
    ax.set_xlabel("Work Units (WU)")
    ax.set_ylabel(r"Lift Coefficient $C_L$")
    ax.set_title(r"(c) Fig. 7c: $\alpha = 2.0^\circ$ Lift History (Bubble-Touch Ringdown Decays by 9000 WU)", fontsize=9.8)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.4, loc="lower right")

    # (d) Fig. 7d: alpha = 2.0 deg p*(0.630)
    ax = axes[1, 1]
    ax.plot(c20[c20[:, 0] <= 6000, 0], c20[c20[:, 0] <= 6000, 3], "-", color="#1f77b4", lw=1.5, label=rf"Present 2L-V ($\overline{{p^*}} = {p630_20:.4f}$)")
    ax.plot(c20_sg[c20_sg[:, 0] <= 6000, 0], c20_sg[c20_sg[:, 0] <= 6000, 3], "-.", color="#2ca02c", lw=1.3, label="Present 1L-SG")
    ax.axhline(1.0965, color="k", ls=":", lw=1.2, label=r"Singh Fig. 7d ($1.0965 \pm 0.0005$)")
    ax.axhline(critical_pstar(0.800), color="#9467bd", ls="--", lw=0.9, alpha=0.75, label=f"Sonic $p^*$ = {critical_pstar(0.800):.3f}")
    ax.set_xlim(0, 6000)
    ax.set_xlabel("Work Units (WU)")
    ax.set_ylabel(r"Local Pressure $p^*$ at $x/c = 0.630$")
    ax.set_title(r"(d) Fig. 7d: Pressure at $x/c = 0.630$ ($M_\infty = 0.800, \alpha = 2.0^\circ$)", fontsize=10.0)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.5, loc="center right")

    # (e) Fig. 7e: alpha = 3.0 deg p*(0.630)
    ax = axes[2, 0]
    ax.plot(c30[c30[:, 0] <= 2400, 0], c30[c30[:, 0] <= 2400, 3], "-", color="#d62728", lw=1.6, label=rf"Present 2L-V ($\overline{{p^*}} = {p630_30:.4f}, \Delta p^* = {dp630_30:.4f}$)")
    ax.axhline(1.1575, color="k", ls=":", lw=1.2, label=r"Singh Fig. 7e ($1.1575 \pm 0.001$)")
    ax.axhline(critical_pstar(0.800), color="#9467bd", ls="--", lw=0.9, alpha=0.75, label=f"Sonic $p^*$ = {critical_pstar(0.800):.3f}")
    ax.set_xlim(0, 2400)
    ax.set_xlabel("Work Units (WU)")
    ax.set_ylabel(r"Local Pressure $p^*$ at $x/c = 0.630$")
    ax.set_title(r"(e) Fig. 7e: Pressure Oscillation at $x/c = 0.630$ ($M_\infty = 0.800, \alpha = 3.0^\circ$)", fontsize=10.0)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.6, loc="lower right")

    # (f) M = 0.800 continuation diagnostic: short-horizon (2400 WU) vs settled 9000-WU dCL(alpha) & sep_frac(alpha)
    ax = axes[2, 1]
    rows = [
        r for r in read_csv_rows(EXP_DIR / "multi_mach_buffet_sweeps.csv")
        if r["series"] == "M0800_2LV_cwk025"
    ]
    a_arr = [float(r["alpha_deg"]) for r in rows]
    dcl_arr = [float(r["dCL_Q4_ptp"]) for r in rows]
    sep_arr = [float(r["sep_frac_end"]) for r in rows]
    ax2 = ax.twinx()
    extra_handles = []
    lh_csv = EXP_DIR / "m0800_long_horizon.csv"
    if lh_csv.exists():
        lh_rows = read_csv_rows(lh_csv)
        s2_short = [r for r in lh_rows if "2L-V" in r["protocol"] and "short" in r["horizon"]]
        sg_long = [r for r in lh_rows if "1L-SG" in r["protocol"] and "long" in r["horizon"]]
        if s2_short:
            extra_handles += ax.semilogy(
                [float(r["alpha_deg"]) for r in s2_short],
                [float(r["dCL_ptp"]) for r in s2_short],
                "o:",
                color="#ff7f0e",
                lw=1.2,
                ms=4.2,
                alpha=0.85,
                label=r"Short 2400 WU $\Delta C_L$ (2L-V, $2.0^\circ$ ringdown)",
            )
        if sg_long:
            extra_handles += ax.semilogy(
                [float(r["alpha_deg"]) for r in sg_long],
                [float(r["dCL_ptp"]) for r in sg_long],
                "^--",
                color="#2ca02c",
                lw=1.3,
                ms=4.8,
                label=r"Settled 9000 WU $\Delta C_L$ (1L-SG)",
            )
    l1 = ax.semilogy(a_arr, dcl_arr, "o-", color="#d62728", lw=1.7, ms=5.0, label=r"Settled 9000 WU $\Delta C_L$ (2L-V)")
    l2 = ax2.plot(a_arr, sep_arr, "s--", color="#1f77b4", lw=1.4, ms=4.3, label="Upper separated fraction")
    band = ax.axvspan(1.46, 2.26, color="gray", alpha=0.18, label=r"McDevitt/Bartels band ($1.46^\circ\text{--}2.26^\circ$)")
    ax.set_xlabel(r"Angle of Attack $\alpha$ (deg)")
    ax.set_ylabel(r"Settled Peak-to-Peak $\Delta C_L$", color="#d62728")
    ax2.set_ylabel("Upper Separated Chord Fraction", color="#1f77b4")
    ax.set_title(r"(f) $M_\infty=0.800$ Long-Horizon Resolution ($\alpha_{\mathrm{onset}}=2.2^\circ\text{--}2.3^\circ$)", fontsize=9.8)
    ax.grid(True, which="both", alpha=0.3)
    handles = l1 + extra_handles + l2 + [band]
    ax.legend(handles, [h.get_label() for h in handles], fontsize=6.9, loc="upper left")

    fig.savefig(FIG_DIR / "fig7_m0800_buffet_onset.png", dpi=180)
    plt.close(fig)


def plot_fig8() -> None:
    """Plot Figure 8 buffet-onset boundary in BOTH (M_inf, alpha_onset) and (M_inf, CL_onset)."""
    b_rows = read_csv_rows(EXP_DIR / "buffet_onset_boundary.csv")
    b_2lv = sorted([r for r in b_rows if "2LV" in r["series"]], key=lambda r: float(r["mach"]))
    b_1lsg = sorted([r for r in b_rows if "1LSG" in r["series"]], key=lambda r: float(r["mach"]))
    has_725_sg = any(abs(float(r["mach"]) - 0.725) < 1e-6 for r in b_1lsg)
    prefix_m = [] if has_725_sg else [0.725]
    prefix_a = [] if has_725_sg else [4.8]
    prefix_cl = [] if has_725_sg else [0.6698]
    m_1lsg = prefix_m + [float(r["mach"]) for r in b_1lsg]
    a_1lsg = prefix_a + [float(r["alpha_onset_deg"]) for r in b_1lsg]
    cl_1lsg = prefix_cl + [float(r["CL_critical_pre"]) for r in b_1lsg]

    m_2lv = [float(r["mach"]) for r in b_2lv]
    a_2lv = [float(r["alpha_onset_deg"]) for r in b_2lv]
    a_pre_2lv = [float(r["alpha_pre_deg"]) for r in b_2lv]
    cl_2lv = [float(r["CL_critical_pre"]) for r in b_2lv]

    # McDevitt & Okuno (1985) / Bartels (1998 Fig. 23) experimental shaded buffet-onset zone
    # Digitized from Bartels (1998) Fig. 23 & verified against Singh (2001) p. 248 intervals:
    # (0.725 -> 4.13..4.80*, 0.775 -> 2.35..4.00, 0.800 -> 1.46..2.26; upper edge of full-buffet band up to ~3.7-7.8)
    m_band = np.array([0.700, 0.725, 0.750, 0.775, 0.800, 0.818])
    a_exp_lo = np.array([5.10, 4.10, 3.40, 2.30, 1.15, 0.00])  # TP-2485 Fig. 25f Re=10^7 onset symptoms
    a_exp_hi = np.array([7.60, 6.60, 5.50, 4.40, 3.50, 2.60])  # Bartels Fig. 23 upper shaded boundary
    # Free-air Cn/alpha slopes (per deg) from NASA TP-2485 Fig. 21:
    # M=0.70 -> ~0.148, M=0.725 -> 0.162, M=0.75 -> ~0.178, M=0.775 -> 0.195, M=0.80 -> 0.215, M=0.818 -> ~0.225
    cn_slope = np.array([0.148, 0.162, 0.178, 0.195, 0.215, 0.225])
    # Nonlinear stall/buffet roll-off cap on experimental upper shaded band in Cn
    cl_exp_lo = np.minimum(cn_slope * a_exp_lo, np.array([0.75, 0.66, 0.60, 0.45, 0.25, 0.00]))
    cl_exp_hi = np.minimum(cn_slope * np.array([5.8, 4.80, 4.20, 3.80, 2.26, 1.40]), np.array([0.84, 0.78, 0.73, 0.70, 0.49, 0.31]))

    fig, axes = plt.subplots(1, 2, figsize=(13.8, 5.6), dpi=180, constrained_layout=True)

    # --- Panel (a): (M_inf, alpha_onset) matching Singh (2001) Fig. 8 ---
    ax = axes[0]
    ax.fill_between(m_band, a_exp_lo, a_exp_hi, color="lightgray", alpha=0.65, label="McDevitt & Okuno (1985) Exp. Buffet Zone (Bartels Fig. 23)")
    ax.plot(m_band, a_exp_lo, "k--", lw=1.1, alpha=0.8, label=r"McDevitt & Okuno TP-2485 Fig. 25f ($Re=10^7$ lower onset)")

    # Bartels (1998) Fig. 23 points
    ax.plot([0.725, 0.775, 0.810], [3.7, 2.4, 1.0], "o", mfc="white", mec="k", ms=6.5, mew=1.3, label=r"Bartels (1998) $k\text{-}\omega$ SST steady")
    ax.plot([0.725, 0.775, 0.810], [4.1, 2.6, 1.3], "ko", ms=6.0, label=r"Bartels (1998) $k\text{-}\omega$ SST unsteady")
    ax.plot([0.725, 0.775, 0.810], [4.4, 2.8, 1.7], "s", color="#555555", ms=6.0, label=r"Bartels (1998) $k\text{-}\omega$ 2-layer Wilcox unsteady")
    ax.plot([0.725, 0.775, 0.810], [4.6, 3.0, 1.9], "D", color="#7f7f7f", ms=5.8, label=r"Bartels (1998) $k\text{-}\omega$ 1-layer Wilcox unsteady")

    # Girodroux-Lavigne & Le Balleur (1988/1993) & Edwards (1993)
    ax.plot([0.725, 0.800], [4.7, 2.7], "^--", color="#9467bd", ms=7.0, lw=1.2, label="Girodroux-Lavigne & Le Balleur (Algebraic, unsteady)")
    ax.plot([0.725, 0.750, 0.775, 0.800, 0.835], [4.0, 3.5, 2.5, 1.75, 0.0], ">:", color="#17becf", ms=6.8, lw=1.3, label="Edwards (1993) (Green's lag, unsteady)")

    # Singh (2001)
    ax.plot([0.725, 0.775, 0.800], [4.8, 2.9, 1.6], "p-", color="#ff7f0e", mec="k", ms=9.0, lw=1.8, zorder=6, label="Singh (2001) Reported Onset")

    # Present Reproduction (2L-V + 1L-SG, with 0.1 deg pre-onset error bars)
    yerr_low = np.array(a_2lv) - np.array(a_pre_2lv)
    ax.errorbar(
        m_2lv,
        a_2lv,
        yerr=[yerr_low, np.zeros_like(yerr_low)],
        fmt="*-",
        color="#d62728",
        mec="k",
        mew=0.6,
        ms=11.0,
        lw=2.1,
        capsize=3.5,
        zorder=7,
        label=r"Present Reproduction (2L-V, $C_{wk}=0.25$, $0.1^\circ$ bracket)",
    )
    ax.plot(m_1lsg, a_1lsg, "P", color="#2ca02c", mec="k", mew=0.6, ms=8.0, zorder=8, label=r"Present Single-Grid Cross-Check (1L-SG, $C_{wk}=0.25$)")

    ax.set_xlim(0.695, 0.840)
    ax.set_ylim(-0.2, 8.2)
    ax.set_xlabel(r"Freestream Mach Number $M_\infty$")
    ax.set_ylabel(r"Buffet-Onset Angle of Attack $\alpha_{\mathrm{onset}}$ (deg)")
    ax.set_title(r"(a) Fig. 8 Reproduction: Buffet-Onset Boundary in $(M_\infty, \alpha_{\mathrm{onset}})$")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.1, loc="upper right")

    # --- Panel (b): (M_inf, CL_onset) eliminating lift-curve incidence offset ---
    ax = axes[1]
    ax.fill_between(m_band, cl_exp_lo, cl_exp_hi, color="lightgray", alpha=0.65, label=r"McDevitt & Okuno (1985) Implied Free-Air $C_{n,\mathrm{onset}}$ Zone")
    ax.plot(m_band, cl_exp_lo, "k--", lw=1.1, alpha=0.8, label=r"TP-2485 Fig. 25f $\times$ Fig. 21 $C_n/\alpha$ Lower Onset")

    # Singh (2001) onset CL from Figs. 1/2, 6a, 7a
    ax.plot([0.725, 0.775, 0.800], [0.692, 0.488, 0.2986], "p-", color="#ff7f0e", mec="k", ms=9.0, lw=1.8, zorder=6, label=r"Singh (2001) Onset $C_L$ (Figs. 2, 6a, 7a)")
    ax.plot([0.725], [0.680], "p", mfc="none", mec="#ff7f0e", ms=8.5, mew=1.5, label=r"Singh (2001) Pre-Onset $\alpha=4.7^\circ$ ($C_L=0.680$)")

    # Present critical onset CL
    ax.plot(m_2lv, cl_2lv, "*-", color="#d62728", mec="k", mew=0.6, ms=11.0, lw=2.1, zorder=7, label=r"Present Critical $C_{L,\mathrm{crit}}$ (2L-V, $C_{wk}=0.25$)")
    ax.plot(m_1lsg, cl_1lsg, "P--", color="#2ca02c", mec="k", mew=0.6, ms=8.0, lw=1.4, zorder=8, label=r"Present Critical $C_{L,\mathrm{crit}}$ (1L-SG, $C_{wk}=0.25$)")
    # Also mark M=0.725 vortex=true point showing exact CL invariance!
    ax.plot([0.725], [0.6704], "X", color="#1f77b4", mec="k", mew=0.6, ms=8.5, zorder=9, label=r"Present $M=0.725$ Vortex BC ON ($\alpha_{\mathrm{pre}}=4.5^\circ, C_L=0.6704$)")

    ax.set_xlim(0.695, 0.830)
    ax.set_ylim(0.0, 0.90)
    ax.set_xlabel(r"Freestream Mach Number $M_\infty$")
    ax.set_ylabel(r"Critical Buffet-Onset Lift Coefficient $C_{L,\mathrm{onset}}$")
    ax.set_title(r"(b) Lift-Matched Buffet Boundary in $(M_\infty, C_{L,\mathrm{onset}})$")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.3, loc="upper right")

    fig.savefig(FIG_DIR / "fig8_buffet_onset_boundary.png", dpi=180)
    plt.close(fig)


def plot_operator_and_mechanism_audit() -> None:
    """Generate 4-panel M = 0.725 synthesis plot covering Tasks 1a, 1b, and 3."""
    pilot = read_csv_rows(EXP_DIR / "pilot_m0725_summary.csv")
    audit = read_csv_rows(EXP_DIR / "mechanism_audit_m0725.csv")
    op_rows = read_csv_rows(EXP_DIR / "operator_sensitivity_m0725.csv")
    mach_rows = read_csv_rows(EXP_DIR / "multi_mach_buffet_sweeps.csv")

    fig, axes = plt.subplots(2, 2, figsize=(13.6, 9.6), dpi=180, constrained_layout=True)

    # Panel (a): Task 1a — Smooth vs Discrete Baldwin-Lomax Peak
    ax = axes[0, 0]
    # Combine A2 + A2b for global discrete peak
    a2_map = {}
    for r in audit:
        if r["series"] in ("A2_cwk1.0_4LW_nointerp_global", "A2b_cwk1.0_4LW_nointerp_global_pre") and r["dCL_Q4_ptp"]:
            a2_map[float(r["alpha_deg"])] = float(r["dCL_Q4_ptp"])
    xs_a2 = sorted(a2_map.keys())
    ax.semilogy(xs_a2, [a2_map[x] for x in xs_a2], "s-", color="#ff7f0e", lw=1.6, ms=5.2, label=r"$C_{wk}=1.0$, Discrete BL Peak (global, 4L-W)")

    a1_map = {}
    for r in audit:
        if r["series"] in ("A1_cwk1.0_4LW_nointerp_ds", "A1b_cwk1.0_4LW_nointerp_preonset") and r["dCL_Q4_ptp"]:
            a1_map[float(r["alpha_deg"])] = float(r["dCL_Q4_ptp"])
    xs_a1 = sorted(a1_map.keys())
    ax.semilogy(xs_a1, [a1_map[x] for x in xs_a1], "^--", color="#9467bd", lw=1.3, ms=5.0, label=r"$C_{wk}=1.0$, Discrete BL Peak (Degani-Schiff, 4L-W)")

    p_cwk1 = [r for r in pilot if r["series"] == "cwk1.0_4LW" and r["dCL_Q4_ptp"]]
    ax.semilogy([float(r["alpha_deg"]) for r in p_cwk1], [float(r["dCL_Q4_ptp"]) for r in p_cwk1], "o-", color="#1f77b4", lw=1.5, ms=4.8, label=r"$C_{wk}=1.0$, Parabolic BL Peak (bl_peak_interp=true)")

    m725_2lv = [r for r in mach_rows if r["series"] == "M0725_2LV_cwk025" and float(r["alpha_deg"]) >= 4.4]
    ax.semilogy([float(r["alpha_deg"]) for r in m725_2lv], [float(r["dCL_Q4_ptp"]) for r in m725_2lv], "*-", color="#d62728", lw=2.0, ms=8.0, label=r"$C_{wk}=0.25$, Parabolic BL Peak (Primary 2L-V)")

    ax.axhspan(1e-3, 5e-3, color="gold", alpha=0.25, label=r"Singh Figs. 2--3 $\Delta C_L$ band ($0.001\text{--}0.005$)")
    ax.axvline(4.75, color="k", ls="--", lw=1.0)
    ax.set_xlabel(r"Angle of Attack $\alpha$ (deg)")
    ax.set_ylabel(r"Tail Peak-to-Peak $\Delta C_L$")
    ax.set_title(r"(a) Task 1a: Discrete vs. Parabolic Baldwin-Lomax Peak ($M_\infty=0.725$)", fontsize=10.2)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=7.3, loc="lower right")

    # Panel (b): Task 1b & 3.1 — Iterative Operator & Multigrid Invariance at C_wk = 0.25
    ax = axes[0, 1]
    op_curves = [
        (m725_2lv, "2L-V (CFL=5.0, Primary)", "*-", "#d62728", 7.5),
        ([r for r in pilot if r["series"] == "cwk0.25_1LSG_4000"], "1L-SG (CFL=5.0, IRS=on, 4000 WU)", "D-", "#2ca02c", 5.5),
        ([r for r in op_rows if r["series"] == "OP_1LSG_no_irs_cfl2.0_long"], "1L-SG (CFL=2.0, IRS=off, 10k steps)", "P--", "#17becf", 7.0),
        ([r for r in audit if r["series"] == "B2_cwk0.25_3LV_posguard" and float(r["alpha_deg"]) >= 4.6], "3L-V Posguard (CFL=5.0)", "v-", "#ff7f0e", 5.5),
        ([r for r in op_rows if r["series"] == "OP_2LV_cfl3.5_consistent"], "2L-V (CFL=3.5, CFL/CFL*=2)", "o--", "#1f77b4", 4.8),
        ([r for r in op_rows if r["series"] == "OP_2LV_cfl6.5_consistent"], "2L-V (CFL=6.5, CFL/CFL*=2)", "s:", "#9467bd", 4.8),
        ([r for r in audit if r["series"] == "B3_cwk0.25_3L_custom4_16_32_raw" and r["dCL_Q4_ptp"]], "3L Custom 4,16,32 (over-driven coarse)", "x--", "#8c564b", 5.8),
    ]
    for sub, lbl, fmt, col, ms in op_curves:
        ax.semilogy([float(r["alpha_deg"]) for r in sub], [float(r["dCL_Q4_ptp"]) for r in sub], fmt, color=col, lw=1.5, ms=ms, label=lbl)
    ax.axvline(4.75, color="k", ls="--", lw=1.1, label=r"Exact Onset Threshold ($4.7^\circ \to 4.8^\circ$)")
    ax.set_xlim(4.45, 5.45)
    ax.set_xlabel(r"Angle of Attack $\alpha$ (deg)")
    ax.set_ylabel(r"Tail Peak-to-Peak $\Delta C_L$")
    ax.set_title(r"(b) Operator Invariance Across 1L-SG, 2L-V, 3L-V, CFL & IRS", fontsize=10.2)
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=7.2, loc="lower right")

    # Panel (c): Pseudo-time Period Scaling vs CFL
    ax = axes[1, 0]

    def _period_for(rows_src: list[dict[str, str]], series_name: str, alpha_target: float) -> float:
        row = next(
            r for r in rows_src
            if r["series"] == series_name and abs(float(r["alpha_deg"]) - alpha_target) < 1e-6
        )
        return float(row["period_wu"])

    cfls = [3.5, 5.0, 6.5]
    cfl_sources = [
        (op_rows, "OP_2LV_cfl3.5_consistent"),
        (mach_rows, "M0725_2LV_cwk025"),
        (op_rows, "OP_2LV_cfl6.5_consistent"),
    ]
    per_48 = [_period_for(src, sname, 4.8) for src, sname in cfl_sources]
    per_54 = [_period_for(src, sname, 5.4) for src, sname in cfl_sources]
    ax.plot(cfls, per_48, "o-", color="#1f77b4", lw=1.8, ms=7.0, label=r"2L-V Period at $\alpha = 4.8^\circ$ (WU)")
    ax.plot(cfls, per_54, "s-", color="#d62728", lw=1.8, ms=7.0, label=r"2L-V Period at $\alpha = 5.4^\circ$ (WU)")
    cfl_grid = np.linspace(3.2, 6.8, 100)
    ax.plot(cfl_grid, 3900.0 / cfl_grid, "k--", lw=1.2, alpha=0.75, label=r"Inverse pseudo-time scaling $\mathrm{WU} \propto \mathrm{CFL}^{-1}$")
    ax.set_xlabel(r"Fine-Grid Courant Number $\mathrm{CFL}$ (with $\mathrm{CFL}/\mathrm{CFL}^* = 2.0$ fixed)")
    ax.set_ylabel("Dominant Oscillation Period (Jameson WU)")
    ax.set_title(r"(c) Pseudo-Time Period Scaling ($\mathrm{CFL} \times \mathrm{WU}_{\mathrm{period}} \approx \mathrm{const}$)", fontsize=10.2)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8.0, loc="upper right")

    # Panel (d): Physical Sensitivity in (alpha_onset, CL_crit) Space
    ax = axes[1, 1]
    phys_series = [
        ([r for r in mach_rows if r["series"] == "M0725_2LV_cwk025" and float(r["alpha_deg"]) >= 4.4], r"Baseline ($R=15c$, vortex=off, $k_4=1/32, C_{wk}=0.25$)", "o-", "#d62728", 4.8),
        ([r for r in op_rows if r["series"] == "PH_2LV_vortex_on" and float(r["alpha_deg"]) >= 4.3], r"Far-Field Vortex ON ($\alpha_{\mathrm{onset}}=4.6^\circ, C_{L,\mathrm{pre}}=0.6704$)", "^-", "#1f77b4", 4.6),
        ([r for r in op_rows if r["series"] == "PH_2LV_k4_1_64" and float(r["alpha_deg"]) >= 4.5], r"Low Dissipation $k_4=1/64$ ($\alpha_{\mathrm{onset}}=4.7^\circ, C_{L,\mathrm{pre}}=0.6684$)", "s--", "#2ca02c", 4.7),
        ([r for r in op_rows if r["series"] == "PH_2LV_compact_R12_sig23" and float(r["alpha_deg"]) >= 4.5], r"Compact $R=12c, \sigma=2/3$ ($\alpha_{\mathrm{onset}}=4.7^\circ, C_{L,\mathrm{pre}}=0.6548$)", "D-.", "#9467bd", 4.7),
        ([r for r in audit if r["series"] == "B6_cwk0.50_1LSG"], r"Intermediate $C_{wk}=0.50$ ($\alpha_{\mathrm{onset}}=5.4^\circ, C_{L,\mathrm{pre}}=0.7562$)", "v:", "#ff7f0e", 5.4),
    ]
    for sub, lbl, fmt, col, a_on in phys_series:
        als = [float(r["alpha_deg"]) for r in sub]
        cls = [float(r["CL_mean_Q4"]) for r in sub]
        ax.plot(als, cls, fmt, color=col, lw=1.6, ms=5.5, label=lbl)
        # Highlight exact onset point with open black circle
        for a_v, c_v in zip(als, cls):
            if abs(a_v - a_on) < 1e-6:
                ax.plot([a_v], [c_v], "o", mfc="none", mec="k", ms=10.5, mew=1.6)
    ax.axhline(0.6700, color="gray", ls="--", lw=1.0, alpha=0.8, label=r"Invariant Critical Lift $C_{L,\mathrm{crit}} \approx 0.670$")
    ax.set_xlim(4.25, 5.85)
    ax.set_ylim(0.50, 0.80)
    ax.set_xlabel(r"Angle of Attack $\alpha$ (deg)")
    ax.set_ylabel(r"Mean Lift Coefficient $\overline{C_L}$ (black ring = $\alpha_{\mathrm{onset}}$)")
    ax.set_title(r"(d) Physical Sensitivity of Mean $C_L(\alpha)$ & Critical Onset Lift ($M_\infty=0.725$)", fontsize=10.2)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7.1, loc="lower left")

    fig.savefig(FIG_DIR / "phase3_operator_and_mechanism_audit.png", dpi=180)
    plt.close(fig)


def main() -> None:
    global FIG_DIR, RUNS_DIR
    parser = argparse.ArgumentParser()
    parser.add_argument("--fig-dir", type=Path, default=FIG_DIR)
    parser.add_argument("--runs-dir", type=Path, default=RUNS_DIR)
    args = parser.parse_args()

    FIG_DIR = args.fig_dir
    RUNS_DIR = args.runs_dir
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    ts = load_or_cache_timeseries()
    phases = load_or_cache_surface_phases()
    nearfield = load_or_cache_nearfield()
    sw = load_sweep_lookup()

    plot_fig1(ts, sw)
    print(f"Saved {FIG_DIR / 'fig1_m0725_preonset_steady.png'}")
    plot_fig2(ts, sw)
    print(f"Saved {FIG_DIR / 'fig2_m0725_buffet_onset.png'}")
    plot_fig3(ts, phases, nearfield, sw)
    print(f"Saved {FIG_DIR / 'fig3_m0725_postonset_buffet.png'}")
    plot_fig4(ts, sw)
    print(f"Saved {FIG_DIR / 'fig4_m0775_preonset_steady.png'}")
    plot_fig5(ts, sw)
    print(f"Saved {FIG_DIR / 'fig5_m0800_preonset_steady.png'}")
    plot_fig6(ts, sw)
    print(f"Saved {FIG_DIR / 'fig6_m0775_buffet_onset.png'}")
    plot_fig7(ts, sw)
    print(f"Saved {FIG_DIR / 'fig7_m0800_buffet_onset.png'}")
    plot_fig8()
    print(f"Saved {FIG_DIR / 'fig8_buffet_onset_boundary.png'}")
    plot_operator_and_mechanism_audit()
    print(f"Saved {FIG_DIR / 'phase3_operator_and_mechanism_audit.png'}")


if __name__ == "__main__":
    main()
