#!/usr/bin/env python3
"""Figure for the independent audit of the M = 0.725 Hopf tracking (session CLAUDE-39175c0a).

Reads only tracked summaries written by `experiments/hopf_extension/run_audit_m0725_branches.py`:
  audit_m0725_inner_convergence.csv, audit_m0725_branch_tracking.csv,
  audit_m0725_urans_timeseries.csv, audit_m0725_urans_fit.json

Output: hopf_fig9_audit_convergence_and_branches.png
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
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
HOPF_DIR = REPO_ROOT / "experiments" / "hopf_extension"

BRANCH_COLOR = {"A": "#1f77b4", "B": "#ff7f0e", "C": "#d62728"}
BRANCH_LABEL = {"A": "A (highest lift)", "B": "B (intermediate)", "C": "C (lowest lift)"}


def _rows(name: str) -> list[dict[str, str]]:
    p = HOPF_DIR / name
    return list(csv.DictReader(p.open())) if p.exists() else []


def generate_audit_figure(fig_dir: Path) -> Path:
    fig_dir.mkdir(parents=True, exist_ok=True)
    conv = _rows("audit_m0725_inner_convergence.csv")
    track = _rows("audit_m0725_branch_tracking.csv")
    ts = _rows("audit_m0725_urans_timeseries.csv")
    fit_p = HOPF_DIR / "audit_m0725_urans_fit.json"
    fits = json.loads(fit_p.read_text()) if fit_p.exists() else {}

    fig, axs = plt.subplots(2, 2, figsize=(13.6, 9.6), dpi=200)
    (ax_a, ax_b), (ax_c, ax_d) = axs

    # (a) propagator eigenvalue vs inner-iteration effort at alpha = 4.80 (dt* = 0.14, K = 6 only)
    base = [r for r in conv if r["dt_star"] == "0.14" and r["prop_omega"]]
    for lev, mk, col in ((2, "o", "#7f7f7f"), (4, "s", "#2ca02c")):
        rr = sorted([r for r in base if int(r["inner_mg_levels"]) == lev], key=lambda r: int(r["inner_cycles"]))
        # one point per inner-cycle count: keep the largest Krylov space
        seen: dict[int, dict[str, str]] = {}
        for r in rr:
            k = int(r["inner_cycles"])
            if k not in seen or int(r["krylov_dim"]) > int(seen[k]["krylov_dim"]):
                seen[k] = r
        xs = sorted(seen)
        if not xs:
            continue
        lab = f"{lev}-level {'V' if lev == 2 else 'W'} inner cycles"
        ax_a.plot(xs, [float(seen[k]["prop_omega"]) for k in xs], "-" + mk, color=col, lw=1.8, ms=6, label=f"$\\omega$, {lab}")
        ax_a.plot(xs, [float(seen[k]["prop_sigma"]) for k in xs], "--" + mk, color=col, lw=1.4, ms=5, mfc="white",
                  label=f"$\\sigma$, {lab}")
    ax_a.set_xscale("log")
    ax_a.set_xticks([10, 30, 80, 160])
    ax_a.set_xticklabels(["10\n(Stage 2 setting)", "30", "80", "160"])
    ax_a.set_xlabel("Inner multigrid cycles per physical step")
    ax_a.set_ylabel("Leading propagator eigenvalue ($U_\\infty/c$)")
    ax_a.set_title("(a) $\\alpha=4.80^\\circ$: eigenvalue depends on inner-iteration count")
    ax_a.grid(True, alpha=0.3)
    ax_a.legend(fontsize=7.8, loc="center right")

    # (b) coexisting steady states C_L(alpha)
    for br in ("A", "B", "C"):
        rr = [r for r in track if r["branch"] == br]
        conv_r = [r for r in rr if r["base_converged"] == "1"]
        unc_r = [r for r in rr if r["base_converged"] != "1"]
        if conv_r:
            ax_b.plot([float(r["alpha_deg"]) for r in conv_r], [float(r["base_CL"]) for r in conv_r], "o",
                      color=BRANCH_COLOR[br], ms=6.5, label=f"Branch {BRANCH_LABEL[br]}")
        if unc_r:
            ax_b.plot([float(r["alpha_deg"]) for r in unc_r], [float(r["base_CL"]) for r in unc_r], "x",
                      color=BRANCH_COLOR[br], ms=7, mew=1.6)
    ax_b.plot([], [], "x", color="black", ms=7, mew=1.6, label="$\\|F\\|_{L^2} > 10^{-5}$ (not an equilibrium)")
    ax_b.set_xlabel("Angle of attack $\\alpha$ (deg)")
    ax_b.set_ylabel("Steady base-flow $C_L$")
    ax_b.set_title("(b) Coexisting steady states near onset ($M_\\infty=0.725$, $321\\times 65$)")
    ax_b.grid(True, alpha=0.3)
    ax_b.legend(fontsize=8, loc="lower left")

    # (c) growth rate on each branch (only residual-gated, resolved modes)
    ax_c.axhline(0.0, color="black", lw=0.9)
    ax_c2 = ax_c.twinx()
    for br in ("A", "B", "C"):
        rr = sorted([r for r in track if r["branch"] == br and r["resolved"] == "1" and r["base_converged"] == "1"],
                    key=lambda r: float(r["alpha_deg"]))
        if not rr:
            continue
        al = [float(r["alpha_deg"]) for r in rr]
        ax_c.plot(al, [float(r["osc_sigma"]) for r in rr], "-o", color=BRANCH_COLOR[br], lw=1.8, ms=6,
                  label=f"$\\sigma$, branch {br}")
        ax_c2.plot(al, [float(r["osc_omega"]) for r in rr], ":s", color=BRANCH_COLOR[br], lw=1.2, ms=4.5, mfc="white")
    ax_c2.plot([], [], ":s", color="black", lw=1.2, ms=4.5, mfc="white", label="$\\omega$ (right axis)")
    ax_c.set_xlabel("Angle of attack $\\alpha$ (deg)")
    ax_c.set_ylabel("Growth rate $\\sigma$ ($U_\\infty/c$)")
    ax_c2.set_ylabel("Frequency $\\omega = 2\\pi f c/U_\\infty$")
    ax_c.set_title("(c) Leading oscillatory mode per branch (converged inner iteration)")
    ax_c.grid(True, alpha=0.3)
    h1, l1 = ax_c.get_legend_handles_labels()
    h2, l2 = ax_c2.get_legend_handles_labels()
    ax_c.legend(h1 + h2, l1 + l2, fontsize=8, loc="lower right")

    # (d) time-accurate run from the equilibrium at 4.80
    name = "eq480"
    rr = [r for r in ts if r["case"] == name]
    if rr:
        t = np.array([float(r["t_star"]) for r in rr])
        cl = np.array([float(r["CL"]) for r in rr])
        dev = np.abs(cl - cl[0])
        ax_d.semilogy(t, np.maximum(dev, 1e-12), color="#444444", lw=1.1, label="$|C_L(t)-C_L(0)|$, BDF2, 40 W-cycles/step")
        f = fits.get(name, {})
        if f and not math.isnan(f.get("fit_sigma", math.nan)):
            t0, t1 = f["fit_t0"], f["fit_t1"]
            m = (t >= t0) & (t <= t1)
            if m.any():
                ref = np.max(dev[m])
                ax_d.semilogy(t[m], ref * np.exp(f["fit_sigma"] * (t[m] - t1)), "--", color="#d62728", lw=2.0,
                              label=f"fit: $\\sigma={f['fit_sigma']:+.3f}$, $\\omega={f['fit_omega']:.3f}$")
            ax_d.axvspan(t0, t1, color="#fde0dd", alpha=0.5)
    ax_d.set_xlabel("Physical time $t^* = t U_\\infty / c$")
    ax_d.set_ylabel("$|C_L - C_L(0)|$")
    ax_d.set_title("(d) Growth from the unstable equilibrium at $\\alpha=4.80^\\circ$ (no $\\alpha$ step)")
    ax_d.grid(True, alpha=0.3, which="both")
    ax_d.legend(fontsize=8, loc="lower right")

    fig.tight_layout()
    out = fig_dir / "hopf_fig9_audit_convergence_and_branches.png"
    fig.savefig(out)
    plt.close(fig)
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fig-dir", default=str(REPO_ROOT / "figures" / "extension-hopf"))
    args = ap.parse_args()
    print(generate_audit_figure(Path(args.fig_dir)))


if __name__ == "__main__":
    main()
