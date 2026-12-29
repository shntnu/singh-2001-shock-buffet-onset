"""Phase 2 verification tests: literature cross-checks, Singh steady targets, and OFAT MG invariance."""

from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
EXP_DIR = REPO_ROOT / "experiments" / "phase2_steady"
sys.path.insert(0, str(EXP_DIR))

from reference_data import MCDEVITT_OKUNO_DATASETS, LOWER_X, UPPER_X, isentropic_p_over_pt


def _read_csv(path: Path) -> list[dict[str, str]]:
    assert path.exists(), f"Missing Phase 2 summary CSV: {path}"
    with open(path) as f:
        rows = list(csv.DictReader(f))
    assert len(rows) > 0, f"Empty CSV: {path}"
    return rows


def test_mcdevitt_okuno_tp2485_isentropic_consistency() -> None:
    """Every single one of the 160 digitized NASA TP-2485 taps must satisfy isentropic P/PT consistency."""
    count = 0
    for key, ds in MCDEVITT_OKUNO_DATASETS.items():
        m_inf = ds["mach"]
        for xs, pairs in [(UPPER_X, ds["upper"]), (LOWER_X, ds["lower"])]:
            assert len(xs) == len(pairs)
            for x, (cp, ppt_tab) in zip(xs, pairs):
                ppt_calc = isentropic_p_over_pt(m_inf, cp)
                assert abs(ppt_calc - ppt_tab) <= 0.0025, f"{key} x={x}: {ppt_calc:.4f} vs {ppt_tab}"
                count += 1
    assert count == 160


def test_martinelli_jameson_1988_cross_check() -> None:
    """Verify M&J (1988) NACA 0012 M=0.70 Re=9e6 cross-check accuracy."""
    rows = _read_csv(EXP_DIR / "martinelli_jameson_1988.csv")
    mj_cwk1 = [r for r in rows if r["variant"] == "mj88_321x65_R20_y4e-6_sig0.67_Cwk1.0"]
    assert len(mj_cwk1) == 4

    for r in mj_cwk1:
        alpha = float(r["alpha_deg"])
        err_fig74 = abs(float(r["CL_err_fig74_pct"]))
        if alpha >= 3.0:
            assert err_fig74 <= 2.0, f"alpha={alpha}: CL error vs M&J Fig. 7.4 central = {err_fig74:.3f}%"
        if r["CL_err_coakley_pct"] != "":
            assert abs(float(r["CL_err_coakley_pct"])) <= 2.0


def test_singh_steady_probes_and_shock_positions() -> None:
    """Verify Singh (2001) steady local pressure probes (<= 2%) and shock location constraints."""
    rows = _read_csv(EXP_DIR / "singh_steady_targets.csv")

    s4 = next(r for r in rows if r["case_id"] == "S4" and r["variant"] == "baseline_cold_cwk0.25")
    assert float(s4["log10_res_rho"]) <= -5.0
    assert abs(float(s4["p_star_err_pct"])) <= 2.0
    assert float(s4["xs_sonic"]) > 0.524

    s5 = next(r for r in rows if r["case_id"] == "S5" and r["variant"] == "baseline_cold_cwk0.25")
    assert float(s5["log10_res_rho"]) <= -4.95
    assert abs(float(s5["p_star_err_pct"])) <= 2.0
    assert float(s5["xs_sonic"]) < 0.748

    # Swanson-Radespiel C_wk=1.0 stabilizes high-alpha S2 (4.5 deg) and marginal S3 (4.7 deg)
    for cid in ("S1", "S2", "S3", "S4", "S5"):
        r1 = next(r for r in rows if r["case_id"] == cid and r["variant"] == "cold_cwk1.0")
        assert float(r1["dCL_tail_ptp"]) < 1e-4, f"{cid} C_wk=1.0 unsteady tail dCL={r1['dCL_tail_ptp']}"


def test_ofat_matrix_completeness_and_multigrid_invariance() -> None:
    """Verify all 6 OFAT groups across S1, S4, S5 and steady multigrid invariance."""
    rows = _read_csv(EXP_DIR / "ofat_sensitivity_matrix.csv")
    assert len(rows) == 99  # 33 variants x 3 anchors (S1, S4, S5)

    for r in rows:
        cl = float(r["CL"])
        cd = float(r["CD"])
        xs = float(r["xs_sonic"])
        assert math.isfinite(cl) and 0.1 < cl < 0.9
        assert math.isfinite(cd) and 0.005 < cd < 0.1
        assert math.isfinite(xs) and 0.2 < xs < 0.8

    # Group 6: Multigrid cycle & single-grid steady-state invariance (|dCL| < 3e-4, < 0.05%)
    for cid in ("S1", "S4", "S5"):
        mg_rows = [r for r in rows if r["case_id"] == cid and r["group"] == "6_Multigrid_Invariance"]
        assert len(mg_rows) == 5
        for r in mg_rows:
            dcl = abs(float(r["dCL_vs_base"]))
            assert dcl < 3e-4, f"{cid} {r['variant_id']} MG invariance violated: |dCL|={dcl:.3e}"
