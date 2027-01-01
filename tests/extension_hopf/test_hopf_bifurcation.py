"""Verification & regression suite for GitHub Issue #2 (Hopf-bifurcation research extension at M_inf = 0.725).

Covers:
  1. Canonical analytical Hopf + SFD + non-D-stable counterexample gate (`--mode canonical_test`).
  2. Gate G1 central-difference epsilon-invariance (`--smooth_c1 true`) & C^0/C^1 steady base-flow consistency.
  3. Stage 2 NACA 0012 (M=0.725, Re_c=10^7, 321x65) per-branch tracking, frozen-mu_t real mode, and 2D eigenmode.
  4. Stage 2 2x-refined 641x129 (327,680-DOF) 5L-W x 30/45 inner-convergence & multiplicity check.
  5. M=0.725 smoothing-width (`--smooth_c1_width` in {1,2,4,8}), 641x129 shock spacing, and frozen real-mode study.
  6. Stage 2 two-regime comparison on archived NAL `c7.inp` (physical J vs discrete DM) & equilibrium-seeded URANS.
  7. Stage 2.5 Lean 4 formal companion (`formal/`): zero `sorry`/`admit`/`axiom`, certificate sync, and `lake build`.
  8. Parametric 7-airfoil C-grid positivity, wake-cut exactness, NACA 0012 backward compatibility, and offline figure regeneration.
"""

from __future__ import annotations

import csv
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
BUILD_SOLVER = REPO_ROOT / "build" / "singh_ns"
HOPF_DIR = REPO_ROOT / "experiments" / "hopf_extension"
FORMAL_DIR = REPO_ROOT / "formal"

sys.path.insert(0, str(REPO_ROOT / "grids"))
sys.path.insert(0, str(REPO_ROOT / "figures" / "extension-hopf"))

from generate_cgrid import generate_cgrid, write_binary_grid
from plot_hopf_extension import generate_all_hopf_figures


def _read_csv(path: Path) -> list[dict[str, str]]:
    assert path.exists(), f"Missing expected CSV artifact: {path}"
    with path.open() as f:
        return list(csv.DictReader(f))


def test_canonical_hopf_and_non_d_stable_gate(tmp_path: Path) -> None:
    """Gate G1a: Analytical Hopf normal-form + SFD equilibrium + 2x2 non-D-stable counterexample."""
    assert BUILD_SOLVER.exists(), f"Solver binary missing at {BUILD_SOLVER}"
    out_dir = tmp_path / "canonical"
    res = subprocess.run(
        [str(BUILD_SOLVER), "--mode", "canonical_test", "--out_dir", str(out_dir)],
        capture_output=True,
        text=True,
        check=True,
    )
    assert res.returncode == 0
    live = json.loads((out_dir / "canonical_verification.json").read_text())
    tracked = json.loads((HOPF_DIR / "canonical_verification.json").read_text())

    for data in (live, tracked):
        assert data["sfd_unstable_equilibrium_res_l2"] < 1.0e-14
        assert data["hopf_eigenvalue_err"] < 1.0e-9
        assert data["stuart_landau_limit_cycle_r_err"] < 1.0e-6
        assert data["non_d_stable_physical_max_re"] == pytest.approx(-0.5, abs=1e-12)
        assert data["non_d_stable_rk5_abs_mu"] > 1.03


def test_gate_g1_epsilon_invariance_and_c1_baseflow_consistency() -> None:
    """Gate G1b: Matrix-free Jv differentiability plateau (< 1e-5) & C^0 vs C^1 steady CL consistency."""
    for fname in ("epsilon_invariance_m0725_a470.csv", "epsilon_invariance_m0725_a480.csv"):
        rows = _read_csv(HOPF_DIR / fname)
        c1_window = [
            float(r["rel_diff_vs_ref1e6"])
            for r in rows
            if r["smooth_c1"].lower() in ("1", "true")
            and r["lin_bl_mode"] == "full"
            and r["direction"] == "global_smooth"
            and r["fd_type"] == "central"
            and 1.0e-8 <= float(r["eps"]) <= 1.0e-5
        ]
        assert len(c1_window) >= 5
        assert max(c1_window) < 1.0e-5, f"{fname}: max C^1 Jv deviation {max(c1_window):.3e} >= 1e-5"

    audit = _read_csv(HOPF_DIR / "smooth_c1_baseflow_audit.csv")
    pre_onset = [r for r in audit if float(r["alpha_deg"]) <= 4.71]
    assert len(pre_onset) >= 3
    for r in pre_onset:
        cl0 = float(r["CL_c0"])
        cl1 = float(r["CL_c1"])
        rel_err = abs(cl1 - cl0) / max(abs(cl0), 1e-12)
        assert rel_err < 0.006, f"alpha={r['alpha_deg']}: C^0 vs C^1 pre-onset CL rel diff {rel_err:.4%} >= 0.6%"


def test_stage2_naca0012_m0725_hopf_crossing_and_frozen_bl() -> None:
    """Stage 2 Gate 1 (CONVERGED_INNER): per-branch M=0.725 tracking, frozen-mu_t real mode, 2D eigenmode."""
    import math

    cert = json.loads((HOPF_DIR / "naca0012_m0725_certificates.json").read_text())
    hc = cert["hopf_crossing"]
    assert hc["found"] == 1.0
    assert hc["branch"] == "B"
    assert hc["same_branch_verified"] == 1
    assert hc["bracket_low_deg"] == pytest.approx(4.66)
    assert hc["bracket_high_deg"] == pytest.approx(4.68)
    assert 4.66 < hc["alpha_c_deg"] < 4.68
    assert 0.65 <= hc["CL_c"] <= 0.67
    assert 0.65 <= hc["omega_c"] <= 0.72

    rows = _read_csv(HOPF_DIR / "naca0012_m0725_hopf_curve.csv")
    full_rows = [r for r in rows if r["lin_bl_mode"] == "full"]
    froz_rows = [r for r in rows if r["lin_bl_mode"] == "frozen"]
    assert {"A", "B", "C"} <= {r["branch"] for r in full_rows}

    for r in rows:
        assert float(r["base_res_l2_vol"]) <= 1.0e-5
        assert r["fallback_used"] in ("0", "1")
        assert (r["fallback_used"] == "1") == (r["inner_iteration"] == "2L-V x80")
        if r["resolved"] == "1":
            ps, po = float(r["osc_prop_sigma"]), float(r["osc_prop_omega"])
            assert float(r["osc_prop_res"]) <= 5.0e-2
            assert math.hypot(float(r["rq_sigma"]) - ps, float(r["rq_omega"]) - po) <= 0.10 * math.hypot(ps, po)
            assert abs(ps + 0.25) > 1e-9
        else:
            assert r["osc_sigma"] == "" and r["osc_omega"] == ""

    by_ba = {(r["branch"], round(float(r["alpha_deg"]), 2)): r for r in full_rows}
    assert float(by_ba[("A", 4.70)]["osc_sigma"]) < 0.0
    assert float(by_ba[("B", 4.66)]["osc_sigma"]) < 0.0 < float(by_ba[("B", 4.68)]["osc_sigma"])
    assert float(by_ba[("C", 4.80)]["osc_sigma"]) > 0.10
    assert float(by_ba[("C", 4.90)]["osc_sigma"]) > 0.15

    # Frozen Baldwin-Lomax perturbation test under CONVERGED_INNER:
    # no oscillatory mode passes the strict gate, while every tested state carries a resolved unstable real (omega=0) mode.
    assert len(froz_rows) >= 5
    for r in froz_rows:
        assert r["resolved"] == "0" and r["osc_sigma"] == ""
        assert r["real_resolved"] == "1"
        assert float(r["real_prop_sigma"]) > 0.50
        assert float(r["real_prop_res"]) <= 1.0e-3

    # 2D near-field & surface oscillatory eigenmode localization
    npz = np.load(HOPF_DIR / "naca0012_m0725_eigenmode_nearfield.npz")
    assert set(("meta", "xc", "yc", "dp_r", "dp_i", "du_r")).issubset(npz.files)
    assert np.isfinite(npz["dp_r"]).all() and np.isfinite(npz["dp_i"]).all()

    surf_eig = _read_csv(HOPF_DIR / "naca0012_m0725_eigenmode_surface_critical.csv")
    up_shock_max = max(float(r["dp_amp"]) for r in surf_eig if r["side"] == "upper" and 0.30 <= float(r["x"]) <= 0.60)
    lo_shock_max = max(float(r["dp_amp"]) for r in surf_eig if r["side"] == "lower" and 0.30 <= float(r["x"]) <= 0.60)
    assert up_shock_max > 4.0 * lo_shock_max, "NACA 0012 lifting buffet mode must be strongly upper-shock localized"


def test_stage2_fine_grid_641x129_bracket() -> None:
    """Stage 2 Gate 2: regenerated 641x129 5L-W x 30 fine-grid stability rows."""
    import math

    fine = _read_csv(HOPF_DIR / "naca0012_641x129_hopf_bracket.csv")
    assert len(fine) >= 7
    assert {"F_A", "F_B", "F_C"} <= {r["branch"] for r in fine}
    for r in fine:
        assert float(r["base_res_l2_vol"]) <= 1.0e-5
        assert r["fallback_used"] in ("0", "1")
        if r["resolved"] == "1":
            ps, po = float(r["osc_sigma"]), float(r["osc_omega"])
            assert float(r["osc_prop_res"]) <= 5.0e-2
            assert math.hypot(float(r["rq_sigma"]) - ps, float(r["rq_omega"]) - po) <= 0.10 * math.hypot(ps, po)
        else:
            assert r["osc_sigma"] == "" and r["osc_omega"] == ""


def test_m0725_multiplicity_smoothing_fine641_and_frozen_mode(tmp_path: Path) -> None:
    """M=0.725 multiplicity study: smooth_c1_width {1,2,4,8}, 641x129 shock spacing, 5L-Wx30/45, frozen real mode & Fig 10."""
    import math
    from plot_m0725_multiplicity import generate_multiplicity_figure

    summary = json.loads((HOPF_DIR / "m0725_multiplicity_summary.json").read_text())
    assert summary["dx_ratio_641_over_321"] == pytest.approx(0.5002, abs=0.01)

    # 1. Model-preserving window w in {1, 2, 4} vs w=8.0 sigmoid-leakage breakdown (converged-only coexistence)
    mshifts = summary["model_shifts_vs_w1_at_a450"]
    for w_ok in ("1.0", "2.0", "4.0"):
        assert abs(mshifts[w_ok]["dCL_vs_w1_at_a450"]) < 0.0030
        assert summary["coexistence_321x65_by_width"][w_ok]["max_abc_seed_dCL"] > 0.012
        assert summary["coexistence_321x65_by_width"][w_ok]["max_sweep_hyst_dCL"] > 0.010
    assert mshifts["8.0"]["dCL_vs_w1_at_a450"] < -0.10

    # Verify sweep coexistence spans in CSV are strictly zero whenever either sweep state is unconverged
    sm_mult = _read_csv(HOPF_DIR / "m0725_smoothing_multiplicity.csv")
    assert len(sm_mult) == 128
    by_wa_sweep: dict[tuple[str, str], list[dict[str, str]]] = {}
    for r in sm_mult:
        if r["protocol"] in ("sweep_up", "sweep_down"):
            by_wa_sweep.setdefault((r["smooth_c1_width"], r["alpha_deg"]), []).append(r)
    for pair in by_wa_sweep.values():
        if any(x["converged"] != "1" for x in pair):
            for x in pair:
                assert float(x["coexisting_span_dCL"]) == 0.0

    # 2. 321x65 CONVERGED_INNER smoothing stability gate (19 rows, zero placeholders, fallback_used column)
    sm_stab = _read_csv(HOPF_DIR / "m0725_smoothing_stability.csv")
    assert len(sm_stab) == 19
    for r in sm_stab:
        assert float(r["base_res_l2_vol"]) <= 1.0e-5
        assert r["fallback_used"] in ("0", "1")
        if r["resolved"] == "1":
            ps, po = float(r["osc_prop_sigma"]), float(r["osc_prop_omega"])
            assert float(r["osc_prop_res"]) <= 5.0e-2
            assert math.hypot(float(r["rq_sigma"]) - ps, float(r["rq_omega"]) - po) <= 0.10 * math.hypot(ps, po)
            assert abs(ps + 0.25) > 1e-9
        else:
            assert r["osc_prop_sigma"] == "" and r["osc_prop_omega"] == ""

    # 3. 641x129 coexistence at 4.46 deg & 5L-W x 30 vs 5L-W x 45 inner convergence + committed solver_path strings
    overlaps_641 = summary["coexistence_641x129_overlaps"]
    assert any(abs(o["alpha_deg"] - 4.46) < 1e-3 and 0.0020 <= o["dxs"] <= 0.0045 for o in overlaps_641)
    drv_src = (HOPF_DIR / "run_m0725_multiplicity_study.py").read_text()
    for r641 in _read_csv(HOPF_DIR / "m0725_641x129_multiplicity.csv"):
        assert f'"{r641["solver_path"]}"' in drv_src, f"solver_path {r641['solver_path']} missing from driver script"

    f_stab = _read_csv(HOPF_DIR / "m0725_641x129_stability.csv")
    ic30 = [r for r in f_stab if r["tag"] == "inner_check_5LWx30"][0]
    ic45 = [r for r in f_stab if r["tag"] == "inner_check_5LWx45"][0]
    assert ic30["resolved"] == "1" and ic45["resolved"] == "1"
    assert abs(float(ic30["osc_prop_sigma"]) - float(ic45["osc_prop_sigma"])) < 0.005
    assert abs(float(ic30["osc_prop_omega"]) - float(ic45["osc_prop_omega"])) / float(ic30["osc_prop_omega"]) < 0.02

    by_f = {(r["branch"], float(r["alpha_deg"])): r for r in f_stab if "5L-W x30" in r["inner_iteration"] and r["resolved"] == "1"}
    assert float(by_f[("F_A", 4.40)]["osc_prop_sigma"]) < 0.0
    assert float(by_f[("F_B", 4.415)]["osc_prop_sigma"]) > 0.05
    assert float(by_f[("F_B", 4.46)]["osc_prop_sigma"]) > 0.0
    assert float(by_f[("F_C", 4.46)]["osc_prop_sigma"]) > 0.15

    # 4. Frozen-mu_t real eigenmode spatial concentration (both cell-summed and area-weighted) & Figure 10
    fdiag = summary["frozen_real_eigenmode_diagnostic"]
    assert fdiag["prop_omega"] == 0.0 and fdiag["prop_sigma"] > 1.0
    assert fdiag["energy_frac_upper_shock_030_060"] > 0.80
    assert fdiag["area_weighted_rup_frac_upper_shock_030_060"] > 0.75
    assert fdiag["area_weighted_rup_frac_upper_sep_shear_043_105"] > 0.30
    assert fdiag["energy_frac_wake_gt_105"] < 0.01
    assert fdiag["energy_frac_lower_side"] < 0.01

    fig10 = generate_multiplicity_figure(tmp_path)
    assert fig10.exists() and fig10.stat().st_size > 50_000


def test_stage2_two_regime_c7_and_eq_seeded_urans() -> None:
    """Stage 2 Gates 4 & 5 (CONVERGED_INNER): c7.inp two-regime comparison & equilibrium-seeded URANS."""
    c7_rows = _read_csv(HOPF_DIR / "two_regime_c7_hopf_vs_dm.csv")
    arch = [r for r in c7_rows if "cwk100" in r["regime"]]
    phys = [r for r in c7_rows if "cwk025" in r["regime"]]
    assert len(arch) == 4 and len(phys) == 4

    for r in c7_rows:
        assert float(r["base_res_l2_vol"]) <= 1.0e-5
        assert r["fallback_used"] in ("0", "1")
        assert (r["fallback_used"] == "1") == (r["inner_iteration"] == "2L-V x80")

    # Archival regime (C_wk=1.00, C_kleb=0.52): no mode passes the strict gate (resolved=0),
    # 1L-SG and 2L-V contract (< 1), while 32/16/4 3L-V amplifies at 4.50 and 4.80 deg and contracts at 5.00 and 5.40 deg.
    for r in arch:
        assert r["resolved"] == "0" and r["phys_sigma"] == ""
        assert float(r["abs_mu_1L_SG"]) < 1.0
        assert float(r["abs_mu_2L_V"]) < 1.0
        if float(r["alpha_deg"]) <= 4.81:
            assert float(r["abs_mu_3L_V_32_16_4"]) > 1.20
        else:
            assert float(r["abs_mu_3L_V_32_16_4"]) < 1.0
    assert max(float(r["abs_mu_3L_V_32_16_4"]) for r in arch) > 1.50

    # Physical regime (C_wk=0.25, C_kleb=0.52): resolved damped modes at 4.45 & 4.60 on C7_B1,
    # marginal positive mode at 4.80 on C7_B1_jump (branch jump flagged, no crossing interpolated).
    phys_res = [r for r in phys if r["resolved"] == "1"]
    assert len(phys_res) >= 3
    phys_sigmas = [float(r["phys_sigma"]) for r in phys_res]
    assert min(phys_sigmas) < -0.10 and max(phys_sigmas) > 0.0
    r480 = [r for r in phys_res if abs(float(r["alpha_deg"]) - 4.80) < 1e-3][0]
    assert "_jump" in r480["branch"]

    # Equilibrium-seeded 4L-W x 40 BDF2 URANS verification
    urans_fit = json.loads((HOPF_DIR / "eq_seeded_urans_fit_m0725.json").read_text())
    urans_rows = _read_csv(HOPF_DIR / "eq_seeded_urans_m0725.csv")
    assert urans_fit["small_amplitude_single_harmonic_valid"] is False
    by_ba = {(r["branch"], round(float(r["alpha_deg"]), 2)): r for r in urans_rows}
    assert float(by_ba[("B", 4.66)]["dCL_ptp"]) < 1.0e-5
    assert float(by_ba[("A", 4.70)]["dCL_ptp"]) < 1.0e-5
    # 4.68 B linear growth & frequency match Branch B CONVERGED_INNER eigenvalue (+0.0637 +/- 0.6938i)
    assert 0.045 <= float(by_ba[("B", 4.68)]["lin_fit_sigma"]) <= 0.080
    assert 0.66 <= float(by_ba[("B", 4.68)]["lin_fit_omega"]) <= 0.72


def test_stage25_lean4_formal_companion_zero_sorry() -> None:
    """Stage 2.5: Lean 4 formal project contains zero sorry/admit/axiom, matches JSON rationals, and builds via `lake build`."""
    lean_files = sorted(FORMAL_DIR.rglob("*.lean"))
    assert len(lean_files) >= 5
    forbidden = re.compile(r"\b(sorry|admit|axiom)\b")
    for lf in lean_files:
        if ".lake" in lf.parts:
            continue
        txt = lf.read_text()
        stripped = re.sub(r"/-.*?-/", "", txt, flags=re.DOTALL)
        stripped = re.sub(r"--[^\n]*", "", stripped)
        m = forbidden.search(stripped)
        assert m is None, f"Forbidden keyword '{m.group(0)}' found in {lf}"

    cert_lean = (FORMAL_DIR / "SinghHopfFormal" / "Certificates.lean").read_text()
    audit_json = json.loads((HOPF_DIR / "audit_m0725_certificates.json").read_text())
    num, den = audit_json["rat_sigma"]
    assert f"sigma_audit_a480 : ℝ := {num} / {den}" in cert_lean

    # Verify all six per-branch CONVERGED_INNER rationals in Certificates.lean match naca0012_m0725_certificates.json
    m0725_json = json.loads((HOPF_DIR / "naca0012_m0725_certificates.json").read_text())
    by_state = {(c["branch"], round(float(c["alpha_deg"]), 2)): c for c in m0725_json["certificates"]}
    expected_defs = [
        ("B", 4.66, "sigma_m0725_B466", "omega_m0725_B466"),
        ("B", 4.68, "sigma_m0725_B468", "omega_m0725_B468"),
        ("C", 4.90, "sigma_m0725_C490", "omega_m0725_C490"),
    ]
    for br, alpha, sig_def, om_def in expected_defs:
        entry = by_state[(br, alpha)]
        sn, sd = entry["rat_osc_sigma"]
        on, od = entry["rat_osc_omega"]
        assert f"{sig_def} : ℝ := {sn} / {sd}" in cert_lean, f"{sig_def} out of sync with JSON"
        assert f"{om_def} : ℝ := {on} / {od}" in cert_lean, f"{om_def} out of sync with JSON"

    lake_bin = shutil.which("lake") or str(Path.home() / ".elan" / "bin" / "lake")
    if Path(lake_bin).exists():
        cache = subprocess.run([lake_bin, "exe", "cache", "get"], cwd=FORMAL_DIR, capture_output=True, text=True)
        assert cache.returncode == 0, f"lake exe cache get failed:\n{cache.stdout[-2000:]}\n{cache.stderr[-2000:]}"
        proc = subprocess.run([lake_bin, "build"], cwd=FORMAL_DIR, capture_output=True, text=True)
        assert proc.returncode == 0, f"lake build failed:\n{proc.stdout}\n{proc.stderr}"


def test_stage3_multi_airfoil_cgrids_and_backward_compatibility(tmp_path: Path) -> None:
    """Grid gate: 4-level positivity, exact wake cut, NACA 0012 bitwise identity, and alpha=0 symmetry."""
    X_def, Y_def, _ = generate_cgrid(
        n_af=96, n_wake=64, n_eta=64, y1=5.0e-6, r_far=15.0,
        te_mode="mod_x4", dist_mode="vinokur", ds_le=0.0015, ds_te=0.0020,
    )
    X_n12, Y_n12, _ = generate_cgrid(
        n_af=96, n_wake=64, n_eta=64, y1=5.0e-6, r_far=15.0,
        te_mode="mod_x4", dist_mode="vinokur", ds_le=0.0015, ds_te=0.0020, airfoil="naca0012",
    )
    assert np.array_equal(X_def, X_n12) and np.array_equal(Y_def, Y_n12)

    for af in ("naca0009", "naca0010", "naca0012", "naca0015", "biconvex14", "biconvex18", "rae2822"):
        X, Y, diag = generate_cgrid(
            n_af=96, n_wake=64, n_eta=64, y1=5.0e-6, r_far=15.0,
            te_mode="mod_x4", dist_mode="vinokur", ds_le=0.0015, ds_te=0.0020, airfoil=af,
        )
        nonpos = sum(lv["n_nonpositive_cells"] for lv in diag["multigrid_levels"])
        assert nonpos == 0, f"{af}: {nonpos} non-positive cells across 4 MG levels"
        assert diag["wake_cut_max_error"] == 0.0
        if af != "rae2822":
            assert np.max(np.abs(X - X[::-1, :])) < 1.0e-13
            assert np.max(np.abs(Y + Y[::-1, :])) < 1.0e-13

        if af == "biconvex18":
            gfile = tmp_path / "biconvex18.x"
            write_binary_grid(gfile, X, Y, n_wake=64, grid_type="cgrid")
            odir = tmp_path / "sym_bi18"
            env = os.environ.copy()
            env["OMP_NUM_THREADS"] = "2"
            subprocess.run(
                [
                    str(BUILD_SOLVER), "--grid", str(gfile), "--out_dir", str(odir),
                    "--mach", "0.7500", "--alpha", "0.0000", "--reynolds", "1.0e7",
                    "--smooth_c1", "true", "--mg_levels", "1", "--fmg", "false", "--max_cycles", "5",
                ],
                env=env,
                capture_output=True,
                text=True,
                check=True,
            )
            hrows = _read_csv(odir / "history.csv")
            assert abs(float(hrows[-1]["CL"])) < 1.0e-13


def test_hopf_figure_regeneration(tmp_path: Path) -> None:
    """Offline regeneration of all 5 Stage 2 Hopf PNG figures from tracked CSV/JSON/NPZ files."""
    outs = generate_all_hopf_figures(tmp_path / "figs")
    assert len(outs) == 5
    for p in outs:
        assert p.exists() and p.stat().st_size > 40_000, f"Figure missing or too small: {p}"
