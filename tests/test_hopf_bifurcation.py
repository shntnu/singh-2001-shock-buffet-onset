"""Verification & regression suite for GitHub Issue #2 (Hopf-bifurcation research extension).

Covers:
  1. Canonical analytical Hopf + SFD + non-D-stable counterexample gate (`--mode canonical_test`).
  2. Gate G1 central-difference epsilon-invariance (`--smooth_c1 true`) & C^0/C^1 steady base-flow consistency.
  3. Stage 2 NACA 0012 (M=0.725, Re_c=10^7, 321x65) Hopf crossing, frozen-mu_t stabilization, and 2D eigenmode.
  4. Stage 2 2x-refined 641x129 (327,680-DOF) mesh-refinement check and multi-Mach (0.760, 0.775, 0.800) anchors.
  5. Stage 2 two-regime spectral proof on archived NAL `c7.inp` (physical J vs discrete DM) and Stuart-Landau URANS fit.
  6. Stage 2.5 Lean 4 formal companion (`formal/`): zero `sorry`/`admit`/`axiom`, certificate sync, and `lake build`.
  7. Stage 3 parametric 7-airfoil C-grid positivity, wake-cut exactness, NACA 0012 backward compatibility, and alpha=0 symmetry.
  8. Stage 3 multi-airfoil envelopes (NACA 0012, 0009-0015 thickness, 14%/18% biconvex hysteresis, RAE 2822) & 8-figure regeneration.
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

REPO_ROOT = Path(__file__).resolve().parents[1]
BUILD_SOLVER = REPO_ROOT / "build" / "singh_ns"
HOPF_DIR = REPO_ROOT / "experiments" / "hopf_extension"
FORMAL_DIR = REPO_ROOT / "formal"

sys.path.insert(0, str(REPO_ROOT / "grids"))
sys.path.insert(0, str(REPO_ROOT / "figures"))

from generate_cgrid import generate_cgrid, write_binary_grid
from plot_hopf_extension import generate_all_hopf_figures


def _read_csv(path: Path) -> list[dict[str, str]]:
    assert path.exists(), f"Missing expected CSV artifact: {path}"
    with path.open() as f:
        return list(csv.DictReader(f))


def test_canonical_hopf_and_non_d_stable_gate(tmp_path: Path) -> None:
    """Gate G1a: Analytical Stuart-Landau Hopf + SFD equilibrium + 2x2 non-D-stable counterexample."""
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
    """Stage 2 Gate 1: Primary 321x65 M=0.725 Hopf crossing, frozen-mu_t stabilization, and 2D eigenmode."""
    cert = json.loads((HOPF_DIR / "naca0012_m0725_certificates.json").read_text())
    hc = cert["hopf_crossing"]
    assert hc["found"] == 1.0
    assert 4.70 < hc["alpha_c_deg"] < 4.80
    assert 4.76 < hc["alpha_c_deg"] < 4.80
    assert 0.64 <= hc["CL_c"] <= 0.68
    assert 0.30 <= hc["omega_c"] <= 0.75
    assert hc["dsigma_dalpha_per_deg"] > 1.0

    rows = _read_csv(HOPF_DIR / "naca0012_m0725_hopf_curve.csv")
    full_by_a = {round(float(r["alpha_deg"]), 2): r for r in rows if r["lin_bl_mode"] == "full"}
    froz_rows = [r for r in rows if r["lin_bl_mode"] == "frozen"]

    assert float(full_by_a[4.70]["osc_sigma"]) < 0.0
    assert float(full_by_a[4.76]["osc_sigma"]) < 0.0
    assert float(full_by_a[4.80]["osc_sigma"]) > 0.0
    assert float(full_by_a[4.90]["osc_sigma"]) > 0.0
    assert float(full_by_a[4.80]["base_res_l2_vol"]) < 1.0e-5
    assert float(full_by_a[4.90]["base_res_l2_vol"]) < 1.0e-5

    # Frozen Baldwin-Lomax perturbation test: holding delta(mu_t) = 0 stabilizes all tested angles
    assert len(froz_rows) >= 4
    for r in froz_rows:
        assert float(r["osc_sigma"]) < -0.05, f"Frozen BL unexpectedly unstable at alpha={r['alpha_deg']}"

    # 2D near-field & surface critical eigenmode localization
    npz = np.load(HOPF_DIR / "naca0012_m0725_eigenmode_nearfield.npz")
    assert set(("meta", "xc", "yc", "dp_r", "dp_i", "du_r")).issubset(npz.files)
    assert np.isfinite(npz["dp_r"]).all() and np.isfinite(npz["dp_i"]).all()

    surf_eig = _read_csv(HOPF_DIR / "naca0012_m0725_eigenmode_surface_critical.csv")
    up_shock_max = max(float(r["dp_amp"]) for r in surf_eig if r["side"] == "upper" and 0.30 <= float(r["x"]) <= 0.60)
    lo_shock_max = max(float(r["dp_amp"]) for r in surf_eig if r["side"] == "lower" and 0.30 <= float(r["x"]) <= 0.60)
    assert up_shock_max > 4.0 * lo_shock_max, "NACA 0012 lifting buffet mode must be strongly upper-shock localized"


def test_stage2_fine_grid_641x129_and_multi_mach_anchors() -> None:
    """Stage 2 Gates 2 & 3: 2x-refined 641x129 mesh check and M = 0.760, 0.775, 0.800 anchors."""
    fine = _read_csv(HOPF_DIR / "naca0012_641x129_hopf_bracket.csv")
    fine_by_a = {round(float(r["alpha_deg"]), 2): r for r in fine}
    assert float(fine_by_a[4.40]["osc_sigma"]) < 0.0
    assert float(fine_by_a[4.50]["osc_sigma"]) > 0.0
    # Critical lift invariance across 4x cell count (321x65 -> 641x129) within 2.5%
    s0, s1 = float(fine_by_a[4.40]["osc_sigma"]), float(fine_by_a[4.50]["osc_sigma"])
    t = -s0 / (s1 - s0)
    cl_c_fine = float(fine_by_a[4.40]["base_CL"]) + t * (
        float(fine_by_a[4.50]["base_CL"]) - float(fine_by_a[4.40]["base_CL"])
    )
    om_c_fine = float(fine_by_a[4.40]["osc_omega"]) + t * (
        float(fine_by_a[4.50]["osc_omega"]) - float(fine_by_a[4.40]["osc_omega"])
    )
    assert 0.645 <= cl_c_fine <= 0.675
    assert 0.28 <= om_c_fine <= 0.36

    anchors = _read_csv(HOPF_DIR / "naca0012_multi_mach_anchors.csv")
    m760 = {round(float(r["alpha_deg"]), 2): r for r in anchors if abs(float(r["mach"]) - 0.760) < 1e-4}
    m775 = {round(float(r["alpha_deg"]), 2): r for r in anchors if abs(float(r["mach"]) - 0.775) < 1e-4}
    m800 = [r for r in anchors if abs(float(r["mach"]) - 0.800) < 1e-4]

    assert float(m760[3.75]["osc_sigma"]) < 0.0 < float(m760[3.85]["osc_sigma"])
    assert 0.43 <= float(m760[3.85]["osc_omega"]) <= 0.52
    assert float(m775[3.16]["osc_sigma"]) < 0.0 < float(m775[3.26]["osc_sigma"])
    assert 0.485 <= float(m775[3.26]["base_CL"]) <= 0.515
    # M = 0.800 high-Mach tongue tip near-tangency & closure
    max_sig_800 = max(float(r["osc_sigma"]) for r in m800)
    assert -0.04 <= max_sig_800 < 0.0


def test_stage2_two_regime_c7_and_stuart_landau_urans() -> None:
    """Stage 2 Gates 4 & 5: Two-regime spectral proof on archived `c7.inp` & supercritical Stuart-Landau fit."""
    c7_rows = _read_csv(HOPF_DIR / "two_regime_c7_hopf_vs_dm.csv")
    arch = [r for r in c7_rows if "cwk100" in r["regime"]]
    phys = [r for r in c7_rows if "cwk025" in r["regime"]]
    assert len(arch) >= 3 and len(phys) >= 3

    # Archival regime (C_wk=1.00, C_kleb=0.52): physical J Hurwitz-stable & 1L-SG/2L-V contracting everywhere,
    # while over-driven archival 32/16/4 3L-V amplifies across the onset bracket (4.50..4.80 deg: |mu| = 1.245..1.576 > 1)
    for r in arch:
        assert float(r["phys_sigma"]) < -0.10
        assert float(r["abs_mu_1L_SG"]) < 1.0
        assert float(r["abs_mu_2L_V"]) < 1.0
        if float(r["alpha_deg"]) <= 4.81:
            assert float(r["abs_mu_3L_V_32_16_4"]) > 1.20
    assert max(float(r["abs_mu_3L_V_32_16_4"]) for r in arch) > 1.50

    # Physical regime (C_wk=0.25, C_kleb=0.52) on verbatim `c7.inp`: physical J crosses zero in (4.68, 4.80)
    phys_sigmas = [float(r["phys_sigma"]) for r in phys]
    assert min(phys_sigmas) < 0.0 < max(phys_sigmas)

    # Stuart-Landau supercritical BDF2 URANS fit
    sl_fit = json.loads((HOPF_DIR / "stuart_landau_fit_m0725.json").read_text())
    sl_rows = _read_csv(HOPF_DIR / "stuart_landau_urans_m0725.csv")
    pre_row = [r for r in sl_rows if abs(float(r["alpha_deg"]) - 4.70) < 1e-3][0]
    assert float(pre_row["dCL_ptp"]) < 1.0e-4
    assert sl_fit["bifurcation_class"] == "supercritical_hopf"
    assert sl_fit["amplitude_sq_slope_per_deg"] > 0.02
    assert sl_fit["amplitude_R2"] > 0.88
    assert 4.72 <= sl_fit["alpha_c_SL_deg"] <= 4.80


def test_stage25_lean4_formal_companion_zero_sorry() -> None:
    """Stage 2.5: Lean 4 formal project contains zero sorry/admit/axiom and builds cleanly with `lake build`."""
    lean_files = sorted(FORMAL_DIR.rglob("*.lean"))
    assert len(lean_files) >= 5
    forbidden = re.compile(r"\b(sorry|admit|axiom)\b")
    for lf in lean_files:
        if ".lake" in lf.parts:
            continue
        txt = lf.read_text()
        # Strip line and block comments before checking for forbidden proof holes
        stripped = re.sub(r"/-.*?-/", "", txt, flags=re.DOTALL)
        stripped = re.sub(r"--[^\n]*", "", stripped)
        m = forbidden.search(stripped)
        assert m is None, f"Forbidden keyword '{m.group(0)}' found in {lf}"

    # Verify rationalized constants in Certificates.lean match naca0012_m0725_certificates.json
    cert_lean = (FORMAL_DIR / "SinghHopfFormal" / "Certificates.lean").read_text()
    cert_json = json.loads((HOPF_DIR / "naca0012_m0725_certificates.json").read_text())
    by_a = {round(float(c["alpha_deg"]), 2): c for c in cert_json["certificates"]}
    for a_val, name in [(4.76, "sigma_m0725_a476"), (4.80, "sigma_m0725_a480"), (4.90, "sigma_m0725_a490")]:
        num, den = by_a[a_val]["rat_osc_sigma"]
        assert f"{name} : ℝ := {num} / {den}" in cert_lean

    lake_bin = shutil.which("lake") or str(Path.home() / ".elan" / "bin" / "lake")
    if Path(lake_bin).exists():
        # Fetch prebuilt Mathlib oleans first so a clean checkout never compiles Mathlib from source.
        cache = subprocess.run([lake_bin, "exe", "cache", "get"], cwd=FORMAL_DIR, capture_output=True, text=True)
        assert cache.returncode == 0, f"lake exe cache get failed:\n{cache.stdout[-2000:]}\n{cache.stderr[-2000:]}"
        proc = subprocess.run([lake_bin, "build"], cwd=FORMAL_DIR, capture_output=True, text=True)
        assert proc.returncode == 0, f"lake build failed:\n{proc.stdout}\n{proc.stderr}"


def test_stage3_multi_airfoil_cgrids_and_backward_compatibility(tmp_path: Path) -> None:
    """Stage 3 grid gate: 4-level positivity, exact wake cut, NACA 0012 bitwise identity, and alpha=0 symmetry."""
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


def test_stage3_envelopes_and_figure_regeneration(tmp_path: Path) -> None:
    """Stage 3 CSVs (NACA 0012 envelope, thickness series, biconvex hysteresis, RAE 2822) & 8 figures."""
    # 3.1 NACA 0012 (M_inf, alpha) Hopf envelope
    env = _read_csv(HOPF_DIR / "naca0012_mach_alpha_envelope.csv")
    lower = [r for r in env if r["branch_type"] == "lower_onset"]
    alphas_lo = [float(r["alpha_c_deg"]) for r in lower]
    assert len(lower) >= 6
    assert all(alphas_lo[i] > alphas_lo[i + 1] for i in range(len(alphas_lo) - 1))
    high_m = {r["mach"]: r for r in env if r["mach"] in ("0.800", "0.810", "0.820")}
    assert len(high_m) == 3
    for m_k, r in high_m.items():
        assert r["branch_type"] == "always_stable_above_tip", f"M={m_k} expected stable above tongue tip"
        assert float(r["max_sigma_scanned"]) < 0.0

    # 3.2 NACA 0009-0015 thickness series
    th = _read_csv(HOPF_DIR / "thickness_series_hopf.csv")
    th725 = [r for r in th if r["mach"] == "0.725"]
    assert [r["airfoil"] for r in th725] == ["naca0009", "naca0010", "naca0012", "naca0015"]
    ac_725 = [float(r["alpha_c_deg"]) for r in th725]
    assert all(ac_725[i] > ac_725[i + 1] for i in range(3)), f"Non-monotonic M=0.725 thickness alpha_c: {ac_725}"
    th760 = [r for r in th if r["mach"] == "0.760"]
    max_sig_760 = [float(r["max_sigma_scanned"]) for r in th760]
    assert max_sig_760[0] < max_sig_760[1] < 0.0 < max_sig_760[2] < max_sig_760[3]

    # 3.3 Circular-arc biconvex 14% & 18% Mach sweep + Mach hysteresis
    bi = _read_csv(HOPF_DIR / "biconvex_hopf_and_hysteresis.csv")
    bi18_lin = {r["mach"]: float(r["osc_sigma"]) for r in bi if r["airfoil"] == "biconvex18" and r["experiment"] == "linear_stability_alpha0"}
    bi14_lin = {r["mach"]: float(r["osc_sigma"]) for r in bi if r["airfoil"] == "biconvex14" and r["experiment"] == "linear_stability_alpha0"}
    assert bi18_lin["0.750"] < 0.0 < bi18_lin["0.765"]
    assert bi14_lin["0.780"] < 0.0 < bi14_lin["0.800"]
    up_745 = [r for r in bi if r["experiment"] == "urans_hysteresis_alpha0" and r["sweep_dir"] == "mach_up" and r["mach"] == "0.745"][0]
    dn_745 = [r for r in bi if r["experiment"] == "urans_hysteresis_alpha0" and r["sweep_dir"] == "mach_down" and r["mach"] == "0.745"][0]
    up_760 = [r for r in bi if r["experiment"] == "urans_hysteresis_alpha0" and r["sweep_dir"] == "mach_up" and r["mach"] == "0.760"][0]
    assert float(up_745["urans_dCL_ptp"]) < 1.0e-4
    assert float(up_760["urans_dCL_ptp"]) > 0.25
    assert float(dn_745["urans_dCL_ptp"]) > 0.02  # subcritical hysteresis loop below M_c = 0.756

    # 3.4 Cambered supercritical RAE 2822 steady validation + Hopf tracking + URANS
    rae = _read_csv(HOPF_DIR / "rae2822_steady_and_hopf.csv")
    case6 = [r for r in rae if r["label"] == "AGARD_Case6_vortexOn_a231"][0]
    case9 = [r for r in rae if r["label"] == "AGARD_Case9_vortexOn_a279"][0]
    assert abs(float(case6["CL_err_pct"])) < 2.0
    assert abs(float(case9["CL_err_pct"])) < 5.0
    rae_onsets = sorted(
        [r for r in rae if r["case_type"] == "hopf_crossing_interpolated"],
        key=lambda r: float(r["mach"]),
    )
    assert len(rae_onsets) == 3
    rae_ac = [float(r["alpha_deg"]) for r in rae_onsets]
    assert rae_ac[0] > rae_ac[1] > rae_ac[2]
    assert float(rae_onsets[0]["CL"]) > 0.90  # supercritical lift elevation vs symmetric NACA 0012 (0.651)

    # Offline regeneration of all 8 PNG figures
    outs = generate_all_hopf_figures(tmp_path / "figs")
    assert len(outs) == 8
    for p in outs:
        assert p.exists() and p.stat().st_size > 40_000, f"Figure missing or too small: {p}"
