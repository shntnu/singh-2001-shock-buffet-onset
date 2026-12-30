"""Phase 3 verification tests: BL peak mechanism, MG posguard invariance, multi-Mach buffet boundary, and Figures 1-8."""

from __future__ import annotations

import csv
import subprocess
import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
SOLVER_BIN = REPO_ROOT / "build" / "singh_ns"
EXP_DIR = REPO_ROOT / "experiments" / "phase3_buffet"
FIG_DIR = REPO_ROOT / "figures"
sys.path.insert(0, str(REPO_ROOT / "grids"))

from generate_cgrid import generate_cgrid, write_binary_grid


def _ensure_solver_built() -> Path:
    if not SOLVER_BIN.exists():
        subprocess.run(["cmake", "-S", "src", "-B", "build"], cwd=REPO_ROOT, check=True)
        subprocess.run(["cmake", "--build", "build", "-j4"], cwd=REPO_ROOT, check=True)
    return SOLVER_BIN


def _read_csv(path: Path) -> list[dict[str, str]]:
    assert path.exists(), f"Missing Phase 3 CSV: {path}"
    with open(path) as f:
        rows = list(csv.DictReader(f))
    assert len(rows) > 0, f"Empty Phase 3 CSV: {path}"
    return rows


def test_phase3_runtime_flags_preserve_symmetry_and_steady_invariance(tmp_path: Path) -> None:
    """Verify --bl_peak_interp, --mg_coarse_cfl, --mg_max_rel_change, --mg_prolong_relax, and --snapshot_every."""
    solver = _ensure_solver_built()
    grid_path = tmp_path / "cgrid_97x25.x"
    X, Y, _ = generate_cgrid(n_af=32, n_wake=16, n_eta=24, y1=5e-5, r_far=15.0)
    write_binary_grid(grid_path, X, Y, n_wake=16, grid_type="cgrid")

    # 1. Symmetric alpha = 0 deg with discrete BL peak (bl_peak_interp=false) + 2L-V posguard + snapshot_every
    out_sym = tmp_path / "sym_nointerp_posguard"
    subprocess.run(
        [
            str(solver),
            "--grid", str(grid_path),
            "--out_dir", str(out_sym),
            "--mach", "0.725",
            "--alpha", "0.0",
            "--reynolds", "1.0e7",
            "--viscous", "true",
            "--turbulent", "true",
            "--bl_cwk", "0.25",
            "--bl_peak_interp", "false",
            "--mg_levels", "2",
            "--mg_cycle", "V",
            "--mg_coarse_cfl", "3.5",
            "--mg_prolong_relax", "0.75",
            "--mg_max_rel_change", "0.25",
            "--fmg", "false",
            "--max_cycles", "30",
            "--snapshot_every", "15",
            "--print_every", "0",
            "--res_tol", "0.0",
        ],
        cwd=REPO_ROOT,
        check=True,
        capture_output=True,
        text=True,
    )
    hist_sym = np.loadtxt(out_sym / "history.csv", delimiter=",", skiprows=1)
    assert abs(float(hist_sym[-1, 8])) < 1e-11, f"Discrete BL peak broke alpha=0 symmetry: CL={hist_sym[-1, 8]}"
    assert (out_sym / "surface_cyc00015.csv").exists()
    assert (out_sym / "surface_cyc00030.csv").exists()

    # 2. Steady fixed-point invariance between 2L-V posguard, un-guarded 2L-V, and 1L-SG
    cls = {}
    for tag, extra in [
        (
            "2lv_posguard",
            [
                "--mg_levels", "2",
                "--mg_cycle", "V",
                "--mg_coarse_cfl", "3.5",
                "--mg_prolong_relax", "0.75",
                "--mg_max_rel_change", "0.25",
                "--max_cycles", "800",
            ],
        ),
        (
            "2lv_raw",
            [
                "--mg_levels", "2",
                "--mg_cycle", "V",
                "--max_cycles", "800",
            ],
        ),
        (
            "1lsg_raw",
            [
                "--mg_levels", "1",
                "--max_cycles", "2000",
            ],
        ),
    ]:
        out_dir = tmp_path / tag
        subprocess.run(
            [
                str(solver),
                "--grid", str(grid_path),
                "--out_dir", str(out_dir),
                "--mach", "0.50",
                "--alpha", "2.0",
                "--reynolds", "1.0e6",
                "--viscous", "true",
                "--turbulent", "true",
                "--bl_cwk", "0.25",
                "--bl_peak_interp", "true",
                "--fmg", "false",
                "--print_every", "0",
                "--res_tol", "1e-11",
                *extra,
            ],
            cwd=REPO_ROOT,
            check=True,
            capture_output=True,
            text=True,
        )
        h = np.loadtxt(out_dir / "history.csv", delimiter=",", skiprows=1)
        assert float(h[-1, 3]) <= -5.5, f"{tag} failed to converge: log10(R/R0)={h[-1, 3]}"
        cls[tag] = float(h[-1, 8])

    assert abs(cls["2lv_posguard"] - cls["2lv_raw"]) < 5e-6, (
        f"2L-V posguard altered 2L-V steady fixed point: {cls['2lv_posguard']:.8f} vs {cls['2lv_raw']:.8f}"
    )
    assert abs(cls["2lv_posguard"] - cls["1lsg_raw"]) < 1e-4, (
        f"2L-V posguard disagreed with 1L-SG steady fixed point: {cls['2lv_posguard']:.6f} vs {cls['1lsg_raw']:.6f}"
    )


def test_mechanism_audit_discrete_bl_peak_and_mg_posguard() -> None:
    """Verify Task 1a (non-monotonic discrete BL chattering) and Task 1b (posguard MG stability & onset)."""
    rows = _read_csv(EXP_DIR / "mechanism_audit_m0725.csv")
    assert len(rows) == 118

    # Task 1a: Discrete BL peak (bl_peak_interp=false, C_wk=1.0) produces O(1e-3..1e-2) oscillations
    # at alpha >= 4.5 deg, AND chatters non-monotonically below physical onset when y_max straddles cell interfaces.
    a2b = {float(r["alpha_deg"]): float(r["dCL_Q4_ptp"]) for r in rows if r["series"] == "A2b_cwk1.0_4LW_nointerp_global_pre"}
    assert a2b[3.8] > 3e-3 and a2b[4.0] > 3e-3
    assert a2b[4.2] < 2e-5  # Quiet cell interior at 4.2 deg
    assert a2b[4.3] > 1e-3 and a2b[4.4] > 2e-3

    a1c = {float(r["alpha_deg"]): float(r["dCL_Q4_ptp"]) for r in rows if r["series"] == "A1c_m0775_cwk1.0_4LW_nointerp_ds"}
    assert a1c[2.5] < 1e-5
    assert a1c[2.6] > 1.5e-3 and a1c[2.7] > 1.5e-3
    assert a1c[2.8] < 2e-4  # Non-monotonic dip at 2.8 deg
    assert a1c[2.9] > 3e-3

    # Task 1b: All positivity-guarded MG series execute 100% crash-free up to alpha = 5.4 deg
    for guarded_series in (
        "B1b_cwk0.25_2LV_posguard",
        "B2_cwk0.25_3LV_posguard",
        "B4_cwk0.25_3L_custom4_16_32_posguard",
        "B5_cwk0.25_4LW_posguard",
        "B7_cwk0.50_2LV_posguard",
    ):
        sub = [r for r in rows if r["series"] == guarded_series]
        assert len(sub) >= 6
        assert all(r["status"] != "diverged" for r in sub), f"{guarded_series} diverged unexpectedly"

    # Both 2L-V posguard and 3L-V posguard reproduce exact alpha = 4.7 -> 4.8 deg onset at M = 0.725
    for v_series in ("B1b_cwk0.25_2LV_posguard", "B2_cwk0.25_3LV_posguard"):
        m = {float(r["alpha_deg"]): float(r["dCL_Q4_ptp"]) for r in rows if r["series"] == v_series}
        assert m[4.7] < 3e-3
        assert m[4.8] > 3e-2

    # Intermediate C_wk = 0.50 shifts onset smoothly upward from 4.8 deg to 5.4 deg
    b6 = {float(r["alpha_deg"]): float(r["dCL_Q4_ptp"]) for r in rows if r["series"] == "B6_cwk0.50_1LSG"}
    assert b6[4.8] < 1e-3 and b6[5.2] < 1.5e-3
    assert b6[5.4] > 2e-3 and b6[5.8] > 8e-3


def test_multi_mach_buffet_onset_boundary_and_steady_probes() -> None:
    """Verify Task 2 multi-Mach onset monotonicity, steady local pressure accuracy, and C_wk=1.0 suppression."""
    b_rows = _read_csv(EXP_DIR / "buffet_onset_boundary.csv")
    s_rows = _read_csv(EXP_DIR / "multi_mach_buffet_sweeps.csv")

    b_2lv = sorted([r for r in b_rows if "2LV" in r["series"]], key=lambda r: float(r["mach"]))
    assert [float(r["mach"]) for r in b_2lv] == [0.7, 0.725, 0.75, 0.775, 0.8]

    alphas = [float(r["alpha_onset_deg"]) for r in b_2lv]
    cl_crits = [float(r["CL_critical_pre"]) for r in b_2lv]
    assert alphas == [5.5, 4.8, 4.0, 3.1, 2.3]
    for i in range(len(alphas) - 1):
        assert alphas[i] > alphas[i + 1]
        assert cl_crits[i] > cl_crits[i + 1]

    # Steady pre-onset local pressure probes (Figs. 4b & 5b) within <= 2% of Singh (2001)
    m775_25 = next(r for r in s_rows if r["series"] == "M0775_2LV_cwk025" and float(r["alpha_deg"]) == 2.5)
    p524_err = abs(float(m775_25["p524_mean_Q4"]) - 0.695) / 0.695
    assert p524_err <= 0.02, f"M=0.775 alpha=2.5 p*(0.524) error {p524_err*100:.2f}% > 2%"

    m800_14 = next(r for r in s_rows if r["series"] == "M0800_2LV_cwk025" and float(r["alpha_deg"]) == 1.4)
    p748_err = abs(float(m800_14["p748_mean_Q4"]) - 1.100) / 1.100
    assert p748_err <= 0.02, f"M=0.800 alpha=1.4 p*(0.748) error {p748_err*100:.2f}% > 2%"

    # Critical lift invariance between 2L-V and 1L-SG at M = 0.775 (both bifurcate at 3.0 deg!)
    b775_2lv = next(r for r in b_rows if r["series"] == "M0775_2LV_cwk025")
    b775_1lsg = next(r for r in b_rows if r["series"] == "M0775_1LSG_cwk025")
    assert abs(float(b775_2lv["CL_critical_pre"]) - float(b775_1lsg["CL_critical_pre"])) < 0.004

    # Universal C_wk = 1.0 buffet suppression across M = 0.775 (to 4.0 deg) and M = 0.800 (to 3.0 deg)
    for cwk1_series in ("M0775_4LW_cwk100", "M0800_4LW_cwk100"):
        sub = [r for r in s_rows if r["series"] == cwk1_series]
        assert len(sub) == 5
        assert all(float(r["dCL_Q4_ptp"]) < 5e-4 for r in sub)


def test_one_sided_shock_buffet_cycle_verification() -> None:
    """Verify M = 0.725, alpha = 5.4 deg oscillation is upper-surface shock buffet, not Karman TE shedding."""
    snaps = _read_csv(EXP_DIR / "m0725_a540_cycle_snapshots.csv")
    assert len(snaps) == 50

    lower_min_cfs = [float(r["lower_min_Cf"]) for r in snaps]
    xs_grads = [float(r["xs_grad"]) for r in snaps]
    sep_fracs = [float(r["sep_frac"]) for r in snaps]
    cls = [float(r["CL"]) for r in snaps]

    # Lower surface remains strictly attached (Cf > 0) at every snapshot in the cycle
    assert min(lower_min_cfs) > 0.001
    # Upper shock translates across ~8% chord while lift oscillates by > 0.50
    assert 0.25 <= min(xs_grads) < max(xs_grads) <= 0.42
    assert max(xs_grads) - min(xs_grads) >= 0.06
    assert 0.55 <= min(sep_fracs) < max(sep_fracs) <= 0.78
    assert max(cls) - min(cls) > 0.45


def test_m0725_operator_invariance_and_physical_cl_crit_invariance() -> None:
    """Verify Task 3 operator invariance of alpha_onset=4.8 deg, CFL^-1 period scaling, and vortex CL_crit invariance."""
    op_rows = _read_csv(EXP_DIR / "operator_sensitivity_m0725.csv")
    mach_rows = _read_csv(EXP_DIR / "multi_mach_buffet_sweeps.csv")

    def series_map(rows: list[dict[str, str]], name: str) -> dict[float, dict[str, str]]:
        return {float(r["alpha_deg"]): r for r in rows if r["series"] == name}

    base = series_map(mach_rows, "M0725_2LV_cwk025")
    cfl35 = series_map(op_rows, "OP_2LV_cfl3.5_consistent")
    cfl65 = series_map(op_rows, "OP_2LV_cfl6.5_consistent")
    s_irs = series_map(op_rows, "OP_2LV_strong_irs_cflstar2.0")
    no_irs = series_map(op_rows, "OP_1LSG_no_irs_cfl2.0_long")

    # Exact alpha = 4.7 deg (damped) -> 4.8 deg (sustained buffet) across all consistent operators
    for m in (base, cfl35, cfl65, s_irs, no_irs):
        assert m[4.7]["status"] != "buffet" and float(m[4.7]["dCL_Q4_ptp"]) < 4e-3
        assert m[4.8]["status"] == "buffet" and float(m[4.8]["dCL_Q4_ptp"]) > 3e-2

    # Pseudo-time WU period scales inversely with CFL at both alpha = 4.8 and 5.4 deg
    assert float(cfl35[4.8]["period_wu"]) > float(base[4.8]["period_wu"]) > float(cfl65[4.8]["period_wu"])
    assert float(cfl35[5.4]["period_wu"]) > float(base[5.4]["period_wu"]) > float(cfl65[5.4]["period_wu"])

    # Physical critical-state invariance under far-field point-vortex BC:
    # alpha_onset shifts by -0.2 deg (4.8 -> 4.6 deg), while pre-onset CL_crit, xs_sonic, and sep_frac match to 4 digits!
    vor = series_map(op_rows, "PH_2LV_vortex_on")
    assert vor[4.5]["status"] != "buffet" and vor[4.6]["status"] == "buffet"
    assert abs(float(vor[4.5]["CL_mean_Q4"]) - float(base[4.7]["CL_mean_Q4"])) < 0.001
    assert abs(float(vor[4.5]["xs_sonic_end"]) - float(base[4.7]["xs_sonic_end"])) < 0.001
    assert abs(float(vor[4.5]["sep_frac_end"]) - float(base[4.7]["sep_frac_end"])) < 1e-4


def test_phase3_figures_and_configs_present() -> None:
    """Verify all reproduced Singh Figures 1-8, synthesis/archival plots, cached plot CSVs, and configs exist."""
    expected_figs = [
        "fig1_m0725_preonset_steady.png",
        "fig2_m0725_buffet_onset.png",
        "fig3_m0725_postonset_buffet.png",
        "fig4_m0775_preonset_steady.png",
        "fig5_m0800_preonset_steady.png",
        "fig6_m0775_buffet_onset.png",
        "fig7_m0800_buffet_onset.png",
        "fig8_buffet_onset_boundary.png",
        "phase3_operator_and_mechanism_audit.png",
        "phase4_wp2_wp4_synthesis.png",
        "phase4_wp5_archival_ablation.png",
        "nal_reference_cl_histories.png",
        "nal_reference_onset_and_amplitude.png",
    ]
    for fname in expected_figs:
        fpath = FIG_DIR / fname
        assert fpath.exists() and fpath.stat().st_size > 50_000, f"Missing or empty figure: {fpath}"

    for csv_name in (
        "fig1_to_fig7_timeseries.csv",
        "m0725_a540_surface_phases.csv",
        "pilot_m0725_timeseries.csv",
        "urans_m0725_timeseries.csv",
    ):
        cpath = EXP_DIR / csv_name
        assert cpath.exists() and cpath.stat().st_size > 10_000, f"Missing plot cache CSV: {cpath}"

    npz_path = EXP_DIR / "m0725_a540_nearfield.npz"
    assert npz_path.exists() and npz_path.stat().st_size > 20_000, f"Missing Fig. 3f nearfield cache: {npz_path}"

    p2_hist = REPO_ROOT / "experiments" / "phase2_steady" / "singh_s1_s5_histories.csv"
    assert p2_hist.exists() and p2_hist.stat().st_size > 20_000, f"Missing Phase 2 S1-S5 history cache: {p2_hist}"

    for mach_tag in ("m0700", "m0725", "m0750", "m0775", "m0800"):
        cfg_path = EXP_DIR / "configs" / f"{mach_tag}_2lv_cwk025.cfg"
        assert cfg_path.exists() and cfg_path.stat().st_size > 100, f"Missing config: {cfg_path}"


def test_clean_checkout_lossless_plot_regeneration(tmp_path: Path) -> None:
    """Verify [B1]: all 6 repo plot scripts regenerate all 18 tracked figures cleanly when build/ is absent."""
    empty_runs = tmp_path / "absent_build_runs"
    out_figs = tmp_path / "regen_figures"
    out_figs.mkdir(parents=True, exist_ok=True)

    scripts = [
        [sys.executable, str(REPO_ROOT / "figures" / "plot_phase2_validation.py"), "--fig-dir", str(out_figs), "--runs-dir", str(empty_runs)],
        [sys.executable, str(REPO_ROOT / "figures" / "plot_phase3_singh_figures.py"), "--fig-dir", str(out_figs), "--runs-dir", str(empty_runs)],
        [sys.executable, str(EXP_DIR / "analyze_pilot_m0725.py"), "--fig-dir", str(out_figs), "--runs-dir", str(empty_runs)],
        [sys.executable, str(REPO_ROOT / "figures" / "plot_phase4_synthesis.py"), "--fig-dir", str(out_figs), "--runs-dir", str(empty_runs)],
        [sys.executable, str(REPO_ROOT / "figures" / "plot_wp5_archival_ablation.py"), "--fig-dir", str(out_figs)],
        [sys.executable, str(REPO_ROOT / "figures" / "plot_nal_reference.py"), "--fig-dir", str(out_figs), "--runs-dir", str(empty_runs)],
    ]
    for cmd in scripts:
        proc = subprocess.run(cmd, cwd=REPO_ROOT, capture_output=True, text=True, check=True)
        combined = proc.stdout + "\n" + proc.stderr
        assert "No artists with labels" not in combined, f"Empty legend warning in {cmd[1]}:\n{combined}"

    all_expected = [
        "phase2_martinelli_jameson_1988.png",
        "phase2_mcdevitt_okuno_cp.png",
        "phase2_singh_s1_s5_steady.png",
        "phase2_ofat_sensitivity.png",
        "phase3_pilot_m0725.png",
        "fig1_m0725_preonset_steady.png",
        "fig2_m0725_buffet_onset.png",
        "fig3_m0725_postonset_buffet.png",
        "fig4_m0775_preonset_steady.png",
        "fig5_m0800_preonset_steady.png",
        "fig6_m0775_buffet_onset.png",
        "fig7_m0800_buffet_onset.png",
        "fig8_buffet_onset_boundary.png",
        "phase3_operator_and_mechanism_audit.png",
        "phase4_wp2_wp4_synthesis.png",
        "phase4_wp5_archival_ablation.png",
        "nal_reference_cl_histories.png",
        "nal_reference_onset_and_amplitude.png",
    ]
    for fname in all_expected:
        regen_p = out_figs / fname
        ref_p = FIG_DIR / fname
        assert regen_p.exists(), f"Clean-checkout plot missing: {regen_p}"
        regen_sz = regen_p.stat().st_size
        ref_sz = ref_p.stat().st_size
        assert regen_sz > 50_000, f"Degraded figure size ({regen_sz} B) for {fname}"
        assert abs(regen_sz - ref_sz) / max(ref_sz, 1) < 0.05, (
            f"Clean-checkout figure {fname} differs in size by >5% ({regen_sz} vs {ref_sz} B)"
        )


def test_cycle_locked_integer_period_windowing_and_fine_preonset_steps() -> None:
    """Verify [B3]: integer-period windowing eliminates sub-period aliasing and M=0.725 uses 0.2 deg steps."""
    sys.path.insert(0, str(EXP_DIR))
    from run_phase3_sweeps import compute_cycle_locked_stats

    # Skewed periodic waveform with exact period T = 780 WU, mean != midpoint, over non-integer total horizon 2450 WU
    wu = np.linspace(0.0, 2450.0, 1634)
    period_true = 780.0
    phase = 2.0 * np.pi * wu / period_true
    cl = 0.6500 + 0.0800 * np.sin(phase) - 0.0250 * np.cos(2.0 * phase)
    stats = compute_cycle_locked_stats(wu, cl)
    assert stats["n_periods_win"] >= 2
    assert abs(stats["period_wu"] - period_true) < 3.0
    assert abs(stats["CL_mean"] - 0.6500) < 3e-4, f"Cycle-locked mean aliased: {stats['CL_mean']}"

    # Verify M0725_2LV_cwk025 0.2-deg pre-onset steps (3.5..4.3) settle cleanly without +0.8-deg jump ringdown
    s_rows = _read_csv(EXP_DIR / "multi_mach_buffet_sweeps.csv")
    m725 = {round(float(r["alpha_deg"]), 2): r for r in s_rows if r["series"] == "M0725_2LV_cwk025"}
    for a_step in (3.5, 3.7, 3.9, 4.1, 4.3):
        assert a_step in m725, f"Missing 0.2-deg pre-onset step alpha={a_step} in M0725_2LV_cwk025"
        assert m725[a_step]["status"] != "buffet"
        assert float(m725[a_step]["dCL_Q4_ptp"]) < 2e-3, f"Unsettled pre-onset ringdown at {a_step} deg"
    for a_post in (4.8, 5.0, 5.4):
        assert int(m725[a_post]["n_periods_win"]) >= 2, f"Expected k>=2 periods at alpha={a_post} deg"


def test_live_transonic_onset_regression_and_b2_divergence_guard(tmp_path: Path) -> None:
    """Verify [B2]/[B4]: live coarse-grid transonic steady vs buffet bifurcation, rel_clips_fine==0, and n_bad guard."""
    solver = _ensure_solver_built()
    grid_path = tmp_path / "cgrid_129x33.x"
    X, Y, _ = generate_cgrid(n_af=48, n_wake=16, n_eta=32, y1=2e-5, r_far=15.0)
    write_binary_grid(grid_path, X, Y, n_wake=16, grid_type="cgrid")

    # 1. Live transonic continuation across pre-onset (2.5 deg) -> post-onset buffet (6.2 deg)
    sweep_dir = tmp_path / "live_transonic_sweep"
    proc = subprocess.run(
        [
            str(solver),
            "--grid", str(grid_path),
            "--out_dir", str(sweep_dir),
            "--mach", "0.725",
            "--reynolds", "1.0e7",
            "--viscous", "true",
            "--turbulent", "true",
            "--bl_cwk", "0.25",
            "--mg_levels", "2",
            "--mg_cycle", "V",
            "--mg_coarse_cfl", "3.5",
            "--mg_prolong_relax", "0.75",
            "--mg_max_rel_change", "0.25",
            "--max_cycles", "550",
            "--res_tol", "0.0",
            "--print_every", "0",
            "--alpha_sweep", "2.50,6.20",
        ],
        cwd=REPO_ROOT,
        check=True,
        capture_output=True,
        text=True,
    )
    assert proc.stdout.count("rel_clips_fine=0") == 2, f"Expected rel_clips_fine=0 on both steps:\n{proc.stdout}"

    h_pre = np.loadtxt(sweep_dir / "alpha_2.50" / "history.csv", delimiter=",", skiprows=1)
    h_post = np.loadtxt(sweep_dir / "alpha_6.20" / "history.csv", delimiter=",", skiprows=1)
    dcl_pre_q3 = float(np.ptp(h_pre[len(h_pre) // 2 : 3 * len(h_pre) // 4, 8]))
    dcl_pre = float(np.ptp(h_pre[3 * len(h_pre) // 4 :, 8]))
    dcl_post_q3 = float(np.ptp(h_post[len(h_post) // 2 : 3 * len(h_post) // 4, 8]))
    dcl_post_q4 = float(np.ptp(h_post[3 * len(h_post) // 4 :, 8]))
    assert dcl_pre < 1.5e-3 and dcl_pre < 0.5 * dcl_pre_q3 and float(h_pre[-1, 3]) < -2.5, (
        f"Pre-onset alpha=2.5 failed to settle: dCL_Q3={dcl_pre_q3}, dCL_Q4={dcl_pre}, logR={h_pre[-1, 3]}"
    )
    assert dcl_post_q4 > 0.015 and dcl_post_q4 > 20.0 * dcl_pre and dcl_post_q4 >= 0.5 * dcl_post_q3, (
        f"Post-onset alpha=6.2 failed to sustain shock buffet: dCL_Q3={dcl_post_q3}, dCL_Q4={dcl_post_q4}"
    )

    # 2. Verify [B2]: extreme unstable CFL triggers n_bad divergence even when check_rel is active on fine grid
    bad_dir = tmp_path / "diverged_check"
    proc_bad = subprocess.run(
        [
            str(solver),
            "--grid", str(grid_path),
            "--out_dir", str(bad_dir),
            "--mach", "0.725",
            "--alpha", "3.5",
            "--reynolds", "1.0e7",
            "--mg_levels", "1",
            "--irs", "false",
            "--cfl", "1.0e7",
            "--mg_max_rel_change", "0.25",
            "--mg_rel_guard_fine", "true",
            "--fmg", "false",
            "--max_cycles", "5",
            "--print_every", "0",
        ],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
    )
    assert proc_bad.returncode != 0 and "diverged" in (proc_bad.stderr + proc_bad.stdout).lower(), (
        "Expected divergence error when check_rel is active under catastrophic step size"
    )


def test_wp2_compact_rfar_grid_metrics_and_1_over_rfar_lift_bound() -> None:
    """Verify WP2.3 ([E6-AGY-f85f064e] & [P4-AGY-f69b18c2]): L0..L3 metric positivity at R_far=6c and O(1/R_far) CL bound."""
    _, _, diag6 = generate_cgrid(
        n_af=96,
        n_wake=64,
        n_eta=64,
        y1=5e-6,
        r_far=6.0,
        te_mode="mod_x4",
        dist_mode="vinokur",
        ds_le=0.0015,
        ds_te=0.0020,
    )
    for lv in range(4):
        assert float(diag6["multigrid_levels"][lv]["min_area"]) > 0.0
        assert int(diag6["multigrid_levels"][lv]["n_nonpositive_cells"]) == 0
    assert float(diag6["wake_cut_max_error"]) < 1e-14
    assert float(diag6["mirror_sym_x_max_error"]) < 1e-14
    assert float(diag6["mirror_sym_y_max_error"]) < 1e-14
    assert float(diag6["bl_min_angle_deg"]) > 80.0

    rows = _read_csv(REPO_ROOT / "experiments" / "phase2_steady" / "rfar_compact_bound.csv")
    assert len(rows) == 36

    for cid, max_err_pct in [("S1", 1.0), ("S4", 1.5), ("S5", 3.8)]:
        sub05 = sorted(
            [r for r in rows if r["case_id"] == cid and abs(float(r["sigma"]) - 0.5) < 1e-3],
            key=lambda r: float(r["r_far_c"]),
        )
        assert [float(r["r_far_c"]) for r in sub05] == [6.0, 8.0, 10.0, 12.0, 15.0, 18.0]
        cls = [float(r["CL"]) for r in sub05]
        # Strict monotonic O(1/R_far) circulation-deficit lift reduction from 18c down to 6c
        for i in range(len(cls) - 1):
            assert cls[i] < cls[i + 1], f"{cid} non-monotonic CL vs R_far: {cls}"
        assert abs(float(sub05[0]["CL_err_singh_pct"])) <= max_err_pct


def test_wp2_m0725_supercritical_hopf_zero_hysteresis() -> None:
    """Verify WP2.2 ([E1]): zero onset-angle hysteresis (4.7 <-> 4.8 deg) on both 2L-V and 1L-SG at M=0.725."""
    rows = _read_csv(EXP_DIR / "hysteresis_m0725.csv")
    assert len(rows) >= 25

    up_2lv = {float(r["alpha_deg"]): r for r in rows if "2L-V" in r["protocol"] and r["direction"] == "upward"}
    dn_2lv = {float(r["alpha_deg"]): r for r in rows if "2L-V" in r["protocol"] and r["direction"] == "downward"}
    assert up_2lv[4.7]["status"] != "buffet" and up_2lv[4.8]["status"] == "buffet"
    assert dn_2lv[4.8]["status"] == "buffet" and dn_2lv[4.7]["status"] != "buffet"
    assert dn_2lv[4.6]["status"] != "buffet" and dn_2lv[4.5]["status"] != "buffet"
    assert abs(float(up_2lv[4.6]["CL_mean"]) - float(dn_2lv[4.6]["CL_mean"])) < 0.001

    up_sg = {float(r["alpha_deg"]): r for r in rows if "1L-SG" in r["protocol"] and r["direction"] == "upward"}
    dn_sg = {float(r["alpha_deg"]): r for r in rows if "1L-SG" in r["protocol"] and r["direction"] == "downward"}
    dn_sg_long = next(r for r in rows if "1L-SG" in r["protocol"] and r["direction"] == "downward_9000WU")
    assert up_sg[4.7]["status"] != "buffet" and up_sg[4.8]["status"] == "buffet"
    assert dn_sg[4.8]["status"] == "buffet"
    assert dn_sg_long["status"] != "buffet" and float(dn_sg_long["dCL_ptp"]) < 4.5e-3
    assert dn_sg[4.6]["status"] != "buffet" and dn_sg[4.5]["status"] != "buffet"


def test_wp2_m0800_9000wu_long_horizon_resolves_s3_transient() -> None:
    """Verify WP2.1 ([E2] & [S3]): 9000-WU integration eliminates the 2.0 deg transient bump and locks >=2 periods."""
    rows = _read_csv(EXP_DIR / "m0800_long_horizon.csv")
    s2_short = {float(r["alpha_deg"]): r for r in rows if "2L-V" in r["protocol"] and "short" in r["horizon"]}
    s2_long = {float(r["alpha_deg"]): r for r in rows if "2L-V" in r["protocol"] and "long" in r["horizon"]}
    sg_short = {float(r["alpha_deg"]): r for r in rows if "1L-SG" in r["protocol"] and "short" in r["horizon"]}
    sg_long = {float(r["alpha_deg"]): r for r in rows if "1L-SG" in r["protocol"] and "long" in r["horizon"]}

    # At alpha = 2.0 deg, 9000-WU integration decays the bubble-touch ringdown by > 25x on both 2L-V and 1L-SG
    assert float(s2_long[2.0]["wu_end"]) >= 8999.0 and float(sg_long[2.0]["wu_end"]) >= 8999.0
    assert float(s2_long[2.0]["dCL_ptp"]) < float(s2_short[2.0]["dCL_ptp"]) / 25.0
    assert float(sg_long[2.0]["dCL_ptp"]) < float(sg_short[2.0]["dCL_ptp"]) / 25.0
    assert float(s2_long[2.0]["dCL_ptp"]) < 1e-4 and float(s2_long[2.1]["dCL_ptp"]) < 1e-4

    # Settled onset at 2.3 deg on 2L-V (k = 6 locked periods) and 2.2-2.3 deg on 1L-SG (k >= 2 periods), matching CL_crit
    assert s2_long[2.2]["status"] != "buffet" and s2_long[2.3]["status"] == "buffet"
    assert int(s2_long[2.3]["n_periods_win"]) >= 4 and float(s2_long[2.3]["dCL_ptp"]) > 0.03
    assert sg_long[2.1]["status"] != "buffet" and sg_long[2.3]["status"] == "buffet"
    assert int(sg_long[2.3]["n_periods_win"]) >= 2 and float(sg_long[2.3]["dCL_ptp"]) > 0.03
    assert abs(float(s2_long[2.2]["CL_mean"]) - float(sg_long[2.1]["CL_mean"])) < 0.001


def test_wp3_coarse_viscous_and_bl_relax_preserve_symmetry_and_steady_fixed_point(tmp_path: Path) -> None:
    """Verify WP3 ([P1-AGY-f69b18c2] & [P2-AGY-f69b18c2]): alpha=0 symmetry and exact S1 steady fixed-point invariance."""
    solver = _ensure_solver_built()
    grid_path = tmp_path / "cgrid_129x33_wp3.x"
    X, Y, _ = generate_cgrid(n_af=48, n_wake=16, n_eta=32, y1=2e-5, r_far=15.0)
    write_binary_grid(grid_path, X, Y, n_wake=16, grid_type="cgrid")

    # 1. Live alpha = 0 deg machine symmetry with --mg_coarse_viscous false, --bl_relax 0.05, and --bl_update_every 3
    sym_dir = tmp_path / "wp3_sym"
    subprocess.run(
        [
            str(solver),
            "--grid", str(grid_path),
            "--out_dir", str(sym_dir),
            "--mach", "0.725",
            "--alpha", "0.0",
            "--reynolds", "1.0e7",
            "--mg_levels", "3",
            "--mg_cycle", "V",
            "--mg_coarse_cfl", "3.5",
            "--mg_prolong_relax", "0.75",
            "--mg_coarse_viscous", "false",
            "--bl_update_every", "3",
            "--bl_relax", "0.05",
            "--fmg", "false",
            "--max_cycles", "40",
            "--print_every", "0",
        ],
        cwd=REPO_ROOT,
        check=True,
    )
    h_sym = np.loadtxt(sym_dir / "history.csv", delimiter=",", skiprows=1)
    assert abs(float(h_sym[-1, 8])) < 1e-13, f"WP3 flags broke alpha=0 CL symmetry: {h_sym[-1, 8]}"
    assert abs(float(h_sym[-1, 12])) < 1e-13, f"WP3 flags broke alpha=0 CM symmetry: {h_sym[-1, 12]}"

    # 2. Verify S1 321x65 steady fixed-point invariance table (|dCL| < 1.5e-5 on 4L-W across Euler-coarse, lag K=10, relax w=0.10)
    inv_rows = {r["case_id"]: r for r in _read_csv(EXP_DIR / "wp3_s1_fixed_point_invariance.csv")}
    for cid, tol in [
        ("S1_euler_coarse_4LW_posguard", 5e-6),
        ("S1_lag_K10_4LW", 6e-6),
        ("S1_relax_w010_4LW", 1.5e-5),
    ]:
        assert float(inv_rows[cid]["abs_dCL_vs_base"]) < tol
        assert float(inv_rows[cid]["log10_res_rho"]) < -3.0


def test_wp3_nal_dlr_mechanism_matrix_m0725() -> None:
    """Verify WP3 ([S1]/[E4]): 15-series M=0.725 mechanism matrix findings on Euler coarse FAS and BL lag/under-relaxation."""
    rows = _read_csv(EXP_DIR / "wp3_nal_dlr_mechanism_m0725.csv")
    assert len(rows) >= 90

    def smap(name: str) -> dict[float, dict[str, str]]:
        return {float(r["alpha_deg"]): r for r in rows if r["series"] == name}

    # 1. 2L-V with convective-only coarse FAS preserves exact 4.7 -> 4.8 deg onset and crash-free execution to 5.4 deg
    a4 = smap("WP3_A4_2LV_euler_coarse_posguard")
    assert a4[4.7]["status"] != "buffet" and a4[4.8]["status"] == "buffet" and a4[5.4]["status"] == "buffet"
    assert abs(float(a4[4.7]["CL_mean_Q4"]) - 0.6695) < 0.001

    # 2. 4L-W + Euler coarse FAS + K=20 BL lag stabilizes 4L-W through 4.7 deg and bifurcates at 4.8 deg
    b4 = smap("WP3_B4_4LW_euler_lag_K20")
    assert b4[4.7]["status"] != "buffet" and float(b4[4.7]["dCL_Q4_ptp"]) < 2e-3
    assert b4[4.8]["status"] == "buffet" and float(b4[4.8]["dCL_Q4_ptp"]) > 0.05

    # 3. Strong BL under-relaxation (omega=0.02) damps dCL(4.8 deg) ~10x without sub-onset noise while mean CL still rolls over
    c1 = smap("WP3_C1_2LV_relax_w025")
    c2 = smap("WP3_C2_2LV_relax_w010")
    c3 = smap("WP3_C3_2LV_relax_w005")
    c4 = smap("WP3_C4_2LV_relax_w002")
    assert float(c1[4.8]["dCL_Q4_ptp"]) > float(c2[4.8]["dCL_Q4_ptp"]) > float(c3[4.8]["dCL_Q4_ptp"]) > float(c4[4.8]["dCL_Q4_ptp"])
    assert float(c4[4.7]["dCL_Q4_ptp"]) < 3e-4 and float(c4[4.8]["dCL_Q4_ptp"]) < 6e-3
    assert float(c4[4.7]["CL_mean_Q4"]) > float(c4[4.8]["CL_mean_Q4"]) > float(c4[5.0]["CL_mean_Q4"]) > float(c4[5.4]["CL_mean_Q4"])


def test_wp4_fine_grid_641x129_metrics_and_critical_state_invariance() -> None:
    """Verify WP4.1 ([E3]): 641x129 grid positivity/orthogonality gates and critical pre-onset CL/p*/xs invariance."""
    _, _, diag = generate_cgrid(
        n_af=192,
        n_wake=128,
        n_eta=128,
        y1=2.5e-6,
        r_far=15.0,
        te_mode="mod_x4",
        dist_mode="vinokur",
        ds_le=0.00075,
        ds_te=0.0010,
    )
    for lv in range(4):
        assert float(diag["multigrid_levels"][lv]["min_area"]) > 0.0
        assert int(diag["multigrid_levels"][lv]["n_nonpositive_cells"]) == 0
    assert float(diag["wake_cut_max_error"]) < 1e-14
    assert float(diag["mirror_sym_x_max_error"]) < 1e-14
    assert float(diag["mirror_sym_y_max_error"]) < 1e-14
    assert float(diag["bl_min_angle_deg"]) > 80.0

    rows = {float(r["alpha_deg"]): r for r in _read_csv(EXP_DIR / "fine_grid_641x129_m0725.csv")}
    assert len(rows) == 10

    # Steady baseline S1 (3.50 deg) settles cleanly within ~1.8% of 321x65
    assert rows[3.5]["status"] == "damped" and float(rows[3.5]["dCL_Q4_raw_ptp"]) < 1e-3
    assert abs(float(rows[3.5]["CL_mean"]) - float(rows[3.5]["CL_321x65"])) / float(rows[3.5]["CL_321x65"]) < 0.02

    # Critical pre-onset state at 4.40 deg decays (Q4 < 5e-3) and matches 321x65 critical CL/p*/xs before 4.50 deg buffet
    assert rows[4.4]["status"] != "buffet" and float(rows[4.4]["dCL_Q4_raw_ptp"]) < 5e-3
    assert float(rows[4.4]["dCL_Q4_raw_ptp"]) < float(rows[4.4]["dCL_Q3_ptp"])
    assert abs(float(rows[4.4]["CL_mean"]) - 0.6695) / 0.6695 < 0.012
    assert abs(float(rows[4.4]["p524_mean"]) - 1.1395) / 1.1395 < 0.002
    assert abs(float(rows[4.4]["xs_sonic_end"]) - 0.4395) < 0.010

    assert rows[4.5]["status"] == "buffet" and float(rows[4.5]["dCL_ptp"]) > 0.12
    assert int(rows[4.5]["n_periods_win"]) >= 2


def test_wp4_bdf2_physical_dual_time_urans_and_live_verification(tmp_path: Path) -> None:
    """Verify WP4.2 ([E3], [P3-AGY-d6278752], [P3-AGY-f69b18c2]): live BDF2 symmetry/restart equivalence & URANS matrix."""
    solver = _ensure_solver_built()
    grid_path = tmp_path / "cgrid_129x33_urans.x"
    X, Y, _ = generate_cgrid(n_af=48, n_wake=16, n_eta=32, y1=2e-5, r_far=15.0)
    write_binary_grid(grid_path, X, Y, n_wake=16, grid_type="cgrid")

    # 1. Live alpha=0 BDF2 dual-time machine symmetry
    sym_dir = tmp_path / "urans_sym"
    subprocess.run(
        [
            str(solver),
            "--grid", str(grid_path),
            "--out_dir", str(sym_dir),
            "--mach", "0.725",
            "--alpha", "0.0",
            "--reynolds", "1.0e7",
            "--mg_levels", "2",
            "--mg_cycle", "V",
            "--mg_coarse_viscous", "false",
            "--fmg", "false",
            "--dual_time_dt", "0.10",
            "--physical_steps", "4",
            "--inner_cycles", "8",
            "--print_every", "0",
        ],
        cwd=REPO_ROOT,
        check=True,
    )
    ph_sym = np.loadtxt(sym_dir / "phys_history.csv", delimiter=",", skiprows=1)
    assert ph_sym.shape[0] == 4
    assert int(ph_sym[0, 3]) == 1 and int(ph_sym[1, 3]) == 2  # BDF1 startup -> BDF2
    assert abs(float(ph_sym[-1, 8])) < 1e-13 and abs(float(ph_sym[-1, 12])) < 1e-13

    # 2. Live bit-exact SGHBDF02 restart continuation equivalence (4 steps vs 2 + 2 steps at alpha=3.5 deg)
    full_dir = tmp_path / "urans_full4"
    seg1_dir = tmp_path / "urans_seg1"
    seg2_dir = tmp_path / "urans_seg2"
    base_args = [
        str(solver),
        "--grid", str(grid_path),
        "--mach", "0.725",
        "--alpha", "3.5",
        "--reynolds", "1.0e7",
        "--mg_levels", "2",
        "--mg_cycle", "V",
        "--mg_coarse_viscous", "false",
        "--fmg", "false",
        "--dual_time_dt", "0.10",
        "--inner_cycles", "6",
        "--inner_res_tol", "0.0",
        "--print_every", "0",
    ]
    subprocess.run([*base_args, "--out_dir", str(full_dir), "--physical_steps", "4"], cwd=REPO_ROOT, check=True)
    subprocess.run([*base_args, "--out_dir", str(seg1_dir), "--physical_steps", "2"], cwd=REPO_ROOT, check=True)
    subprocess.run(
        [*base_args, "--restart", str(seg1_dir / "restart.sav"), "--out_dir", str(seg2_dir), "--physical_steps", "2"],
        cwd=REPO_ROOT,
        check=True,
    )
    ph_full = np.loadtxt(full_dir / "phys_history.csv", delimiter=",", skiprows=1)
    ph_seg2 = np.loadtxt(seg2_dir / "phys_history.csv", delimiter=",", skiprows=1)
    assert int(ph_seg2[0, 3]) == 2  # resumed directly in BDF2 order 2!
    assert abs(float(ph_full[-1, 1]) - float(ph_seg2[-1, 1])) < 1e-14
    assert abs(float(ph_full[-1, 8]) - float(ph_seg2[-1, 8])) < 1e-13
    assert abs(float(ph_full[-1, 9]) - float(ph_seg2[-1, 9])) < 1e-13

    # 3. Quantitative verification of WP4.2 M=0.725 physical URANS campaign
    u_rows = {r["case_id"]: r for r in _read_csv(EXP_DIR / "urans_dual_time_m0725.csv")}
    assert len(u_rows) == 6

    a47 = u_rows["URANS_cwk025_a4.70_dt0.10"]
    a48 = u_rows["URANS_cwk025_a4.80_dt0.10"]
    a50_10 = u_rows["URANS_cwk025_a5.00_dt0.10"]
    a50_05 = u_rows["URANS_cwk025_a5.00_dt0.05"]
    cwk1_48 = u_rows["URANS_cwk100_a4.80_dt0.10"]
    cwk1_50 = u_rows["URANS_cwk100_a5.00_dt0.10"]

    # Exact 0.1-deg onset correspondence (4.70 damped -> 4.80 sustained physical buffet)
    assert a47["status"] == "damped" and float(a47["dCL_ptp"]) < 5e-4
    assert abs(float(a47["CL_mean"]) - 0.6695) < 0.001
    assert a48["status"] == "buffet" and float(a48["dCL_ptp"]) > 0.12 and int(a48["n_periods_win"]) >= 2
    assert 0.25 <= float(a48["f_bar_tp2485"]) <= 0.36

    # Temporal dt* = 0.10 vs 0.05 convergence at alpha = 5.00 deg
    assert a50_10["status"] == "buffet" and a50_05["status"] == "buffet"
    assert int(a50_10["n_periods_win"]) >= 2 and int(a50_05["n_periods_win"]) >= 2
    assert abs(float(a50_10["CL_mean"]) - float(a50_05["CL_mean"])) / float(a50_05["CL_mean"]) < 0.025
    assert abs(float(a50_10["CL_max"]) - float(a50_05["CL_max"])) / float(a50_05["CL_max"]) < 0.005
    assert abs(float(a50_10["dCL_ptp"]) - float(a50_05["dCL_ptp"])) / float(a50_05["dCL_ptp"]) < 0.035
    assert abs(float(a50_10["p524_mean"]) - float(a50_05["p524_mean"])) / float(a50_05["p524_mean"]) < 0.010
    assert 0.28 <= float(a50_10["f_bar_tp2485"]) < float(a50_05["f_bar_tp2485"]) <= 0.40
    assert float(a50_05["median_res_dual_end"]) < float(a50_10["median_res_dual_end"])

    # Swanson-Radespiel C_wk = 1.0 suppresses physical URANS shock buffet as well
    assert cwk1_48["status"] == "damped" and float(cwk1_48["dCL_ptp"]) < 5e-4
    assert cwk1_50["status"] == "damped" and float(cwk1_50["dCL_ptp"]) < 1e-3


def test_wp5_archival_ablation_data_and_plot_regeneration(tmp_path: Path) -> None:
    """Verify WP5 archival-ingredient ablation CSVs (steady, cod1.f causal, buffet) and clean-checkout plot."""
    # 1. Steady lift waterfall on S1/S4/S5 (15 rows)
    steady_rows = _read_csv(EXP_DIR / "wp5_steady_ablation.csv")
    assert len(steady_rows) == 15
    s_map = {(r["variant"], r["case_id"]): r for r in steady_rows}
    for cid in ("S1", "S4", "S5"):
        cl_repo = float(s_map[("V0_repo_cwk100_ck030", cid)]["CL"])
        cl_c7 = float(s_map[("V1_c7_cwk100_ck030", cid)]["CL"])
        cl_ck52 = float(s_map[("V2_c7_cwk100_ck052", cid)]["CL"])
        # Archived c7.inp mesh alone lowers steady CL by > 0.010 across all three targets
        assert cl_repo - cl_c7 > 0.010, f"{cid}: expected c7.inp to lower CL > 0.010 (got {cl_repo - cl_c7:.5f})"
        # C_kleb = 0.52 changes attached steady CL by < 0.001
        assert abs(cl_ck52 - cl_c7) < 0.001

    # 2. Controlled causal ablation on scratch cod1.f at S1 (8 rows)
    f77_rows = {r["mutation"]: r for r in _read_csv(EXP_DIR / "wp5_cod1f_causal_ablation.csv")}
    assert len(f77_rows) == 8
    m1 = f77_rows["M1_cod1f_real8"]
    m6 = f77_rows["M6_cod1f_wall_B1"]
    m7 = f77_rows["M7_cod1f_half_diss"]
    # REAL*8 preserves cod1.f's ~8.4e-4 residual floor and barely moves CL
    assert abs(float(m1["dCL_vs_M0"])) < 5e-4
    assert float(m1["res_final"]) > 5e-4
    # Wall stencil B1 and halved JST dissipation are the dominant steady-lift shifts
    assert float(m6["dCL_vs_M0"]) > 0.004
    assert float(m7["dCL_vs_M0"]) > 0.007

    # 3. Buffet onset & amplitude ablation on c7.inp (28 rows)
    buf_rows = _read_csv(EXP_DIR / "wp5_buffet_ablation.csv")
    assert len(buf_rows) == 28
    b_map = {(r["series"], round(float(r["mach"]), 3), round(float(r["alpha_deg"]), 2)): r for r in buf_rows}
    for s_cwk1 in ("WP5_C1_c7_cwk100_ck030", "WP5_C2_c7_cwk100_ck052", "WP5_C3_c7_archBL_cwk100"):
        for m, a in ((0.725, 4.7), (0.725, 4.8)):
            row = b_map[(s_cwk1, m, a)]
            assert row["status"] == "steady" and float(row["dCL_Q4_ptp"]) < 5e-4
        for m, a in ((0.725, 5.4), (0.800, 2.0), (0.800, 2.3)):
            row = b_map[(s_cwk1, m, a)]
            assert row["status"] != "buffet"
            assert float(row["dCL_Q4_ptp"]) < float(row["dCL_Q3_ptp"])

    # Under physical C_wk=0.25, C_kleb=0.52 shifts buffet earlier (M=0.80 2.0 deg, M=0.725 4.5 deg)
    c4_m80_20 = b_map[("WP5_C4_c7_cwk025_ck052", 0.800, 2.0)]
    c4_m725_45 = b_map[("WP5_C4_c7_cwk025_ck052", 0.725, 4.5)]
    assert c4_m80_20["status"] == "buffet" and float(c4_m80_20["dCL_Q4_ptp"]) > 0.01
    assert c4_m725_45["status"] == "buffet" and float(c4_m725_45["dCL_Q4_ptp"]) > 0.20

    # 4. Clean-checkout plot regeneration into tmp_path + tracked PNG check
    tracked_png = REPO_ROOT / "figures" / "phase4_wp5_archival_ablation.png"
    assert tracked_png.exists() and tracked_png.stat().st_size > 40_000
    out_dir = tmp_path / "wp5_fig"
    proc = subprocess.run(
        [sys.executable, str(REPO_ROOT / "figures" / "plot_wp5_archival_ablation.py"), "--fig-dir", str(out_dir)],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=True,
    )
    combined = proc.stdout + "\n" + proc.stderr
    assert "No artists with labels" not in combined
    regen_png = out_dir / "phase4_wp5_archival_ablation.png"
    assert regen_png.exists() and regen_png.stat().st_size > 40_000


def test_nal_archival_supplement_integrity_and_reference_runs() -> None:
    """Verify verbatim archival SHA-256 provenance, repo-crosswalk completeness, and 13-case NAL cod1.f accuracy."""
    import hashlib

    verbatim_sha256 = [
        ("paper/supplement/nal-code/src/cod1.f", "11d37c1c585a13c26e6ed74524d177381063ee8d119457612d512cf14e67f9b0"),
        ("paper/supplement/nal-code/src/edd.f", "af88ae412b5b69c8fa763a3b866be87981b7f726292c68d729f8cf1ecdb6536d"),
        ("paper/supplement/nal-code/cases/archive_validation_m080/input", "32356376e86c08fd76853dc75416da50cbb44b60fca284a2dca2ac4bdfbd6817"),
        ("paper/supplement/nal-code/cases/archive_validation_m080/rdc7.inp", "eb91cc5251719d097ffc2ffd1f1bdc872af44dc7e19099db0a686d2bf77b0c02"),
        ("paper/supplement/nal-code/cases/archive_validation_m080/c7.inp", "e7df31e0c93359e181322bb7d408f6dc331c5a47a30ddd85aa9a35a8d8e1bc0a"),
        ("paper/supplement/nal-code/cases/archive_saxena_m080/input", "da6e49068a7b12fc617f9e1c46175bdae9d34de895a06358e6f1b0385d31cad6"),
        ("paper/supplement/nal-manuscript/acta_buff.doc", "de3b8889b900c1853fc5e9a4b0db7fa17a8ff0fb4a107b252cbdf27770beacf6"),
        ("paper/supplement/nal-manuscript/buffet.doc", "f8c24f71f942aee00d4ec41a6d2d059cdc30410e3fc46541d69a58875372bc92"),
        ("paper/singh-2001-shock-buffet-onset.pdf", "d004dd9acb9f63ab4488f8d055e22364a28ae0928e0be6dd16caba722c163996"),
    ]
    for rel_path, expected_hash in verbatim_sha256:
        p = REPO_ROOT / rel_path
        assert p.exists(), f"Missing verbatim archival file: {p}"
        actual = hashlib.sha256(p.read_bytes()).hexdigest()
        assert actual == expected_hash, f"Archival provenance SHA-256 mismatch on {rel_path}: {actual} != {expected_hash}"

    plates = list((REPO_ROOT / "paper" / "supplement" / "nal-manuscript" / "figures").glob("*.png"))
    assert len(plates) == 20, f"Expected 20 extracted manuscript figure plates, found {len(plates)}"

    crosswalk = _read_csv(REPO_ROOT / "paper" / "supplement" / "repo-crosswalk.csv")
    assert len(crosswalk) == 19
    assert all(r["status"] in ("match", "differs", "absent") for r in crosswalk)

    nal_dir = REPO_ROOT / "experiments" / "nal_reference"
    nal_rows = _read_csv(nal_dir / "summary.csv")
    assert len(nal_rows) == 13

    singh_cl_targets = {
        "M0725_a3.50": 0.5430,
        "M0725_a4.50": 0.6600,
        "M0725_a4.70": 0.6800,
        "M0725_a4.80": 0.6922,
        "M0725_a5.00": 0.7096,
        "M0725_a5.40": 0.7285,
        "M0775_a2.50": 0.4310,
        "M0775_a2.90": 0.4882,
        "M0775_a3.50": 0.5593,
        "M0800_a1.40": 0.2640,
        "M0800_a1.60": 0.2987,
        "M0800_a2.00": 0.3638,
    }
    for r in nal_rows:
        cname = r["case"]
        assert r["exit_ok"] == "True" and int(r["cycles"]) == 400
        assert (nal_dir / "histories" / f"{cname}.csv").exists()
        assert (nal_dir / "surface" / f"{cname}.csv").exists()
        if cname in singh_cl_targets:
            target = singh_cl_targets[cname]
            err_pct = 100.0 * abs(float(r["CL_mean_2nd_half"]) - target) / target
            assert err_pct <= 0.40, f"NAL cod1.f {cname} CL error {err_pct:.3f}% > 0.40%"


def test_makefile_single_command_entrypoints(tmp_path: Path) -> None:
    """Verify root Makefile (help, grids, run-cfg) and .agents/environment.json bootstrap schema."""
    import json

    env_json = REPO_ROOT / ".agents" / "environment.json"
    assert env_json.exists()
    env_cfg = json.loads(env_json.read_text(encoding="utf-8"))
    assert "uv sync" in env_cfg["install"] and "make build grids" in env_cfg["install"]

    help_proc = subprocess.run(["make", "help"], cwd=REPO_ROOT, capture_output=True, text=True, check=True)
    for target in (
        "make verify",
        "make figures",
        "make run-cfg",
        "make quick-buffet-m0725",
        "make nal-reference",
        "make steady-baselines",
    ):
        assert target in help_proc.stdout

    solver = _ensure_solver_built()
    cli_help = subprocess.run([str(solver), "--help"], cwd=REPO_ROOT, capture_output=True, text=True, check=True)
    assert "Usage: singh_ns" in cli_help.stdout and "--alpha_sweep" in cli_help.stdout

    out_run = tmp_path / "make_run_cfg_s1"
    subprocess.run(
        [
            "make",
            "run-cfg",
            "CFG=experiments/phase2_steady/configs/s1_m0725_a35.cfg",
            f"ARGS=--max_cycles 5 --fmg false --print_every 0 --out_dir {out_run}",
        ],
        cwd=REPO_ROOT,
        check=True,
    )
    assert (out_run / "history.csv").exists()
    assert (REPO_ROOT / "build" / "phase2_grids" / "cgrid_321x65_y5.0e-6_R15_mod_x4_vinokur.x").exists()
    assert (REPO_ROOT / "build" / "phase3_grids" / "cgrid_321x65_y5.0e-6_R15_mod_x4_vinokur.x").exists()

