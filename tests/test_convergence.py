"""Phase 1 Gate 5: Steady transonic convergence (>=5 orders) and SG vs. MG equivalence."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
SOLVER_BIN = REPO_ROOT / "build" / "singh_ns"
sys.path.insert(0, str(REPO_ROOT / "grids"))

from generate_cgrid import generate_cgrid, write_binary_grid


def ensure_solver_built() -> Path:
    if not SOLVER_BIN.exists():
        subprocess.run(["cmake", "-S", "src", "-B", "build"], cwd=REPO_ROOT, check=True)
        subprocess.run(["cmake", "--build", "build", "-j4"], cwd=REPO_ROOT, check=True)
    return SOLVER_BIN


def load_surface_cp(path: Path) -> np.ndarray:
    with open(path) as f:
        rows = [line.strip().split(",") for line in f.readlines()[1:]]
    return np.array([float(r[5]) for r in rows])


def test_steady_transonic_5_order_convergence_and_mg_sg_equivalence(tmp_path: Path) -> None:
    """Steady transonic baseline (M=0.725, alpha=3.5 deg, Re=1e7) on 321x65:
    1) >= 5.0 orders of magnitude residual drop with 4-level W-cycle MG.
    2) Engineering accuracy (< 1.5% CL) within 60 MG cycles.
    3) 4L-W MG, 4L-V MG, and 1L single-grid agree to |dCL| < 1e-4 and max|dCp| < 1e-4.
    """
    solver = ensure_solver_built()
    grid_path = tmp_path / "naca0012_321x65.x"
    X, Y, _ = generate_cgrid(n_af=96, n_wake=64, n_eta=64, y1=5e-6, r_far=15.0)
    write_binary_grid(grid_path, X, Y, n_wake=64, grid_type="cgrid")

    # 1. 4-level W-cycle multigrid (cold start, no FMG so full >= 5 order drop is audited cleanly)
    out_w = tmp_path / "s1_4lw"
    subprocess.run(
        [
            str(solver),
            "--grid", str(grid_path),
            "--out_dir", str(out_w),
            "--mach", "0.725",
            "--alpha", "3.5",
            "--re", "1e7",
            "--mg_levels", "4",
            "--mg_cycle", "W",
            "--fmg", "false",
            "--max_cycles", "550",
            "--print_every", "100",
            "--res_tol", "1e-7",
        ],
        cwd=REPO_ROOT,
        check=True,
        capture_output=True,
        text=True,
    )
    hist_w = np.loadtxt(out_w / "history.csv", delimiter=",", skiprows=1)
    log_drop_w = float(hist_w[-1, 3])
    cl_w = float(hist_w[-1, 8])
    cp_w = load_surface_cp(out_w / "surface.csv")

    assert log_drop_w <= -5.0, f"Expected >= 5 orders drop, got {log_drop_w:.3f}"

    # Engineering accuracy (< 1.5% CL) reached within 60 cycles
    cl_at_60 = float(hist_w[59, 8])
    assert abs(cl_at_60 - cl_w) / abs(cl_w) < 0.015, (
        f"Engineering accuracy not reached by cycle 60: CL(60)={cl_at_60:.5f} vs final {cl_w:.5f}"
    )

    # 2. 4-level V-cycle independent cold-start run
    out_v = tmp_path / "s1_4lv"
    subprocess.run(
        [
            str(solver),
            "--grid", str(grid_path),
            "--out_dir", str(out_v),
            "--mach", "0.725",
            "--alpha", "3.5",
            "--re", "1e7",
            "--mg_levels", "4",
            "--mg_cycle", "V",
            "--fmg", "false",
            "--max_cycles", "550",
            "--print_every", "200",
            "--res_tol", "1e-7",
        ],
        cwd=REPO_ROOT,
        check=True,
        capture_output=True,
        text=True,
    )
    hist_v = np.loadtxt(out_v / "history.csv", delimiter=",", skiprows=1)
    cl_v = float(hist_v[-1, 8])
    cp_v = load_surface_cp(out_v / "surface.csv")
    assert abs(cl_w - cl_v) < 1e-4, f"W-cycle vs V-cycle CL diff: {abs(cl_w - cl_v):.3e}"
    assert float(np.max(np.abs(cp_w - cp_v))) < 1e-3

    # 3. Single-grid fixed-point invariance check on 321x65 (restarted from 4L-W MG for 500 SG steps)
    out_sg = tmp_path / "s1_sg_verify"
    subprocess.run(
        [
            str(solver),
            "--grid", str(grid_path),
            "--restart", str(out_w / "restart.sav"),
            "--out_dir", str(out_sg),
            "--mach", "0.725",
            "--alpha", "3.5",
            "--re", "1e7",
            "--mg_levels", "1",
            "--fmg", "false",
            "--max_cycles", "500",
            "--print_every", "250",
            "--res_tol", "1e-10",
        ],
        cwd=REPO_ROOT,
        check=True,
        capture_output=True,
        text=True,
    )
    hist_sg = np.loadtxt(out_sg / "history.csv", delimiter=",", skiprows=1)
    cl_sg = float(hist_sg[-1, 8])
    cp_sg = load_surface_cp(out_sg / "surface.csv")
    assert abs(cl_w - cl_sg) < 1e-4, f"321x65 MG vs SG fixed-point CL drift: {abs(cl_w - cl_sg):.3e}"
    assert float(np.max(np.abs(cp_w - cp_sg))) < 1e-4, (
        f"321x65 MG vs SG fixed-point Cp drift: {np.max(np.abs(cp_w - cp_sg)):.3e}"
    )


def test_independent_cold_start_sg_vs_mg_equivalence(tmp_path: Path) -> None:
    """Independent cold-start 3-level W-cycle MG vs 1-level single-grid on 161x33 transonic RANS
    (M=0.725, alpha=2.0 deg, Re=1e7, both initialized from uniform freestream) must converge
    >= 5 orders and match to |dCL| < 1e-4 and max|dCp| < 1e-4.
    """
    solver = ensure_solver_built()
    grid_path = tmp_path / "naca0012_161x33.x"
    X, Y, _ = generate_cgrid(n_af=48, n_wake=32, n_eta=32, y1=2e-5, r_far=15.0)
    write_binary_grid(grid_path, X, Y, n_wake=32, grid_type="cgrid")

    out_mg = tmp_path / "cold_mg"
    out_sg = tmp_path / "cold_sg"
    common = [
        str(solver),
        "--grid", str(grid_path),
        "--mach", "0.725",
        "--alpha", "2.0",
        "--re", "1e7",
        "--fmg", "false",
        "--res_tol", "1e-7",
    ]

    subprocess.run(
        common + ["--out_dir", str(out_mg), "--mg_levels", "3", "--mg_cycle", "W",
                  "--max_cycles", "500", "--print_every", "250"],
        cwd=REPO_ROOT,
        check=True,
        capture_output=True,
        text=True,
    )
    subprocess.run(
        common + ["--out_dir", str(out_sg), "--mg_levels", "1",
                  "--max_cycles", "8000", "--print_every", "2000"],
        cwd=REPO_ROOT,
        check=True,
        capture_output=True,
        text=True,
    )

    hist_mg = np.loadtxt(out_mg / "history.csv", delimiter=",", skiprows=1)
    hist_sg = np.loadtxt(out_sg / "history.csv", delimiter=",", skiprows=1)
    cl_mg = float(hist_mg[-1, 8])
    cl_sg = float(hist_sg[-1, 8])
    cp_mg = load_surface_cp(out_mg / "surface.csv")
    cp_sg = load_surface_cp(out_sg / "surface.csv")

    assert float(hist_mg[-1, 3]) <= -5.0
    assert float(hist_sg[-1, 3]) <= -5.0
    assert abs(cl_mg - cl_sg) < 1e-4, f"Cold-start MG ({cl_mg:.6f}) vs SG ({cl_sg:.6f}) diff={abs(cl_mg-cl_sg):.3e}"
    assert float(np.max(np.abs(cp_mg - cp_sg))) < 1e-4, (
        f"Cold-start MG vs SG max|dCp| = {np.max(np.abs(cp_mg - cp_sg)):.3e}"
    )
