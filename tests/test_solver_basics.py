"""Phase 1 Gates 2 & 3: Freestream preservation, alpha=0 turbulent symmetry, and restart fidelity."""

from __future__ import annotations

import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
SOLVER_BIN = REPO_ROOT / "build" / "singh_ns"
sys.path.insert(0, str(REPO_ROOT / "grids"))

from generate_cgrid import generate_cgrid, write_binary_grid


def ensure_solver_built() -> Path:
    if not SOLVER_BIN.exists():
        subprocess.run(["cmake", "-S", "src", "-B", "build"], cwd=REPO_ROOT, check=True)
        subprocess.run(["cmake", "--build", "build", "-j4"], cwd=REPO_ROOT, check=True)
    return SOLVER_BIN


@pytest.fixture(scope="module")
def default_grid(tmp_path_factory: pytest.TempPathFactory) -> Path:
    grid_path = tmp_path_factory.mktemp("grids") / "naca0012_321x65.x"
    X, Y, _ = generate_cgrid(n_af=96, n_wake=64, n_eta=64, y1=5e-6, r_far=15.0)
    write_binary_grid(grid_path, X, Y, n_wake=64, grid_type="cgrid")
    return grid_path


@pytest.mark.parametrize("viscous", ["true", "false"])
def test_freestream_preservation(default_grid: Path, viscous: str) -> None:
    solver = ensure_solver_built()
    proc = subprocess.run(
        [
            str(solver),
            "--grid", str(default_grid),
            "--mach", "0.725",
            "--alpha", "3.5",
            "--re", "1e7",
            "--viscous", viscous,
            "--freestream_check",
        ],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=True,
    )
    m = re.search(r"FREESTREAM_CHECK\s+(.*)", proc.stdout)
    assert m is not None, f"Missing FREESTREAM_CHECK line:\n{proc.stdout}"
    metrics = dict(tok.split("=") for tok in m.group(1).split())
    metrics = {k: float(v) for k, v in metrics.items()}

    assert metrics["qc_max"] < 1e-13
    assert metrics["qv_max"] < 1e-13
    assert metrics["d_max"] < 1e-13
    assert metrics["r_max"] < 1e-13
    assert metrics["r_l2"] < 1e-14
    assert metrics["int_j2_max"] < 1e-13


def test_zero_incidence_turbulent_symmetry(default_grid: Path, tmp_path: Path) -> None:
    solver = ensure_solver_built()
    out_dir = tmp_path / "sym_alpha0"
    subprocess.run(
        [
            str(solver),
            "--grid", str(default_grid),
            "--out_dir", str(out_dir),
            "--mach", "0.725",
            "--alpha", "0.0",
            "--re", "1e7",
            "--viscous", "true",
            "--turbulent", "true",
            "--mg_levels", "4",
            "--mg_cycle", "W",
            "--fmg", "false",
            "--max_cycles", "150",
            "--print_every", "50",
            "--res_tol", "1e-10",
        ],
        cwd=REPO_ROOT,
        check=True,
        capture_output=True,
        text=True,
    )

    hist = np.loadtxt(out_dir / "history.csv", delimiter=",", skiprows=1)
    final_cl = float(hist[-1, 8])
    final_cd = float(hist[-1, 9])
    log_drop = float(hist[-1, 3])

    assert abs(final_cl) < 1e-10, f"Asymmetric lift at alpha=0: CL={final_cl:.3e}"
    assert 0.006 < final_cd < 0.011, f"Unexpected turbulent zero-lift drag: CD={final_cd:.6f}"
    assert log_drop < -3.0, f"Insufficient convergence on alpha=0 symmetry check: logR={log_drop:.3f}"

    # Verify exact upper/lower surface Cp and Cf mirror symmetry
    with open(out_dir / "surface.csv") as f:
        rows = [line.strip().split(",") for line in f.readlines()[1:]]
    lo = [r for r in rows if r[1] == "lower"][::-1]
    up = [r for r in rows if r[1] == "upper"]
    assert len(lo) == len(up) == 96

    cp_diff = max(abs(float(a[5]) - float(b[5])) for a, b in zip(lo, up))
    cf_diff = max(abs(float(a[6]) - float(b[6])) for a, b in zip(lo, up))
    assert cp_diff < 1e-10, f"Upper/lower Cp asymmetry: {cp_diff:.3e}"
    assert cf_diff < 1e-10, f"Upper/lower Cf asymmetry: {cf_diff:.3e}"

    # Verify binary .sav restart reproduces identical state immediately
    out_restart = tmp_path / "sym_restart"
    subprocess.run(
        [
            str(solver),
            "--grid", str(default_grid),
            "--restart", str(out_dir / "restart.sav"),
            "--out_dir", str(out_restart),
            "--mach", "0.725",
            "--alpha", "0.0",
            "--re", "1e7",
            "--fmg", "false",
            "--max_cycles", "5",
            "--print_every", "5",
            "--res_tol", "0.0",
        ],
        cwd=REPO_ROOT,
        check=True,
        capture_output=True,
        text=True,
    )
    hist_r = np.loadtxt(out_restart / "history.csv", delimiter=",", skiprows=1)
    assert abs(float(hist_r[-1, 8])) < 1e-10
    assert abs(float(hist_r[-1, 9]) - final_cd) < 1e-5
