"""Phase 1 Gate 4: Independent inviscid, laminar, Blasius, and Baldwin-Lomax verification tests."""

from __future__ import annotations

import struct
import subprocess
import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
SOLVER_BIN = REPO_ROOT / "build" / "singh_ns"
sys.path.insert(0, str(REPO_ROOT / "grids"))

from generate_cgrid import generate_cgrid, generate_flat_plate_grid, write_binary_grid


def ensure_solver_built() -> Path:
    if not SOLVER_BIN.exists():
        subprocess.run(["cmake", "-S", "src", "-B", "build"], cwd=REPO_ROOT, check=True)
        subprocess.run(["cmake", "--build", "build", "-j4"], cwd=REPO_ROOT, check=True)
    return SOLVER_BIN


def read_field_binary(path: Path) -> tuple[int, int, np.ndarray]:
    with open(path, "rb") as f:
        magic = f.read(8)
        assert magic == b"SGHFLD01"
        ni, nj, nf = struct.unpack("<iii", f.read(12))
        arr = np.frombuffer(f.read(), dtype="<f8").reshape((nf, nj, ni)).copy()
    return ni, nj, arr


def test_inviscid_naca0012_thomas_salas_vortex_bc(tmp_path: Path) -> None:
    """Inviscid NACA 0012 (M=0.80, alpha=1.25 deg) vs Thomas & Salas (1986) & Swanson & Turkel (1987)."""
    solver = ensure_solver_built()
    grid_path = tmp_path / "naca_inv_321x65.x"
    X, Y, _ = generate_cgrid(n_af=96, n_wake=64, n_eta=64, y1=1e-3, r_far=15.0)
    write_binary_grid(grid_path, X, Y, n_wake=64, grid_type="cgrid")

    results = {}
    for vortex in ("true", "false"):
        out_dir = tmp_path / f"ts86_vortex_{vortex}"
        subprocess.run(
            [
                str(solver),
                "--grid", str(grid_path),
                "--out_dir", str(out_dir),
                "--mach", "0.80",
                "--alpha", "1.25",
                "--viscous", "false",
                "--turbulent", "false",
                "--farfield_vortex", vortex,
                "--fmg", "false",
                "--max_cycles", "250",
                "--print_every", "100",
                "--res_tol", "1e-9",
            ],
            cwd=REPO_ROOT,
            check=True,
            capture_output=True,
            text=True,
        )
        hist = np.loadtxt(out_dir / "history.csv", delimiter=",", skiprows=1)
        results[vortex] = {
            "log_drop": float(hist[-1, 3]),
            "CL": float(hist[-1, 8]),
            "CD": float(hist[-1, 9]),
        }

    # Convergence check
    assert results["true"]["log_drop"] <= -5.0
    assert results["false"]["log_drop"] <= -5.0

    # Thomas & Salas (1986, Fig. 6): CL = 0.358, CD = 0.0226
    # Swanson & Turkel (1987, Table I, Martinelli Eq. 17): CL = 0.3567, CD = 0.0234
    cl_on = results["true"]["CL"]
    cd_on = results["true"]["CD"]
    assert abs(cl_on - 0.3567) / 0.3567 < 0.02, f"Inviscid CL={cl_on:.5f} outside 2% of 0.3567"
    assert abs(cd_on - 0.0226) / 0.0226 < 0.04, f"Inviscid CD={cd_on:.5f} outside 4% of 0.0226"

    # Thomas & Salas (1986, Fig. 3): omitting point-vortex BC at R_far=15c drops CL by ~7-8%
    cl_off = results["false"]["CL"]
    rel_drop = (cl_on - cl_off) / cl_on
    assert 0.05 < rel_drop < 0.11, f"Expected ~7-8% vortex BC lift shift, got {rel_drop*100:.2f}%"


def test_laminar_naca0012_re5000_swanson_turkel(tmp_path: Path) -> None:
    """Laminar NACA 0012 (M=0.50, Re=5000, alpha=0) vs Swanson & Turkel (1987) sep @ x/c ~ 0.811."""
    solver = ensure_solver_built()
    grid_path = tmp_path / "naca_lam_321x65.x"
    X, Y, _ = generate_cgrid(n_af=96, n_wake=64, n_eta=64, y1=2e-4, r_far=15.0)
    write_binary_grid(grid_path, X, Y, n_wake=64, grid_type="cgrid")

    out_dir = tmp_path / "lam_re5000"
    subprocess.run(
        [
            str(solver),
            "--grid", str(grid_path),
            "--out_dir", str(out_dir),
            "--mach", "0.50",
            "--alpha", "0.0",
            "--re", "5000",
            "--viscous", "true",
            "--turbulent", "false",
            "--fmg", "false",
            "--max_cycles", "300",
            "--print_every", "100",
            "--res_tol", "1e-9",
            "--write_field", "true",
        ],
        cwd=REPO_ROOT,
        check=True,
        capture_output=True,
        text=True,
    )

    hist = np.loadtxt(out_dir / "history.csv", delimiter=",", skiprows=1)
    assert float(hist[-1, 3]) <= -5.0
    assert abs(float(hist[-1, 8])) < 1e-10
    cd = float(hist[-1, 9])
    assert 0.053 < cd < 0.058, f"Laminar Re=5000 CD={cd:.5f} outside [0.053, 0.058]"

    with open(out_dir / "surface.csv") as f:
        rows = [line.strip().split(",") for line in f.readlines()[1:]]
    up = [r for r in rows if r[1] == "upper"]
    lo = [r for r in rows if r[1] == "lower"][::-1]
    xs = np.array([float(r[2]) for r in up])
    cfs_u = np.array([float(r[6]) for r in up])
    cfs_l = np.array([float(r[6]) for r in lo])
    cps_u = np.array([float(r[5]) for r in up])

    # Exact symmetry of Cf on separated airfoil
    assert np.max(np.abs(cfs_u - cfs_l)) < 1e-10

    # Symmetric laminar separation near x/c = 0.811 (Swanson & Turkel 1987)
    neg = np.where((xs > 0.3) & (cfs_u < 0.0))[0]
    assert len(neg) > 0, "Expected laminar separation on aft airfoil"
    k = int(neg[0])
    x_sep = xs[k - 1] + (0.0 - cfs_u[k - 1]) * (xs[k] - xs[k - 1]) / (cfs_u[k] - cfs_u[k - 1])
    assert 0.79 <= x_sep <= 0.83, f"Laminar separation x_sep={x_sep:.4f} outside [0.79, 0.83]"

    # Zero trailing-edge pressure recovery (Cp remains negative at TE)
    assert cps_u[-1] < 0.0, f"Expected no TE pressure recovery, got Cp_TE={cps_u[-1]:.4f}"

    # Symmetric wake recirculation bubble behind TE
    ni, nj, arr = read_field_binary(out_dir / "field.bin")
    xc = arr[0]
    u = arr[3]
    xw = xc[0, 256:]
    uw = u[0, 256:]
    neg_w = np.where(uw < 0.0)[0]
    assert len(neg_w) >= 5, "Expected wake recirculation bubble behind TE"
    x_reatt = float(xw[neg_w[-1]])
    assert 1.05 <= x_reatt <= 1.30, f"Unexpected wake bubble length x_reatt={x_reatt:.4f}"


def test_flat_plate_blasius_cf(tmp_path: Path) -> None:
    """Laminar flat plate (M=0.20, Re=1e5) Cf(x) vs exact Blasius 0.664 / sqrt(Re_x)."""
    solver = ensure_solver_built()
    grid_path = tmp_path / "fp_blasius.x"
    X, Y, _ = generate_flat_plate_grid(n_pre=16, n_plate=80, n_eta=64, x_min=-0.5, x_max=1.0, y_max=1.0, y1=1e-4)
    write_binary_grid(grid_path, X, Y, n_wake=16, grid_type="flat_plate")

    out_dir = tmp_path / "blasius"
    subprocess.run(
        [
            str(solver),
            "--grid", str(grid_path),
            "--out_dir", str(out_dir),
            "--mach", "0.20",
            "--alpha", "0.0",
            "--re", "1e5",
            "--viscous", "true",
            "--turbulent", "false",
            "--k4", "0.004",
            "--jst_wall", "B3",
            "--fmg", "false",
            "--max_cycles", "400",
            "--print_every", "200",
            "--res_tol", "1e-9",
        ],
        cwd=REPO_ROOT,
        check=True,
        capture_output=True,
        text=True,
    )

    hist = np.loadtxt(out_dir / "history.csv", delimiter=",", skiprows=1)
    assert float(hist[-1, 3]) <= -4.5

    with open(out_dir / "surface.csv") as f:
        rows = [line.strip().split(",") for line in f.readlines()[1:]]
    xb = np.array([float(r[2]) for r in rows])
    cfb = np.array([float(r[6]) for r in rows])
    blasius = 0.664 / np.sqrt(1e5 * np.maximum(xb, 1e-12))

    mask = (xb >= 0.15) & (xb <= 0.90)
    rel_err = (cfb[mask] - blasius[mask]) / blasius[mask]
    l2_rel = float(np.sqrt(np.mean(rel_err**2)))
    assert l2_rel < 0.035, f"Blasius Cf L2 relative error too large: {l2_rel*100:.2f}%"


def test_turbulent_re1e7_baldwin_lomax_diagnostics(tmp_path: Path) -> None:
    """Turbulent Re=1e7 NACA 0012 (M=0.725, alpha=3.5 deg): y+ ~ 1, healthy mu_t, zero freestream mu_t."""
    solver = ensure_solver_built()
    grid_path = tmp_path / "naca0012_321x65.x"
    X, Y, _ = generate_cgrid(n_af=96, n_wake=64, n_eta=64, y1=5e-6, r_far=15.0)
    write_binary_grid(grid_path, X, Y, n_wake=64, grid_type="cgrid")

    out_dir = tmp_path / "turb_bl_diag"
    subprocess.run(
        [
            str(solver),
            "--grid", str(grid_path),
            "--out_dir", str(out_dir),
            "--mach", "0.725",
            "--alpha", "3.5",
            "--re", "1e7",
            "--viscous", "true",
            "--turbulent", "true",
            "--fmg", "true",
            "--max_cycles", "150",
            "--print_every", "50",
            "--res_tol", "1e-9",
            "--write_field", "true",
        ],
        cwd=REPO_ROOT,
        check=True,
        capture_output=True,
        text=True,
    )

    with open(out_dir / "surface.csv") as f:
        rows = [line.strip().split(",") for line in f.readlines()[1:]]
    up = [r for r in rows if r[1] == "upper"]
    xs = np.array([float(r[2]) for r in up])
    cfs = np.array([float(r[6]) for r in up])
    yplus = np.array([float(r[7]) for r in up])
    mut_max = np.array([float(r[8]) for r in up])

    # First cell center y+ ~ 1 (target [0.3, 2.0])
    med_yp = float(np.median(yplus))
    assert 0.3 <= med_yp <= 2.0, f"Unexpected median wall y+ = {med_yp:.3f}"
    assert float(np.max(yplus)) < 3.0

    # Healthy turbulent eddy viscosity inside boundary layer (O(200..2500))
    peak_mut = float(np.max(mut_max))
    assert 200.0 <= peak_mut <= 3000.0, f"Unexpected peak mu_t/mu_inf = {peak_mut:.1f}"

    # Pre-shock turbulent boundary layer cleanly attached (Cf > 0.002 on x in [0.05, 0.25])
    pre = (xs >= 0.05) & (xs <= 0.25)
    assert np.all(cfs[pre] > 0.002), "Unexpected pre-shock skin friction drop"

    # Zero spurious eddy viscosity in inviscid outer freestream (excluding the turbulent wake)
    ni, nj, arr = read_field_binary(out_dir / "field.bin")
    xc, yc, mut = arr[0], arr[1], arr[7]
    upstream_mask = xc < -0.5
    far_vert_mask = np.abs(yc) > 2.0
    max_upstream_mut = float(np.max(mut[upstream_mask]))
    max_far_vert_mut = float(np.max(mut[far_vert_mask]))
    assert max_upstream_mut < 1e-6, f"Spurious mu_t upstream of airfoil: {max_upstream_mut:.4e}"
    assert max_far_vert_mut < 1e-2, f"Spurious mu_t in far vertical freestream: {max_far_vert_mut:.4e}"
