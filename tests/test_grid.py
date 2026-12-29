"""Phase 1 Gate 1: Grid quality, positivity, GCL, wake-cut, symmetry & MG divisibility tests."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "grids"))

from generate_cgrid import (
    compute_level_metrics,
    generate_cgrid,
    generate_flat_plate_grid,
    read_binary_grid,
    write_binary_grid,
)


def test_default_321x65_cgrid_all_gates(tmp_path: Path) -> None:
    X, Y, diag = generate_cgrid(n_af=96, n_wake=64, n_eta=64, y1=5e-6, r_far=15.0)

    # Exact dimensions and 4-level multigrid divisibility
    assert X.shape == (321, 65)
    assert Y.shape == (321, 65)
    assert len(diag["multigrid_levels"]) == 4
    expected_shapes = [(321, 65), (161, 33), (81, 17), (41, 9)]
    for lvl_info, (ni, nj) in zip(diag["multigrid_levels"], expected_shapes):
        assert (lvl_info["ni_nodes"], lvl_info["nj_nodes"]) == (ni, nj)
        assert lvl_info["n_nonpositive_cells"] == 0, f"Non-positive cells on level {lvl_info['level']}"
        assert lvl_info["min_area"] > 0.0
        assert lvl_info["gcl_max_error"] < 1e-14
        assert lvl_info["min_interior_angle_deg"] > 20.0

    # Level 0 tighter quality assertions
    assert diag["multigrid_levels"][0]["min_interior_angle_deg"] > 35.0
    assert diag["bl_min_angle_deg"] > 75.0

    # Exact wake-cut coincidence and mirror symmetry
    assert diag["wake_cut_max_error"] < 1e-15
    assert diag["mirror_sym_x_max_error"] < 1e-15
    assert diag["mirror_sym_y_max_error"] < 1e-15

    # Wall spacing y1 and stretching ratio
    assert abs(diag["y1_min_airfoil"] - 5e-6) / 5e-6 < 1e-3
    assert abs(diag["y1_max_airfoil"] - 5e-6) / 5e-6 < 1e-3
    assert diag["max_normal_stretch_ratio"] <= 1.28

    # Binary write/read roundtrip bit-exact
    grid_file = tmp_path / "test_321x65.x"
    write_binary_grid(grid_file, X, Y, n_wake=64, grid_type="cgrid")
    Xr, Yr, nw, gtype = read_binary_grid(grid_file)
    assert nw == 64
    assert gtype == "cgrid"
    assert np.array_equal(X, Xr)
    assert np.array_equal(Y, Yr)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"y1": 1e-6, "r_far": 15.0},
        {"y1": 1e-5, "r_far": 15.0},
        {"y1": 5e-6, "r_far": 12.0},
        {"y1": 5e-6, "r_far": 18.0},
        {"te_mode": "tmr_scaled"},
        {"dist_mode": "cosine"},
        {"dist_mode": "cosine_blend"},
    ],
)
def test_cgrid_sensitivity_variants(kwargs: dict) -> None:
    X, Y, diag = generate_cgrid(**kwargs)
    assert X.shape == (321, 65)
    for lvl in diag["multigrid_levels"]:
        assert lvl["n_nonpositive_cells"] == 0
        assert lvl["gcl_max_error"] < 1e-14
    assert diag["wake_cut_max_error"] < 1e-15
    assert diag["mirror_sym_y_max_error"] < 1e-15
    assert diag["max_normal_stretch_ratio"] <= 1.28


def test_flat_plate_grid_metrics() -> None:
    X, Y, diag = generate_flat_plate_grid()
    m = compute_level_metrics(X, Y)
    assert m["n_nonpositive_cells"] == 0
    assert m["gcl_max_error"] < 1e-14
    assert abs(m["min_interior_angle_deg"] - 90.0) < 1e-10
