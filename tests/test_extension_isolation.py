"""Guard: the Hopf extension (Issue #2) must never change the Singh (2001) reproduction.

The extension shares `src/` with the reproduction, but every option it adds must be off by default and
unused by the reproduction's own configs, runners and make targets.
"""

from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SOLVER = REPO_ROOT / "build" / "singh_ns"

# Explicit "extension off" settings; these must equal the solver defaults.
EXTENSION_OFF = ["--mode", "steady", "--smooth_c1", "false", "--sfd_chi", "0", "--jfnk_iters", "0"]
EXTENSION_KEYS = (
    "smooth_c1",
    "smooth_c1_width",
    "smooth_bl_temp",
    "sfd_chi",
    "sfd_delta",
    "jfnk_iters",
    "jfnk_tol",
    "lin_bl_mode",
    "fd_eps",
    "krylov_dim",
    "resolvent_dt",
    "resolvent_steps",
    "fgmres_iters",
    "fgmres_tol",
    "prec_cycles",
    "prop_mode",
    "shift_sigma",
    "shift_omega",
    "polish_iters",
)
EXTENSION_AIRFOILS = (
    "naca0009",
    "naca0010",
    "naca0015",
    "biconvex14",
    "biconvex18",
    "rae2822",
)
EXTENSION_MODES = (
    "dm_multipliers",
    "eps_audit",
    "canonical_test",
)


def _run(out: Path, grid: Path, extra: list[str]) -> dict[str, bytes]:
    env = {**os.environ, "OMP_NUM_THREADS": "1"}
    subprocess.run(
        [str(SOLVER), "--grid", str(grid), "--out_dir", str(out), "--mach", "0.725", "--alpha", "4.5",
         "--reynolds", "1e7", "--bl_cwk", "0.25", "--bl_ckleb", "0.30", "--max_cycles", "40", *extra],
        env=env, capture_output=True, text=True, check=True,
    )
    return {name: (out / name).read_bytes() for name in ("history.csv", "surface.csv", "restart.sav")}


def test_extension_options_are_off_by_default(tmp_path: Path) -> None:
    """Default run is byte-identical to one with the extension explicitly off, and differs when it is on."""
    assert SOLVER.exists(), f"Solver binary missing at {SOLVER}"
    grid = tmp_path / "grid.x"
    subprocess.run([sys.executable, str(REPO_ROOT / "grids" / "generate_cgrid.py"), "--out", str(grid)],
                   capture_output=True, text=True, check=True)
    default = _run(tmp_path / "default", grid, [])
    assert default == _run(tmp_path / "off", grid, EXTENSION_OFF)
    # Sensitivity check: the comparison above would notice a flipped default.
    for name, on in (("smooth", ["--smooth_c1", "true"]), ("sfd", ["--sfd_chi", "0.45", "--sfd_delta", "8"]),
                     ("jfnk", ["--jfnk_iters", "1"])):
        assert _run(tmp_path / name, grid, on)["restart.sav"] != default["restart.sav"], name


def test_reproduction_files_do_not_use_the_extension() -> None:
    """Reproduction configs, runners, plots and make targets never reference the extension."""
    files = [p for d in ("phase2_steady", "phase3_buffet", "nal_reference")
             for p in (REPO_ROOT / "experiments" / d).rglob("*") if p.suffix in (".py", ".cfg")]
    files += (REPO_ROOT / "figures").glob("*.py")
    assert len(files) > 10
    pattern = re.compile(
        r"hopf_extension|extension-hopf|extension_hopf|SinghHopfFormal"
        r"|--mode(?:[=\s]+|[\"']\s*,\s*[\"'])[\"']?stability\b"
        r"|(?:^\s*mode\s*=\s*|[\"']mode[\"']\s*:\s*)[\"']?stability\b"
        r"|\b("
        + "|".join((*EXTENSION_KEYS, *EXTENSION_AIRFOILS, *EXTENSION_MODES))
        + r")\b",
        flags=re.MULTILINE,
    )
    for path in files:
        hit = pattern.search(path.read_text())
        assert hit is None, f"{path.relative_to(REPO_ROOT)} uses the extension: {hit.group(0)}"
    for leak in ("extension_hopf", "SinghHopfFormal", "--mode stability", 'mode = "stability"', "dm_multipliers"):
        assert pattern.search(leak) is not None, f"isolation regex missed: {leak}"
    for safe in ('open(p, mode="r")', "# coarse-level stability", "--mode steady"):
        assert pattern.search(safe) is None, f"isolation regex false positive: {safe}"

    makefile = (REPO_ROOT / "Makefile").read_text()
    for target in ("figures", "reproduce-all"):
        rule = re.search(rf"^{target}:.*\n(?:\t.*\n)*", makefile, flags=re.M)
        assert rule is not None and "hopf" not in rule.group(0), f"make {target} pulls in the extension"
