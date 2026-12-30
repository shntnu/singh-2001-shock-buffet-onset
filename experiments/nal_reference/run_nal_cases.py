"""Run Singh (2001) conditions with the ORIGINAL NAL Fortran solver (SRC-NAL-CODE).

The solver, grid (archive file `c7.inp`, which is a 321x65 NACA 0012 C-grid despite its
legacy name), index file and input template are used exactly as found in the archive.
Only these input fields are changed per case: title, Mach, Reynolds number, alpha,
and the number of multigrid V-cycles (NVCYMX). Every other parameter, including CFL,
dissipation, transition location and multigrid schedule, stays at the archive value
(`paper/supplement/nal-code/cases/archive_validation_m080/input`).

Usage:
    uv run python experiments/nal_reference/run_nal_cases.py            # all cases
    uv run python experiments/nal_reference/run_nal_cases.py --only M0725_a4.80
    uv run python experiments/nal_reference/run_nal_cases.py --cycles 400 --jobs 4

Outputs:
    build/nal_runs/<case>/          full run directories (gitignored)
    experiments/nal_reference/histories/<case>.csv   per-cycle CL, CD, residual (compact)
    experiments/nal_reference/surface/<case>.csv          final wall p* = p/(rho_inf U_inf^2)
    experiments/nal_reference/summary.csv            one row per case
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
NAL = REPO / "paper" / "supplement" / "nal-code"
TEMPLATE = NAL / "cases" / "archive_validation_m080"
EXE = REPO / "build" / "nal" / "nsmg"
RUNS = REPO / "build" / "nal_runs"
OUT = Path(__file__).resolve().parent

RE_SINGH = 1.0e7
# Singh (2001) Figs. 1-7 conditions (Mach, alpha in degrees)
CASES = [
    (0.725, 3.5), (0.725, 4.5), (0.725, 4.7), (0.725, 4.8), (0.725, 5.0), (0.725, 5.4),
    (0.775, 2.5), (0.775, 2.9), (0.775, 3.5),
    (0.800, 1.4), (0.800, 1.6), (0.800, 2.0), (0.800, 3.0),
]


def case_name(m: float, a: float) -> str:
    return f"M{round(m * 1000):04d}_a{a:.2f}"


def make_input(template: str, title: str, mach: float, re_: float, alpha: float, cycles: int) -> str:
    lines = template.split("\r\n") if "\r\n" in template else template.split("\n")
    # 0-based line indices in the archive input (see `subroutine reads` in cod1.f)
    lines[9] = title[:60]
    f = lines[13]
    lines[13] = f"{cycles:10d}" + f[10:]                      # NVCYMX (format 7i10)
    f = lines[15]
    lines[15] = f"{mach:10.3E}{re_:10.2E}" + f[20:]         # MA-INF, RE-INF (format 7e10.5)
    f = lines[17]
    lines[17] = f"{alpha:10.2f}" + f[10:]                     # ALFAA (format 5e10.5)
    return "\r\n".join(lines)


LIFT = re.compile(r"lift,drag,supersonic\s+(\S+)\s+(\S+)\s+(\d+)")
RES = re.compile(r"nt =\s*(\d+)\s+nb =\s*(\d+)\s+res =\s*(\S+)")


def parse_history(log: str):
    rows, res = [], None
    for line in log.splitlines():
        m = RES.search(line)
        if m:
            res = float(m.group(3))
        m = LIFT.search(line)
        if m:
            rows.append((len(rows) + 1, float(m.group(1)), float(m.group(2)), int(m.group(3)), res))
    return rows


def parse_cp(path: Path):
    tok = path.read_text().split()
    n = int(tok[5])
    v = np.array(tok[6:6 + 2 * n], float).reshape(n, 2)
    return v  # columns: x/c, wall p* = p/(rho_inf U_inf^2) (outplot unit 99; lower TE -> LE -> upper TE)


def run_case(mach: float, alpha: float, cycles: int) -> dict:
    name = case_name(mach, alpha)
    d = RUNS / name
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)
    for f in ("c7.inp", "rdc7.inp"):
        shutil.copy(TEMPLATE / f, d / f)
    tmpl = (TEMPLATE / "input").read_bytes().decode("latin-1")
    txt = make_input(tmpl, f"Singh2001 {name} Re=1e7", mach, RE_SINGH, alpha, cycles)
    (d / "input").write_bytes(txt.encode("latin-1"))
    p = subprocess.run([str(EXE)], cwd=d, capture_output=True, text=True)
    (d / "out.log").write_text(p.stdout + p.stderr)
    hist = parse_history(p.stdout)
    # fort.79: one line per completed V-cycle on the finest level: wu, res_max, res_l2, cycle
    wu = []
    if (d / "fort.79").exists():
        wu = [float(l.split()[0]) for l in (d / "fort.79").read_text().splitlines() if l.strip()]
    hist = [(h[0], wu[i] if i < len(wu) else float("nan"), *h[1:]) for i, h in enumerate(hist)]
    (OUT / "histories").mkdir(exist_ok=True)
    with open(OUT / "histories" / f"{name}.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["cycle", "work_units", "CL", "CD", "n_supersonic", "res_rho"])
        w.writerows(hist)
    cp_ok = (d / "ns_cp").exists() and (d / "ns_cp").stat().st_size > 0
    if cp_ok:
        cp = parse_cp(d / "ns_cp")
        (OUT / "surface").mkdir(exist_ok=True)
        np.savetxt(OUT / "surface" / f"{name}.csv", cp, delimiter=",", header="x_c,p_star", comments="", fmt="%.6f")
    cl = np.array([h[2] for h in hist])
    tail = cl[len(cl) // 2:] if len(cl) else cl
    return {
        "case": name, "mach": mach, "alpha_deg": alpha, "re": RE_SINGH, "cycles": len(hist),
        "exit_ok": "terminated normally" in p.stdout,
        "CL_final": cl[-1] if len(cl) else np.nan,
        "CL_mean_2nd_half": tail.mean() if len(tail) else np.nan,
        "dCL_pp_2nd_half": (tail.max() - tail.min()) if len(tail) else np.nan,
        "CD_final": hist[-1][3] if hist else np.nan,
        "res_final": hist[-1][5] if hist else np.nan,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cycles", type=int, default=400)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args()
    if not EXE.exists():
        subprocess.run(["bash", str(NAL / "build.sh")], check=True)
    cases = [c for c in CASES if not a.only or case_name(*c) in a.only]
    with cf.ProcessPoolExecutor(a.jobs) as ex:
        rows = list(ex.map(run_case, *zip(*cases), [a.cycles] * len(cases)))
    summ = OUT / "summary.csv"
    old = {}
    if summ.exists() and a.only:
        with open(summ) as fh:
            old = {r["case"]: r for r in csv.DictReader(fh)}
    for r in rows:
        old[r["case"]] = r
    keys = list(rows[0].keys())
    with open(summ, "w", newline="") as fh:
        w = csv.DictWriter(fh, keys)
        w.writeheader()
        for k in sorted(old):
            w.writerow({kk: old[k][kk] for kk in keys})
    for r in rows:
        print({k: (f"{v:.5g}" if isinstance(v, float) else v) for k, v in r.items()})


if __name__ == "__main__":
    main()
