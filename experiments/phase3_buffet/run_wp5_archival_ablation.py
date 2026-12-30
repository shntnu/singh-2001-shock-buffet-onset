"""Phase 4 / WP5: Archival-ingredient ablation in the double-precision C++20 solver.

Tests the exact numerical & mesh ingredients recovered from J. P. Singh's original
NAL Fortran 77 archive (`paper/supplement/`) inside our clean-room C++20 solver
(`build/singh_ns`) and pairs them with a controlled causal ablation of scratch
copies of `cod1.f` (run strictly inside `build/`).

Stages:
  --stage steady   Exact 321x65 repo grid vs. archived c7.inp steady ablation on S1, S4, S5
                   -> experiments/phase3_buffet/wp5_steady_ablation.csv
  --stage f77      Controlled scratch-copy causal ablation on cod1.f at S1
                   -> experiments/phase3_buffet/wp5_cod1f_causal_ablation.csv
  --stage buffet   Warm-started 2L-V continuation sweeps at M=0.725 & M=0.800
                   -> experiments/phase3_buffet/wp5_buffet_ablation.csv
  --stage all      Run all three stages

Usage:
    OMP_NUM_THREADS=1 uv run python experiments/phase3_buffet/run_wp5_archival_ablation.py --stage all
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
EXP_DIR = Path(__file__).resolve().parent
BUILD_DIR = REPO / "build"
WP5_GRIDS = BUILD_DIR / "wp5_grids"
WP5_RUNS = BUILD_DIR / "wp5_runs"
SOLVER = BUILD_DIR / "singh_ns"
NAL_DIR = REPO / "paper" / "supplement" / "nal-code"
NAL_C7 = NAL_DIR / "cases" / "archive_validation_m080" / "c7.inp"

sys.path.insert(0, str(REPO / "grids"))
sys.path.insert(0, str(REPO / "experiments" / "nal_reference"))

from generate_cgrid import generate_cgrid, write_binary_grid
import run_nal_cases as nal_runner


def ensure_grids() -> tuple[Path, Path]:
    WP5_GRIDS.mkdir(parents=True, exist_ok=True)
    g_repo = WP5_GRIDS / "repo_exact_321x65_R15.x"
    if not g_repo.exists():
        # Match c7.inp's 256-airfoil / 64-wake partition (n_af=128, n_wake=32 -> 2*(128+32)+1 = 321)
        # using the repo's algebraic generator so V0 -> V1 isolates coordinate/TE distribution cleanly.
        Xr, Yr, _ = generate_cgrid(
            n_af=128, n_wake=32, n_eta=64, y1=5.0e-6, r_far=15.0,
            te_mode="mod_x4", dist_mode="vinokur",
        )
        write_binary_grid(g_repo, Xr, Yr, n_wake=32, grid_type="cgrid")

    g_c7 = WP5_GRIDS / "c7_nal_321x65.x"
    if not g_c7.exists():
        tok = NAL_C7.read_text().split()
        ni, nk = int(tok[0].rstrip(",")), int(tok[1].rstrip(","))
        vals = np.array(tok[3:], float)
        n = ni * nk
        X = vals[:n].reshape((nk, ni)).T
        Y = vals[n : 2 * n].reshape((nk, ni)).T
        write_binary_grid(g_c7, X, Y, n_wake=32, grid_type="cgrid")
    return g_repo, g_c7


def _env_single_thread() -> dict[str, str]:
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = "1"
    return env


def run_steady_stage(jobs_workers: int = 4) -> None:
    t0 = time.time()
    g_repo, g_c7 = ensure_grids()

    base_flags = [
        "--reynolds", "1.0e7", "--farfield_vortex", "false", "--bl_cwk", "1.0",
        "--mg_levels", "4", "--mg_cycle", "W", "--fmg", "true", "--fmg_cycles", "20",
        "--max_cycles", "400", "--res_tol", "1e-8", "--print_every", "0",
    ]
    variants = [
        ("V0_repo_cwk100_ck030", g_repo, "repo_321x65", "Algebraic 321x65 (128/32 partition, C_wk=1.0, C_kleb=0.30)", []),
        ("V1_c7_cwk100_ck030",   g_c7,   "c7_nal_321x65", "Archived c7.inp mesh only (C_wk=1.0, C_kleb=0.30)", []),
        ("V2_c7_cwk100_ck052",   g_c7,   "c7_nal_321x65", "Archived c7.inp + C_kleb=0.52", ["--bl_ckleb", "0.52"]),
        ("V3_c7_archBL_cwk100",  g_c7,   "c7_nal_321x65", "Archived c7.inp + archival BL flags (C_kleb=0.52, kappa=0.41, global 0.5c, discrete peak, grid_cut, x_tr=0.03)", [
            "--bl_ckleb", "0.52", "--bl_kappa", "0.41", "--bl_fmax_mode", "global",
            "--bl_y_cut", "0.5", "--bl_peak_interp", "false", "--bl_wake_y_mode", "grid_cut",
            "--bl_transition", "forced", "--bl_x_tr", "0.03",
        ]),
        ("V4_c7_archBL_sig067_rhoE", g_c7, "c7_nal_321x65", "V3 + Martinelli sigma=0.67 + jst_energy=rhoE", [
            "--bl_ckleb", "0.52", "--bl_kappa", "0.41", "--bl_fmax_mode", "global",
            "--bl_y_cut", "0.5", "--bl_peak_interp", "false", "--bl_wake_y_mode", "grid_cut",
            "--bl_transition", "forced", "--bl_x_tr", "0.03",
            "--sigma", "0.67", "--jst_energy", "rhoE",
        ]),
    ]
    cases = [
        ("S1", 0.725, 3.5, 0.543, np.nan),
        ("S4", 0.775, 2.5, 0.431, 0.695),
        ("S5", 0.800, 1.4, 0.264, 1.100),
    ]

    jobs = [(vn, g, gtag, desc, fl, cn, m, a, cl_ref, p_ref)
            for vn, g, gtag, desc, fl in variants
            for cn, m, a, cl_ref, p_ref in cases]

    def _run(job):
        vn, g, gtag, desc, fl, cn, m, a, cl_ref, p_ref = job
        od = WP5_RUNS / "steady" / f"{vn}_{cn}"
        if od.exists():
            shutil.rmtree(od)
        od.mkdir(parents=True)
        cmd = [str(SOLVER), "--grid", str(g), "--out_dir", str(od),
               "--mach", str(m), "--alpha", str(a)] + base_flags + fl
        p = subprocess.run(cmd, env=_env_single_thread(), capture_output=True, text=True)
        if p.returncode != 0:
            raise RuntimeError(f"{vn}_{cn} failed: {p.stderr or p.stdout}")
        rows = list(csv.DictReader((od / "history.csv").open()))
        last = rows[-1]
        cl = float(last["CL"])
        cd = float(last["CD"])
        cdp = float(last["CDp"])
        cdv = float(last["CDv"])
        lr = float(last["log10_res_rho"])
        p524 = float(last["p_x0.524"])
        p748 = float(last["p_x0.748"])
        p_probe = p524 if cn == "S4" else (p748 if cn == "S5" else np.nan)
        return {
            "variant": vn,
            "grid": gtag,
            "case_id": cn,
            "mach": m,
            "alpha_deg": a,
            "CL": f"{cl:.6f}",
            "CL_singh": f"{cl_ref:.3f}",
            "CL_err_vs_singh_pct": f"{100.0 * (cl - cl_ref) / cl_ref:+.3f}",
            "CD": f"{cd:.6f}",
            "CDp": f"{cdp:.6f}",
            "CDv": f"{cdv:.6f}",
            "p_x0524": f"{p524:.5f}",
            "p_x0748": f"{p748:.5f}",
            "p_probe_err_pct": "" if np.isnan(p_ref) else f"{100.0 * (p_probe - p_ref) / p_ref:+.3f}",
            "cycles": int(last["cycle"]),
            "log10_res_rho": f"{lr:.3f}",
            "description": desc,
        }

    with cf.ThreadPoolExecutor(jobs_workers) as ex:
        out_rows = list(ex.map(_run, jobs))

    out_csv = EXP_DIR / "wp5_steady_ablation.csv"
    with out_csv.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)
    print(f"[steady] Wrote {len(out_rows)} rows to {out_csv} in {time.time() - t0:.1f}s")
    for r in out_rows:
        print(f"  {r['variant']:26s} {r['case_id']} CL={r['CL']} ({r['CL_err_vs_singh_pct']}%) "
              f"p524={r['p_x0524']} p748={r['p_x0748']} lr={r['log10_res_rho']}")


def run_f77_causal_stage(jobs_workers: int = 4) -> None:
    """Controlled causal ablation on scratch copies of cod1.f in build/ (never edits archive)."""
    t0 = time.time()
    orig = (NAL_DIR / "src" / "cod1.f").read_text(encoding="latin-1")
    hdrs = list((NAL_DIR / "src").glob("*.h"))
    tpl = NAL_DIR / "cases" / "archive_validation_m080"

    # Prepare clean mutations
    c_wake = (
        orig.replace("eps(i,k,lvl) = min(eps(i,k,lvl),3000.)", "continue")
            .replace("fwake = fwake2", "continue")
            .replace("eps(i,k,lvl) = .7*eps(i-1,k,lvl) + .3*eps(i,k,lvl)", "continue")
            .replace("eps(i,k,lvl) = .7*eps(i+1,k,lvl) + .3*eps(i,k,lvl)", "continue")
    )
    c_farf = orig
    for v in ("u", "w", "t"):
        c_farf = c_farf.replace(f"{v}(1,k) = 2.*{v}(2,k) - {v}(3,k)", f"{v}(1,k) = {v}(2,k)")
        c_farf = c_farf.replace(f"{v}(ilp1,k) = 2.*{v}(il,k) - {v}(il-1,k)", f"{v}(ilp1,k) = {v}(il,k)")
        c_farf = c_farf.replace(f"{v}(i,klp1) = 2.*{v}(i,kl) - {v}(i,kl-1)", f"{v}(i,klp1) = {v}(i,kl)")

    c_bl = (
        orig.replace("0.52*abn1(k)/zmax", "0.30*abn1(k)/zmax")
            .replace("if (xi.lt. xtrau(nb) .and. zc(i,kl).gt.0. ) goto 100", "continue")
            .replace("if (xi.lt. xtral(nb) .and. zc(i,kl).lt.0. ) goto 100", "continue")
    )
    c_sig05 = orig.replace("volm=volm*(1.+(volm1/volm)**sigma)", "volm=volm*(1.+(volm1/volm)**0.5)")
    c_half = orig.replace("zkap2 = 0.5", "zkap2 = 0.25").replace("zkap4=1./32.", "zkap4=1./64.")

    old_k = (
        "      dzr(i)  = volm * ( e2(i) * (  r(i,k+1,lvl) -    r(i,k,lvl ) )\n"
        "     &                 - e4(i) * (  r(i,k+2,lvl) - 3. * r(i,k+1,lvl)\n"
        "     &                       + 3. * r(i,k ,lvl) -     r(i,k-1,lvl) ) )\n"
        "      dzru(i) = volm * ( e2(i) * ( ru(i,k+1,lvl) -   ru(i,k ,lvl) )\n"
        "     &                 - e4(i) * ( ru(i,k+2,lvl) - 3. * ru(i,k+1,lvl)\n"
        "     &                      + 3. * ru(i,k ,lvl) -    ru(i,k-1,lvl) ) )\n"
        "      dzrw(i) = volm * ( e2(i) * ( rw(i,k+1,lvl) -   rw(i,k ,lvl) )\n"
        "     &                 - e4(i) * ( rw(i,k+2,lvl) - 3. * rw(i,k+1,lvl)\n"
        "     &                      + 3. * rw(i,k ,lvl) -    rw(i,k-1,lvl) ) )\n"
        "      dzre(i) = volm * ( e2(i) * ( re(i,k+1,lvl) -   re(i,k ,lvl) )\n"
        "     &                 - e4(i) * ( re(i,k+2,lvl) - 3. * re(i,k+1,lvl)\n"
        "     &                      + 3. * re(i,k,lvl ) -    re(i,k-1,lvl) ) )"
    )
    new_k = (
        "      if (k.eq.2) then\n"
        "      dzr(i)  = volm * ( e2(i) * (  r(i,k+1,lvl) -    r(i,k,lvl ) )\n"
        "     &                 - e4(i) * (  r(i,k+2,lvl) - 2. * r(i,k+1,lvl)\n"
        "     &                       +      r(i,k ,lvl) ) )\n"
        "      dzru(i) = volm * ( e2(i) * ( ru(i,k+1,lvl) -   ru(i,k ,lvl) )\n"
        "     &                 - e4(i) * ( ru(i,k+2,lvl) - 2. * ru(i,k+1,lvl)\n"
        "     &                       +     ru(i,k ,lvl) ) )\n"
        "      dzrw(i) = volm * ( e2(i) * ( rw(i,k+1,lvl) -   rw(i,k ,lvl) )\n"
        "     &                 - e4(i) * ( rw(i,k+2,lvl) - 2. * rw(i,k+1,lvl)\n"
        "     &                       +     rw(i,k ,lvl) ) )\n"
        "      dzre(i) = volm * ( e2(i) * ( re(i,k+1,lvl) -   re(i,k ,lvl) )\n"
        "     &                 - e4(i) * ( re(i,k+2,lvl) - 2. * re(i,k+1,lvl)\n"
        "     &                       +     re(i,k ,lvl) ) )\n"
        "      else\n" + old_k + "\n      endif"
    )
    c_b1 = orig.replace("\r\n", "\n").replace(old_k, new_k, 1)

    muts = [
        ("M0_cod1f_verbatim", orig, [], 120, "Unmodified archived cod1.f (REAL*4)"),
        ("M1_cod1f_real8", orig, ["-fdefault-real-8"], 120, "Compile cod1.f in IEEE double precision (-fdefault-real-8)"),
        ("M2_cod1f_wake_std", c_wake, [], 120, "Remove eps<=3000 cap, wake 0.7/0.3 march, and F_wake2-only override"),
        ("M3_cod1f_farf_1st", c_farf, [], 120, "Replace 2-pt far-field extrapolation with 1st-order interior state"),
        ("M4_cod1f_ck030_notr", c_bl, [], 120, "Set C_kleb=0.30 and disable forced x_tr=0.03 transition"),
        ("M5_cod1f_sigma05", c_sig05, [], 120, "Set Martinelli exponent sigma=0.50 (vs archive 0.67)"),
        ("M6_cod1f_wall_B1", c_b1, [], 120, "Zero wall-cell 2nd diff E_0=0 at k=2 (Stencil B1 vs unzeroed ghost)"),
        ("M7_cod1f_half_diss", c_half, [], 120, "Halve JST dissipation (zkap2=0.25, zkap4=1/64)"),
    ]

    def _run(args):
        name, code, extra_ff, cyc, desc = args
        d = WP5_RUNS / "f77_causal" / name
        if d.exists():
            shutil.rmtree(d)
        d.mkdir(parents=True)
        for h in hdrs:
            shutil.copy(h, d / h.name)
        (d / "cod1.f").write_text(code, encoding="latin-1")
        ff = ["-O2", "-std=legacy", "-ffixed-line-length-none", "-fno-automatic", "-finit-local-zero", "-w"] + extra_ff
        subprocess.run(["gfortran"] + ff + ["cod1.f", "-o", "nsmg"], cwd=d, check=True)
        for fn in ("c7.inp", "rdc7.inp"):
            shutil.copy(tpl / fn, d / fn)
        tmpl = (tpl / "input").read_bytes().decode("latin-1")
        (d / "input").write_bytes(nal_runner.make_input(tmpl, name, 0.725, 1.0e7, 3.5, cyc).encode("latin-1"))
        p = subprocess.run([str((d / "nsmg").resolve())], cwd=d, capture_output=True, text=True)
        hist = nal_runner.parse_history(p.stdout)
        cl = hist[-1][1]
        cd = hist[-1][2]
        res = hist[-1][4]
        return {
            "mutation": name,
            "case_id": "S1",
            "mach": 0.725,
            "alpha_deg": 3.5,
            "cycles": len(hist),
            "CL": f"{cl:.5f}",
            "dCL_vs_M0": "",
            "CD": f"{cd:.5f}",
            "res_final": f"{res:.3e}",
            "description": desc,
        }

    with cf.ThreadPoolExecutor(jobs_workers) as ex:
        rows = list(ex.map(_run, muts))
    cl0 = float(rows[0]["CL"])
    for r in rows:
        r["dCL_vs_M0"] = f"{float(r['CL']) - cl0:+.5f}"

    out_csv = EXP_DIR / "wp5_cod1f_causal_ablation.csv"
    with out_csv.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print(f"[f77] Wrote {len(rows)} rows to {out_csv} in {time.time() - t0:.1f}s", flush=True)
    for r in rows:
        print(f"  {r['mutation']:22s} CL={r['CL']} ({r['dCL_vs_M0']}) CD={r['CD']} res={r['res_final']}", flush=True)


def run_buffet_stage(jobs_workers: int = 4, only_mach: float | None = None) -> None:
    """Warm-started 2L-V posguard continuation sweeps testing archival ingredients in C++."""
    t0 = time.time()
    _, g_c7 = ensure_grids()

    # 4 series x 2 Mach numbers = 8 independent continuation chains (run 4 in parallel!)
    series_defs = [
        ("WP5_C1_c7_cwk100_ck030", "c7.inp + C_wk=1.0 + C_kleb=0.30 (control)", ["--bl_cwk", "1.0", "--bl_ckleb", "0.30"]),
        ("WP5_C2_c7_cwk100_ck052", "c7.inp + C_wk=1.0 + C_kleb=0.52 (archival Klebanoff)", ["--bl_cwk", "1.0", "--bl_ckleb", "0.52"]),
        ("WP5_C3_c7_archBL_cwk100", "c7.inp + C_wk=1.0 + C_kleb=0.52 + archival BL/JST flags", [
            "--bl_cwk", "1.0", "--bl_ckleb", "0.52", "--bl_kappa", "0.41",
            "--bl_fmax_mode", "global", "--bl_y_cut", "0.5", "--bl_peak_interp", "false",
            "--bl_wake_y_mode", "grid_cut", "--bl_transition", "forced", "--bl_x_tr", "0.03",
            "--sigma", "0.67", "--jst_energy", "rhoE",
        ]),
        ("WP5_C4_c7_cwk025_ck052", "c7.inp + C_wk=0.25 + C_kleb=0.52", ["--bl_cwk", "0.25", "--bl_ckleb", "0.52"]),
    ]

    mach_sweeps = [
        (0.725, 3.5, [4.5, 4.7, 4.8, 5.4]),
        (0.800, 1.4, [1.6, 2.0, 2.3]),
    ]
    if only_mach is not None:
        mach_sweeps = [ms for ms in mach_sweeps if abs(ms[0] - only_mach) < 1e-4]

    chains = [(sn, desc, fl, m, a0, alist)
              for sn, desc, fl in series_defs
              for m, a0, alist in mach_sweeps]

    def _valid_history(path: Path, min_rows: int) -> list[dict] | None:
        if not path.exists():
            return None
        rows = [r for r in csv.DictReader(path.open()) if r.get("CL") and r.get("log10_res_rho")]
        return rows if len(rows) >= min_rows else None

    def _run_chain(chain):
        sn, desc, fl, m, a0, alist = chain
        mtag = f"M{round(m * 1000):04d}"
        base_dir = WP5_RUNS / "buffet" / f"{sn}_{mtag}"
        base_dir.mkdir(parents=True, exist_ok=True)

        # 1. Fast 4L-W FMG steady seed at a0 (reuse if complete)
        seed_dir = base_dir / f"seed_a{a0:.2f}"
        if not ((seed_dir / "restart.sav").exists() and _valid_history(seed_dir / "history.csv", 150)):
            if seed_dir.exists():
                shutil.rmtree(seed_dir)
            seed_dir.mkdir(parents=True)
            seed_cmd = [
                str(SOLVER), "--grid", str(g_c7), "--out_dir", str(seed_dir),
                "--mach", str(m), "--alpha", str(a0), "--reynolds", "1.0e7",
                "--farfield_vortex", "false", "--mg_levels", "4", "--mg_cycle", "W",
                "--fmg", "true", "--fmg_cycles", "15", "--max_cycles", "180",
                "--res_tol", "1e-6", "--print_every", "0",
            ] + fl
            p0 = subprocess.run(seed_cmd, env=_env_single_thread(), capture_output=True, text=True)
            if p0.returncode != 0:
                raise RuntimeError(f"Seed failed {sn}_{mtag}: {p0.stderr or p0.stdout}")

        # 2. Sequential warm-started 2L-V posguard steps along alist (reuse completed steps)
        prev_sav = seed_dir / "restart.sav"
        out = []
        for a in alist:
            sdir = base_dir / f"a{a:.2f}"
            rows = _valid_history(sdir / "history.csv", 700) if (sdir / "restart.sav").exists() else None
            if rows is None:
                if sdir.exists():
                    shutil.rmtree(sdir)
                sdir.mkdir(parents=True)
                cmd = [
                    str(SOLVER), "--grid", str(g_c7), "--out_dir", str(sdir),
                    "--restart", str(prev_sav),
                    "--mach", str(m), "--alpha", str(a), "--reynolds", "1.0e7",
                    "--farfield_vortex", "false",
                    "--mg_levels", "2", "--mg_cycle", "V", "--mg_fine_pre", "1", "--mg_coarsest_sweeps", "2",
                    "--mg_coarse_cfl", "3.5", "--mg_prolong_relax", "0.75", "--mg_max_rel_change", "0.25",
                    "--fmg", "false", "--max_cycles", "700", "--res_tol", "0.0", "--print_every", "0",
                ] + fl
                p = subprocess.run(cmd, env=_env_single_thread(), capture_output=True, text=True)
                if p.returncode != 0:
                    out.append({
                        "series": sn, "mach": m, "alpha_deg": a, "cycles": 0, "wu_end": 0.0,
                        "CL_mean_2nd": "", "dCL_Q3_ptp": "", "dCL_Q4_ptp": "",
                        "p524_mean": "", "p630_mean": "", "log10_res_end": "", "status": "diverged",
                        "description": desc,
                    })
                    break
                rows = _valid_history(sdir / "history.csv", 10)
                if rows is None:
                    out.append({
                        "series": sn, "mach": m, "alpha_deg": a, "cycles": 0, "wu_end": 0.0,
                        "CL_mean_2nd": "", "dCL_Q3_ptp": "", "dCL_Q4_ptp": "",
                        "p524_mean": "", "p630_mean": "", "log10_res_end": "", "status": "diverged",
                        "description": desc,
                    })
                    break
            cl = np.array([float(r["CL"]) for r in rows])
            p524 = np.array([float(r["p_x0.524"]) for r in rows])
            p630 = np.array([float(r["p_x0.630"]) for r in rows])
            n = len(cl)
            q3 = cl[n // 2 : 3 * n // 4]
            q4 = cl[3 * n // 4 :]
            d3, d4 = float(np.ptp(q3)), float(np.ptp(q4))
            status = "buffet" if (d4 >= 5.0e-3 and d4 >= 0.5 * d3) else ("wiggles" if d4 >= 5.0e-4 else "steady")
            row = {
                "series": sn,
                "mach": m,
                "alpha_deg": a,
                "cycles": n,
                "wu_end": f"{float(rows[-1]['wu']):.1f}",
                "CL_mean_2nd": f"{float(q4.mean()):.5f}",
                "dCL_Q3_ptp": f"{d3:.3e}",
                "dCL_Q4_ptp": f"{d4:.3e}",
                "p524_mean": f"{float(p524[3 * n // 4 :].mean()):.5f}",
                "p630_mean": f"{float(p630[3 * n // 4 :].mean()):.5f}",
                "log10_res_end": f"{float(rows[-1]['log10_res_rho']):+.3f}",
                "status": status,
                "description": desc,
            }
            out.append(row)
            print(f"  done {sn} M={m:.3f} a={a:4.1f} CL={row['CL_mean_2nd']} dQ3={row['dCL_Q3_ptp']} dQ4={row['dCL_Q4_ptp']} [{status}]", flush=True)
            prev_sav = sdir / "restart.sav"
        return out

    new_rows = []
    with cf.ThreadPoolExecutor(jobs_workers) as ex:
        for chunk in ex.map(_run_chain, chains):
            new_rows.extend(chunk)

    out_csv = EXP_DIR / "wp5_buffet_ablation.csv"
    merged: dict[tuple[str, float, float], dict] = {}
    if only_mach is not None and out_csv.exists():
        for r in csv.DictReader(out_csv.open()):
            merged[(r["series"], round(float(r["mach"]), 4), round(float(r["alpha_deg"]), 3))] = r
    for r in new_rows:
        merged[(r["series"], round(float(r["mach"]), 4), round(float(r["alpha_deg"]), 3))] = r
    ordered = sorted(merged.values(), key=lambda x: (x["series"], float(x["mach"]), float(x["alpha_deg"])))
    with out_csv.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(new_rows[0].keys()))
        w.writeheader()
        w.writerows(ordered)
    print(f"[buffet] Wrote {len(ordered)} rows to {out_csv} in {time.time() - t0:.1f}s", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=("steady", "f77", "buffet", "all"), default="all")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--mach", type=float, default=None)
    args = ap.parse_args()
    if args.stage in ("steady", "all"):
        run_steady_stage(args.jobs)
    if args.stage in ("f77", "all"):
        run_f77_causal_stage(args.jobs)
    if args.stage in ("buffet", "all"):
        run_buffet_stage(args.jobs, args.mach)


if __name__ == "__main__":
    main()
