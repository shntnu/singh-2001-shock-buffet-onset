"""Extension (Issue #5), not a Singh (2001) result: unmodified cod1.f with input-deck-only changes
(alpha, ntdown, LVMX, INREAD restart). Run directories go to gitignored build/mult_inv/nal.
Job = [tag, mach, alpha, cycles, ntdown|null, lvmx|null, restart_from_run_name|null]"""
import sys, shutil, subprocess, csv, json, concurrent.futures as cf
from pathlib import Path
import numpy as np
REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "experiments" / "nal_reference"))
import run_nal_cases as R
OUT = REPO / "build" / "mult_inv" / "nal"

def name_of(tag, mach, alpha): return f"{tag}_M{round(mach*1000):04d}_a{alpha:.2f}"

def run(job):
    tag, mach, alpha, cycles, ntdown, lvmx = job[:6]
    restart = job[6] if len(job) > 6 else None
    name = name_of(tag, mach, alpha)
    d = OUT / name
    hist_csv = d / "hist.csv"
    if not hist_csv.exists():
        if d.exists(): shutil.rmtree(d)
        d.mkdir(parents=True)
        for f in ("c7.inp", "rdc7.inp"): shutil.copy(R.TEMPLATE / f, d / f)
        tmpl = (R.TEMPLATE / "input").read_bytes().decode("latin-1")
        txt = R.make_input(tmpl, f"variant {name}", mach, R.RE_SINGH, alpha, cycles)
        L = txt.split("\r\n")
        if lvmx is not None:
            L[11] = L[11][:50] + f"{lvmx:10d}" + L[11][60:]
        if ntdown is not None:
            f = list(ntdown) + [0] * (7 - len(ntdown))
            L[27] = "".join(f"{v:5d}" for v in f)
        if restart is not None:
            L[21] = f"{1:10d}" + L[21][10:]          # INREAD = 1
            shutil.copy(OUT / restart / "mg_outa1x", d / "mg_outa1")
        (d / "input").write_bytes("\r\n".join(L).encode("latin-1"))
        p = subprocess.run([str(R.EXE)], cwd=d, capture_output=True, text=True)
        (d / "out.log").write_text(p.stdout + p.stderr)
        if lvmx == 1:   # single grid: per-sweep history is in fort.75 (wu, cl, cd)
            h = [(i + 1, float(a[1]), float(a[2]), 0, float("nan")) for i, a in
                 enumerate(l.split() for l in (d / "fort.75").read_text().splitlines() if l.strip())]
        else:
            h = R.parse_history(p.stdout)
        with open(hist_csv, "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(["cycle", "CL", "CD", "nsup", "res"]); w.writerows(h)
    a = np.genfromtxt(hist_csv, delimiter=",", names=True)
    cl = np.atleast_1d(a["CL"]); n = len(cl)
    if n < 20: return dict(name=name, n=n)
    t = cl[n // 2:]
    q = [np.ptp(cl[i * n // 4:(i + 1) * n // 4]) for i in range(4)]
    return dict(name=name, n=n, CL=float(t.mean()), pp=float(np.ptp(t)), pp_q=q, res=float(np.atleast_1d(a["res"])[-1]))

if __name__ == "__main__":
    jobs = json.loads(sys.argv[1])
    with cf.ProcessPoolExecutor(4) as ex:
        for r in ex.map(run, jobs):
            if "pp" not in r: print(r); continue
            print(f"{r['name']:34s} n={r['n']:5d} CL={r['CL']:.5f} pp={r['pp']:.5f} quarters=" + "/".join(f"{x:.5f}" for x in r['pp_q']) + f" res={r['res']:.2e}", flush=True)
