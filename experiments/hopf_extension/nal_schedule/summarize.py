"""Build summary.csv from build/mult_inv/nal/*/hist.csv (see run_nal_variants.py). Extension, Issue #5."""
import csv, re
from pathlib import Path
import numpy as np
REPO = Path(__file__).resolve().parents[3]
RUNS = REPO / "build" / "mult_inv" / "nal"
SCHED = {  # tag: (schedule label, levels, start)
    "arch": ("32/16/4", 3, "cold"), "warm": ("32/16/4", 3, "restart from previous angle (4.50 cold)"),
    "s64_32_4": ("64/32/4", 3, "cold"), "s8_8_4": ("8/8/4", 3, "cold"), "s2_2_4": ("2/2/4", 3, "cold"),
    "long2_2_4": ("2/2/4", 3, "cold"), "long1_1_4": ("1/1/4", 3, "cold"), "long3200_1_1_4": ("1/1/4", 3, "cold"),
    "L2_16_4": ("16/4", 2, "cold"), "sg_rst": ("single grid", 1, "restart from 32/16/4 x400"),
    "sg20k": ("single grid", 1, "restart from 32/16/4 x400"),
}
rows = []
for h in sorted(RUNS.glob("*/hist.csv")):
    m = re.match(r"(.*)_M(\d{4})_a([\d.]+)$", h.parent.name)
    tag, mach, alpha = m.group(1), int(m.group(2)) / 1000, float(m.group(3))
    cl = np.genfromtxt(h, delimiter=",", names=True)["CL"]
    n = len(cl); q = [np.ptp(cl[i * n // 4:(i + 1) * n // 4]) for i in range(4)]
    lab, lv, start = SCHED[tag]
    rows.append(dict(mach=f"{mach:.3f}", alpha_deg=f"{alpha:.2f}", ntdown=lab, levels=lv, start=start,
                     iterations=n, iteration_unit="RK5 sweeps" if lv == 1 else "MG cycles",
                     CL_mean_2nd_half=f"{cl[n // 2:].mean():.6f}", dCL_pp_2nd_half=f"{np.ptp(cl[n // 2:]):.6f}",
                     dCL_pp_q2=f"{q[1]:.6f}", dCL_pp_q3=f"{q[2]:.6f}", dCL_pp_q4=f"{q[3]:.6f}", run=h.parent.name))
rows.sort(key=lambda r: (r["mach"], float(r["alpha_deg"]), -r["levels"], r["ntdown"], r["iterations"]))
out = Path(__file__).resolve().parent / "summary.csv"
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, list(rows[0])); w.writeheader(); w.writerows(rows)
print(f"wrote {out} ({len(rows)} rows)")
