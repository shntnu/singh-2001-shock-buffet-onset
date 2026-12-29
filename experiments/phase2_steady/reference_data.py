"""Verified experimental and numerical reference datasets for Phase 2 validation.

Sources:
1. Martinelli & Jameson (1988), AIAA-88-0414, Table 1 (p. 11):
   NACA 0012, M = 0.70, Re = 9.0e6, forced transition x_tr = 0.05, 320x64 C-grid,
   Baldwin-Lomax turbulence model, far-field point-vortex BC.
2. McDevitt & Okuno (1985), NASA TP-2485:
   Static and dynamic pressure measurements on a NACA 0012 airfoil in the Ames
   High Reynolds Number Facility (streamlined free-air walls, Re ~ 1e7):
   - Data Set 6 (Fig. 18f, p. 55): M = 0.726, alpha = 3.91 deg, Re = 9.3e6
   - Data Set 5 (Fig. 17f, p. 49): M = 0.775, alpha = 2.05 deg, Re = 9.9e6
   - Data Set 4 (Fig. 16e, p. 42): M = 0.805, alpha = 1.00 deg, Re = 8.3e6
   - Data Set 4 (Fig. 16f, p. 43): M = 0.793, alpha = 1.00 deg, Re = 10.3e6
3. Singh (2001), Acta Mechanica 151, 245-253 (and author preprint):
   Steady pre-onset targets S1-S5 at Re = 1.0e7 on 321x65 algebraic C-grid.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path


def critical_cp(mach: float, gamma: float = 1.4) -> float:
    """Return sonic pressure coefficient Cp* where local isentropic Mach = 1."""
    ratio = (2.0 + (gamma - 1.0) * mach * mach) / (gamma + 1.0)
    return (2.0 / (gamma * mach * mach)) * (ratio ** (gamma / (gamma - 1.0)) - 1.0)


def isentropic_p_over_pt(mach_inf: float, cp: float, gamma: float = 1.4) -> float:
    """Return p / p_{t,inf} from freestream Mach and surface Cp."""
    p_inf_over_pt = (1.0 + 0.5 * (gamma - 1.0) * mach_inf * mach_inf) ** (-gamma / (gamma - 1.0))
    return p_inf_over_pt * (1.0 + 0.5 * gamma * mach_inf * mach_inf * cp)


# 1. Martinelli & Jameson (1988), Tables 1-3 & Fig. 7.4 (M = 0.70, Re = 9e6, x_tr = 0.05)
# Note: Table 1 lists CCS-A (flux-limited upwind), while Fig. 7.4b prints CCS-B (scalar JST central, CL=0.5006, CDp=0.0088)
# and Tables 2-3 compare directly against Coakley (1987, Ref. 11) and Maksymiuk & Pulliam ARC2D (1987, Ref. 12).
MARTINELLI_JAMESON_1988_TABLE1 = [
    {
        "case_id": "MJ1",
        "mach": 0.70,
        "reynolds": 9.0e6,
        "alpha_deg": 1.49,
        "x_tr": 0.05,
        "CL_ref": 0.2517,
        "CL_mj88_fig74": 0.2517,
        "CDp_ref": 0.0022,
        "CDv_ref": 0.0059,
        "CD_ref": 0.0081,
        "CL_coakley87": 0.255,
        "CD_coakley87": 0.0083,
        "CL_arc2d87": None,
        "CD_arc2d87": None,
        "CL_harris_exp": 0.241,
        "CD_harris_exp": 0.0079,
    },
    {
        "case_id": "MJ2",
        "mach": 0.70,
        "reynolds": 9.0e6,
        "alpha_deg": 3.00,
        "x_tr": 0.05,
        "CL_ref": 0.4836,
        "CL_mj88_fig74": 0.5006,
        "CDp_ref": 0.0090,
        "CDv_ref": 0.0059,
        "CD_ref": 0.0150,
        "CL_coakley87": 0.504,
        "CD_coakley87": 0.0142,
        "CL_arc2d87": 0.503,
        "CD_arc2d87": 0.0144,
        "CL_harris_exp": None,
        "CD_harris_exp": None,
    },
    {
        "case_id": "MJ3",
        "mach": 0.70,
        "reynolds": 9.0e6,
        "alpha_deg": 4.00,
        "x_tr": 0.05,
        "CL_ref": 0.6445,
        "CL_mj88_fig74": 0.6445,
        "CDp_ref": 0.0207,
        "CDv_ref": 0.0043,
        "CD_ref": 0.0256,
        "CL_coakley87": None,
        "CD_coakley87": None,
        "CL_arc2d87": None,
        "CD_arc2d87": None,
        "CL_harris_exp": None,
        "CD_harris_exp": None,
    },
    {
        "case_id": "MJ4",
        "mach": 0.70,
        "reynolds": 9.0e6,
        "alpha_deg": 5.00,
        "x_tr": 0.05,
        "CL_ref": 0.7577,
        "CL_mj88_fig74": 0.7581,
        "CDp_ref": 0.0378,
        "CDv_ref": 0.0045,
        "CD_ref": 0.0423,
        "CL_coakley87": 0.766,
        "CD_coakley87": 0.0428,
        "CL_arc2d87": 0.763,
        "CD_arc2d87": 0.0431,
        "CL_harris_exp": None,
        "CD_harris_exp": None,
    },
]


# 2. Singh (2001) Steady Pre-Onset Targets (Re = 1.0e7)
SINGH_2001_STEADY_TARGETS = [
    {
        "case_id": "S1",
        "figure": "Fig. 1",
        "mach": 0.725,
        "alpha_deg": 3.5,
        "reynolds": 1.0e7,
        "CL_target": 0.543,
        "CL_mcdevitt_free_air": 0.567,
        "xs_mcdevitt_fig34": 0.34,
        "probe_x": None,
        "p_star_target": None,
        "Cp_probe_target": None,
        "xs_constraint": "steady attached / mild SBLI",
        "settle_wu_paper": 300.0,
    },
    {
        "case_id": "S2",
        "figure": "Fig. 1",
        "mach": 0.725,
        "alpha_deg": 4.5,
        "reynolds": 1.0e7,
        "CL_target": 0.660,
        "CL_mcdevitt_free_air": None,
        "xs_mcdevitt_fig34": None,
        "probe_x": None,
        "p_star_target": None,
        "Cp_probe_target": None,
        "xs_constraint": "steady",
        "settle_wu_paper": 300.0,
    },
    {
        "case_id": "S3",
        "figure": "Fig. 1",
        "mach": 0.725,
        "alpha_deg": 4.7,
        "reynolds": 1.0e7,
        "CL_target": 0.680,
        "CL_mcdevitt_free_air": None,
        "xs_mcdevitt_fig34": None,
        "probe_x": None,
        "p_star_target": None,
        "Cp_probe_target": None,
        "xs_constraint": "marginally steady (pre-onset)",
        "settle_wu_paper": 300.0,
    },
    {
        "case_id": "S4",
        "figure": "Fig. 4a-b",
        "mach": 0.775,
        "alpha_deg": 2.5,
        "reynolds": 1.0e7,
        "CL_target": 0.431,
        "CL_mcdevitt_free_air": 0.488,
        "xs_mcdevitt_fig34": 0.485,
        "probe_x": 0.524,
        "p_star_target": 0.695,
        "Cp_probe_target": 2.0 * (0.695 - 1.0 / (1.4 * 0.775**2)),
        "xs_constraint": "x_s/c > 0.524",
        "settle_wu_paper": 400.0,
    },
    {
        "case_id": "S5",
        "figure": "Fig. 5a-b",
        "mach": 0.800,
        "alpha_deg": 1.4,
        "reynolds": 1.0e7,
        "CL_target": 0.264,
        "CL_mcdevitt_free_air": 0.301,
        "xs_mcdevitt_fig34": 0.56,
        "probe_x": 0.748,
        "p_star_target": 1.100,
        "Cp_probe_target": 2.0 * (1.100 - 1.0 / (1.4 * 0.800**2)),
        "xs_constraint": "x_s/c < 0.748",
        "settle_wu_paper": 800.0,
    },
]


# 3. McDevitt & Okuno (1985) NASA TP-2485 Experimental Airfoil Orifice Tables
UPPER_X = [
    0.000, 0.025, 0.050, 0.075, 0.100,
    0.150, 0.200, 0.250, 0.300, 0.350,
    0.400, 0.450, 0.500, 0.550, 0.600,
    0.650, 0.700, 0.750, 0.800, 0.850,
    0.900, 0.930, 0.950, 0.980, 1.000,
]

LOWER_X = [
    0.025, 0.050, 0.100, 0.200, 0.300,
    0.400, 0.500, 0.600, 0.700, 0.800,
    0.850, 0.900, 0.930, 0.950, 0.980,
]

MCDEVITT_OKUNO_DATASETS = {
    "Set6_Fig18f": {
        "dataset": "Data Set 6 (Fig. 18f)",
        "mach": 0.726,
        "alpha_deg": 3.91,
        "reynolds": 9.3e6,
        "xs_exp_interval": (0.30, 0.35),
        "peak_x": 0.300,
        "peak_Cp": -1.522,
        "post_shock_tap_x": 0.500,
        "post_shock_Cp": -0.550,
        "te_Cp": 0.181,
        "cn_over_alpha_per_deg": 0.162,
        # (Cp, P/PT) pairs from NASA TP-2485 p. 55 (PDF page 58)
        "upper": [
            (0.847, 0.924), (-1.017, 0.440), (-1.153, 0.405), (-1.291, 0.369), (-1.341, 0.356),
            (-1.409, 0.338), (-1.462, 0.325), (-1.489, 0.318), (-1.522, 0.309), (-0.955, 0.456),
            (-0.823, 0.490), (-0.711, 0.520), (-0.550, 0.561), (-0.388, 0.603), (-0.270, 0.634),
            (-0.206, 0.651), (-0.157, 0.663), (-0.107, 0.676), (-0.058, 0.689), (0.014, 0.708),
            (0.041, 0.715), (0.072, 0.723), (0.101, 0.730), (0.136, 0.740), (0.181, 0.751),
        ],
        "lower": [
            (0.486, 0.830), (0.244, 0.768), (-0.021, 0.699), (-0.198, 0.653), (-0.251, 0.639),
            (-0.224, 0.646), (-0.200, 0.652), (-0.165, 0.661), (-0.118, 0.674), (-0.054, 0.690),
            (-0.016, 0.700), (0.026, 0.711), (0.051, 0.718), (0.079, 0.725), (0.125, 0.737),
        ],
    },
    "Set5_Fig17f": {
        "dataset": "Data Set 5 (Fig. 17f)",
        "mach": 0.775,
        "alpha_deg": 2.05,
        "reynolds": 9.9e6,
        "xs_exp_interval": (0.45, 0.50),
        "peak_x": 0.450,
        "peak_Cp": -1.182,
        "post_shock_tap_x": 0.550,
        "post_shock_Cp": -0.497,
        "te_Cp": 0.212,
        "cn_over_alpha_per_deg": 0.195,
        # (Cp, P/PT) pairs from NASA TP-2485 p. 49 (PDF page 52)
        "upper": [
            (1.090, 0.980), (-0.431, 0.549), (-0.634, 0.491), (-0.805, 0.443), (-0.878, 0.422),
            (-0.975, 0.395), (-1.067, 0.369), (-1.089, 0.362), (-1.136, 0.349), (-1.164, 0.341),
            (-1.174, 0.338), (-1.182, 0.336), (-0.608, 0.499), (-0.497, 0.530), (-0.364, 0.568),
            (-0.246, 0.601), (-0.149, 0.629), (-0.082, 0.648), (-0.034, 0.662), (0.016, 0.676),
            (0.061, 0.688), (0.092, 0.697), (0.123, 0.706), (0.160, 0.716), (0.212, 0.731),
        ],
        "lower": [
            (0.212, 0.731), (-0.036, 0.661), (-0.295, 0.587), (-0.466, 0.539), (-0.478, 0.536),
            (-0.390, 0.561), (-0.320, 0.580), (-0.242, 0.603), (-0.164, 0.625), (-0.074, 0.650),
            (-0.023, 0.665), (0.034, 0.681), (0.065, 0.690), (0.101, 0.700), (0.151, 0.714),
        ],
    },
    "Set4_Fig16e": {
        "dataset": "Data Set 4 (Fig. 16e)",
        "mach": 0.805,
        "alpha_deg": 1.00,
        "reynolds": 8.3e6,
        "xs_exp_interval": (0.50, 0.55),
        "peak_x": 0.500,
        "peak_Cp": -1.056,
        "post_shock_tap_x": 0.750,
        "post_shock_Cp": -0.178,
        "te_Cp": 0.204,
        "cn_over_alpha_per_deg": 0.215,
        # (Cp, P/PT) pairs from NASA TP-2485 p. 42 (PDF page 45)
        "upper": [
            (1.171, 1.000), (-0.154, 0.607), (-0.403, 0.534), (-0.575, 0.483), (-0.631, 0.466),
            (-0.747, 0.432), (-0.849, 0.402), (-0.890, 0.390), (-0.949, 0.372), (-0.986, 0.361),
            (-1.004, 0.356), (-1.030, 0.348), (-1.056, 0.340), (-0.675, 0.453), (-0.437, 0.524),
            (-0.372, 0.543), (-0.282, 0.569), (-0.178, 0.600), (-0.074, 0.631), (0.025, 0.661),
            (0.086, 0.679), (0.118, 0.688), (0.148, 0.697), (0.178, 0.706), (0.204, 0.713),
        ],
        "lower": [
            (0.101, 0.683), (-0.169, 0.603), (-0.432, 0.525), (-0.657, 0.460), (-0.783, 0.421),
            (-0.819, 0.412), (-0.869, 0.396), (-0.216, 0.590), (-0.140, 0.612), (-0.034, 0.644),
            (-0.007, 0.651), (0.072, 0.675), (0.077, 0.676), (0.132, 0.693), (0.152, 0.698),
        ],
    },
    "Set4_Fig16f": {
        "dataset": "Data Set 4 (Fig. 16f)",
        "mach": 0.793,
        "alpha_deg": 1.00,
        "reynolds": 10.3e6,
        "xs_exp_interval": (0.55, 0.60),
        "peak_x": 0.500,
        "peak_Cp": -1.117,
        "post_shock_tap_x": 0.750,
        "post_shock_Cp": -0.279,
        "te_Cp": 0.125,
        "cn_over_alpha_per_deg": 0.215,
        # (Cp, P/PT) pairs from NASA TP-2485 p. 43 (PDF page 46)
        "upper": [
            (1.154, 0.996), (-0.203, 0.601), (-0.454, 0.528), (-0.626, 0.478), (-0.681, 0.462),
            (-0.802, 0.427), (-0.904, 0.398), (-0.947, 0.385), (-1.009, 0.367), (-1.046, 0.356),
            (-1.064, 0.351), (-1.091, 0.343), (-1.117, 0.335), (-0.988, 0.373), (-0.519, 0.510),
            (-0.450, 0.529), (-0.370, 0.553), (-0.279, 0.579), (-0.177, 0.609), (-0.041, 0.649),
            (0.005, 0.662), (0.042, 0.673), (0.072, 0.681), (0.104, 0.691), (0.125, 0.697),
        ],
        "lower": [
            (0.066, 0.680), (-0.229, 0.594), (-0.493, 0.517), (-0.707, 0.454), (-0.858, 0.411),
            (-0.876, 0.405), (-0.957, 0.382), (-0.367, 0.553), (-0.222, 0.596), (-0.063, 0.642),
            (-0.063, 0.642), (0.038, 0.671), (0.010, 0.663), (0.096, 0.688), (0.075, 0.682),
        ],
    },
}


def verify_and_export_tp2485_csv(out_csv: Path) -> None:
    """Cross-verify all 160 NASA TP-2485 pressure taps against isentropic P/PT and export CSV."""
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    rows = []
    max_err = 0.0
    for key, ds in MCDEVITT_OKUNO_DATASETS.items():
        m_inf = ds["mach"]
        assert len(ds["upper"]) == len(UPPER_X)
        assert len(ds["lower"]) == len(LOWER_X)
        for side, xs, pairs in [("upper", UPPER_X, ds["upper"]), ("lower", LOWER_X, ds["lower"])]:
            for x, (cp, ppt_tab) in zip(xs, pairs):
                ppt_calc = isentropic_p_over_pt(m_inf, cp)
                err = abs(ppt_calc - ppt_tab)
                max_err = max(max_err, err)
                if err > 0.0025:
                    raise ValueError(
                        f"TP-2485 consistency check failed for {key} {side} x={x}: "
                        f"Cp={cp}, P/PT_tab={ppt_tab}, P/PT_calc={ppt_calc:.4f}"
                    )
                rows.append({
                    "dataset_key": key,
                    "dataset": ds["dataset"],
                    "mach": m_inf,
                    "alpha_deg": ds["alpha_deg"],
                    "reynolds": ds["reynolds"],
                    "side": side,
                    "x_c": x,
                    "Cp": cp,
                    "p_over_pt": ppt_tab,
                })

    with open(out_csv, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print(f"Verified 160 NASA TP-2485 taps (max |P/PT_isen - P/PT_table| = {max_err:.4f}) -> {out_csv}")


def trapz_cn_from_mcdevitt(key: str) -> float:
    """Integrate approximate experimental normal-force coefficient Cn = int (Cp_lo - Cp_up) dx."""
    ds = MCDEVITT_OKUNO_DATASETS[key]
    xu = UPPER_X
    cpu = [p[0] for p in ds["upper"]]
    # Add LE (x=0) and TE (x=1) from upper surface to lower surface for closed chord integral
    xl = [0.0] + LOWER_X + [1.0]
    cpl = [cpu[0]] + [p[0] for p in ds["lower"]] + [cpu[-1]]

    iu = sum(0.5 * (cpu[k] + cpu[k + 1]) * (xu[k + 1] - xu[k]) for k in range(len(xu) - 1))
    il = sum(0.5 * (cpl[k] + cpl[k + 1]) * (xl[k + 1] - xl[k]) for k in range(len(xl) - 1))
    return il - iu


if __name__ == "__main__":
    out = Path(__file__).resolve().parent / "mcdevitt_okuno_tp2485_cp.csv"
    verify_and_export_tp2485_csv(out)
    for k in MCDEVITT_OKUNO_DATASETS:
        cn_tap = trapz_cn_from_mcdevitt(k)
        ds = MCDEVITT_OKUNO_DATASETS[k]
        print(f"  {k}: M={ds['mach']}, alpha={ds['alpha_deg']} deg -> tap-integrated Cn = {cn_tap:.4f}")
