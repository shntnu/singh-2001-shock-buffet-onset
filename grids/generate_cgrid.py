#!/usr/bin/env python3
"""Algebraic 321x65 C-grid generator for NACA 0012 (and flat-plate H-grid).

Conforms to docs/solver-spec.md §1 (Singh 1995/1996/1999, Martinelli & Jameson 1988,
Radespiel et al. 1990):
- Default 321 x 65 nodes (320 x 64 cells):
    - Lower wake cut: 64 cells (i = 0..63)
    - Lower airfoil (TE -> LE): 96 cells (i = 64..159)
    - Upper airfoil (LE -> TE): 96 cells (i = 160..255)
    - Upper wake cut: 64 cells (i = 256..319)
- Strictly counter-clockwise (positive Jacobian everywhere across all 4 MG levels).
- Exact upper/lower mirror symmetry (y(i_LE - k, j) = -y(i_LE + k, j) to 0.0)
  and exact wake-cut node coincidence (x(i, 0) = x(320 - i, 0) to 0.0).
- Hermite cubic normal extrusion blending for near-orthogonal boundary-layer cells.
"""

from __future__ import annotations

import argparse
import json
import math
import struct
from pathlib import Path
from typing import Literal

import numpy as np
from scipy.optimize import brentq


GRID_MAGIC = b"SGHGRID1"


SUPPORTED_AIRFOILS = (
    "naca0009",
    "naca0010",
    "naca0012",
    "naca0015",
    "biconvex14",
    "biconvex18",
    "rae2822",
)

# Exact 65-station RAE 2822 coordinates from Cook, McDonald & Firmin (1979),
# AGARD Advisory Report No. 138, Paper A6, Table 6.1 (x = sin^2(k * pi / 128), closed TE).
RAE2822_UPPER_XY = np.array([
    [0.000000, 0.000000], [0.000602, 0.003165], [0.002408, 0.006306], [0.005412, 0.009416],
    [0.009607, 0.012480], [0.014984, 0.015489], [0.021530, 0.018441], [0.029228, 0.021348],
    [0.038060, 0.024219], [0.048005, 0.027062], [0.059039, 0.029874], [0.071136, 0.032644],
    [0.084265, 0.035360], [0.098396, 0.038011], [0.113495, 0.040585], [0.129524, 0.043071],
    [0.146447, 0.045457], [0.164221, 0.047729], [0.182803, 0.049874], [0.202150, 0.051885],
    [0.222215, 0.053753], [0.242949, 0.055470], [0.264302, 0.057026], [0.286222, 0.058414],
    [0.308658, 0.059629], [0.331555, 0.060660], [0.354858, 0.061497], [0.378510, 0.062133],
    [0.402455, 0.062562], [0.426635, 0.062779], [0.450991, 0.062774], [0.475466, 0.062530],
    [0.500000, 0.062029], [0.524534, 0.061254], [0.549009, 0.060194], [0.573365, 0.058845],
    [0.597545, 0.057218], [0.621490, 0.055344], [0.645142, 0.053258], [0.668445, 0.050993],
    [0.691342, 0.048575], [0.713778, 0.046029], [0.735698, 0.043377], [0.757051, 0.040641],
    [0.777785, 0.037847], [0.797850, 0.035017], [0.817197, 0.032176], [0.835779, 0.029347],
    [0.853553, 0.026554], [0.870476, 0.023817], [0.886505, 0.021153], [0.901604, 0.018580],
    [0.915735, 0.016113], [0.928864, 0.013769], [0.940961, 0.011562], [0.951995, 0.009508],
    [0.961940, 0.007622], [0.970772, 0.005915], [0.978470, 0.004401], [0.985016, 0.003092],
    [0.990393, 0.002001], [0.994588, 0.001137], [0.997592, 0.000510], [0.999398, 0.000128],
    [1.000000, 0.000000],
], dtype=np.float64)

RAE2822_LOWER_XY = np.array([
    [0.000000,  0.000000], [0.000602, -0.003160], [0.002408, -0.006308], [0.005412, -0.009443],
    [0.009607, -0.012559], [0.014984, -0.015649], [0.021530, -0.018707], [0.029228, -0.021722],
    [0.038060, -0.024685], [0.048005, -0.027586], [0.059039, -0.030416], [0.071136, -0.033170],
    [0.084265, -0.035843], [0.098396, -0.038431], [0.113495, -0.040929], [0.129524, -0.043326],
    [0.146447, -0.045610], [0.164221, -0.047773], [0.182803, -0.049805], [0.202150, -0.051694],
    [0.222215, -0.053427], [0.242949, -0.054994], [0.264302, -0.056376], [0.286222, -0.057547],
    [0.308658, -0.058459], [0.331555, -0.059046], [0.354858, -0.059236], [0.378510, -0.058974],
    [0.402455, -0.058224], [0.426635, -0.056979], [0.450991, -0.055257], [0.475466, -0.053099],
    [0.500000, -0.050563], [0.524534, -0.047719], [0.549009, -0.044642], [0.573365, -0.041397],
    [0.597545, -0.038043], [0.621490, -0.034631], [0.645142, -0.031207], [0.668445, -0.027814],
    [0.691342, -0.024495], [0.713778, -0.021289], [0.735698, -0.018232], [0.757051, -0.015357],
    [0.777785, -0.012690], [0.797850, -0.010244], [0.817197, -0.008027], [0.835779, -0.006048],
    [0.853553, -0.004314], [0.870476, -0.002829], [0.886505, -0.001592], [0.901604, -0.000600],
    [0.915735,  0.000157], [0.928864,  0.000694], [0.940961,  0.001033], [0.951995,  0.001197],
    [0.961940,  0.001212], [0.970772,  0.001112], [0.978470,  0.000935], [0.985016,  0.000719],
    [0.990393,  0.000497], [0.994588,  0.000296], [0.997592,  0.000137], [0.999398,  0.000035],
    [1.000000,  0.000000],
], dtype=np.float64)


def naca0012_y(x: np.ndarray, te_mode: Literal["mod_x4", "tmr_scaled"] = "mod_x4") -> np.ndarray:
    """Return upper-surface y(x) for closed-TE NACA 0012 on x in [0, 1]."""
    x_clip = np.clip(x, 0.0, 1.0)
    if te_mode == "mod_x4":
        y = 0.6 * (
            0.2969 * np.sqrt(x_clip)
            - 0.1260 * x_clip
            - 0.3516 * x_clip**2
            + 0.2843 * x_clip**3
            - 0.1036 * x_clip**4
        )
    elif te_mode == "tmr_scaled":
        s0 = 1.008930411365
        xs = s0 * x_clip
        y = (
            0.6
            * (
                0.2969 * np.sqrt(xs)
                - 0.1260 * xs
                - 0.3516 * xs**2
                + 0.2843 * xs**3
                - 0.1015 * xs**4
            )
            / s0
        )
    else:
        raise ValueError(f"Unknown te_mode: {te_mode}")
    y = np.where(x_clip <= 0.0, 0.0, y)
    y = np.where(x_clip >= 1.0, 0.0, y)
    return y


def biconvex_y(x: np.ndarray, tc: float) -> np.ndarray:
    """Symmetric sharp-LE/TE circular-arc biconvex upper surface y(x) of thickness ratio tc."""
    x_clip = np.clip(x, 0.0, 1.0)
    R = (1.0 + tc * tc) / (4.0 * tc)
    y = np.sqrt(np.maximum(R * R - (x_clip - 0.5) ** 2, 0.0)) - (R - 0.5 * tc)
    y = np.where((x_clip <= 0.0) | (x_clip >= 1.0), 0.0, y)
    return y


def rae2822_y(x: np.ndarray, side: Literal["upper", "lower"]) -> np.ndarray:
    """C^2 cubic-spline evaluation of AGARD-AR-138 RAE 2822 in angular coordinate theta = arcsin(sqrt(x))."""
    from scipy.interpolate import CubicSpline

    pts = RAE2822_UPPER_XY if side == "upper" else RAE2822_LOWER_XY
    th_tab = np.arcsin(np.sqrt(np.clip(pts[:, 0], 0.0, 1.0)))
    th_tab[0] = 0.0
    th_tab[-1] = 0.5 * math.pi
    cs = CubicSpline(th_tab, pts[:, 1], bc_type="natural")

    x_clip = np.clip(x, 0.0, 1.0)
    th = np.arcsin(np.sqrt(x_clip))
    y = cs(th)
    y = np.where((x_clip <= 0.0) | (x_clip >= 1.0), 0.0, y)
    return y


def airfoil_info(airfoil: str) -> dict:
    af = airfoil.lower()
    if af == "naca0009":
        return {"name": af, "symmetric": True, "sharp_le": False, "tc": 0.09}
    if af == "naca0010":
        return {"name": af, "symmetric": True, "sharp_le": False, "tc": 0.10}
    if af == "naca0012":
        return {"name": af, "symmetric": True, "sharp_le": False, "tc": 0.12}
    if af == "naca0015":
        return {"name": af, "symmetric": True, "sharp_le": False, "tc": 0.15}
    if af == "biconvex14":
        return {"name": af, "symmetric": True, "sharp_le": True, "tc": 0.14}
    if af == "biconvex18":
        return {"name": af, "symmetric": True, "sharp_le": True, "tc": 0.18}
    if af == "rae2822":
        return {"name": af, "symmetric": False, "sharp_le": False, "tc": 0.121}
    raise ValueError(f"Unsupported airfoil {airfoil!r}; expected one of {SUPPORTED_AIRFOILS}")


def airfoil_surface_y(
    x: np.ndarray,
    airfoil: str = "naca0012",
    side: Literal["upper", "lower"] = "upper",
    te_mode: Literal["mod_x4", "tmr_scaled"] = "mod_x4",
) -> np.ndarray:
    af = airfoil.lower()
    if af in ("naca0009", "naca0010", "naca0012", "naca0015"):
        tc = airfoil_info(af)["tc"]
        y = (tc / 0.12) * naca0012_y(x, te_mode) if af != "naca0012" else naca0012_y(x, te_mode)
        return y if side == "upper" else -y
    if af in ("biconvex14", "biconvex18"):
        tc = airfoil_info(af)["tc"]
        y = biconvex_y(x, tc)
        return y if side == "upper" else -y
    if af == "rae2822":
        return rae2822_y(x, side)
    raise ValueError(f"Unsupported airfoil: {airfoil}")


def vinokur_two_sided(n_cells: int, ds0: float, ds1: float) -> np.ndarray:
    """Vinokur (1983) two-sided hyperbolic tangent/sine stretching on [0, 1].

    Returns n_cells + 1 monotonically increasing values in [0, 1] with
    first interval ~ ds0 and last interval ~ ds1.
    """
    if n_cells < 2:
        return np.linspace(0.0, 1.0, n_cells + 1)

    s0 = 1.0 / (n_cells * ds0)
    s1 = 1.0 / (n_cells * ds1)
    B = math.sqrt(s0 * s1)
    A = math.sqrt(s0 / s1)

    xi = np.linspace(0.0, 1.0, n_cells + 1)
    if abs(B - 1.0) < 1e-8:
        u = xi
    elif B > 1.0:
        # Solve sinh(delta) / delta = B for delta > 0
        delta = brentq(lambda d: math.sinh(d) / d - B, 1e-9, 50.0, xtol=1e-14)
        u = 0.5 * (1.0 + np.tanh(delta * (xi - 0.5)) / math.tanh(0.5 * delta))
    else:
        # Solve sin(delta) / delta = B for delta in (0, pi)
        delta = brentq(lambda d: math.sin(d) / d - B, 1e-9, math.pi - 1e-9, xtol=1e-14)
        u = 0.5 * (1.0 + np.tan(delta * (xi - 0.5)) / math.tan(0.5 * delta))

    s = u / (A + (1.0 - A) * u)
    s[0] = 0.0
    s[-1] = 1.0
    return s


def geometric_stretch(n_cells: int, d0: float, total_len: float) -> tuple[np.ndarray, float]:
    """Return n_cells + 1 points in [0, total_len] with exact first step d0 and ratio r."""
    if n_cells < 1:
        raise ValueError("n_cells must be >= 1")
    if abs(d0 * n_cells - total_len) < 1e-14:
        return np.linspace(0.0, total_len, n_cells + 1), 1.0

    target = total_len / d0

    def func(r: float) -> float:
        if abs(r - 1.0) < 1e-12:
            return float(n_cells) - target
        return (r**n_cells - 1.0) / (r - 1.0) - target

    if target > n_cells:
        r_hi = 1.01
        while func(r_hi) < 0.0:
            r_hi *= 1.5
        r = brentq(func, 1.0 + 1e-12, r_hi, xtol=1e-14)
    else:
        r = brentq(func, 1e-6, 1.0 - 1e-12, xtol=1e-14)

    j = np.arange(n_cells + 1, dtype=np.float64)
    pts = d0 * (r**j - 1.0) / (r - 1.0)
    pts[0] = 0.0
    pts[-1] = total_len
    return pts, float(r)


def distribute_airfoil_upper(
    n_af: int,
    te_mode: Literal["mod_x4", "tmr_scaled"] = "mod_x4",
    dist_mode: Literal["vinokur", "cosine", "cosine_blend"] = "vinokur",
    ds_le: float = 0.0015,
    ds_te: float = 0.0020,
    airfoil: str = "naca0012",
    side: Literal["upper", "lower"] = "upper",
) -> tuple[np.ndarray, np.ndarray]:
    """Distribute n_af + 1 nodes on an airfoil side from LE (0,0) to TE (1,0)."""
    info = airfoil_info(airfoil)
    if dist_mode == "cosine":
        theta = np.linspace(0.0, math.pi, n_af + 1)
        x = 0.5 * (1.0 - np.cos(theta))
        x[0] = 0.0
        x[-1] = 1.0
        return x, airfoil_surface_y(x, airfoil, side, te_mode)

    if dist_mode == "cosine_blend":
        xi = np.linspace(0.0, 1.0, n_af + 1)
        x = 0.6 * 0.5 * (1.0 - np.cos(math.pi * xi)) + 0.4 * xi
        x[0] = 0.0
        x[-1] = 1.0
        return x, airfoil_surface_y(x, airfoil, side, te_mode)

    if dist_mode != "vinokur":
        raise ValueError(f"Unknown dist_mode: {dist_mode}")

    n_dense = 20001
    u_dense = np.linspace(0.0, 1.0, n_dense)
    # Blunt-nose airfoils resolve sqrt(x) curvature via x = u^2; sharp-LE biconvex uses linear x = u
    x_dense = u_dense if info["sharp_le"] else (u_dense**2)
    y_dense = airfoil_surface_y(x_dense, airfoil, side, te_mode)
    ds_seg = np.hypot(np.diff(x_dense), np.diff(y_dense))
    s_dense = np.concatenate([[0.0], np.cumsum(ds_seg)])
    total_arc = float(s_dense[-1])

    s_norm = vinokur_two_sided(n_af, ds_le / total_arc, ds_te / total_arc)
    s_target = s_norm * total_arc
    u_nodes = np.interp(s_target, s_dense, u_dense)
    x = u_nodes if info["sharp_le"] else (u_nodes**2)
    x[0] = 0.0
    x[-1] = 1.0
    y = airfoil_surface_y(x, airfoil, side, te_mode)
    return x, y


def smooth_normals_upper(x_in: np.ndarray, y_in: np.ndarray, n_af: int, sharp_le: bool = False) -> tuple[np.ndarray, np.ndarray]:
    """Compute monotonically fanning unit outward directions along upper inner boundary.

    - From LE (x=0) to maximum thickness (x~0.30): exact airfoil outward normal (90 deg).
    - Aft of max thickness to TE (x=1): gently clamp rightward boat-tail tilt (<= 8 deg)
      so direction smoothly stays vertical (0, 1) — giving 82..90 deg orthogonality to the
      airfoil surface and 90 deg to the wake with zero concave ray convergence at the TE.
    """
    n_tot = len(x_in)
    tx = np.zeros(n_tot)
    ty = np.zeros(n_tot)

    for i in range(1, n_tot - 1):
        dx1, dy1 = x_in[i] - x_in[i - 1], y_in[i] - y_in[i - 1]
        dx2, dy2 = x_in[i + 1] - x_in[i], y_in[i + 1] - y_in[i]
        l1 = math.hypot(dx1, dy1)
        l2 = math.hypot(dx2, dy2)
        tx[i] = 0.5 * (dx1 / l1 + dx2 / l2)
        ty[i] = 0.5 * (dy1 / l1 + dy2 / l2)

    tx[0] = 0.0
    ty[0] = 1.0
    tx[-1] = 1.0
    ty[-1] = 0.0

    nx = -ty
    ny = tx
    nlen = np.hypot(nx, ny)
    nx /= nlen
    ny /= nlen

    # Prevent concave inward tilting aft of max thickness or inside supercritical aft reflex coves:
    # clamp nx <= 0 and enforce monotonic non-decreasing nx from -1 (LE) to 0 (mid-chord..wake).
    nx = np.minimum(nx, 0.0)
    nx = np.maximum.accumulate(nx)
    ny = np.sqrt(np.maximum(1.0 - nx * nx, 0.0))

    n_smooth = 10 if sharp_le else 4
    i_start = 1 if sharp_le else 2
    for _ in range(n_smooth):
        nx_new = nx.copy()
        ny_new = ny.copy()
        for i in range(i_start, n_af):
            nx_new[i] = 0.25 * nx[i - 1] + 0.5 * nx[i] + 0.25 * nx[i + 1]
            ny_new[i] = 0.25 * ny[i - 1] + 0.5 * ny[i] + 0.25 * ny[i + 1]
            m = math.hypot(nx_new[i], ny_new[i])
            nx_new[i] /= m
            ny_new[i] /= m
        nx, ny = nx_new, ny_new

    nx[0] = -1.0
    ny[0] = 0.0
    nx[n_af:] = 0.0
    ny[n_af:] = 1.0
    return nx, ny


def _extrude_half_cgrid(
    x_af: np.ndarray,
    y_af_pos_oriented: np.ndarray,
    x_wake: np.ndarray,
    n_af: int,
    n_wake: int,
    n_eta: int,
    y1: float,
    r_far: float,
    d_ref: np.ndarray,
    sharp_le: bool,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Extrude one half-C-grid (in upper-half orientation y >= 0 outward) from shared wake cut."""
    y_wake = np.zeros_like(x_wake)
    x_in = np.concatenate([x_af, x_wake[1:]])
    y_in = np.concatenate([y_af_pos_oriented, y_wake[1:]])
    n_half = len(x_in)

    arc_af = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(x_af), np.diff(y_af_pos_oriented)))])
    s_af_norm = arc_af / arc_af[-1]
    idx_af = np.linspace(0.0, 1.0, n_af + 1)
    theta_param = 0.5 * idx_af + 0.5 * s_af_norm
    theta = math.pi - 0.5 * math.pi * theta_param
    theta[0] = math.pi
    theta[-1] = 0.5 * math.pi

    x_out_af = 1.0 + r_far * np.cos(theta)
    y_out_af = r_far * np.sin(theta)
    x_out_af[0] = 1.0 - r_far
    y_out_af[0] = 0.0
    x_out_af[-1] = 1.0
    y_out_af[-1] = r_far

    ds_out_te = float(math.hypot(x_out_af[-1] - x_out_af[-2], y_out_af[-1] - y_out_af[-2]))
    x_out_wake_pts, r_out_wake = geometric_stretch(n_wake, ds_out_te, r_far)
    x_out_wake = 1.0 + x_out_wake_pts
    y_out_wake = np.full_like(x_out_wake, r_far)

    x_out = np.concatenate([x_out_af, x_out_wake[1:]])
    y_out = np.concatenate([y_out_af, y_out_wake[1:]])

    nx_in, ny_in = smooth_normals_upper(x_in, y_in, n_af, sharp_le=sharp_le)

    nj = n_eta + 1
    x_up = np.zeros((n_half, nj), dtype=np.float64)
    y_up = np.zeros((n_half, nj), dtype=np.float64)

    u_dense = np.concatenate([
        np.geomspace(1e-9, 1e-2, 400, endpoint=False),
        np.linspace(1e-2, 1.0, 600),
    ])
    u_dense = np.concatenate([[0.0], u_dense])

    for i in range(n_half):
        dx_chord = x_out[i] - x_in[i]
        dy_chord = y_out[i] - y_in[i]
        L_chord = math.hypot(dx_chord, dy_chord)
        cx = dx_chord / L_chord
        cy = dy_chord / L_chord

        if i >= n_af:
            d_line = d_ref
            w_w = d_line / r_far
            w_w[0] = 0.0
            w_w[-1] = 1.0
            x_up[i, :] = (1.0 - w_w) * x_in[i] + w_w * x_out[i]
            y_up[i, :] = d_line
        else:
            r_dense = u_dense * L_chord
            w = u_dense ** 1.15
            w[0] = 0.0
            w[-1] = 1.0

            vx = (1.0 - w) * nx_in[i] + w * cx
            vy = (1.0 - w) * ny_in[i] + w * cy
            vmag = np.hypot(vx, vy)
            vx /= vmag
            vy /= vmag

            xd = x_in[i] + r_dense * vx
            yd = y_in[i] + r_dense * vy
            sd = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(xd), np.diff(yd)))])
            s_tot = float(sd[-1])

            s_pts, _ = geometric_stretch(n_eta, y1, s_tot)
            x_up[i, :] = np.interp(s_pts, sd, xd)
            y_up[i, :] = np.interp(s_pts, sd, yd)
            x_up[i, 0], y_up[i, 0] = x_in[i], y_in[i]
            x_up[i, -1], y_up[i, -1] = x_out[i], y_out[i]

    y_up[0, :] = 0.0
    y_up[n_af:, 0] = 0.0
    return x_up, y_up, r_out_wake


def generate_cgrid(
    n_af: int = 96,
    n_wake: int = 64,
    n_eta: int = 64,
    y1: float = 5e-6,
    r_far: float = 15.0,
    te_mode: Literal["mod_x4", "tmr_scaled"] = "mod_x4",
    dist_mode: Literal["vinokur", "cosine", "cosine_blend"] = "vinokur",
    ds_le: float = 0.0015,
    ds_te: float = 0.0020,
    airfoil: str = "naca0012",
) -> tuple[np.ndarray, np.ndarray, dict]:
    """Generate an algebraic C-grid for symmetric (NACA 00XX, biconvex) or cambered (RAE 2822) airfoils.

    Returns (X, Y, diagnostics) where X, Y have shape (ni, nj) with:
        ni = 2 * n_wake + 2 * n_af + 1   (default 321)
        nj = n_eta + 1                   (default 65)
    """
    info = airfoil_info(airfoil)
    x_af_up, y_af_up = distribute_airfoil_upper(n_af, te_mode, dist_mode, ds_le, ds_te, airfoil=info["name"], side="upper")

    if info["symmetric"]:
        dx_te_actual = float(x_af_up[-1] - x_af_up[-2])
    else:
        x_af_lo, y_af_lo = distribute_airfoil_upper(n_af, te_mode, dist_mode, ds_le, ds_te, airfoil=info["name"], side="lower")
        dx_te_actual = 0.5 * float((x_af_up[-1] - x_af_up[-2]) + (x_af_lo[-1] - x_af_lo[-2]))

    wake_len = r_far
    wake_pts, r_wake = geometric_stretch(n_wake, dx_te_actual, wake_len)
    x_wake = 1.0 + wake_pts
    d_ref, r_eta_ref = geometric_stretch(n_eta, y1, r_far)

    x_up, y_up, r_out_wake = _extrude_half_cgrid(
        x_af_up, y_af_up, x_wake, n_af, n_wake, n_eta, y1, r_far, d_ref, sharp_le=info["sharp_le"]
    )

    ni = 2 * (n_af + n_wake) + 1
    nj = n_eta + 1
    i_le = n_af + n_wake
    X = np.zeros((ni, nj), dtype=np.float64)
    Y = np.zeros((ni, nj), dtype=np.float64)

    X[i_le:, :] = x_up
    Y[i_le:, :] = y_up

    if info["symmetric"]:
        X[:i_le, :] = x_up[:0:-1, :]
        Y[:i_le, :] = -y_up[:0:-1, :]
    else:
        x_lo_m, y_lo_m, _ = _extrude_half_cgrid(
            x_af_lo, -y_af_lo, x_wake, n_af, n_wake, n_eta, y1, r_far, d_ref, sharp_le=info["sharp_le"]
        )
        X[:i_le, :] = x_lo_m[:0:-1, :]
        Y[:i_le, :] = -y_lo_m[:0:-1, :]

    Y = np.where(Y == 0.0, 0.0, Y)

    diag = compute_diagnostics(
        X, Y, n_wake, n_af, n_eta, y1, r_far, te_mode, dist_mode, r_eta_ref, r_wake, r_out_wake, airfoil=info["name"]
    )
    return X, Y, diag


def generate_flat_plate_grid(
    n_pre: int = 16,
    n_plate: int = 80,
    n_eta: int = 64,
    x_min: float = -0.5,
    x_max: float = 1.0,
    y_max: float = 0.5,
    y1: float = 1e-4,
) -> tuple[np.ndarray, np.ndarray, dict]:
    """Generate a Cartesian stretched H-grid for flat-plate Blasius verification.

    Plate lies on j = 0 for x in [0, x_max] (i_plate_start = n_pre .. n_pre + n_plate).
    Symmetry plane lies on j = 0 for x in [x_min, 0] (i = 0 .. n_pre).
    """
    dx_le = 0.004
    pre_pts, _ = geometric_stretch(n_pre, dx_le, -x_min)
    x_pre = -pre_pts[::-1]  # from x_min to 0.0
    plate_pts, _ = geometric_stretch(n_plate, dx_le, x_max)
    x_1d = np.concatenate([x_pre[:-1], plate_pts])

    y_1d, r_eta = geometric_stretch(n_eta, y1, y_max)
    X, Y = np.meshgrid(x_1d, y_1d, indexing="ij")
    diag = {
        "grid_type": "flat_plate",
        "ni": int(X.shape[0]),
        "nj": int(X.shape[1]),
        "n_pre": n_pre,
        "n_plate": n_plate,
        "n_eta": n_eta,
        "y1": y1,
        "r_eta": r_eta,
    }
    return X, Y, diag


def compute_level_metrics(X: np.ndarray, Y: np.ndarray) -> dict:
    """Compute cell areas, GCL face-sum max error, min interior angle, max aspect ratio."""
    xA, yA = X[:-1, :-1], Y[:-1, :-1]
    xB, yB = X[1:, :-1], Y[1:, :-1]
    xC, yC = X[1:, 1:], Y[1:, 1:]
    xD, yD = X[:-1, 1:], Y[:-1, 1:]

    area = 0.5 * ((xC - xA) * (yD - yB) - (yC - yA) * (xD - xB))

    # Face vectors (matching solver convention):
    # S_right (B->C), S_left (A->D), S_top (C->D), S_bot (B->A)
    sRx, sRy = (yC - yB), (xB - xC)
    sLx, sLy = (yD - yA), (xA - xD)
    sTx, sTy = (yD - yC), (xC - xD)
    sBx, sBy = (yA - yB), (xB - xA)

    gcl_x = sRx - sLx + sTx - sBx
    gcl_y = sRy - sLy + sTy - sBy
    gcl_max = float(np.max(np.hypot(gcl_x, gcl_y)))

    # Corner interior angles of each quad
    def corner_angles(ax, ay, bx, by, cx, cy):
        ux, uy = ax - bx, ay - by
        vx, vy = cx - bx, cy - by
        dot = ux * vx + uy * vy
        mag = np.hypot(ux, uy) * np.hypot(vx, vy)
        cos_a = np.clip(dot / np.maximum(mag, 1e-30), -1.0, 1.0)
        return np.degrees(np.arccos(cos_a))

    angA = corner_angles(xD, yD, xA, yA, xB, yB)
    angB = corner_angles(xA, yA, xB, yB, xC, yC)
    angC = corner_angles(xB, yB, xC, yC, xD, yD)
    angD = corner_angles(xC, yC, xD, yD, xA, yA)
    min_angle = float(min(angA.min(), angB.min(), angC.min(), angD.min()))

    ds_xi = 0.5 * (np.hypot(xB - xA, yB - yA) + np.hypot(xC - xD, yC - yD))
    ds_eta = 0.5 * (np.hypot(xD - xA, yD - yA) + np.hypot(xC - xB, yC - yB))
    ar = np.maximum(ds_xi / np.maximum(ds_eta, 1e-30), ds_eta / np.maximum(ds_xi, 1e-30))

    return {
        "ni_nodes": int(X.shape[0]),
        "nj_nodes": int(X.shape[1]),
        "ni_cells": int(X.shape[0] - 1),
        "nj_cells": int(X.shape[1] - 1),
        "min_area": float(area.min()),
        "max_area": float(area.max()),
        "n_nonpositive_cells": int(np.sum(area <= 0.0)),
        "gcl_max_error": gcl_max,
        "min_interior_angle_deg": min_angle,
        "max_aspect_ratio": float(ar.max()),
    }


def compute_diagnostics(
    X: np.ndarray,
    Y: np.ndarray,
    n_wake: int,
    n_af: int,
    n_eta: int,
    y1: float,
    r_far: float,
    te_mode: str,
    dist_mode: str,
    r_eta_ref: float,
    r_wake: float,
    r_out_wake: float,
    airfoil: str = "naca0012",
) -> dict:
    ni, nj = X.shape
    i_le = n_wake + n_af
    i_te_lo = n_wake
    i_te_up = n_wake + 2 * n_af

    # Wake-cut node identity
    wake_err = float(
        np.max(
            np.hypot(
                X[: n_wake + 1, 0] - X[ni - 1 : ni - 1 - n_wake - 1 : -1, 0],
                Y[: n_wake + 1, 0] - Y[ni - 1 : ni - 1 - n_wake - 1 : -1, 0],
            )
        )
    )

    # Mirror symmetry error
    sym_x_err = float(np.max(np.abs(X[:i_le, :] - X[ni - 1 : i_le : -1, :])))
    sym_y_err = float(np.max(np.abs(Y[:i_le, :] + Y[ni - 1 : i_le : -1, :])))

    # Wall normal spacing on airfoil
    dy_wall = np.hypot(X[i_te_lo : i_te_up + 1, 1] - X[i_te_lo : i_te_up + 1, 0], Y[i_te_lo : i_te_up + 1, 1] - Y[i_te_lo : i_te_up + 1, 0])
    # Stretching ratio along airfoil normal lines
    ds_normal = np.hypot(np.diff(X[i_te_lo : i_te_up + 1, :], axis=1), np.diff(Y[i_te_lo : i_te_up + 1, :], axis=1))
    stretch_ratios = ds_normal[:, 1:] / np.maximum(ds_normal[:, :-1], 1e-30)

    # Probe nearest cell centers on upper surface
    xc_up = 0.5 * (X[i_le:i_te_up, 0] + X[i_le + 1 : i_te_up + 1, 0])
    probes = {}
    for xp in [0.524, 0.630, 0.748]:
        idx = int(np.argmin(np.abs(xc_up - xp)))
        probes[f"x={xp:.3f}"] = {
            "upper_cell_idx": idx,
            "global_i": i_le + idx,
            "x_center": float(xc_up[idx]),
            "dx_cell": float(X[i_le + idx + 1, 0] - X[i_le + idx, 0]),
        }

    # Check all 4 multigrid levels (if divisible by 8)
    levels = []
    Xc, Yc = X, Y
    for lvl in range(4):
        levels.append({"level": lvl, **compute_level_metrics(Xc, Yc)})
        if (Xc.shape[0] - 1) % 2 == 0 and (Xc.shape[1] - 1) % 2 == 0:
            Xc = Xc[::2, ::2]
            Yc = Yc[::2, ::2]
        else:
            break

    # Boundary-layer orthogonality (j = 0..30 on airfoil)
    x_bl = X[i_te_lo : i_te_up + 1, :32]
    y_bl = Y[i_te_lo : i_te_up + 1, :32]
    bl_metrics = compute_level_metrics(x_bl, y_bl)

    return {
        "grid_type": "cgrid",
        "airfoil": airfoil,
        "ni": ni,
        "nj": nj,
        "n_wake": n_wake,
        "n_af": n_af,
        "n_eta": n_eta,
        "i_te_lo": i_te_lo,
        "i_le": i_le,
        "i_te_up": i_te_up,
        "y1_target": y1,
        "y1_min_airfoil": float(dy_wall.min()),
        "y1_max_airfoil": float(dy_wall.max()),
        "r_far": r_far,
        "r_eta_ref": r_eta_ref,
        "max_normal_stretch_ratio": float(stretch_ratios.max()),
        "r_wake": r_wake,
        "r_out_wake": r_out_wake,
        "te_mode": te_mode,
        "dist_mode": dist_mode,
        "wake_cut_max_error": wake_err,
        "mirror_sym_x_max_error": sym_x_err,
        "mirror_sym_y_max_error": sym_y_err,
        "bl_min_angle_deg": bl_metrics["min_interior_angle_deg"],
        "probes_upper": probes,
        "multigrid_levels": levels,
    }


def write_binary_grid(path: Path, X: np.ndarray, Y: np.ndarray, n_wake: int, grid_type: str = "cgrid") -> None:
    """Write self-describing IEEE-754 double binary grid file.

    Format:
      8 bytes magic: b"SGHGRID1"
      int32 ni, int32 nj, int32 n_wake, int32 gtype (0=cgrid, 1=flat_plate)
      float64 X[ni * nj] (row-major: i outer, j inner -> X[i, j])
      float64 Y[ni * nj]
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    ni, nj = X.shape
    gtype = 0 if grid_type == "cgrid" else 1
    Xc = np.ascontiguousarray(X, dtype="<f8")
    Yc = np.ascontiguousarray(Y, dtype="<f8")
    with open(path, "wb") as f:
        f.write(GRID_MAGIC)
        f.write(struct.pack("<iiii", ni, nj, n_wake, gtype))
        f.write(Xc.tobytes())
        f.write(Yc.tobytes())


def read_binary_grid(path: Path) -> tuple[np.ndarray, np.ndarray, int, str]:
    """Read binary grid file written by write_binary_grid."""
    with open(path, "rb") as f:
        magic = f.read(8)
        if magic != GRID_MAGIC:
            raise ValueError(f"Invalid grid magic: {magic!r}")
        ni, nj, n_wake, gtype = struct.unpack("<iiii", f.read(16))
        X = np.frombuffer(f.read(ni * nj * 8), dtype="<f8").reshape((ni, nj)).copy()
        Y = np.frombuffer(f.read(ni * nj * 8), dtype="<f8").reshape((ni, nj)).copy()
    return X, Y, n_wake, ("cgrid" if gtype == 0 else "flat_plate")


def write_plot3d_ascii(path: Path, X: np.ndarray, Y: np.ndarray) -> None:
    """Write standard 2D Plot3D ASCII (.x) file (Fortran column-major i-fastest)."""
    ni, nj = X.shape
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as f:
        f.write(f"1\n{ni} {nj}\n")
        for arr in (X, Y):
            vals = arr.ravel(order="F")
            for k in range(0, len(vals), 4):
                f.write(" ".join(f"{v:22.15e}" for v in vals[k : k + 4]) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate algebraic C-grid for NACA 00XX, biconvex, or RAE 2822.")
    parser.add_argument("--out", type=Path, required=True, help="Output binary grid path (e.g. build/naca0012_321x65.x)")
    parser.add_argument("--diag", type=Path, default=None, help="Optional diagnostics JSON output path")
    parser.add_argument("--plot3d-ascii", type=Path, default=None, help="Optional Plot3D ASCII export path")
    parser.add_argument("--grid-type", choices=["cgrid", "flat_plate"], default="cgrid")
    parser.add_argument("--airfoil", choices=list(SUPPORTED_AIRFOILS), default="naca0012", help="Airfoil profile (default naca0012)")
    parser.add_argument("--n-af", type=int, default=96, help="Airfoil cells per side (default 96)")
    parser.add_argument("--n-wake", type=int, default=64, help="Wake cells per side (default 64)")
    parser.add_argument("--n-eta", type=int, default=64, help="Normal cells (default 64)")
    parser.add_argument("--y1", type=float, default=5e-6, help="First wall-normal spacing (default 5e-6)")
    parser.add_argument("--r-far", type=float, default=15.0, help="Far-field radius / wake length in chords (default 15.0)")
    parser.add_argument("--te-mode", choices=["mod_x4", "tmr_scaled"], default="mod_x4")
    parser.add_argument("--dist-mode", choices=["vinokur", "cosine", "cosine_blend"], default="vinokur")
    parser.add_argument("--ds-le", type=float, default=0.0015)
    parser.add_argument("--ds-te", type=float, default=0.0020)
    args = parser.parse_args()

    if args.grid_type == "cgrid":
        X, Y, diag = generate_cgrid(
            n_af=args.n_af,
            n_wake=args.n_wake,
            n_eta=args.n_eta,
            y1=args.y1,
            r_far=args.r_far,
            te_mode=args.te_mode,
            dist_mode=args.dist_mode,
            ds_le=args.ds_le,
            ds_te=args.ds_te,
            airfoil=args.airfoil,
        )
        n_wake_hdr = args.n_wake
    else:
        X, Y, diag = generate_flat_plate_grid(y1=args.y1)
        n_wake_hdr = diag["n_pre"]

    write_binary_grid(args.out, X, Y, n_wake_hdr, grid_type=args.grid_type)
    if args.plot3d_ascii is not None:
        write_plot3d_ascii(args.plot3d_ascii, X, Y)

    diag_path = args.diag if args.diag is not None else args.out.with_suffix(".diag.json")
    diag_path.parent.mkdir(parents=True, exist_ok=True)
    with open(diag_path, "w") as f:
        json.dump(diag, f, indent=2)

    print(json.dumps(diag, indent=2))


if __name__ == "__main__":
    main()
