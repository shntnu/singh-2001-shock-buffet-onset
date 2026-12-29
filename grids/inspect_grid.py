#!/usr/bin/env python3
"""Visual quality & metric inspection plots for generated algebraic C-grids."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from generate_cgrid import read_binary_grid


def plot_grid_inspection(grid_path: Path, out_path: Path) -> None:
    X, Y, n_wake, gtype = read_binary_grid(grid_path)
    ni, nj = X.shape

    fig, axes = plt.subplots(2, 2, figsize=(12, 10), dpi=150)

    def draw_mesh(ax, x_sub, y_sub, step_i=1, step_j=1, lw=0.4):
        for i in range(0, x_sub.shape[0], step_i):
            ax.plot(x_sub[i, :], y_sub[i, :], color="#1f4e79", lw=lw, alpha=0.8)
        for j in range(0, x_sub.shape[1], step_j):
            ax.plot(x_sub[:, j], y_sub[:, j], color="#1f4e79", lw=lw, alpha=0.8)

    # 1. Full far-field view (coarsened by 4 for readability)
    ax = axes[0, 0]
    draw_mesh(ax, X, Y, step_i=4, step_j=2, lw=0.35)
    ax.set_aspect("equal")
    ax.set_title(f"Full C-Grid ({ni}x{nj}, {gtype})")
    ax.set_xlabel("x/c")
    ax.set_ylabel("y/c")

    # 2. Airfoil neighborhood
    ax = axes[0, 1]
    draw_mesh(ax, X, Y, step_i=2, step_j=1, lw=0.35)
    ax.set_xlim(-0.25, 1.35)
    ax.set_ylim(-0.6, 0.6)
    ax.set_aspect("equal")
    ax.set_title("Near-Airfoil View")
    ax.set_xlabel("x/c")
    ax.set_ylabel("y/c")

    # 3. Leading-edge zoom
    ax = axes[1, 0]
    draw_mesh(ax, X, Y, step_i=1, step_j=1, lw=0.4)
    ax.set_xlim(-0.04, 0.08)
    ax.set_ylim(-0.06, 0.06)
    ax.set_aspect("equal")
    ax.set_title("Leading-Edge Zoom")
    ax.set_xlabel("x/c")
    ax.set_ylabel("y/c")

    # 4. Trailing-edge + wake-cut zoom
    ax = axes[1, 1]
    draw_mesh(ax, X, Y, step_i=1, step_j=1, lw=0.4)
    ax.set_xlim(0.92, 1.08)
    ax.set_ylim(-0.06, 0.06)
    ax.set_aspect("equal")
    ax.set_title("Trailing-Edge & Wake-Cut Zoom")
    ax.set_xlabel("x/c")
    ax.set_ylabel("y/c")

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path)
    plt.close(fig)
    print(f"Saved grid inspection plot to {out_path}")


def main() -> None:
    parser = argparse.ArgumentParser(description="Inspect generated C-grid visually.")
    parser.add_argument("--grid", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    plot_grid_inspection(args.grid, args.out)


if __name__ == "__main__":
    main()
