#pragma once

#include "state.hpp"

#include <string>
#include <vector>

namespace singh {

enum class GridType : int {
    CGrid = 0,
    FlatPlate = 1
};

struct Grid {
    GridType type = GridType::CGrid;
    int ni_nodes = 0; // N_i = ni + 1
    int nj_nodes = 0; // N_j = nj + 1
    int ni = 0;       // cells in xi
    int nj = 0;       // cells in eta

    // C-grid partition (cells):
    //   [0, i_te_lo)        : lower wake cut
    //   [i_te_lo, i_le)     : lower airfoil (TE -> LE)
    //   [i_le, i_te_up)     : upper airfoil (LE -> TE)
    //   [i_te_up, ni)       : upper wake cut
    // For FlatPlate:
    //   [0, n_wake)         : symmetry plane ahead of leading edge
    //   [n_wake, ni)        : adiabatic no-slip plate wall
    int n_wake = 0;
    int i_te_lo = 0;
    int i_le = 0;
    int i_te_up = 0;

    // Nodes: (ni_nodes) x (nj_nodes), i fastest: j * ni_nodes + i
    std::vector<double> x;
    std::vector<double> y;

    // Cell metrics (interior cells + ghost centroids via Field2D)
    Field2D vol;       // cell area Omega > 0
    Field2D xc;        // cell center x (populated for i in [-1..ni], j in [-1..nj])
    Field2D yc;        // cell center y
    Field2D wall_dist; // arc length along constant-i line from j=0 face midpoint to cell center

    // Face vectors:
    //   sxi (i, j) for i in [0..ni], j in [0..nj-1]: points from cell (i-1,j) to (i,j) (+xi)
    //   seta(i, j) for i in [0..ni-1], j in [0..nj]: points from cell (i,j-1) to (i,j) (+eta)
    std::vector<double> sxi_x, sxi_y, sxi_mag;
    std::vector<double> seta_x, seta_y, seta_mag;

    // Cell-average directional face vectors for spectral radii
    Field2D s_avg_xi_x, s_avg_xi_y, s_avg_xi_mag;
    Field2D s_avg_eta_x, s_avg_eta_y, s_avg_eta_mag;

    // Perpendicular height from j=0 wall face to cell center (i, 0)
    std::vector<double> h_wall;

    inline int node_idx(int i, int j) const { return j * ni_nodes + i; }
    inline double xn(int i, int j) const { return x[node_idx(i, j)]; }
    inline double yn(int i, int j) const { return y[node_idx(i, j)]; }

    inline int fxi_idx(int i, int j) const { return j * (ni + 1) + i; }
    inline int feta_idx(int i, int j) const { return j * ni + i; }

    inline bool is_wall_cell(int i) const {
        if (type == GridType::CGrid) return (i >= i_te_lo && i < i_te_up);
        return (i >= n_wake);
    }

    inline bool is_wake_cell(int i) const {
        if (type == GridType::CGrid) return (i < i_te_lo || i >= i_te_up);
        return false;
    }

    inline bool is_sym_cell(int i) const {
        if (type == GridType::FlatPlate) return (i < n_wake);
        return false;
    }

    inline int wake_pair(int i) const { return ni - 1 - i; }

    void compute_metrics();
};

Grid load_binary_grid(const std::string& path);
Grid coarsen_grid(const Grid& fine);
std::vector<Grid> build_grid_hierarchy(const Grid& fine, int mg_levels);

} // namespace singh
