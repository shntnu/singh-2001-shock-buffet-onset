#include "grid.hpp"

#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>

namespace singh {

void Grid::compute_metrics() {
    ni = ni_nodes - 1;
    nj = nj_nodes - 1;

    if (type == GridType::CGrid) {
        i_te_lo = n_wake;
        i_le = ni / 2;
        i_te_up = ni - n_wake;
    } else {
        i_te_lo = n_wake;
        i_le = n_wake;
        i_te_up = ni;
    }

    vol.resize(ni, nj, 0.0);
    xc.resize(ni, nj, 0.0);
    yc.resize(ni, nj, 0.0);
    wall_dist.resize(ni, nj, 0.0);

    size_t n_fxi = static_cast<size_t>(ni + 1) * static_cast<size_t>(nj);
    size_t n_feta = static_cast<size_t>(ni) * static_cast<size_t>(nj + 1);
    sxi_x.assign(n_fxi, 0.0);
    sxi_y.assign(n_fxi, 0.0);
    sxi_mag.assign(n_fxi, 0.0);
    seta_x.assign(n_feta, 0.0);
    seta_y.assign(n_feta, 0.0);
    seta_mag.assign(n_feta, 0.0);

    // xi-faces: between (i-1, j) and (i, j), edge from node (i, j) to (i, j+1), outward +xi = (dy, -dx)
    for (int j = 0; j < nj; ++j) {
        for (int i = 0; i <= ni; ++i) {
            double dx = xn(i, j + 1) - xn(i, j);
            double dy = yn(i, j + 1) - yn(i, j);
            int id = fxi_idx(i, j);
            sxi_x[id] = dy;
            sxi_y[id] = -dx;
            sxi_mag[id] = std::hypot(dy, dx);
        }
    }

    // eta-faces: between (i, j-1) and (i, j), edge from node (i+1, j) to (i, j), outward +eta = (y_i - y_{i+1}, x_{i+1} - x_i)
    for (int j = 0; j <= nj; ++j) {
        for (int i = 0; i < ni; ++i) {
            double dx = xn(i + 1, j) - xn(i, j);
            double dy = yn(i + 1, j) - yn(i, j);
            int id = feta_idx(i, j);
            seta_x[id] = -dy;
            seta_y[id] = dx;
            seta_mag[id] = std::hypot(dy, dx);
        }
    }

    double min_vol = 1e300;
    double max_gcl = 0.0;

    // Cell volumes and centroids
    for (int j = 0; j < nj; ++j) {
        for (int i = 0; i < ni; ++i) {
            double xA = xn(i, j), yA = yn(i, j);
            double xB = xn(i + 1, j), yB = yn(i + 1, j);
            double xC = xn(i + 1, j + 1), yC = yn(i + 1, j + 1);
            double xD = xn(i, j + 1), yD = yn(i, j + 1);

            double area = 0.5 * ((xC - xA) * (yD - yB) - (yC - yA) * (xD - xB));
            vol(i, j) = area;
            min_vol = std::min(min_vol, area);

            xc(i, j) = 0.25 * (xA + xB + xC + xD);
            yc(i, j) = 0.25 * (yA + yB + yC + yD);

            // Verify exact face-sum identity
            int r = fxi_idx(i + 1, j), l = fxi_idx(i, j);
            int t = feta_idx(i, j + 1), b = feta_idx(i, j);
            double gx = sxi_x[r] - sxi_x[l] + seta_x[t] - seta_x[b];
            double gy = sxi_y[r] - sxi_y[l] + seta_y[t] - seta_y[b];
            max_gcl = std::max(max_gcl, std::hypot(gx, gy));
        }
    }

    if (min_vol <= 0.0) {
        throw std::runtime_error("Grid has non-positive cell area: min_vol = " + std::to_string(min_vol));
    }

    // Ghost cell centroids (needed for auxiliary-cell Green-Gauss on boundary/wake faces)
    // Bottom boundary (j = -1)
    for (int i = 0; i < ni; ++i) {
        if (is_wake_cell(i)) {
            int ip = wake_pair(i);
            xc(i, -1) = xc(ip, 0);
            yc(i, -1) = yc(ip, 0);
            vol(i, -1) = vol(ip, 0);
        } else {
            double xf = 0.5 * (xn(i, 0) + xn(i + 1, 0));
            double yf = 0.5 * (yn(i, 0) + yn(i + 1, 0));
            xc(i, -1) = 2.0 * xf - xc(i, 0);
            yc(i, -1) = 2.0 * yf - yc(i, 0);
            vol(i, -1) = vol(i, 0);
        }
    }
    // Top boundary (j = nj)
    for (int i = 0; i < ni; ++i) {
        double xf = 0.5 * (xn(i, nj) + xn(i + 1, nj));
        double yf = 0.5 * (yn(i, nj) + yn(i + 1, nj));
        xc(i, nj) = 2.0 * xf - xc(i, nj - 1);
        yc(i, nj) = 2.0 * yf - yc(i, nj - 1);
        vol(i, nj) = vol(i, nj - 1);
    }
    // Left boundary (i = -1) & Right boundary (i = ni)
    for (int j = 0; j < nj; ++j) {
        double xf_l = 0.5 * (xn(0, j) + xn(0, j + 1));
        double yf_l = 0.5 * (yn(0, j) + yn(0, j + 1));
        xc(-1, j) = 2.0 * xf_l - xc(0, j);
        yc(-1, j) = 2.0 * yf_l - yc(0, j);
        vol(-1, j) = vol(0, j);

        double xf_r = 0.5 * (xn(ni, j) + xn(ni, j + 1));
        double yf_r = 0.5 * (yn(ni, j) + yn(ni, j + 1));
        xc(ni, j) = 2.0 * xf_r - xc(ni - 1, j);
        yc(ni, j) = 2.0 * yf_r - yc(ni - 1, j);
        vol(ni, j) = vol(ni - 1, j);
    }

    // Cell-average directional face vectors for Martinelli spectral radii
    s_avg_xi_x.resize(ni, nj);
    s_avg_xi_y.resize(ni, nj);
    s_avg_xi_mag.resize(ni, nj);
    s_avg_eta_x.resize(ni, nj);
    s_avg_eta_y.resize(ni, nj);
    s_avg_eta_mag.resize(ni, nj);

    for (int j = 0; j < nj; ++j) {
        for (int i = 0; i < ni; ++i) {
            int r = fxi_idx(i + 1, j), l = fxi_idx(i, j);
            int t = feta_idx(i, j + 1), b = feta_idx(i, j);
            double ax = 0.5 * (sxi_x[r] + sxi_x[l]);
            double ay = 0.5 * (sxi_y[r] + sxi_y[l]);
            s_avg_xi_x(i, j) = ax;
            s_avg_xi_y(i, j) = ay;
            s_avg_xi_mag(i, j) = std::hypot(ax, ay);

            double bx = 0.5 * (seta_x[t] + seta_x[b]);
            double by = 0.5 * (seta_y[t] + seta_y[b]);
            s_avg_eta_x(i, j) = bx;
            s_avg_eta_y(i, j) = by;
            s_avg_eta_mag(i, j) = std::hypot(bx, by);
        }
    }

    // Wall-normal arc-length distance along constant-i lines + perpendicular height h_wall
    h_wall.assign(static_cast<size_t>(ni), 0.0);
    for (int i = 0; i < ni; ++i) {
        double xf = 0.5 * (xn(i, 0) + xn(i + 1, 0));
        double yf = 0.5 * (yn(i, 0) + yn(i + 1, 0));

        // Exact perpendicular distance from j=0 face to cell center (i, 0)
        int fb = feta_idx(i, 0);
        double sm = std::max(seta_mag[fb], 1e-30);
        double nx = seta_x[fb] / sm;
        double ny = seta_y[fb] / sm;
        double hn = (xc(i, 0) - xf) * nx + (yc(i, 0) - yf) * ny;
        h_wall[i] = std::max(hn, 1e-15);

        double d = std::hypot(xc(i, 0) - xf, yc(i, 0) - yf);
        wall_dist(i, 0) = d;
        for (int j = 1; j < nj; ++j) {
            d += std::hypot(xc(i, j) - xc(i, j - 1), yc(i, j) - yc(i, j - 1));
            wall_dist(i, j) = d;
        }
    }
}

Grid load_binary_grid(const std::string& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("Cannot open grid file: " + path);

    char magic[8];
    in.read(magic, 8);
    if (std::memcmp(magic, "SGHGRID1", 8) != 0) {
        throw std::runtime_error("Invalid binary grid header in: " + path);
    }

    int32_t hdr[4];
    in.read(reinterpret_cast<char*>(hdr), 16);
    int ni_nodes = hdr[0];
    int nj_nodes = hdr[1];
    int n_wake = hdr[2];
    int gtype = hdr[3];

    size_t n = static_cast<size_t>(ni_nodes) * static_cast<size_t>(nj_nodes);
    std::vector<double> x_rowmajor(n), y_rowmajor(n);
    in.read(reinterpret_cast<char*>(x_rowmajor.data()), static_cast<std::streamsize>(n * sizeof(double)));
    in.read(reinterpret_cast<char*>(y_rowmajor.data()), static_cast<std::streamsize>(n * sizeof(double)));
    if (!in) throw std::runtime_error("Truncated grid file: " + path);

    Grid g;
    g.type = (gtype == 0) ? GridType::CGrid : GridType::FlatPlate;
    g.ni_nodes = ni_nodes;
    g.nj_nodes = nj_nodes;
    g.n_wake = n_wake;
    g.x.resize(n);
    g.y.resize(n);

    // Python writes X[i, j] with j fastest (row-major); convert to i fastest: j * ni_nodes + i
    for (int i = 0; i < ni_nodes; ++i) {
        for (int j = 0; j < nj_nodes; ++j) {
            g.x[g.node_idx(i, j)] = x_rowmajor[static_cast<size_t>(i) * nj_nodes + j];
            g.y[g.node_idx(i, j)] = y_rowmajor[static_cast<size_t>(i) * nj_nodes + j];
        }
    }
    g.compute_metrics();
    return g;
}

Grid coarsen_grid(const Grid& fine) {
    if (fine.ni % 2 != 0 || fine.nj % 2 != 0) {
        throw std::runtime_error("Grid dimensions not divisible by 2 for coarsening");
    }
    if (fine.type == GridType::CGrid && fine.n_wake % 2 != 0) {
        throw std::runtime_error("Wake cell count not divisible by 2 for coarsening");
    }
    if (fine.type == GridType::FlatPlate && fine.n_wake % 2 != 0) {
        throw std::runtime_error("FlatPlate n_pre not divisible by 2 for coarsening");
    }

    Grid coarse;
    coarse.type = fine.type;
    coarse.ni_nodes = fine.ni / 2 + 1;
    coarse.nj_nodes = fine.nj / 2 + 1;
    coarse.n_wake = fine.n_wake / 2;

    size_t n = static_cast<size_t>(coarse.ni_nodes) * static_cast<size_t>(coarse.nj_nodes);
    coarse.x.resize(n);
    coarse.y.resize(n);

    for (int j = 0; j < coarse.nj_nodes; ++j) {
        for (int i = 0; i < coarse.ni_nodes; ++i) {
            coarse.x[coarse.node_idx(i, j)] = fine.xn(2 * i, 2 * j);
            coarse.y[coarse.node_idx(i, j)] = fine.yn(2 * i, 2 * j);
        }
    }
    coarse.compute_metrics();
    return coarse;
}

std::vector<Grid> build_grid_hierarchy(const Grid& fine, int mg_levels) {
    std::vector<Grid> grids;
    grids.reserve(mg_levels);
    grids.push_back(fine);
    for (int l = 1; l < mg_levels; ++l) {
        grids.push_back(coarsen_grid(grids.back()));
    }
    return grids;
}

} // namespace singh
