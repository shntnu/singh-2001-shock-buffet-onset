#include "boundary.hpp"

#include <algorithm>
#include <cmath>

namespace singh {

namespace {

inline void store_prim_to_cell(Field4& W, Field2D& p_arr, Field2D& mu_l_arr,
                               int i, int j, double rho, double u, double v, double p,
                               const Config& cfg) {
    const double gm1 = cfg.gamma - 1.0;
    W(0, i, j) = rho;
    W(1, i, j) = rho * u;
    W(2, i, j) = rho * v;
    W(3, i, j) = p / gm1 + 0.5 * rho * (u * u + v * v);
    p_arr(i, j) = p;
    const double T = cfg.gamma * cfg.mach * cfg.mach * (p / rho);
    mu_l_arr(i, j) = sutherland_mu(T, cfg.suth_S());
}

inline void copy_cell(LevelState& st, int dst_i, int dst_j, int src_i, int src_j) {
    for (int k = 0; k < 4; ++k) st.W(k, dst_i, dst_j) = st.W(k, src_i, src_j);
    st.p(dst_i, dst_j) = st.p(src_i, src_j);
    st.mu_l(dst_i, dst_j) = st.mu_l(src_i, src_j);
}

// Compute 1D normal Riemann invariant boundary state (Kroll & Jain 1987; Thomas & Salas 1986 Eqs. 16-20).
// (nx, ny) is the OUTWARD unit normal pointing from interior to exterior.
// (xf, yf) is the face midpoint for Thomas & Salas compressible point-vortex reference state.
void compute_riemann_state(double r_int, double u_int, double v_int, double p_int,
                           double nx, double ny, double xf, double yf,
                           const Config& cfg, double cl_vortex,
                           double& r_b, double& u_b, double& v_b, double& p_b) {
    const double g = cfg.gamma;
    const double gm1 = g - 1.0;
    const double a_inf = cfg.a_inf();
    const double alpha = cfg.alpha_rad();

    double u_ref = std::cos(alpha);
    double v_ref = std::sin(alpha);
    double a_ref = a_inf;
    double r_ref = 1.0;
    double p_ref = cfg.p_inf();

    if (cfg.farfield_vortex && std::abs(cl_vortex) > 0.0 && cfg.mach < 0.999) {
        // Exact Thomas & Salas (1986) Eqs. 16a-c centered at quarter-chord (0.25, 0)
        const double dx = xf - 0.25;
        const double dy = yf;
        const double rad = std::hypot(dx, dy);
        if (rad > 1e-6) {
            const double theta = std::atan2(dy, dx);
            const double beta = std::sqrt(1.0 - cfg.mach * cfg.mach);
            const double st = std::sin(theta - alpha);
            const double denom = 1.0 - cfg.mach * cfg.mach * st * st;
            const double F = (cl_vortex / (4.0 * M_PI)) * (beta / rad) / denom;
            u_ref = std::cos(alpha) + F * std::sin(theta);
            v_ref = std::sin(alpha) - F * std::cos(theta);
            const double a2_ref = a_inf * a_inf + 0.5 * gm1 * (1.0 - u_ref * u_ref - v_ref * v_ref);
            if (a2_ref > 1e-6) {
                a_ref = std::sqrt(a2_ref);
                r_ref = std::pow(a_ref / a_inf, 2.0 / gm1);
                p_ref = r_ref * a2_ref / g;
            }
        }
    }

    const double a_int = std::sqrt(std::max(g * p_int / r_int, 1e-30));
    const double vn_int = u_int * nx + v_int * ny;
    const double vn_ref = u_ref * nx + v_ref * ny;

    // Supersonic inflow / outflow guards
    if (vn_int <= -a_int) {
        r_b = r_ref;
        u_b = u_ref;
        v_b = v_ref;
        p_b = p_ref;
        return;
    }
    if (vn_int >= a_int) {
        r_b = r_int;
        u_b = u_int;
        v_b = v_int;
        p_b = p_int;
        return;
    }

    const double Rp = vn_int + 2.0 * a_int / gm1;
    const double Rm = vn_ref - 2.0 * a_ref / gm1;
    const double vn_b = 0.5 * (Rp + Rm);
    const double a_b = std::max(0.25 * gm1 * (Rp - Rm), 1e-6);

    // Coordinate-free tangential velocity for exact mirror symmetry
    double utx, uty, s_b;
    if (!cfg.smooth_c1) {
        if (vn_b < 0.0) {
            // Subsonic inflow: tangential velocity and entropy from reference state
            utx = u_ref - vn_ref * nx;
            uty = v_ref - vn_ref * ny;
            s_b = p_ref / std::pow(r_ref, g);
        } else {
            // Subsonic outflow: tangential velocity and entropy from interior
            utx = u_int - vn_int * nx;
            uty = v_int - vn_int * ny;
            s_b = p_int / std::pow(r_int, g);
        }
    } else {
        const double bw = (cfg.smooth_c1_width == 1.0) ? (1.0e-3 * a_inf) : (1.0e-3 * cfg.smooth_c1_width * a_inf);
        const double z = std::clamp(vn_b / bw, -60.0, 60.0);
        const double w_out = 1.0 / (1.0 + std::exp(-z));
        const double w_in = 1.0 - w_out;
        const double utx_in = u_ref - vn_ref * nx;
        const double uty_in = v_ref - vn_ref * ny;
        const double s_in = p_ref / std::pow(r_ref, g);
        const double utx_out = u_int - vn_int * nx;
        const double uty_out = v_int - vn_int * ny;
        const double s_out = p_int / std::pow(r_int, g);
        utx = w_in * utx_in + w_out * utx_out;
        uty = w_in * uty_in + w_out * uty_out;
        s_b = w_in * s_in + w_out * s_out;
    }

    r_b = std::pow((a_b * a_b) / (g * s_b), 1.0 / gm1);
    p_b = r_b * a_b * a_b / g;
    u_b = vn_b * nx + utx;
    v_b = vn_b * ny + uty;
}

} // namespace

void init_freestream(const Grid& g, const Config& cfg, LevelState& st) {
    const double r_inf = 1.0;
    const double u_inf = cfg.u_inf();
    const double v_inf = cfg.v_inf();
    const double p_inf = cfg.p_inf();

    for (int j = -NG; j < g.nj + NG; ++j) {
        for (int i = -NG; i < g.ni + NG; ++i) {
            store_prim_to_cell(st.W, st.p, st.mu_l, i, j, r_inf, u_inf, v_inf, p_inf, cfg);
            st.mu_t(i, j) = 0.0;
        }
    }
}

void update_thermodynamics_interior(const Grid& g, const Config& cfg, LevelState& st) {
    const double gm1 = cfg.gamma - 1.0;
    const double gM2 = cfg.gamma * cfg.mach * cfg.mach;
    const double S_star = cfg.suth_S();

    #pragma omp parallel for schedule(static)
    for (int j = 0; j < g.nj; ++j) {
        for (int i = 0; i < g.ni; ++i) {
            const int id = st.W.idx(i, j);
            const double r = st.W.c[0][id];
            const double inv_r = 1.0 / r;
            const double u = st.W.c[1][id] * inv_r;
            const double v = st.W.c[2][id] * inv_r;
            const double p = gm1 * (st.W.c[3][id] - 0.5 * r * (u * u + v * v));
            st.p.data[id] = p;
            const double T = gM2 * p * inv_r;
            st.mu_l.data[id] = sutherland_mu(T, S_star);
        }
    }
}

void apply_boundary_conditions(const Grid& g, const Config& cfg, LevelState& st, double cl_vortex) {
    const int ni = g.ni;
    const int nj = g.nj;

    // 1. Bottom boundary (j = 0): solid wall, symmetry plane, or wake cut
    for (int i = 0; i < ni; ++i) {
        if (g.is_wake_cell(i)) {
            int ip = g.wake_pair(i);
            copy_cell(st, i, -1, ip, 0);
            copy_cell(st, i, -2, ip, 1);
        } else if (g.is_wall_cell(i)) {
            const double r0 = st.W(0, i, 0);
            const double inv_r0 = 1.0 / r0;
            const double u0 = st.W(1, i, 0) * inv_r0;
            const double v0 = st.W(2, i, 0) * inv_r0;
            const double p0 = st.p(i, 0);

            if (cfg.viscous) {
                // Adiabatic no-slip wall (Singh 1995/1999; Swanson & Radespiel 1991 Eq. 11)
                store_prim_to_cell(st.W, st.p, st.mu_l, i, -1, r0, -u0, -v0, p0, cfg);
                store_prim_to_cell(st.W, st.p, st.mu_l, i, -2, r0, -u0, -v0, p0, cfg);
            } else {
                // Inviscid slip wall: reflect normal velocity across wall face
                int fb = g.feta_idx(i, 0);
                double sm = std::max(g.seta_mag[fb], 1e-30);
                double nx = g.seta_x[fb] / sm;
                double ny = g.seta_y[fb] / sm;
                double vn = u0 * nx + v0 * ny;
                double ug = u0 - 2.0 * vn * nx;
                double vg = v0 - 2.0 * vn * ny;
                store_prim_to_cell(st.W, st.p, st.mu_l, i, -1, r0, ug, vg, p0, cfg);
                store_prim_to_cell(st.W, st.p, st.mu_l, i, -2, r0, ug, vg, p0, cfg);
            }
        } else {
            // FlatPlate symmetry plane ahead of leading edge
            const double r0 = st.W(0, i, 0);
            const double inv_r0 = 1.0 / r0;
            const double u0 = st.W(1, i, 0) * inv_r0;
            const double v0 = st.W(2, i, 0) * inv_r0;
            const double p0 = st.p(i, 0);
            store_prim_to_cell(st.W, st.p, st.mu_l, i, -1, r0, u0, -v0, p0, cfg);
            const double r1 = st.W(0, i, 1);
            const double inv_r1 = 1.0 / r1;
            const double u1 = st.W(1, i, 1) * inv_r1;
            const double v1 = st.W(2, i, 1) * inv_r1;
            const double p1 = st.p(i, 1);
            store_prim_to_cell(st.W, st.p, st.mu_l, i, -2, r1, u1, -v1, p1, cfg);
        }
    }

    // 2. Top outer far-field boundary (j = nj - 1 -> ghosts nj, nj+1)
    for (int i = 0; i < ni; ++i) {
        int ft = g.feta_idx(i, nj);
        double sm = std::max(g.seta_mag[ft], 1e-30);
        // seta at j=nj points outward (+eta)
        double nx = g.seta_x[ft] / sm;
        double ny = g.seta_y[ft] / sm;
        double xf = 0.5 * (g.xn(i, nj) + g.xn(i + 1, nj));
        double yf = 0.5 * (g.yn(i, nj) + g.yn(i + 1, nj));

        double r_int = st.W(0, i, nj - 1);
        double u_int = st.W(1, i, nj - 1) / r_int;
        double v_int = st.W(2, i, nj - 1) / r_int;
        double p_int = st.p(i, nj - 1);

        double rb, ub, vb, pb;
        compute_riemann_state(r_int, u_int, v_int, p_int, nx, ny, xf, yf, cfg, cl_vortex,
                              rb, ub, vb, pb);
        store_prim_to_cell(st.W, st.p, st.mu_l, i, nj, rb, ub, vb, pb, cfg);
        store_prim_to_cell(st.W, st.p, st.mu_l, i, nj + 1, rb, ub, vb, pb, cfg);
    }

    // 3. Left boundary (i = 0 -> ghosts -1, -2): lower wake outflow (CGrid) or inflow (FlatPlate)
    for (int j = 0; j < nj; ++j) {
        int fl = g.fxi_idx(0, j);
        double sm = std::max(g.sxi_mag[fl], 1e-30);
        // sxi at i=0 points INTO domain (+xi), so outward normal is -sxi
        double nx = -g.sxi_x[fl] / sm;
        double ny = -g.sxi_y[fl] / sm;
        double xf = 0.5 * (g.xn(0, j) + g.xn(0, j + 1));
        double yf = 0.5 * (g.yn(0, j) + g.yn(0, j + 1));

        double r_int = st.W(0, 0, j);
        double u_int = st.W(1, 0, j) / r_int;
        double v_int = st.W(2, 0, j) / r_int;
        double p_int = st.p(0, j);

        double rb, ub, vb, pb;
        compute_riemann_state(r_int, u_int, v_int, p_int, nx, ny, xf, yf, cfg, cl_vortex,
                              rb, ub, vb, pb);
        store_prim_to_cell(st.W, st.p, st.mu_l, -1, j, rb, ub, vb, pb, cfg);
        store_prim_to_cell(st.W, st.p, st.mu_l, -2, j, rb, ub, vb, pb, cfg);
    }

    // 4. Right boundary (i = ni - 1 -> ghosts ni, ni+1): upper wake outflow (CGrid) or subsonic outflow (FlatPlate)
    for (int j = 0; j < nj; ++j) {
        double r_int = st.W(0, ni - 1, j);
        double u_int = st.W(1, ni - 1, j) / r_int;
        double v_int = st.W(2, ni - 1, j) / r_int;
        double p_int = st.p(ni - 1, j);

        double rb, ub, vb, pb;
        if (g.type == GridType::FlatPlate) {
            // Standard subsonic boundary-layer outflow: fix p = p_inf, extrapolate rho, u, v
            rb = r_int;
            ub = u_int;
            vb = v_int;
            pb = cfg.p_inf();
        } else {
            int fr = g.fxi_idx(ni, j);
            double sm = std::max(g.sxi_mag[fr], 1e-30);
            // sxi at i=ni points OUT of domain (+xi)
            double nx = g.sxi_x[fr] / sm;
            double ny = g.sxi_y[fr] / sm;
            double xf = 0.5 * (g.xn(ni, j) + g.xn(ni, j + 1));
            double yf = 0.5 * (g.yn(ni, j) + g.yn(ni, j + 1));
            compute_riemann_state(r_int, u_int, v_int, p_int, nx, ny, xf, yf, cfg, cl_vortex,
                                  rb, ub, vb, pb);
        }
        store_prim_to_cell(st.W, st.p, st.mu_l, ni, j, rb, ub, vb, pb, cfg);
        store_prim_to_cell(st.W, st.p, st.mu_l, ni + 1, j, rb, ub, vb, pb, cfg);
    }

    // 5. Corner ghost cells (for 4-cell vertex averages at domain corners)
    if (g.type == GridType::CGrid) {
        // Wake exit corners pair seamlessly across the wake cut
        copy_cell(st, -1, -1, ni, 0);
        copy_cell(st, ni, -1, -1, 0);
    } else {
        copy_cell(st, -1, -1, -1, 0);
        copy_cell(st, ni, -1, ni, 0);
    }
    // Outer corners: average of two adjacent ghost cells
    for (int k = 0; k < 4; ++k) {
        st.W(k, -1, nj) = 0.5 * (st.W(k, -1, nj - 1) + st.W(k, 0, nj));
        st.W(k, ni, nj) = 0.5 * (st.W(k, ni, nj - 1) + st.W(k, ni - 1, nj));
    }
    st.p(-1, nj) = 0.5 * (st.p(-1, nj - 1) + st.p(0, nj));
    st.p(ni, nj) = 0.5 * (st.p(ni, nj - 1) + st.p(ni - 1, nj));
    st.mu_l(-1, nj) = 0.5 * (st.mu_l(-1, nj - 1) + st.mu_l(0, nj));
    st.mu_l(ni, nj) = 0.5 * (st.mu_l(ni, nj - 1) + st.mu_l(ni - 1, nj));

    // Also update ghost mu_t (wake continuation + zero-gradient elsewhere)
    for (int i = 0; i < ni; ++i) {
        if (g.is_wake_cell(i)) {
            int ip = g.wake_pair(i);
            st.mu_t(i, -1) = st.mu_t(ip, 0);
            st.mu_t(i, -2) = st.mu_t(ip, 1);
        } else {
            st.mu_t(i, -1) = 0.0;
            st.mu_t(i, -2) = 0.0;
        }
        st.mu_t(i, nj) = st.mu_t(i, nj - 1);
        st.mu_t(i, nj + 1) = st.mu_t(i, nj - 1);
    }
    for (int j = 0; j < nj; ++j) {
        st.mu_t(-1, j) = st.mu_t(0, j);
        st.mu_t(-2, j) = st.mu_t(0, j);
        st.mu_t(ni, j) = st.mu_t(ni - 1, j);
        st.mu_t(ni + 1, j) = st.mu_t(ni - 1, j);
    }
}

void apply_freestream_all_ghosts(const Grid& g, const Config& cfg, LevelState& st) {
    const double r_inf = 1.0;
    const double u_inf = cfg.u_inf();
    const double v_inf = cfg.v_inf();
    const double p_inf = cfg.p_inf();

    for (int j = -NG; j < g.nj + NG; ++j) {
        for (int i = -NG; i < g.ni + NG; ++i) {
            if (i >= 0 && i < g.ni && j >= 0 && j < g.nj) continue;
            store_prim_to_cell(st.W, st.p, st.mu_l, i, j, r_inf, u_inf, v_inf, p_inf, cfg);
            st.mu_t(i, j) = 0.0;
        }
    }
}

} // namespace singh
