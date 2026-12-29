#include "flux.hpp"

#include <algorithm>
#include <cmath>

namespace singh {

namespace {

inline void euler_flux_dot_S(double r, double ru, double rv, double rE, double p,
                             double sx, double sy,
                             double& f0, double& f1, double& f2, double& f3) {
    const double inv_r = 1.0 / r;
    const double u = ru * inv_r;
    const double v = rv * inv_r;
    const double vn = u * sx + v * sy;
    f0 = r * vn;
    f1 = ru * vn + p * sx;
    f2 = rv * vn + p * sy;
    f3 = (rE + p) * vn;
}

// Evaluate auxiliary dual-cell diamond Green-Gauss gradient for (v1 -> v2 -> v3 -> v4) CCW
inline void diamond_grad(double x1, double y1, double f1,
                         double x2, double y2, double f2,
                         double x3, double y3, double f3,
                         double x4, double y4, double f4,
                         double& dfdx, double& dfdy) {
    const double area2 = (x3 - x1) * (y4 - y2) - (y3 - y1) * (x4 - x2);
    const double inv_area2 = 1.0 / ((std::abs(area2) > 1e-30) ? area2 : (area2 >= 0.0 ? 1e-30 : -1e-30));

    // Trapezoidal Green-Gauss:
    //   2 * Omega' * dfdx = +(f2+f1)(y2-y1) + (f3+f2)(y3-y2) + (f4+f3)(y4-y3) + (f1+f4)(y1-y4)
    //   2 * Omega' * dfdy = -[(f2+f1)(x2-x1) + (f3+f2)(x3-x2) + (f4+f3)(x4-x3) + (f1+f4)(x1-x4)]
    // Note: algebraically simplifies to:
    //   (f1 - f3)*(y2 - y4) + (f2 - f4)*(y3 - y1)  [Wait: verify!]
    //   Let's verify: (f1+f2)(y2-y1)+(f2+f3)(y3-y2)+(f3+f4)(y4-y3)+(f4+f1)(y1-y4)
    //     coeff of f1: (y2-y1) + (y1-y4) = y2 - y4
    //     coeff of f2: (y2-y1) + (y3-y2) = y3 - y1
    //     coeff of f3: (y3-y2) + (y4-y3) = y4 - y2 = -(y2 - y4)
    //     coeff of f4: (y4-y3) + (y1-y4) = y1 - y3 = -(y3 - y1)
    //   Exact! And when f1=f2=f3=f4=C: (C-C)*(...) + (C-C)*(...) = 0.0 identically!
    const double num_x = (f1 - f3) * (y2 - y4) + (f2 - f4) * (y3 - y1);
    const double num_y = -((f1 - f3) * (x2 - x4) + (f2 - f4) * (x3 - x1));
    dfdx = num_x * inv_area2;
    dfdy = num_y * inv_area2;
}

inline void viscous_flux_from_grad(double uf, double vf,
                                   double ux, double uy, double vx, double vy,
                                   double thx, double thy,
                                   double mu_l_f, double mu_t_f,
                                   double sx, double sy,
                                   const Config& cfg,
                                   double& fv1, double& fv2, double& fv3) {
    const double inv_Re = 1.0 / cfg.reynolds;
    const double mu_eff = (mu_l_f + mu_t_f) * inv_Re;
    const double two_thirds = 2.0 / 3.0;
    const double txx = mu_eff * two_thirds * (2.0 * ux - vy);
    const double tyy = mu_eff * two_thirds * (2.0 * vy - ux);
    const double txy = mu_eff * (uy + vx);

    const double k_eff = (cfg.gamma / (cfg.gamma - 1.0)) * inv_Re *
                         (mu_l_f / cfg.prandtl + mu_t_f / cfg.prandtl_t);
    const double qx = -k_eff * thx;
    const double qy = -k_eff * thy;

    const double Thx = uf * txx + vf * txy - qx;
    const double Thy = uf * txy + vf * tyy - qy;

    fv1 = txx * sx + txy * sy;
    fv2 = txy * sx + tyy * sy;
    fv3 = Thx * sx + Thy * sy;
}

} // namespace

void compute_convective_flux(const Grid& g, const Config& cfg, LevelState& st,
                             bool freestream_all_faces) {
    const int ni = g.ni;
    const int nj = g.nj;

    // 1. xi-faces: i = 0..ni, j = 0..nj-1
    #pragma omp parallel for schedule(static)
    for (int j = 0; j < nj; ++j) {
        // Left boundary face i = 0 (ghost -1 holds characteristic state W_b)
        {
            int fid = g.fxi_idx(0, j);
            double sx = g.sxi_x[fid], sy = g.sxi_y[fid];
            double f0, f1, f2, f3;
            if (freestream_all_faces) {
                double fl0, fl1, fl2, fl3, fr0, fr1, fr2, fr3;
                euler_flux_dot_S(st.W(0, -1, j), st.W(1, -1, j), st.W(2, -1, j), st.W(3, -1, j), st.p(-1, j), sx, sy, fl0, fl1, fl2, fl3);
                euler_flux_dot_S(st.W(0, 0, j), st.W(1, 0, j), st.W(2, 0, j), st.W(3, 0, j), st.p(0, j), sx, sy, fr0, fr1, fr2, fr3);
                f0 = 0.5 * (fl0 + fr0); f1 = 0.5 * (fl1 + fr1); f2 = 0.5 * (fl2 + fr2); f3 = 0.5 * (fl3 + fr3);
            } else {
                euler_flux_dot_S(st.W(0, -1, j), st.W(1, -1, j), st.W(2, -1, j), st.W(3, -1, j), st.p(-1, j), sx, sy, f0, f1, f2, f3);
            }
            st.F_xi(0, 0, j) = f0; st.F_xi(1, 0, j) = f1; st.F_xi(2, 0, j) = f2; st.F_xi(3, 0, j) = f3;
        }

        // Interior xi-faces i = 1..ni-1: arithmetic flux average
        for (int i = 1; i < ni; ++i) {
            int fid = g.fxi_idx(i, j);
            double sx = g.sxi_x[fid], sy = g.sxi_y[fid];
            double fl0, fl1, fl2, fl3, fr0, fr1, fr2, fr3;
            euler_flux_dot_S(st.W(0, i - 1, j), st.W(1, i - 1, j), st.W(2, i - 1, j), st.W(3, i - 1, j), st.p(i - 1, j), sx, sy, fl0, fl1, fl2, fl3);
            euler_flux_dot_S(st.W(0, i, j), st.W(1, i, j), st.W(2, i, j), st.W(3, i, j), st.p(i, j), sx, sy, fr0, fr1, fr2, fr3);
            st.F_xi(0, i, j) = 0.5 * (fl0 + fr0);
            st.F_xi(1, i, j) = 0.5 * (fl1 + fr1);
            st.F_xi(2, i, j) = 0.5 * (fl2 + fr2);
            st.F_xi(3, i, j) = 0.5 * (fl3 + fr3);
        }

        // Right boundary face i = ni (ghost ni holds characteristic state W_b)
        {
            int fid = g.fxi_idx(ni, j);
            double sx = g.sxi_x[fid], sy = g.sxi_y[fid];
            double f0, f1, f2, f3;
            if (freestream_all_faces) {
                double fl0, fl1, fl2, fl3, fr0, fr1, fr2, fr3;
                euler_flux_dot_S(st.W(0, ni - 1, j), st.W(1, ni - 1, j), st.W(2, ni - 1, j), st.W(3, ni - 1, j), st.p(ni - 1, j), sx, sy, fl0, fl1, fl2, fl3);
                euler_flux_dot_S(st.W(0, ni, j), st.W(1, ni, j), st.W(2, ni, j), st.W(3, ni, j), st.p(ni, j), sx, sy, fr0, fr1, fr2, fr3);
                f0 = 0.5 * (fl0 + fr0); f1 = 0.5 * (fl1 + fr1); f2 = 0.5 * (fl2 + fr2); f3 = 0.5 * (fl3 + fr3);
            } else {
                euler_flux_dot_S(st.W(0, ni, j), st.W(1, ni, j), st.W(2, ni, j), st.W(3, ni, j), st.p(ni, j), sx, sy, f0, f1, f2, f3);
            }
            st.F_xi(0, ni, j) = f0; st.F_xi(1, ni, j) = f1; st.F_xi(2, ni, j) = f2; st.F_xi(3, ni, j) = f3;
        }
    }

    // 2. eta-faces: i = 0..ni-1, j = 0..nj
    // Bottom face j = 0 (wall / symmetry / wake-cut)
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < ni; ++i) {
        int fid = g.feta_idx(i, 0);
        double sx = g.seta_x[fid], sy = g.seta_y[fid];
        if (!freestream_all_faces && (g.is_wall_cell(i) || g.is_sym_cell(i))) {
            double pw = st.p(i, 0);
            if (!cfg.viscous && g.is_wall_cell(i) && cfg.inviscid_linear_pw && nj > 1) {
                pw = std::max(1.5 * st.p(i, 0) - 0.5 * st.p(i, 1), 0.1 * st.p(i, 0));
            }
            st.F_eta(0, i, 0) = 0.0;
            st.F_eta(1, i, 0) = pw * sx;
            st.F_eta(2, i, 0) = pw * sy;
            st.F_eta(3, i, 0) = 0.0;
        } else {
            // Wake cut (or freestream audit): exact central average across j=-1 and j=0
            double fb0, fb1, fb2, fb3, ft0, ft1, ft2, ft3;
            euler_flux_dot_S(st.W(0, i, -1), st.W(1, i, -1), st.W(2, i, -1), st.W(3, i, -1), st.p(i, -1), sx, sy, fb0, fb1, fb2, fb3);
            euler_flux_dot_S(st.W(0, i, 0), st.W(1, i, 0), st.W(2, i, 0), st.W(3, i, 0), st.p(i, 0), sx, sy, ft0, ft1, ft2, ft3);
            st.F_eta(0, i, 0) = 0.5 * (fb0 + ft0);
            st.F_eta(1, i, 0) = 0.5 * (fb1 + ft1);
            st.F_eta(2, i, 0) = 0.5 * (fb2 + ft2);
            st.F_eta(3, i, 0) = 0.5 * (fb3 + ft3);
        }
    }

    // Interior eta-faces j = 1..nj-1
    #pragma omp parallel for schedule(static)
    for (int j = 1; j < nj; ++j) {
        for (int i = 0; i < ni; ++i) {
            int fid = g.feta_idx(i, j);
            double sx = g.seta_x[fid], sy = g.seta_y[fid];
            double fb0, fb1, fb2, fb3, ft0, ft1, ft2, ft3;
            euler_flux_dot_S(st.W(0, i, j - 1), st.W(1, i, j - 1), st.W(2, i, j - 1), st.W(3, i, j - 1), st.p(i, j - 1), sx, sy, fb0, fb1, fb2, fb3);
            euler_flux_dot_S(st.W(0, i, j), st.W(1, i, j), st.W(2, i, j), st.W(3, i, j), st.p(i, j), sx, sy, ft0, ft1, ft2, ft3);
            st.F_eta(0, i, j) = 0.5 * (fb0 + ft0);
            st.F_eta(1, i, j) = 0.5 * (fb1 + ft1);
            st.F_eta(2, i, j) = 0.5 * (fb2 + ft2);
            st.F_eta(3, i, j) = 0.5 * (fb3 + ft3);
        }
    }

    // Top far-field eta-face j = nj
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < ni; ++i) {
        int fid = g.feta_idx(i, nj);
        double sx = g.seta_x[fid], sy = g.seta_y[fid];
        double f0, f1, f2, f3;
        if (freestream_all_faces) {
            double fb0, fb1, fb2, fb3, ft0, ft1, ft2, ft3;
            euler_flux_dot_S(st.W(0, i, nj - 1), st.W(1, i, nj - 1), st.W(2, i, nj - 1), st.W(3, i, nj - 1), st.p(i, nj - 1), sx, sy, fb0, fb1, fb2, fb3);
            euler_flux_dot_S(st.W(0, i, nj), st.W(1, i, nj), st.W(2, i, nj), st.W(3, i, nj), st.p(i, nj), sx, sy, ft0, ft1, ft2, ft3);
            f0 = 0.5 * (fb0 + ft0); f1 = 0.5 * (fb1 + ft1); f2 = 0.5 * (fb2 + ft2); f3 = 0.5 * (fb3 + ft3);
        } else {
            euler_flux_dot_S(st.W(0, i, nj), st.W(1, i, nj), st.W(2, i, nj), st.W(3, i, nj), st.p(i, nj), sx, sy, f0, f1, f2, f3);
        }
        st.F_eta(0, i, nj) = f0; st.F_eta(1, i, nj) = f1; st.F_eta(2, i, nj) = f2; st.F_eta(3, i, nj) = f3;
    }

    // 3. Assemble Qc = F_xi(i+1,j) - F_xi(i,j) + F_eta(i,j+1) - F_eta(i,j)
    #pragma omp parallel for schedule(static)
    for (int j = 0; j < nj; ++j) {
        for (int i = 0; i < ni; ++i) {
            for (int k = 0; k < 4; ++k) {
                st.Qc(k, i, j) = (st.F_xi(k, i + 1, j) - st.F_xi(k, i, j))
                               + (st.F_eta(k, i, j + 1) - st.F_eta(k, i, j));
            }
        }
    }
}

void compute_viscous_flux(const Grid& g, const Config& cfg, LevelState& st,
                          bool freestream_all_faces) {
    const int ni = g.ni;
    const int nj = g.nj;

    if (!cfg.viscous) {
        st.Qv.fill(0.0);
        std::fill(st.tau_wx.begin(), st.tau_wx.end(), 0.0);
        std::fill(st.tau_wy.begin(), st.tau_wy.end(), 0.0);
        return;
    }

    auto cell_u = [&](int i, int j) { return st.W(1, i, j) / st.W(0, i, j); };
    auto cell_v = [&](int i, int j) { return st.W(2, i, j) / st.W(0, i, j); };
    auto cell_th = [&](int i, int j) { return st.p(i, j) / st.W(0, i, j); };

    // 1. Vertex values via simple 4-cell average (Martinelli et al. 1986; Swanson & Radespiel 1991)
    #pragma omp parallel for schedule(static)
    for (int j = 0; j <= nj; ++j) {
        for (int i = 0; i <= ni; ++i) {
            int nid = g.node_idx(i, j);
            if (!freestream_all_faces && j == 0) {
                bool is_wall_node = false;
                bool is_te_node = false;
                if (g.type == GridType::CGrid) {
                    is_te_node = (i == g.i_te_lo || i == g.i_te_up);
                    is_wall_node = (i > g.i_te_lo && i < g.i_te_up);
                } else {
                    is_wall_node = (i >= g.n_wake);
                }

                if (is_wall_node) {
                    st.node_u[nid] = 0.0;
                    st.node_v[nid] = 0.0;
                    int il = std::max(i - 1, 0);
                    int ir = std::min(i, ni - 1);
                    st.node_th[nid] = 0.5 * (cell_th(il, 0) + cell_th(ir, 0));
                    continue;
                }
                if (is_te_node) {
                    // Sharp TE sits on the airfoil solid surface: u = v = 0;
                    // symmetric 4-cell average of p/rho around the TE.
                    st.node_u[nid] = 0.0;
                    st.node_v[nid] = 0.0;
                    st.node_th[nid] = 0.25 * (cell_th(g.i_te_lo - 1, 0) + cell_th(g.i_te_lo, 0)
                                            + cell_th(g.i_te_up - 1, 0) + cell_th(g.i_te_up, 0));
                    continue;
                }
            }

            // Standard 4-cell arithmetic average (automatically exact across wake cut via j=-1 ghosts)
            st.node_u[nid] = 0.25 * (cell_u(i - 1, j - 1) + cell_u(i, j - 1)
                                   + cell_u(i, j) + cell_u(i - 1, j));
            st.node_v[nid] = 0.25 * (cell_v(i - 1, j - 1) + cell_v(i, j - 1)
                                   + cell_v(i, j) + cell_v(i - 1, j));
            st.node_th[nid] = 0.25 * (cell_th(i - 1, j - 1) + cell_th(i, j - 1)
                                    + cell_th(i, j) + cell_th(i - 1, j));
        }
    }

    // 2. xi-face viscous fluxes: i = 0..ni, j = 0..nj-1
    // Diamond CCW: v1 = L(i-1,j), v2 = P(i,j), v3 = R(i,j), v4 = Q(i,j+1)
    #pragma omp parallel for schedule(static)
    for (int j = 0; j < nj; ++j) {
        for (int i = 0; i <= ni; ++i) {
            int fid = g.fxi_idx(i, j);
            double sx = g.sxi_x[fid], sy = g.sxi_y[fid];

            double x1 = g.xc(i - 1, j), y1 = g.yc(i - 1, j);
            double x2 = g.xn(i, j),     y2 = g.yn(i, j);
            double x3 = g.xc(i, j),     y3 = g.yc(i, j);
            double x4 = g.xn(i, j + 1), y4 = g.yn(i, j + 1);

            int nP = g.node_idx(i, j);
            int nQ = g.node_idx(i, j + 1);

            double uL = cell_u(i - 1, j), uR = cell_u(i, j);
            double vL = cell_v(i - 1, j), vR = cell_v(i, j);
            double thL = cell_th(i - 1, j), thR = cell_th(i, j);

            double ux, uy, vx, vy, thx, thy;
            diamond_grad(x1, y1, uL, x2, y2, st.node_u[nP], x3, y3, uR, x4, y4, st.node_u[nQ], ux, uy);
            diamond_grad(x1, y1, vL, x2, y2, st.node_v[nP], x3, y3, vR, x4, y4, st.node_v[nQ], vx, vy);
            diamond_grad(x1, y1, thL, x2, y2, st.node_th[nP], x3, y3, thR, x4, y4, st.node_th[nQ], thx, thy);

            double uf = 0.5 * (uL + uR);
            double vf = 0.5 * (vL + vR);
            double mul = 0.5 * (st.mu_l(i - 1, j) + st.mu_l(i, j));
            double mut = 0.5 * (st.mu_t(i - 1, j) + st.mu_t(i, j));

            double fv1, fv2, fv3;
            viscous_flux_from_grad(uf, vf, ux, uy, vx, vy, thx, thy, mul, mut, sx, sy, cfg, fv1, fv2, fv3);
            st.F_xi(0, i, j) = 0.0;
            st.F_xi(1, i, j) = fv1;
            st.F_xi(2, i, j) = fv2;
            st.F_xi(3, i, j) = fv3;
        }
    }

    // 3. eta-face viscous fluxes: i = 0..ni-1, j = 0..nj
    // Bottom face j = 0 (solid wall, symmetry, or wake cut)
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < ni; ++i) {
        int fid = g.feta_idx(i, 0);
        double sx = g.seta_x[fid], sy = g.seta_y[fid];

        if (!freestream_all_faces && g.is_wall_cell(i)) {
            // Exact half-cell normal gradient from u_w = v_w = 0 to cell center (i, 0);
            // adiabatic q_w . n = 0, u_w = v_w = 0 => viscous energy flux = 0 identically.
            double sm = std::max(g.seta_mag[fid], 1e-30);
            double nx = sx / sm;
            double ny = sy / sm;
            double inv_hn = 1.0 / g.h_wall[i];

            double u0 = cell_u(i, 0);
            double v0 = cell_v(i, 0);
            double ux = u0 * inv_hn * nx;
            double uy = u0 * inv_hn * ny;
            double vx = v0 * inv_hn * nx;
            double vy = v0 * inv_hn * ny;

            double mu_w = st.mu_l(i, 0) / cfg.reynolds; // mu_t_w = 0 at wall
            const double two_thirds = 2.0 / 3.0;
            double txx = mu_w * two_thirds * (2.0 * ux - vy);
            double tyy = mu_w * two_thirds * (2.0 * vy - ux);
            double txy = mu_w * (uy + vx);

            // Store wall shear stress vector tau . n_into_fluid for force / Cf integration
            st.tau_wx[i] = txx * nx + txy * ny;
            st.tau_wy[i] = txy * nx + tyy * ny;

            st.F_eta(0, i, 0) = 0.0;
            st.F_eta(1, i, 0) = txx * sx + txy * sy;
            st.F_eta(2, i, 0) = txy * sx + tyy * sy;
            st.F_eta(3, i, 0) = 0.0;
        } else if (!freestream_all_faces && g.is_sym_cell(i)) {
            // Symmetry plane: zero shear stress and zero normal heat flux
            st.tau_wx[i] = 0.0;
            st.tau_wy[i] = 0.0;
            st.F_eta(0, i, 0) = 0.0;
            st.F_eta(1, i, 0) = 0.0;
            st.F_eta(2, i, 0) = 0.0;
            st.F_eta(3, i, 0) = 0.0;
        } else {
            // Wake cut (or freestream audit): exact dual-cell diamond across paired wake cells
            // Diamond CCW: v1 = B(i,-1), v2 = C(i+1,0), v3 = T(i,0), v4 = D(i,0)
            st.tau_wx[i] = 0.0;
            st.tau_wy[i] = 0.0;

            double x1 = g.xc(i, -1),   y1 = g.yc(i, -1);
            double x2 = g.xn(i + 1, 0), y2 = g.yn(i + 1, 0);
            double x3 = g.xc(i, 0),    y3 = g.yc(i, 0);
            double x4 = g.xn(i, 0),    y4 = g.yn(i, 0);

            int nC = g.node_idx(i + 1, 0);
            int nD = g.node_idx(i, 0);

            double uB = cell_u(i, -1), uT = cell_u(i, 0);
            double vB = cell_v(i, -1), vT = cell_v(i, 0);
            double thB = cell_th(i, -1), thT = cell_th(i, 0);

            double ux, uy, vx, vy, thx, thy;
            diamond_grad(x1, y1, uB, x2, y2, st.node_u[nC], x3, y3, uT, x4, y4, st.node_u[nD], ux, uy);
            diamond_grad(x1, y1, vB, x2, y2, st.node_v[nC], x3, y3, vT, x4, y4, st.node_v[nD], vx, vy);
            diamond_grad(x1, y1, thB, x2, y2, st.node_th[nC], x3, y3, thT, x4, y4, st.node_th[nD], thx, thy);

            double uf = 0.5 * (uB + uT);
            double vf = 0.5 * (vB + vT);
            double mul = 0.5 * (st.mu_l(i, -1) + st.mu_l(i, 0));
            double mut = 0.5 * (st.mu_t(i, -1) + st.mu_t(i, 0));

            double fv1, fv2, fv3;
            viscous_flux_from_grad(uf, vf, ux, uy, vx, vy, thx, thy, mul, mut, sx, sy, cfg, fv1, fv2, fv3);
            st.F_eta(0, i, 0) = 0.0;
            st.F_eta(1, i, 0) = fv1;
            st.F_eta(2, i, 0) = fv2;
            st.F_eta(3, i, 0) = fv3;
        }
    }

    // Interior and top eta-faces: j = 1..nj
    // Diamond CCW: v1 = B(i, j-1), v2 = C(i+1, j), v3 = T(i, j), v4 = D(i, j)
    #pragma omp parallel for schedule(static)
    for (int j = 1; j <= nj; ++j) {
        for (int i = 0; i < ni; ++i) {
            int fid = g.feta_idx(i, j);
            double sx = g.seta_x[fid], sy = g.seta_y[fid];

            double x1 = g.xc(i, j - 1), y1 = g.yc(i, j - 1);
            double x2 = g.xn(i + 1, j), y2 = g.yn(i + 1, j);
            double x3 = g.xc(i, j),     y3 = g.yc(i, j);
            double x4 = g.xn(i, j),     y4 = g.yn(i, j);

            int nC = g.node_idx(i + 1, j);
            int nD = g.node_idx(i, j);

            double uB = cell_u(i, j - 1), uT = cell_u(i, j);
            double vB = cell_v(i, j - 1), vT = cell_v(i, j);
            double thB = cell_th(i, j - 1), thT = cell_th(i, j);

            double ux, uy, vx, vy, thx, thy;
            diamond_grad(x1, y1, uB, x2, y2, st.node_u[nC], x3, y3, uT, x4, y4, st.node_u[nD], ux, uy);
            diamond_grad(x1, y1, vB, x2, y2, st.node_v[nC], x3, y3, vT, x4, y4, st.node_v[nD], vx, vy);
            diamond_grad(x1, y1, thB, x2, y2, st.node_th[nC], x3, y3, thT, x4, y4, st.node_th[nD], thx, thy);

            double uf = 0.5 * (uB + uT);
            double vf = 0.5 * (vB + vT);
            double mul = 0.5 * (st.mu_l(i, j - 1) + st.mu_l(i, j));
            double mut = 0.5 * (st.mu_t(i, j - 1) + st.mu_t(i, j));

            double fv1, fv2, fv3;
            viscous_flux_from_grad(uf, vf, ux, uy, vx, vy, thx, thy, mul, mut, sx, sy, cfg, fv1, fv2, fv3);
            st.F_eta(0, i, j) = 0.0;
            st.F_eta(1, i, j) = fv1;
            st.F_eta(2, i, j) = fv2;
            st.F_eta(3, i, j) = fv3;
        }
    }

    // 4. Assemble Qv = -(F_v,xi(i+1,j) - F_v,xi(i,j) + F_v,eta(i,j+1) - F_v,eta(i,j))
    #pragma omp parallel for schedule(static)
    for (int j = 0; j < nj; ++j) {
        for (int i = 0; i < ni; ++i) {
            st.Qv(0, i, j) = 0.0;
            for (int k = 1; k < 4; ++k) {
                st.Qv(k, i, j) = -((st.F_xi(k, i + 1, j) - st.F_xi(k, i, j))
                                 + (st.F_eta(k, i, j + 1) - st.F_eta(k, i, j)));
            }
        }
    }
}

} // namespace singh
