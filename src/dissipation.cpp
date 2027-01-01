#include "dissipation.hpp"

#include <algorithm>
#include <cmath>

namespace singh {

namespace {

inline double sabs_zero(double x, double delta) {
    return std::sqrt(x * x + delta * delta) - delta;
}

inline double smax_tie(double a, double b, double tau) {
    const double d = a - b;
    return 0.5 * (a + b + std::sqrt(d * d + tau * tau) - tau);
}

inline double spos_floor(double x, double tau) {
    return 0.5 * (x + std::sqrt(x * x + tau * tau));
}

} // namespace

void compute_spectral_radii(const Grid& g, const Config& cfg, LevelState& st) {
    const int ni = g.ni;
    const int nj = g.nj;
    const double gamma = cfg.gamma;
    const double sigma = cfg.sigma;
    const bool sc1 = cfg.smooth_c1;
    const double sw = cfg.smooth_c1_width;

    #pragma omp parallel for schedule(static)
    for (int j = 0; j < nj; ++j) {
        for (int i = 0; i < ni; ++i) {
            const double r = st.W(0, i, j);
            const double inv_r = 1.0 / r;
            const double u = st.W(1, i, j) * inv_r;
            const double v = st.W(2, i, j) * inv_r;
            const double a = std::sqrt(std::max(gamma * st.p(i, j) * inv_r, 1e-30));

            const double u_xi = u * g.s_avg_xi_x(i, j) + v * g.s_avg_xi_y(i, j);
            const double u_eta = u * g.s_avg_eta_x(i, j) + v * g.s_avg_eta_y(i, j);
            const double c_xi = a * g.s_avg_xi_mag(i, j);
            const double c_eta = a * g.s_avg_eta_mag(i, j);

            const double d_xi = (sw == 1.0) ? (1.0e-4 * c_xi + 1.0e-14) : (1.0e-4 * sw * c_xi + 1.0e-14);
            const double d_eta = (sw == 1.0) ? (1.0e-4 * c_eta + 1.0e-14) : (1.0e-4 * sw * c_eta + 1.0e-14);
            const double lxi = (sc1 ? sabs_zero(u_xi, d_xi) : std::abs(u_xi)) + c_xi;
            const double leta = (sc1 ? sabs_zero(u_eta, d_eta) : std::abs(u_eta)) + c_eta;

            st.lam_xi(i, j) = std::max(lxi, 1e-30);
            st.lam_eta(i, j) = std::max(leta, 1e-30);

            const double ratio_el = st.lam_eta(i, j) / st.lam_xi(i, j);
            const double ratio_le = st.lam_xi(i, j) / st.lam_eta(i, j);
            const double phi_xi = 1.0 + std::pow(ratio_el, sigma);
            const double phi_eta = 1.0 + std::pow(ratio_le, sigma);

            st.Lam_xi(i, j) = phi_xi * st.lam_xi(i, j);
            st.Lam_eta(i, j) = phi_eta * st.lam_eta(i, j);
        }
    }

    // Fill 1 ghost layer for Lam_xi, Lam_eta
    for (int i = 0; i < ni; ++i) {
        if (g.is_wake_cell(i)) {
            int ip = g.wake_pair(i);
            st.Lam_xi(i, -1) = st.Lam_xi(ip, 0);
            st.Lam_eta(i, -1) = st.Lam_eta(ip, 0);
        } else {
            st.Lam_xi(i, -1) = st.Lam_xi(i, 0);
            st.Lam_eta(i, -1) = st.Lam_eta(i, 0);
        }
        st.Lam_xi(i, nj) = st.Lam_xi(i, nj - 1);
        st.Lam_eta(i, nj) = st.Lam_eta(i, nj - 1);
    }
    for (int j = 0; j < nj; ++j) {
        st.Lam_xi(-1, j) = st.Lam_xi(0, j);
        st.Lam_eta(-1, j) = st.Lam_eta(0, j);
        st.Lam_xi(ni, j) = st.Lam_xi(ni - 1, j);
        st.Lam_eta(ni, j) = st.Lam_eta(ni - 1, j);
    }
}

void compute_pressure_switches(const Grid& g, const Config& cfg, LevelState& st) {
    const int ni = g.ni;
    const int nj = g.nj;
    constexpr double eps_p = 1e-12;
    const bool sc1 = cfg.smooth_c1;
    const double sw = cfg.smooth_c1_width;
    const double dp_smooth = (sw == 1.0) ? (1.0e-5 * cfg.p_inf()) : (1.0e-5 * sw * cfg.p_inf());

    #pragma omp parallel for schedule(static)
    for (int j = 0; j < nj; ++j) {
        for (int i = 0; i < ni; ++i) {
            const double pc = st.p(i, j);
            const double pl = st.p(i - 1, j);
            const double pr = st.p(i + 1, j);
            const double d2_xi = pr - 2.0 * pc + pl;
            const double num_xi = sc1 ? sabs_zero(d2_xi, dp_smooth) : std::abs(d2_xi);
            st.nu_xi(i, j) = num_xi
                           / (std::abs(pr) + 2.0 * std::abs(pc) + std::abs(pl) + eps_p);

            const double pb = st.p(i, j - 1);
            const double pt = st.p(i, j + 1);
            const double d2_eta = pt - 2.0 * pc + pb;
            const double num_eta = sc1 ? sabs_zero(d2_eta, dp_smooth) : std::abs(d2_eta);
            st.nu_eta(i, j) = num_eta
                            / (std::abs(pt) + 2.0 * std::abs(pc) + std::abs(pb) + eps_p);
        }
    }

    // Ghost switches for boundary faces & 4pt sensor
    for (int i = 0; i < ni; ++i) {
        if (g.is_wake_cell(i)) {
            int ip = g.wake_pair(i);
            st.nu_eta(i, -1) = st.nu_eta(ip, 0);
            st.nu_eta(i, -2) = st.nu_eta(ip, 1);
        } else {
            st.nu_eta(i, -1) = st.nu_eta(i, 0);
            st.nu_eta(i, -2) = st.nu_eta(i, 0);
        }
        st.nu_eta(i, nj) = st.nu_eta(i, nj - 1);
        st.nu_eta(i, nj + 1) = st.nu_eta(i, nj - 1);
    }
    for (int j = 0; j < nj; ++j) {
        st.nu_xi(-1, j) = st.nu_xi(0, j);
        st.nu_xi(-2, j) = st.nu_xi(0, j);
        st.nu_xi(ni, j) = st.nu_xi(ni - 1, j);
        st.nu_xi(ni + 1, j) = st.nu_xi(ni - 1, j);
    }
}

void compute_dissipation(const Grid& g, const Config& cfg, LevelState& st,
                         Field4& out_D, bool fixed_2nd_coarse) {
    const int ni = g.ni;
    const int nj = g.nj;
    const bool use_rhoH = (cfg.jst_energy == "rhoH");
    const bool use_4pt = (cfg.jst_sensor == "4pt");
    const bool use_cell_4th = (cfg.jst_4th == "cell");
    const bool use_wall_B3 = (cfg.jst_wall == "B3");
    const bool sc1 = cfg.smooth_c1;
    const double sw = cfg.smooth_c1_width;
    const double k2 = cfg.k2;
    const double k4 = cfg.k4;
    const double tau_nu = (sw == 1.0) ? 1.0e-4 : (1.0e-4 * sw);
    const double tau_e4 = ((sw == 1.0) ? 1.0e-4 : (1.0e-4 * sw)) * std::max(k4, 1.0e-6);

    auto wtilde = [&](int k, int i, int j) -> double {
        if (k == 3 && use_rhoH) return st.W(3, i, j) + st.p(i, j);
        return st.W(k, i, j);
    };

    if (fixed_2nd_coarse) {
        // Jameson/Martinelli fixed 2nd-difference coarse-grid dissipation (eps0 ~ 0.05)
        const double eps0 = cfg.coarse_eps0;

        // xi-faces i = 0..ni
        #pragma omp parallel for schedule(static)
        for (int j = 0; j < nj; ++j) {
            for (int i = 0; i <= ni; ++i) {
                const double Lam = 0.5 * (st.Lam_xi(i - 1, j) + st.Lam_xi(i, j));
                const double fac = Lam * eps0;
                for (int k = 0; k < 4; ++k) {
                    st.F_xi(k, i, j) = fac * (wtilde(k, i, j) - wtilde(k, i - 1, j));
                }
            }
        }

        // eta-faces j = 0..nj
        #pragma omp parallel for schedule(static)
        for (int j = 0; j <= nj; ++j) {
            for (int i = 0; i < ni; ++i) {
                if (j == 0 && (g.is_wall_cell(i) || g.is_sym_cell(i))) {
                    for (int k = 0; k < 4; ++k) st.F_eta(k, i, 0) = 0.0;
                    continue;
                }
                const double Lam = 0.5 * (st.Lam_eta(i, j - 1) + st.Lam_eta(i, j));
                const double fac = Lam * eps0;
                for (int k = 0; k < 4; ++k) {
                    st.F_eta(k, i, j) = fac * (wtilde(k, i, j) - wtilde(k, i, j - 1));
                }
            }
        }

        #pragma omp parallel for schedule(static)
        for (int j = 0; j < nj; ++j) {
            for (int i = 0; i < ni; ++i) {
                for (int k = 0; k < 4; ++k) {
                    out_D(k, i, j) = (st.F_xi(k, i + 1, j) - st.F_xi(k, i, j))
                                   + (st.F_eta(k, i, j + 1) - st.F_eta(k, i, j));
                }
            }
        }
        return;
    }

    // Full JST scalar artificial dissipation
    compute_pressure_switches(g, cfg, st);

    // 1. xi-direction dissipative fluxes (Stencil A1 at i=0 and i=ni: E_{-1} = 0, E_{ni} = 0)
    #pragma omp parallel for schedule(static)
    for (int j = 0; j < nj; ++j) {
        // Compute 2nd differences E_i for i in [-1..ni] (with A1: E_{-1} = E_{ni} = 0)
        // Use small stack/thread-local arrays per j-row (avoid allocations)
        for (int i = 0; i <= ni; ++i) {
            double nu_face;
            if (!sc1) {
                if (use_4pt) {
                    nu_face = std::max({st.nu_xi(i - 2, j), st.nu_xi(i - 1, j),
                                        st.nu_xi(i, j),     st.nu_xi(i + 1, j)});
                } else {
                    nu_face = std::max(st.nu_xi(i - 1, j), st.nu_xi(i, j));
                }
            } else {
                if (use_4pt) {
                    nu_face = smax_tie(smax_tie(st.nu_xi(i - 2, j), st.nu_xi(i - 1, j), tau_nu),
                                       smax_tie(st.nu_xi(i, j),     st.nu_xi(i + 1, j), tau_nu), tau_nu);
                } else {
                    nu_face = smax_tie(st.nu_xi(i - 1, j), st.nu_xi(i, j), tau_nu);
                }
            }
            const double eps2 = k2 * nu_face;
            const double eps4 = sc1 ? spos_floor(k4 - eps2, tau_e4) : std::max(0.0, k4 - eps2);
            const double Lam_f = 0.5 * (st.Lam_xi(i - 1, j) + st.Lam_xi(i, j));

            // For cell-centered Eq. (15) 4th-diff option:
            double c4_L = 0.0, c4_R = 0.0;
            if (use_cell_4th) {
                double e4_L = sc1 ? spos_floor(k4 - k2 * st.nu_xi(i - 1, j), tau_e4)
                                  : std::max(0.0, k4 - k2 * st.nu_xi(i - 1, j));
                double e4_R = sc1 ? spos_floor(k4 - k2 * st.nu_xi(i, j), tau_e4)
                                  : std::max(0.0, k4 - k2 * st.nu_xi(i, j));
                c4_L = st.Lam_xi(i - 1, j) * e4_L;
                c4_R = st.Lam_xi(i, j) * e4_R;
            }

            for (int k = 0; k < 4; ++k) {
                const double w_im1 = wtilde(k, i - 1, j);
                const double w_i   = wtilde(k, i, j);
                const double D1 = w_i - w_im1;

                // Stencil A1: E_{-1} = 0 at left outflow, E_{ni} = 0 at right outflow
                const double E_L = (i == 0)  ? 0.0 : (w_i - 2.0 * w_im1 + wtilde(k, i - 2, j));
                const double E_R = (i == ni) ? 0.0 : (wtilde(k, i + 1, j) - 2.0 * w_i + w_im1);

                if (use_cell_4th) {
                    st.F_xi(k, i, j) = Lam_f * eps2 * D1 - (c4_R * E_R - c4_L * E_L);
                } else {
                    st.F_xi(k, i, j) = Lam_f * (eps2 * D1 - eps4 * (E_R - E_L));
                }
            }
        }
    }

    // 2. eta-direction dissipative fluxes
    //    - Solid wall / sym (j=0): Stencil B1 (d_{i,-1/2}=0, E_{i,0}=0) or B3 (d_{i,-1/2}=d_{i,1/2}=0)
    //    - Wake cut (j=0): exact continuation across paired cells via j=-1, j=-2 ghosts
    //    - Outer far-field (j=nj): Stencil A1 (E_{i,nj} = 0)
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < ni; ++i) {
        const bool is_solid = (g.is_wall_cell(i) || g.is_sym_cell(i));
        for (int j = 0; j <= nj; ++j) {
            if (is_solid && j == 0) {
                for (int k = 0; k < 4; ++k) st.F_eta(k, i, 0) = 0.0;
                continue;
            }
            if (is_solid && use_wall_B3 && j == 1) {
                for (int k = 0; k < 4; ++k) st.F_eta(k, i, 1) = 0.0;
                continue;
            }

            double nu_face;
            if (!sc1) {
                if (use_4pt) {
                    nu_face = std::max({st.nu_eta(i, j - 2), st.nu_eta(i, j - 1),
                                        st.nu_eta(i, j),     st.nu_eta(i, j + 1)});
                } else {
                    nu_face = std::max(st.nu_eta(i, j - 1), st.nu_eta(i, j));
                }
            } else {
                if (use_4pt) {
                    nu_face = smax_tie(smax_tie(st.nu_eta(i, j - 2), st.nu_eta(i, j - 1), tau_nu),
                                       smax_tie(st.nu_eta(i, j),     st.nu_eta(i, j + 1), tau_nu), tau_nu);
                } else {
                    nu_face = smax_tie(st.nu_eta(i, j - 1), st.nu_eta(i, j), tau_nu);
                }
            }
            const double eps2 = k2 * nu_face;
            const double eps4 = sc1 ? spos_floor(k4 - eps2, tau_e4) : std::max(0.0, k4 - eps2);
            const double Lam_f = 0.5 * (st.Lam_eta(i, j - 1) + st.Lam_eta(i, j));

            double c4_B = 0.0, c4_T = 0.0;
            if (use_cell_4th) {
                double e4_B = sc1 ? spos_floor(k4 - k2 * st.nu_eta(i, j - 1), tau_e4)
                                  : std::max(0.0, k4 - k2 * st.nu_eta(i, j - 1));
                double e4_T = sc1 ? spos_floor(k4 - k2 * st.nu_eta(i, j), tau_e4)
                                  : std::max(0.0, k4 - k2 * st.nu_eta(i, j));
                c4_B = st.Lam_eta(i, j - 1) * e4_B;
                c4_T = st.Lam_eta(i, j) * e4_T;
            }

            for (int k = 0; k < 4; ++k) {
                const double w_jm1 = wtilde(k, i, j - 1);
                const double w_j   = wtilde(k, i, j);
                const double D1 = w_j - w_jm1;

                // E_B at cell (i, j-1):
                //   - For solid wall cell j-1 == 0: Stencil B1 forces E_{i,0} = 0!
                //   - For wake cut at j == 0: j-1 == -1 uses exact paired ghost j=-2!
                double E_B;
                if (is_solid && j == 1) {
                    E_B = 0.0;
                } else {
                    E_B = w_j - 2.0 * w_jm1 + wtilde(k, i, j - 2);
                }

                // E_T at cell (i, j):
                //   - At outer farfield j == nj: Stencil A1 forces E_{i,nj} = 0!
                double E_T;
                if (j == nj) {
                    E_T = 0.0;
                } else {
                    E_T = wtilde(k, i, j + 1) - 2.0 * w_j + w_jm1;
                }

                if (use_cell_4th) {
                    st.F_eta(k, i, j) = Lam_f * eps2 * D1 - (c4_T * E_T - c4_B * E_B);
                } else {
                    st.F_eta(k, i, j) = Lam_f * (eps2 * D1 - eps4 * (E_T - E_B));
                }
            }
        }
    }

    // 3. Assemble D = d_xi(i+1,j) - d_xi(i,j) + d_eta(i,j+1) - d_eta(i,j)
    #pragma omp parallel for schedule(static)
    for (int j = 0; j < nj; ++j) {
        for (int i = 0; i < ni; ++i) {
            for (int k = 0; k < 4; ++k) {
                out_D(k, i, j) = (st.F_xi(k, i + 1, j) - st.F_xi(k, i, j))
                               + (st.F_eta(k, i, j + 1) - st.F_eta(k, i, j));
            }
        }
    }
}

} // namespace singh
