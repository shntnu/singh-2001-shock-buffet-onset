#include "smoother.hpp"

#include "boundary.hpp"
#include "dissipation.hpp"
#include "flux.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace singh {

namespace {

// Solve strictly diagonally dominant 1D tridiagonal system with zero-Neumann endpoints:
//   Row 0:     (1 + e[0]) x[0] - e[0] x[1] = b[0]
//   Row m:    -e[m] x[m-1] + (1 + 2 e[m]) x[m] - e[m] x[m+1] = b[m]
//   Row n-1:  -e[n-1] x[n-2] + (1 + e[n-1]) x[n-1] = b[n-1]
// Solves all 4 components simultaneously sharing the same scalar matrix factors!
inline void thomas_solve_4comp(int n, const double* e,
                               double* x0, double* x1, double* x2, double* x3,
                               double* c_prime) {
    if (n <= 1) return;

    // Row 0
    {
        double diag = 1.0 + e[0];
        double inv = 1.0 / diag;
        c_prime[0] = -e[0] * inv;
        x0[0] *= inv;
        x1[0] *= inv;
        x2[0] *= inv;
        x3[0] *= inv;
    }

    // Forward sweep
    for (int m = 1; m < n; ++m) {
        double a = -e[m];
        double b = (m == n - 1) ? (1.0 + e[m]) : (1.0 + 2.0 * e[m]);
        double c = (m == n - 1) ? 0.0 : -e[m];
        double denom = b - a * c_prime[m - 1];
        double inv = 1.0 / denom;
        c_prime[m] = c * inv;
        x0[m] = (x0[m] - a * x0[m - 1]) * inv;
        x1[m] = (x1[m] - a * x1[m - 1]) * inv;
        x2[m] = (x2[m] - a * x2[m - 1]) * inv;
        x3[m] = (x3[m] - a * x3[m - 1]) * inv;
    }

    // Back substitution
    for (int m = n - 2; m >= 0; --m) {
        double cp = c_prime[m];
        x0[m] -= cp * x0[m + 1];
        x1[m] -= cp * x1[m + 1];
        x2[m] -= cp * x2[m + 1];
        x3[m] -= cp * x3[m + 1];
    }
}

} // namespace

void compute_timestep_and_irs(const Grid& g, const Config& cfg, LevelState& st,
                              bool is_coarse_level) {
    const int ni = g.ni;
    const int nj = g.nj;
    const double cfl = (is_coarse_level && cfg.mg_coarse_cfl > 0.0) ? cfg.mg_coarse_cfl : cfg.cfl;
    const double cfl_ratio = std::max(cfl, cfg.cfl) / cfg.cfl_star;
    const double sigma = cfg.sigma;
    // Keep parabolic spectral-radius bound in coarse dt even when coarse Qv=0:
    // prolongating dW_2h ~ dt_2h * R_restr into L0 wall/wake cells requires dt_2h bounded by Re_cell diffusion scale.
    const double cv = cfg.viscous ? cfg.cv_visc : 0.0;
    const double gamma_over_Re = cfg.gamma / cfg.reynolds;
    const double inv_Pr = 1.0 / cfg.prandtl;
    const double inv_Prt = 1.0 / cfg.prandtl_t;

    #pragma omp parallel for schedule(static)
    for (int j = 0; j < nj; ++j) {
        for (int i = 0; i < ni; ++i) {
            const double vol = g.vol(i, j);
            const double lxi = st.lam_xi(i, j);
            const double leta = st.lam_eta(i, j);

            double lv_sum = 0.0;
            if (cfg.viscous) {
                const double rho = st.W(0, i, j);
                double mut_dt = st.mu_t(i, j);
                if (cfg.dual_time_dt > 0.0) {
                    double mut_bot = mut_dt;
                    if (j > 0 || g.is_wake_cell(i)) {
                        mut_bot = 0.5 * (mut_dt + st.mu_t(i, j - 1));
                    }
                    const double mut_top = (j + 1 < nj) ? (0.5 * (mut_dt + st.mu_t(i, j + 1))) : mut_dt;
                    mut_dt = std::max(mut_dt, 0.5 * (mut_bot + mut_top));
                } else if (j == 0 && g.is_wake_cell(i)) {
                    mut_dt = std::max(mut_dt, 0.25 * (mut_dt + st.mu_t(i, -1)));
                }
                const double diff = (gamma_over_Re / rho) * (st.mu_l(i, j) * inv_Pr + mut_dt * inv_Prt);
                const double sxi2 = g.s_avg_xi_mag(i, j) * g.s_avg_xi_mag(i, j);
                const double seta2 = g.s_avg_eta_mag(i, j) * g.s_avg_eta_mag(i, j);
                lv_sum = diff * (sxi2 + seta2) / vol;
            }

            st.dt(i, j) = cfl * vol / (lxi + leta + cv * lv_sum);

            // Variable-coefficient Martinelli IRS weights (Singh 1995/1999; Swanson & Radespiel 1991 Eq. 29;
            // bounded by minimum RK5 stage factor alpha_2 = 1/6 so effective CFL <= CFL* at all 5 stages)
            double local_cfl_ratio = cfl_ratio;
            if (cfg.dual_time_dt > 0.0 && st.bdf_coeff > 0.0) {
                local_cfl_ratio /= (1.0 + (1.0 / 6.0) * st.bdf_coeff * st.dt(i, j) / cfg.dual_time_dt);
            }
            const double lsum = lxi + leta;
            const double phi_xi = 1.0 + std::pow(leta / lxi, sigma);
            const double phi_eta = 1.0 + std::pow(lxi / leta, sigma);

            const double r_xi = local_cfl_ratio * (lxi / lsum) * phi_xi;
            const double r_eta = local_cfl_ratio * (leta / lsum) * phi_eta;

            st.eps_xi(i, j) = std::max(0.0, 0.25 * (r_xi * r_xi - 1.0));
            st.eps_eta(i, j) = std::max(0.0, 0.25 * (r_eta * r_eta - 1.0));
        }
    }
}

void apply_irs(const Grid& g, const Config& cfg, const LevelState& st,
               Field4& R, double const_eps) {
    const int ni = g.ni;
    const int nj = g.nj;
    const bool use_const = (const_eps > 0.0);

    // 1. xi-sweep: j = 0..nj-1 (each row is contiguous in memory!)
    #pragma omp parallel
    {
        std::vector<double> e_buf(ni), cp_buf(ni);
        std::vector<double> x0(ni), x1(ni), x2(ni), x3(ni);

        #pragma omp for schedule(static)
        for (int j = 0; j < nj; ++j) {
            for (int i = 0; i < ni; ++i) {
                e_buf[i] = use_const ? const_eps : st.eps_xi(i, j);
                x0[i] = R(0, i, j);
                x1[i] = R(1, i, j);
                x2[i] = R(2, i, j);
                x3[i] = R(3, i, j);
            }
            thomas_solve_4comp(ni, e_buf.data(), x0.data(), x1.data(), x2.data(), x3.data(), cp_buf.data());
            for (int i = 0; i < ni; ++i) {
                R(0, i, j) = x0[i];
                R(1, i, j) = x1[i];
                R(2, i, j) = x2[i];
                R(3, i, j) = x3[i];
            }
        }
    }

    // 2. eta-sweep:
    //    - Solid wall / symmetry stations: length-nj tridiagonal from j=0 to nj-1
    //    - C-grid wake stations: if cfg.irs_coupled_wake, solve coupled length-(2*nj) tridiagonal
    //      seamlessly across the wake cut: (i_lo, nj-1)..(i_lo, 0) -> (i_up, 0)..(i_up, nj-1)
    if (g.type == GridType::CGrid && cfg.irs_coupled_wake) {
        // Airfoil columns i in [i_te_lo, i_te_up)
        #pragma omp parallel
        {
            std::vector<double> e_buf(nj), cp_buf(nj);
            std::vector<double> x0(nj), x1(nj), x2(nj), x3(nj);

            #pragma omp for schedule(static)
            for (int i = g.i_te_lo; i < g.i_te_up; ++i) {
                for (int j = 0; j < nj; ++j) {
                    e_buf[j] = use_const ? const_eps : st.eps_eta(i, j);
                    x0[j] = R(0, i, j);
                    x1[j] = R(1, i, j);
                    x2[j] = R(2, i, j);
                    x3[j] = R(3, i, j);
                }
                thomas_solve_4comp(nj, e_buf.data(), x0.data(), x1.data(), x2.data(), x3.data(), cp_buf.data());
                for (int j = 0; j < nj; ++j) {
                    R(0, i, j) = x0[j];
                    R(1, i, j) = x1[j];
                    R(2, i, j) = x2[j];
                    R(3, i, j) = x3[j];
                }
            }
        }

        // Coupled wake pairs iw = 0..n_wake-1
        const int n2 = 2 * nj;
        #pragma omp parallel
        {
            std::vector<double> e_buf(n2), cp_buf(n2);
            std::vector<double> x0(n2), x1(n2), x2(n2), x3(n2);

            #pragma omp for schedule(static)
            for (int iw = 0; iw < g.n_wake; ++iw) {
                const int i_lo = iw;
                const int i_up = g.wake_pair(iw);

                for (int j = 0; j < nj; ++j) {
                    int kl = nj - 1 - j; // lower outer (0) -> lower wake cut (nj-1)
                    e_buf[kl] = use_const ? const_eps : st.eps_eta(i_lo, j);
                    x0[kl] = R(0, i_lo, j);
                    x1[kl] = R(1, i_lo, j);
                    x2[kl] = R(2, i_lo, j);
                    x3[kl] = R(3, i_lo, j);

                    int ku = nj + j;     // upper wake cut (nj) -> upper outer (2*nj-1)
                    e_buf[ku] = use_const ? const_eps : st.eps_eta(i_up, j);
                    x0[ku] = R(0, i_up, j);
                    x1[ku] = R(1, i_up, j);
                    x2[ku] = R(2, i_up, j);
                    x3[ku] = R(3, i_up, j);
                }

                thomas_solve_4comp(n2, e_buf.data(), x0.data(), x1.data(), x2.data(), x3.data(), cp_buf.data());

                for (int j = 0; j < nj; ++j) {
                    int kl = nj - 1 - j;
                    R(0, i_lo, j) = x0[kl];
                    R(1, i_lo, j) = x1[kl];
                    R(2, i_lo, j) = x2[kl];
                    R(3, i_lo, j) = x3[kl];

                    int ku = nj + j;
                    R(0, i_up, j) = x0[ku];
                    R(1, i_up, j) = x1[ku];
                    R(2, i_up, j) = x2[ku];
                    R(3, i_up, j) = x3[ku];
                }
            }
        }
    } else {
        // Independent columns for all i = 0..ni-1
        #pragma omp parallel
        {
            std::vector<double> e_buf(nj), cp_buf(nj);
            std::vector<double> x0(nj), x1(nj), x2(nj), x3(nj);

            #pragma omp for schedule(static)
            for (int i = 0; i < ni; ++i) {
                for (int j = 0; j < nj; ++j) {
                    e_buf[j] = use_const ? const_eps : st.eps_eta(i, j);
                    x0[j] = R(0, i, j);
                    x1[j] = R(1, i, j);
                    x2[j] = R(2, i, j);
                    x3[j] = R(3, i, j);
                }
                thomas_solve_4comp(nj, e_buf.data(), x0.data(), x1.data(), x2.data(), x3.data(), cp_buf.data());
                for (int j = 0; j < nj; ++j) {
                    R(0, i, j) = x0[j];
                    R(1, i, j) = x1[j];
                    R(2, i, j) = x2[j];
                    R(3, i, j) = x3[j];
                }
            }
        }
    }
}

void rk5_step(const Grid& g, const Config& cfg, LevelState& st,
              double cl_vortex, bool is_coarse_level,
              std::array<double, 4>* out_stage0_res_l2) {
    static constexpr double alpha[5] = {0.25, 1.0 / 6.0, 0.375, 0.5, 1.0};
    const int ni = g.ni;
    const int nj = g.nj;
    const double beta = cfg.rk_beta;
    const double gamma_rk = cfg.rk_gamma;
    const double gm1 = cfg.gamma - 1.0;
    const bool use_coarse_2nd = (is_coarse_level && cfg.coarse_dissipation == "fixed_2nd");
    const bool check_rel = (is_coarse_level || cfg.mg_rel_guard_fine) && (cfg.mg_max_rel_change > 0.0);
    const double max_rel = cfg.mg_max_rel_change;

    const bool active_viscous = cfg.viscous && (!is_coarse_level || cfg.mg_coarse_viscous);
    const bool dual_active = (cfg.dual_time_dt > 0.0 && st.bdf_coeff > 0.0);
    const double inv_dt_phys = dual_active ? (1.0 / cfg.dual_time_dt) : 0.0;

    // Stage 0 preparation: save W0, evaluate viscous flux Qv(W0), spectral radii, dt, IRS weights
    update_thermodynamics_interior(g, cfg, st);
    apply_boundary_conditions(g, cfg, st, cl_vortex);
    st.W0.copy_from(st.W);

    if (active_viscous) {
        compute_viscous_flux(g, cfg, st);
    } else {
        st.Qv.fill(0.0);
    }
    compute_spectral_radii(g, cfg, st);
    compute_timestep_and_irs(g, cfg, st, is_coarse_level);

    for (int m = 0; m < 5; ++m) {
        if (m > 0) {
            update_thermodynamics_interior(g, cfg, st);
            apply_boundary_conditions(g, cfg, st, cl_vortex);
        }

        compute_convective_flux(g, cfg, st);

        // JST dissipation at stages 1 (m=0), 3 (m=2), 5 (m=4) with Singh (2001) Eq. (3) blending
        if (m == 0) {
            compute_dissipation(g, cfg, st, st.D, use_coarse_2nd);
        } else if (m == 2) {
            compute_dissipation(g, cfg, st, st.D_tmp, use_coarse_2nd);
            const double omb = 1.0 - beta;
            #pragma omp parallel for schedule(static)
            for (int j = 0; j < nj; ++j) {
                for (int i = 0; i < ni; ++i) {
                    for (int k = 0; k < 4; ++k) {
                        st.D(k, i, j) = beta * st.D_tmp(k, i, j) + omb * st.D(k, i, j);
                    }
                }
            }
        } else if (m == 4) {
            compute_dissipation(g, cfg, st, st.D_tmp, use_coarse_2nd);
            const double omg = 1.0 - gamma_rk;
            #pragma omp parallel for schedule(static)
            for (int j = 0; j < nj; ++j) {
                for (int i = 0; i < ni; ++i) {
                    for (int k = 0; k < 4; ++k) {
                        st.D(k, i, j) = gamma_rk * st.D_tmp(k, i, j) + omg * st.D(k, i, j);
                    }
                }
            }
        }

        // Optional exact stage-0 PDE residual norm:
        //   - steady/pseudo-time mode (!dual_active): unweighted cell RMS(||R / Omega||_2)
        //   - physical dual-time mode (dual_active): volume-weighted L2(Omega) norm sqrt(sum(Omega * (R*/Omega)^2) / sum(Omega))
        if (m == 0 && out_stage0_res_l2 != nullptr) {
            double s0 = 0.0, s1 = 0.0, s2 = 0.0, s3 = 0.0;
            double w_tot = 0.0;
            for (int j = 0; j < nj; ++j) {
                for (int i = 0; i < ni; ++i) {
                    const double vol = g.vol(i, j);
                    const double inv_v = 1.0 / vol;
                    double r0 = (st.Qc(0, i, j) + st.Qv(0, i, j) - st.D(0, i, j)) * inv_v;
                    double r1 = (st.Qc(1, i, j) + st.Qv(1, i, j) - st.D(1, i, j)) * inv_v;
                    double r2 = (st.Qc(2, i, j) + st.Qv(2, i, j) - st.D(2, i, j)) * inv_v;
                    double r3 = (st.Qc(3, i, j) + st.Qv(3, i, j) - st.D(3, i, j)) * inv_v;
                    if (dual_active) {
                        r0 += inv_dt_phys * (st.bdf_coeff * st.W0(0, i, j) + st.S_bdf(0, i, j));
                        r1 += inv_dt_phys * (st.bdf_coeff * st.W0(1, i, j) + st.S_bdf(1, i, j));
                        r2 += inv_dt_phys * (st.bdf_coeff * st.W0(2, i, j) + st.S_bdf(2, i, j));
                        r3 += inv_dt_phys * (st.bdf_coeff * st.W0(3, i, j) + st.S_bdf(3, i, j));
                    }
                    const double wt = dual_active ? vol : 1.0;
                    s0 += wt * r0 * r0;
                    s1 += wt * r1 * r1;
                    s2 += wt * r2 * r2;
                    s3 += wt * r3 * r3;
                    w_tot += wt;
                }
            }
            const double inv_w = 1.0 / std::max(w_tot, 1e-30);
            (*out_stage0_res_l2)[0] = std::sqrt(s0 * inv_w);
            (*out_stage0_res_l2)[1] = std::sqrt(s1 * inv_w);
            (*out_stage0_res_l2)[2] = std::sqrt(s2 * inv_w);
            (*out_stage0_res_l2)[3] = std::sqrt(s3 * inv_w);
        }

        // Build scaled RK stage increment with Melson-Sanetrik-Atkins (1993) point-implicit BDF denominator
        const double am = alpha[m];
        #pragma omp parallel for schedule(static)
        for (int j = 0; j < nj; ++j) {
            for (int i = 0; i < ni; ++i) {
                const double vol = g.vol(i, j);
                const double dt_tau = st.dt(i, j);
                const double dual_denom = dual_active ? (1.0 + am * st.bdf_coeff * dt_tau * inv_dt_phys) : 1.0;
                const double fac = (am * dt_tau / vol) / dual_denom;
                const double vol_rate = vol * inv_dt_phys;
                for (int k = 0; k < 4; ++k) {
                    double res = st.Qc(k, i, j) + st.Qv(k, i, j) - st.D(k, i, j);
                    if (is_coarse_level) res += st.P_mg(k, i, j);
                    if (dual_active) res += vol_rate * (st.bdf_coeff * st.W0(k, i, j) + st.S_bdf(k, i, j));
                    st.dW(k, i, j) = fac * res;
                }
            }
        }

        // Variable-coefficient Martinelli IRS applied to scaled stage increment
        if (cfg.irs_enabled) {
            apply_irs(g, cfg, st, st.dW);
        }

        // Update W = W0 - dW with strict positivity guard & optional relative-change limiter
        int n_bad = 0;
        long long stage_rel_clips = 0;
        #pragma omp parallel for schedule(static) reduction(+:n_bad,stage_rel_clips)
        for (int j = 0; j < nj; ++j) {
            for (int i = 0; i < ni; ++i) {
                const double r0 = st.W0(0, i, j);
                const double ru0 = st.W0(1, i, j);
                const double rv0 = st.W0(2, i, j);
                const double rE0 = st.W0(3, i, j);
                const double u2_0 = (r0 > 1e-12) ? ((ru0 * ru0 + rv0 * rv0) / (r0 * r0)) : 0.0;
                const double u2_cap = std::max(16.0, 1.05 * u2_0);
                const double p0 = check_rel ? std::max(gm1 * (rE0 - 0.5 * (ru0 * ru0 + rv0 * rv0) / r0), 1e-6) : 1.0;
                const double r_min = check_rel ? std::max(1e-6, (1.0 - max_rel) * r0) : 1e-6;
                const double p_min = check_rel ? std::max(1e-6, (1.0 - max_rel) * p0) : 1e-6;
                const double r_max = check_rel ? ((1.0 + 2.0 * max_rel) * r0) : 1e300;
                const double p_max = check_rel ? ((1.0 + 2.0 * max_rel) * p0) : 1e300;

                double r_new  = r0  - st.dW(0, i, j);
                double ru_new = ru0 - st.dW(1, i, j);
                double rv_new = rv0 - st.dW(2, i, j);
                double rE_new = rE0 - st.dW(3, i, j);

                double p_new = (r_new > 1e-6)
                             ? gm1 * (rE_new - 0.5 * (ru_new * ru_new + rv_new * rv_new) / r_new)
                             : -1.0;
                double u2_new = (r_new > 1e-6) ? ((ru_new * ru_new + rv_new * rv_new) / (r_new * r_new)) : 1e300;

                const bool hard_fail0 = (!std::isfinite(p_new) || r_new <= 1e-6 || p_new <= 1e-6);
                const bool soft_fail0 = check_rel && (r_new <= r_min || p_new <= p_min
                                                   || r_new > r_max || p_new > p_max || u2_new > u2_cap);

                if (hard_fail0 || soft_fail0) {
                    if (check_rel) ++stage_rel_clips;
                    // Under-relax safely if a transient overshoot tries to push rho/p negative or jump wildly
                    double relax = 0.5;
                    bool ok = false;
                    const int max_it = check_rel ? 12 : 8;
                    for (int it = 0; it < max_it; ++it) {
                        r_new  = r0  - relax * st.dW(0, i, j);
                        ru_new = ru0 - relax * st.dW(1, i, j);
                        rv_new = rv0 - relax * st.dW(2, i, j);
                        rE_new = rE0 - relax * st.dW(3, i, j);
                        p_new = (r_new > 1e-6)
                              ? gm1 * (rE_new - 0.5 * (ru_new * ru_new + rv_new * rv_new) / r_new)
                              : -1.0;
                        u2_new = (r_new > 1e-6) ? ((ru_new * ru_new + rv_new * rv_new) / (r_new * r_new)) : 1e300;
                        if (std::isfinite(p_new) && r_new > r_min && p_new > p_min
                            && r_new <= r_max && p_new <= p_max && (!check_rel || u2_new <= u2_cap)) {
                            ok = true;
                            break;
                        }
                        relax *= 0.5;
                    }
                    if (!ok) {
                        // Unconditionally count hard thermodynamic/NaN failures toward n_bad ([B2] / [P1-AGY-d6278752])
                        if (!std::isfinite(p_new) || r_new <= 1e-6 || p_new <= 1e-6) {
                            ++n_bad;
                        }
                        r_new = r0;
                        ru_new = ru0;
                        rv_new = rv0;
                        rE_new = rE0;
                    }
                }

                st.W(0, i, j) = r_new;
                st.W(1, i, j) = ru_new;
                st.W(2, i, j) = rv_new;
                st.W(3, i, j) = rE_new;
            }
        }
        st.rel_clips += stage_rel_clips;
        if (n_bad > ni * nj / 10) {
            throw std::runtime_error("Solver diverged: excessive non-positive cells (" + std::to_string(n_bad) + ")");
        }
    }

    update_thermodynamics_interior(g, cfg, st);
    apply_boundary_conditions(g, cfg, st, cl_vortex);
}

} // namespace singh
