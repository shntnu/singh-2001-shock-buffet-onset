#include "turbulence.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace singh {

namespace {

// Non-uniform 3-point quadratic peak interpolation around index p in [1, n-2]
inline void refine_peak_quadratic(const double* y, const double* F, int p, int n,
                                  double& y_max, double& F_max) {
    y_max = y[p];
    F_max = F[p];
    if (p <= 0 || p >= n - 1) return;
    if (F[p] < F[p - 1] || F[p] < F[p + 1]) return;

    const double h1 = y[p] - y[p - 1];
    const double h2 = y[p + 1] - y[p];
    if (h1 <= 1e-15 || h2 <= 1e-15) return;

    const double d1 = (F[p] - F[p - 1]) / h1;
    const double d2 = (F[p + 1] - F[p]) / h2;
    const double a = (d2 - d1) / (h1 + h2);
    if (a >= -1e-15) return; // not strictly concave down

    const double b = (d1 * h2 + d2 * h1) / (h1 + h2);
    double dy = -b / (2.0 * a);
    dy = std::clamp(dy, -0.5 * h1, 0.5 * h2);
    const double f_fit = F[p] + b * dy + a * dy * dy;
    if (f_fit >= F[p] && y[p] + dy > 0.0) {
        y_max = y[p] + dy;
        F_max = f_fit;
    }
}

inline double sig_smooth(double z) {
    const double zc = std::clamp(z, -60.0, 60.0);
    return 1.0 / (1.0 + std::exp(-zc));
}

inline double sabs_om(double x, double delta) {
    return std::sqrt(x * x + delta * delta) - delta;
}

inline double smin_tie(double a, double b, double tau) {
    const double d = a - b;
    return 0.5 * (a + b - std::sqrt(d * d + tau * tau) + tau);
}

inline double spos_val(double x, double tau) {
    return 0.5 * (x + std::sqrt(x * x + tau * tau));
}

// Smooth C^infty Boltzmann soft-argmax expectation using L4 temperature scale
// (exponent shift m cancels algebraically between numerator and denominator).
inline double boltzmann_max(const double* a, const double* w, int n, double beta_temp, double floor_scale) {
    double sum4 = 0.0;
    double wsum_raw = 0.0;
    double m = -1e300;
    for (int j = 0; j < n; ++j) {
        if (w[j] <= 0.0) continue;
        const double aj = a[j];
        const double a2 = aj * aj;
        sum4 += w[j] * a2 * a2;
        wsum_raw += w[j];
        m = std::max(m, aj);
    }
    if (wsum_raw <= 1e-30) return 0.0;
    const double scale = std::pow(sum4 / std::max(wsum_raw, 1.0) + std::pow(floor_scale, 4), 0.25);
    const double T = std::max(beta_temp * scale, 1e-14);
    double num = 0.0, den = 0.0;
    for (int j = 0; j < n; ++j) {
        if (w[j] <= 0.0) continue;
        const double ej = w[j] * std::exp(std::clamp((a[j] - m) / T, -80.0, 0.0));
        num += ej * a[j];
        den += ej;
    }
    return (den > 1e-300) ? (num / den) : 0.0;
}

void compute_baldwin_lomax_smooth_c1(const Grid& g, const Config& cfg, LevelState& st) {
    const int ni = g.ni;
    const int nj = g.nj;
    const double Re = cfg.reynolds;
    const double kappa = cfg.bl_kappa;
    const double Aplus = cfg.bl_aplus;
    const double K_clauser = cfg.bl_K;
    const double Ccp = cfg.bl_ccp;
    const double Ckleb = cfg.bl_ckleb;
    const double Cwk = cfg.bl_cwk;
    const double Cmutm = cfg.bl_cmutm;
    const double fds = cfg.bl_fds;
    const double y_cut = cfg.bl_y_cut;
    const double sw = cfg.smooth_c1_width;
    const double beta_T = std::max((sw == 1.0) ? cfg.smooth_bl_temp : (cfg.smooth_bl_temp * sw), 1.0e-3);
    const double w_ycut = (sw == 1.0) ? (0.02 * y_cut + 1e-12) : (0.02 * sw * y_cut + 1e-12);
    const double w_shk_y = (sw == 1.0) ? 0.003 : (0.003 * sw);
    const double w_shk_nu = (sw == 1.0) ? 0.008 : (0.008 * sw);
    const double w_ds_yp = (sw == 1.0) ? 10.0 : (10.0 * sw);
    const double w_ds_y = (sw == 1.0) ? 1.0e-4 : (1.0e-4 * sw);
    const double w_ds_fmin = (sw == 1.0) ? 0.15 : (0.15 * sw);
    const double w_ds_drop = (sw == 1.0) ? 0.025 : (0.025 * sw);
    const double w_fwake = (sw == 1.0) ? 1.0e-4 : (1.0e-4 * sw);
    const double w_cross = (sw == 1.0) ? 0.03 : (0.03 * sw);
    const double w_nat = (sw == 1.0) ? (0.05 * Cmutm + 1e-6) : (0.05 * sw * Cmutm + 1e-6);
    const double tau_s_cfg = (sw == 1.0) ? 2.0e-5 : (2.0e-5 * sw);

    const bool use_tau_max = (cfg.bl_tau_mode == "tau_max");
    const bool use_ds = (cfg.bl_fmax_mode == "degani_schiff");
    const bool tr_natural = (cfg.bl_transition == "bl_natural");
    const bool tr_forced = (cfg.bl_transition == "forced");
    const bool wake_min_vel = (cfg.bl_wake_y_mode == "min_vel");

    compute_vorticity(g, cfg, st);

    // 1. Airfoil / solid-wall stations
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < ni; ++i) {
        if (!g.is_wall_cell(i)) {
            if (g.is_sym_cell(i)) {
                for (int j = 0; j < nj; ++j) st.mu_t(i, j) = 0.0;
            }
            continue;
        }

        double tr_weight = 1.0;
        if (tr_forced) {
            const double xw = 0.5 * (g.xn(i, 0) + g.xn(i + 1, 0));
            const double dx_ramp = 0.015;
            if (xw <= cfg.bl_x_tr) {
                tr_weight = 0.0;
            } else if (xw < cfg.bl_x_tr + dx_ramp) {
                const double t = (xw - cfg.bl_x_tr) / dx_ramp;
                tr_weight = t * t * (3.0 - 2.0 * t);
            }
            if (tr_weight <= 0.0) {
                for (int j = 0; j < nj; ++j) st.mu_t(i, j) = 0.0;
                continue;
            }
        }

        // Stack buffers for nj <= 256 (avoids millions of OpenMP heap malloc/free lock contentions)
        std::array<double, 256> s_chi_ray, s_mu_om, s_U, s_y, s_yp, s_F, s_mut_in, s_chi_peak, s_mut_col, s_ones;
        std::vector<double> v_chi_ray, v_mu_om, v_U, v_y, v_yp, v_F, v_mut_in, v_chi_peak, v_mut_col, v_ones;
        double *chi_ray, *mu_om_arr, *U_arr, *y_arr, *yp_arr, *F_arr, *mut_in, *chi_peak, *mut_col, *ones_col;
        if (nj <= 256) {
            chi_ray = s_chi_ray.data(); mu_om_arr = s_mu_om.data(); U_arr = s_U.data();
            y_arr = s_y.data(); yp_arr = s_yp.data(); F_arr = s_F.data(); mut_in = s_mut_in.data();
            chi_peak = s_chi_peak.data(); mut_col = s_mut_col.data(); ones_col = s_ones.data();
        } else {
            v_chi_ray.resize(nj); v_mu_om.resize(nj); v_U.resize(nj);
            v_y.resize(nj); v_yp.resize(nj); v_F.resize(nj); v_mut_in.resize(nj);
            v_chi_peak.resize(nj, 0.0); v_mut_col.resize(nj, 0.0); v_ones.resize(nj, 1.0);
            chi_ray = v_chi_ray.data(); mu_om_arr = v_mu_om.data(); U_arr = v_U.data();
            y_arr = v_y.data(); yp_arr = v_yp.data(); F_arr = v_F.data(); mut_in = v_mut_in.data();
            chi_peak = v_chi_peak.data(); mut_col = v_mut_col.data(); ones_col = v_ones.data();
        }
        chi_peak[0] = 0.0;

        // Smooth wall-normal search mask chi_ray[j] (y <= y_cut and shock-vorticity survival)
        double surv_shk = 1.0;
        for (int j = 0; j < nj; ++j) {
            const double y = g.wall_dist(i, j);
            const double w_cut = sig_smooth((y_cut - y) / w_ycut);
            if (use_ds && j >= 2) {
                const double p_shk = sig_smooth((y - 0.02) / w_shk_y)
                                   * sig_smooth((st.nu_xi(i, j) - 0.05) / w_shk_nu);
                surv_shk *= (1.0 - p_shk);
            }
            chi_ray[j] = w_cut * surv_shk;
            mu_om_arr[j] = st.mu_l(i, j) * st.vort(i, j);
            const double r = st.W(0, i, j);
            const double u = st.W(1, i, j) / r;
            const double v = st.W(2, i, j) / r;
            U_arr[j] = std::sqrt(u * u + v * v + 1e-12) - 1e-6;
        }

        const double rho_w = st.W(0, i, 0);
        const double mu_w = st.mu_l(i, 0);
        double mu_omega_ref = 0.0;
        if (use_tau_max) {
            mu_omega_ref = boltzmann_max(mu_om_arr, chi_ray, nj, beta_T, 1e-6);
        } else {
            const double u0 = st.W(1, i, 0) / rho_w;
            const double v0 = st.W(2, i, 0) / rho_w;
            const double om_w = (std::sqrt(u0 * u0 + v0 * v0 + 1e-12) - 1e-6) / g.h_wall[i];
            mu_omega_ref = mu_w * om_w;
        }
        mu_omega_ref = spos_val(mu_omega_ref - 1e-12, 1e-12) + 1e-12;

        const double yplus_coeff = std::sqrt(Re * rho_w * mu_omega_ref) / mu_w;
        const double U_max = boltzmann_max(U_arr, chi_ray, nj, beta_T, 1e-4);

        for (int j = 0; j < nj; ++j) {
            const double y = g.wall_dist(i, j);
            const double yp = y * yplus_coeff;
            const double D = 1.0 - std::exp(-yp / Aplus);
            const double ell = kappa * y * D;
            const double rho = st.W(0, i, j);
            const double om = st.vort(i, j);

            y_arr[j] = y;
            yp_arr[j] = yp;
            F_arr[j] = y * om * D;
            mut_in[j] = Re * rho * ell * ell * om;
        }

        // Smooth Degani-Schiff first-peak survival mask over j = 1..nj-1
        // Maintain left-to-right running sum4, wsum, m_run identically to m = 1..j-1 summation order
        double surv_ds = 1.0;
        const double f_min_outer = 0.05 * spos_val(U_max - 0.1, 0.01) + 0.005;
        double run_sum4 = 0.0, run_wsum = 0.0, run_max = -1e300;
        for (int j = 1; j < nj; ++j) {
            if (use_ds && j >= 2) {
                const int m_new = j - 1;
                const double wm_new = chi_peak[m_new];
                if (wm_new > 0.0) {
                    const double fm2 = F_arr[m_new] * F_arr[m_new];
                    run_sum4 += wm_new * fm2 * fm2;
                    run_wsum += wm_new;
                    run_max = std::max(run_max, F_arr[m_new]);
                }
                if (run_wsum > 1e-30) {
                    const double sc = std::pow(run_sum4 / std::max(run_wsum, 1.0) + 1e-32, 0.25);
                    const double T_run = std::max(beta_T * sc, 1e-14);
                    double nf = 0.0, ny = 0.0, nyp = 0.0, df = 0.0;
                    for (int m = 1; m < j; ++m) {
                        if (chi_peak[m] <= 0.0) continue;
                        const double em = chi_peak[m] * std::exp(std::clamp((F_arr[m] - run_max) / T_run, -80.0, 0.0));
                        nf += em * F_arr[m];
                        ny += em * y_arr[m];
                        nyp += em * yp_arr[m];
                        df += em;
                    }
                    if (df > 1e-300) {
                        const double F_prev = nf / df;
                        const double y_prev = ny / df;
                        const double yp_prev = nyp / df;
                        const double p_drop = sig_smooth((yp_prev - 50.0) / w_ds_yp)
                                            * sig_smooth((y_prev - 5.0e-4) / w_ds_y)
                                            * sig_smooth((F_prev - f_min_outer) / (w_ds_fmin * f_min_outer + 1e-6))
                                            * sig_smooth((fds * F_prev - F_arr[j]) / (w_ds_drop * F_prev + 1e-6));
                        surv_ds *= (1.0 - p_drop);
                    }
                }
            }
            chi_peak[j] = chi_ray[j] * surv_ds;
        }

        // Boltzmann peak localization for (y_max, F_max)
        double sum4_F = 0.0, wsum_F = 0.0, m_F = -1e300;
        for (int j = 1; j < nj; ++j) {
            if (chi_peak[j] <= 0.0) continue;
            const double f2 = F_arr[j] * F_arr[j];
            sum4_F += chi_peak[j] * f2 * f2;
            wsum_F += chi_peak[j];
            m_F = std::max(m_F, F_arr[j]);
        }
        double y_max = 1e-6, F_max = 0.0;
        if (wsum_F > 1e-30) {
            const double sc_F = std::pow(sum4_F / std::max(wsum_F, 1.0) + 1e-32, 0.25);
            const double T_F = std::max(beta_T * sc_F, 1e-14);
            double ny = 0.0, nf = 0.0, df = 0.0;
            for (int j = 1; j < nj; ++j) {
                if (chi_peak[j] <= 0.0) continue;
                const double ej = chi_peak[j] * std::exp(std::clamp((F_arr[j] - m_F) / T_F, -80.0, 0.0));
                ny += ej * y_arr[j];
                nf += ej * F_arr[j];
                df += ej;
            }
            if (df > 1e-300) {
                y_max = std::max(ny / df, 1e-12);
                F_max = std::max(nf / df, 0.0);
            }
        }

        const double fw1 = y_max * F_max;
        const double fw2 = Cwk * y_max * (U_max * U_max) / (F_max + 1e-12);
        const double F_wake = smin_tie(fw1, fw2, w_fwake * (fw1 + 1e-8));

        // Smooth latched inner-to-outer crossover
        double surv_in = 1.0;
        for (int j = 0; j < nj; ++j) {
            const double rho = st.W(0, i, j);
            const double ratio = Ckleb * y_arr[j] / y_max;
            const double r2 = ratio * ratio;
            const double F_kleb = 1.0 / (1.0 + 5.5 * r2 * r2 * r2);
            const double mut_out = Re * K_clauser * Ccp * rho * F_wake * F_kleb;

            const double p_cross = sig_smooth((mut_in[j] - mut_out) / (w_cross * (mut_out + 1e-4)));
            surv_in *= (1.0 - p_cross);
            const double mt = (surv_in * mut_in[j] + (1.0 - surv_in) * mut_out) * tr_weight;
            mut_col[j] = mt;
            ones_col[j] = 1.0;
        }

        double nat_weight = 1.0;
        if (tr_natural) {
            const double max_mut = boltzmann_max(mut_col, ones_col, nj, beta_T, 1e-2);
            nat_weight = sig_smooth((max_mut - Cmutm) / w_nat);
        }
        for (int j = 0; j < nj; ++j) {
            st.mu_t(i, j) = nat_weight * mut_col[j];
        }
    }

    // 2. Wake stations (C-grid only)
    if (g.type == GridType::CGrid) {
        const int i_te_lo_wall = g.i_te_lo;
        const int i_te_up_wall = g.i_te_up - 1;

        #pragma omp parallel for schedule(static)
        for (int iw = 0; iw < g.n_wake; ++iw) {
            const int i_lo = g.i_te_lo - 1 - iw;
            const int i_up = g.i_te_up + iw;

            const int n_half = nj;
            const int n_tot = 2 * n_half;
            std::array<double, 512> ss_prof, sU_prof, som_prof, sw_core, sw_side, sy_side, sF_side;
            std::vector<double> vs_prof, vU_prof, vom_prof, vw_core, vw_side, vy_side, vF_side;
            double *s_prof, *U_prof, *om_prof, *w_core, *w_side, *y_side, *F_side;
            if (n_tot <= 512) {
                s_prof = ss_prof.data(); U_prof = sU_prof.data(); om_prof = som_prof.data(); w_core = sw_core.data();
                w_side = sw_side.data(); y_side = sy_side.data(); F_side = sF_side.data();
            } else {
                vs_prof.resize(n_tot); vU_prof.resize(n_tot); vom_prof.resize(n_tot); vw_core.resize(n_tot);
                vw_side.resize(n_tot); vy_side.resize(n_tot); vF_side.resize(n_tot);
                s_prof = vs_prof.data(); U_prof = vU_prof.data(); om_prof = vom_prof.data(); w_core = vw_core.data();
                w_side = vw_side.data(); y_side = vy_side.data(); F_side = vF_side.data();
            }

            for (int j = 0; j < n_half; ++j) {
                int kl = n_half - 1 - j;
                double rL = st.W(0, i_lo, j);
                double uL = st.W(1, i_lo, j) / rL;
                double vL = st.W(2, i_lo, j) / rL;
                double dL = g.wall_dist(i_lo, j);
                s_prof[kl] = -dL;
                U_prof[kl] = std::sqrt(uL * uL + vL * vL + 1e-12) - 1e-6;
                om_prof[kl] = st.vort(i_lo, j);
                w_core[kl] = sig_smooth((y_cut - dL) / w_ycut);

                int ku = n_half + j;
                double rU = st.W(0, i_up, j);
                double uU = st.W(1, i_up, j) / rU;
                double vU = st.W(2, i_up, j) / rU;
                double dU = g.wall_dist(i_up, j);
                s_prof[ku] = +dU;
                U_prof[ku] = std::sqrt(uU * uU + vU * vU + 1e-12) - 1e-6;
                om_prof[ku] = st.vort(i_up, j);
                w_core[ku] = sig_smooth((y_cut - dU) / w_ycut);
            }

            // Smooth wake centerline s0 and U_min (strictly s0 == 0.0 when symmetric!)
            double s0 = 0.0;
            double U_min = 0.5 * (U_prof[n_half - 1] + U_prof[n_half]);
            if (wake_min_vel) {
                double sum4 = 0.0, wsum = 0.0, u_min_shift = 1e300;
                for (int k = 0; k < n_tot; ++k) {
                    const double u2 = U_prof[k] * U_prof[k];
                    sum4 += w_core[k] * u2 * u2;
                    wsum += w_core[k];
                    u_min_shift = std::min(u_min_shift, U_prof[k]);
                }
                const double sc = std::pow(sum4 / std::max(wsum, 1.0) + 1e-24, 0.25);
                const double T_min = std::max(beta_T * sc, 1e-14);
                double ns = 0.0, nu = 0.0, du = 0.0;
                for (int k = 0; k < n_tot; ++k) {
                    const double ek = w_core[k] * std::exp(std::clamp(-(U_prof[k] - u_min_shift) / T_min, -80.0, 0.0));
                    ns += ek * s_prof[k];
                    nu += ek * U_prof[k];
                    du += ek;
                }
                if (du > 1e-300) {
                    s0 = ns / du;
                    U_min = nu / du;
                }
            }

            const double tau_s = tau_s_cfg;
            auto eval_half_wake_smooth = [&](bool upper_half, double& F_wake_out, double& y_max_out) {
                for (int k = 0; k < n_tot; ++k) {
                    const double ds = upper_half ? (s_prof[k] - s0) : (s0 - s_prof[k]);
                    const double m_half = sig_smooth(ds / tau_s);
                    w_side[k] = w_core[k] * m_half;
                    y_side[k] = spos_val(ds, tau_s);
                    F_side[k] = y_side[k] * om_prof[k];
                }
                const double U_max_side = boltzmann_max(U_prof, w_side, n_tot, beta_T, 1e-4);

                double sum4 = 0.0, wsum = 0.0, m_F = -1e300;
                for (int k = 0; k < n_tot; ++k) {
                    if (w_side[k] <= 0.0) continue;
                    const double f2 = F_side[k] * F_side[k];
                    sum4 += w_side[k] * f2 * f2;
                    wsum += w_side[k];
                    m_F = std::max(m_F, F_side[k]);
                }
                double ym = 1e-4, Fm = 0.0;
                if (wsum > 1e-30) {
                    const double sc = std::pow(sum4 / std::max(wsum, 1.0) + 1e-32, 0.25);
                    const double T_F = std::max(beta_T * sc, 1e-14);
                    double ny = 0.0, nf = 0.0, df = 0.0;
                    for (int k = 0; k < n_tot; ++k) {
                        if (w_side[k] <= 0.0) continue;
                        const double ek = w_side[k] * std::exp(std::clamp((F_side[k] - m_F) / T_F, -80.0, 0.0));
                        ny += ek * y_side[k];
                        nf += ek * F_side[k];
                        df += ek;
                    }
                    if (df > 1e-300) {
                        ym = std::max(ny / df, 1e-12);
                        Fm = std::max(nf / df, 0.0);
                    }
                }
                const double U_dif = spos_val(U_max_side - U_min, (sw == 1.0) ? 1e-4 : (1e-4 * sw));
                const double fw1 = ym * Fm;
                const double fw2 = Cwk * ym * (U_dif * U_dif) / (Fm + 1e-12);
                F_wake_out = smin_tie(fw1, fw2, w_fwake * (fw1 + 1e-8));
                y_max_out = ym;
            };

            double Fw_up = 0.0, ym_up = 1.0;
            double Fw_lo = 0.0, ym_lo = 1.0;
            eval_half_wake_smooth(true, Fw_up, ym_up);
            eval_half_wake_smooth(false, Fw_lo, ym_lo);

            const double xw_wake = 0.5 * (g.xn(i_up, 0) + g.xn(i_up + 1, 0));
            const double relax_fac = (cfg.bl_wake_relax > 1e-12)
                                   ? (1.0 - std::exp(-spos_val(xw_wake - 1.0, 1e-5) / cfg.bl_wake_relax))
                                   : 1.0;

            for (int j = 0; j < nj; ++j) {
                {
                    const double s = +g.wall_dist(i_up, j);
                    const double m_up = sig_smooth((s - s0) / tau_s);
                    const double y = sabs_om(s - s0, tau_s) + 0.5 * tau_s;
                    const double Fw = m_up * Fw_up + (1.0 - m_up) * Fw_lo;
                    const double ym = m_up * ym_up + (1.0 - m_up) * ym_lo;
                    const double ratio = Ckleb * y / ym;
                    const double r2 = ratio * ratio;
                    const double F_kleb = 1.0 / (1.0 + 5.5 * r2 * r2 * r2);
                    const double mt_eq = Re * K_clauser * Ccp * st.W(0, i_up, j) * Fw * F_kleb;
                    const double mt_te = st.mu_t(i_te_up_wall, j);
                    st.mu_t(i_up, j) = spos_val(mt_te + (mt_eq - mt_te) * relax_fac, 1e-8);
                }
                {
                    const double s = -g.wall_dist(i_lo, j);
                    const double m_up = sig_smooth((s - s0) / tau_s);
                    const double y = sabs_om(s - s0, tau_s) + 0.5 * tau_s;
                    const double Fw = m_up * Fw_up + (1.0 - m_up) * Fw_lo;
                    const double ym = m_up * ym_up + (1.0 - m_up) * ym_lo;
                    const double ratio = Ckleb * y / ym;
                    const double r2 = ratio * ratio;
                    const double F_kleb = 1.0 / (1.0 + 5.5 * r2 * r2 * r2);
                    const double mt_eq = Re * K_clauser * Ccp * st.W(0, i_lo, j) * Fw * F_kleb;
                    const double mt_te = st.mu_t(i_te_lo_wall, j);
                    st.mu_t(i_lo, j) = spos_val(mt_te + (mt_eq - mt_te) * relax_fac, 1e-8);
                }
            }
        }
    }

    sync_ghost_mu_t(g, st);
}

} // namespace

void compute_vorticity(const Grid& g, const Config& cfg, LevelState& st) {
    const int ni = g.ni;
    const int nj = g.nj;
    const bool sc1 = cfg.smooth_c1;

    auto cell_u = [&](int i, int j) { return st.W(1, i, j) / st.W(0, i, j); };
    auto cell_v = [&](int i, int j) { return st.W(2, i, j) / st.W(0, i, j); };

    // Distance-weighted face velocities for Green-Gauss cell velocity gradient:
    //   Omega * du/dx = sum_f u_f * S_x,out,  Omega * dv/dx = sum_f v_f * S_x,out, etc.
    // On stretched boundary-layer meshes, distance-weighted interpolation is exact for linear u(y).
    #pragma omp parallel for schedule(static)
    for (int j = 0; j < nj; ++j) {
        for (int i = 0; i < ni; ++i) {
            const double xc_c = g.xc(i, j), yc_c = g.yc(i, j);
            const double u_c = cell_u(i, j), v_c = cell_v(i, j);

            auto interp_face = [&](int i2, int j2, double xf, double yf, double& uf, double& vf) {
                double d1 = std::hypot(xf - xc_c, yf - yc_c);
                double d2 = std::hypot(g.xc(i2, j2) - xf, g.yc(i2, j2) - yf);
                double denom = d1 + d2;
                double w1 = (denom > 1e-30) ? (d2 / denom) : 0.5;
                double w2 = 1.0 - w1;
                uf = w1 * u_c + w2 * cell_u(i2, j2);
                vf = w1 * v_c + w2 * cell_v(i2, j2);
            };

            // Right face (i+1, j) -> +sxi(i+1, j)
            double uR, vR;
            {
                double xf = 0.5 * (g.xn(i + 1, j) + g.xn(i + 1, j + 1));
                double yf = 0.5 * (g.yn(i + 1, j) + g.yn(i + 1, j + 1));
                interp_face(i + 1, j, xf, yf, uR, vR);
            }
            // Left face (i, j) -> -sxi(i, j)
            double uL, vL;
            {
                double xf = 0.5 * (g.xn(i, j) + g.xn(i, j + 1));
                double yf = 0.5 * (g.yn(i, j) + g.yn(i, j + 1));
                interp_face(i - 1, j, xf, yf, uL, vL);
            }
            // Top face (i, j+1) -> +seta(i, j+1)
            double uT, vT;
            {
                double xf = 0.5 * (g.xn(i, j + 1) + g.xn(i + 1, j + 1));
                double yf = 0.5 * (g.yn(i, j + 1) + g.yn(i + 1, j + 1));
                interp_face(i, j + 1, xf, yf, uT, vT);
            }
            // Bottom face (i, j) -> -seta(i, j)
            double uB, vB;
            if (j == 0 && g.is_wall_cell(i) && cfg.viscous) {
                uB = 0.0;
                vB = 0.0;
            } else {
                double xf = 0.5 * (g.xn(i, j) + g.xn(i + 1, j));
                double yf = 0.5 * (g.yn(i, j) + g.yn(i + 1, j));
                interp_face(i, j - 1, xf, yf, uB, vB);
            }

            const int fR = g.fxi_idx(i + 1, j), fL = g.fxi_idx(i, j);
            const int fT = g.feta_idx(i, j + 1), fB = g.feta_idx(i, j);
            const double inv_vol = 1.0 / g.vol(i, j);

            const double dvdx = (vR * g.sxi_x[fR] - vL * g.sxi_x[fL]
                               + vT * g.seta_x[fT] - vB * g.seta_x[fB]) * inv_vol;
            const double dudy = (uR * g.sxi_y[fR] - uL * g.sxi_y[fL]
                               + uT * g.seta_y[fT] - uB * g.seta_y[fB]) * inv_vol;

            const double raw_om = dvdx - dudy;
            const double om_del = (cfg.smooth_c1_width == 1.0) ? 1.0e-4 : (1.0e-4 * cfg.smooth_c1_width);
            st.vort(i, j) = sc1 ? sabs_om(raw_om, om_del) : std::abs(raw_om);
        }
    }
}

void compute_baldwin_lomax(const Grid& g, const Config& cfg, LevelState& st) {
    if (!cfg.viscous || !cfg.turbulent) {
        st.mu_t.fill(0.0);
        return;
    }
    if (cfg.smooth_c1) {
        compute_baldwin_lomax_smooth_c1(g, cfg, st);
        return;
    }

    const int ni = g.ni;
    const int nj = g.nj;
    const double Re = cfg.reynolds;
    const double kappa = cfg.bl_kappa;
    const double Aplus = cfg.bl_aplus;
    const double K_clauser = cfg.bl_K;
    const double Ccp = cfg.bl_ccp;
    const double Ckleb = cfg.bl_ckleb;
    const double Cwk = cfg.bl_cwk;
    const double Cmutm = cfg.bl_cmutm;
    const double fds = cfg.bl_fds;
    const double y_cut = cfg.bl_y_cut;

    const bool use_tau_max = (cfg.bl_tau_mode == "tau_max");
    const bool use_ds = (cfg.bl_fmax_mode == "degani_schiff");
    const bool tr_natural = (cfg.bl_transition == "bl_natural");
    const bool tr_forced = (cfg.bl_transition == "forced");
    const bool wake_min_vel = (cfg.bl_wake_y_mode == "min_vel");

    compute_vorticity(g, cfg, st);

    // 1. Airfoil / solid-wall stations (each constant-i line is completely independent!)
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < ni; ++i) {
        if (!g.is_wall_cell(i)) {
            if (g.is_sym_cell(i)) {
                for (int j = 0; j < nj; ++j) st.mu_t(i, j) = 0.0;
            }
            continue;
        }

        // Forced transition check (x_wall < x_tr)
        double tr_weight = 1.0;
        if (tr_forced) {
            const double xw = 0.5 * (g.xn(i, 0) + g.xn(i + 1, 0));
            const double dx_ramp = 0.015;
            if (xw < cfg.bl_x_tr) {
                tr_weight = 0.0;
            } else if (xw < cfg.bl_x_tr + dx_ramp) {
                tr_weight = (xw - cfg.bl_x_tr) / dx_ramp;
            }
            if (tr_weight <= 0.0) {
                for (int j = 0; j < nj; ++j) st.mu_t(i, j) = 0.0;
                continue;
            }
        }

        // Determine j_end within y <= y_cut
        int j_end = nj - 1;
        for (int j = 0; j < nj; ++j) {
            if (g.wall_dist(i, j) > y_cut) {
                j_end = std::max(j - 1, 2);
                break;
            }
        }

        // Shock-cell cap in Degani-Schiff mode: avoid shock-foot vorticity above y = 0.02c
        int j_search_end = j_end;
        if (use_ds) {
            for (int j = 2; j <= j_end; ++j) {
                if (g.wall_dist(i, j) > 0.02 && st.nu_xi(i, j) > 0.05) {
                    j_search_end = std::max(j - 1, 2);
                    break;
                }
            }
        }

        // Wall quantities & reference shear stress (tau_max vs tau_wall)
        const double rho_w = st.W(0, i, 0);
        const double mu_w = st.mu_l(i, 0);

        double mu_omega_ref = 0.0;
        if (use_tau_max) {
            for (int j = 0; j <= j_search_end; ++j) {
                mu_omega_ref = std::max(mu_omega_ref, st.mu_l(i, j) * st.vort(i, j));
            }
        } else {
            // Exact wall shear gradient |u_0| / h_wall
            const double u0 = st.W(1, i, 0) / rho_w;
            const double v0 = st.W(2, i, 0) / rho_w;
            const double omega_w = std::hypot(u0, v0) / g.h_wall[i];
            mu_omega_ref = mu_w * omega_w;
        }
        mu_omega_ref = std::max(mu_omega_ref, 1e-12);

        // y+ = y * sqrt(Re * rho_w * mu_omega_ref) / mu_w
        const double yplus_coeff = std::sqrt(Re * rho_w * mu_omega_ref) / mu_w;

        // Per-line local arrays (nj <= 256 typically)
        std::vector<double> y_arr(nj), yp_arr(nj), F_arr(nj), mut_in(nj);
        double U_max = 0.0;

        for (int j = 0; j < nj; ++j) {
            const double y = g.wall_dist(i, j);
            const double yp = y * yplus_coeff;
            const double D = 1.0 - std::exp(-yp / Aplus);
            const double ell = kappa * y * D;
            const double rho = st.W(0, i, j);
            const double om = st.vort(i, j);

            y_arr[j] = y;
            yp_arr[j] = yp;
            F_arr[j] = y * om * D;
            mut_in[j] = Re * rho * ell * ell * om;

            if (j <= j_end) {
                const double u = st.W(1, i, j) / rho;
                const double v = st.W(2, i, j) / rho;
                U_max = std::max(U_max, std::hypot(u, v));
            }
        }

        // Peak search for (F_max, y_max)
        int j_peak = 1;
        double F_peak = F_arr[1];
        if (use_ds) {
            // Degani-Schiff (1986) first-peak cutoff: skip viscous sublayer / inner reverse-flow kinks
            // (require y+ > 50, y > 5e-4, and a genuine outer-layer peak F_peak > 0.05 * U_max before cutting off)
            const double f_min_outer = 0.05 * std::max(U_max, 0.1);
            for (int j = 1; j <= j_search_end; ++j) {
                if (F_arr[j] > F_peak) {
                    F_peak = F_arr[j];
                    j_peak = j;
                } else if (j > j_peak
                           && yp_arr[j_peak] > 50.0
                           && y_arr[j_peak] > 5.0e-4
                           && F_peak > f_min_outer
                           && F_arr[j] < fds * F_peak) {
                    break;
                }
            }
        } else {
            for (int j = 1; j <= j_search_end; ++j) {
                if (F_arr[j] > F_peak) {
                    F_peak = F_arr[j];
                    j_peak = j;
                }
            }
        }

        double y_max = y_arr[j_peak];
        double F_max = F_peak;
        if (cfg.bl_peak_interp) {
            refine_peak_quadratic(y_arr.data(), F_arr.data(), j_peak, j_search_end + 1, y_max, F_max);
        }

        if (F_max <= 1e-12 || y_max <= 1e-12) {
            for (int j = 0; j < nj; ++j) st.mu_t(i, j) = 0.0;
            continue;
        }

        const double U_dif = U_max; // U_min = 0 on solid wall
        const double F_wake = std::min(y_max * F_max, Cwk * y_max * (U_dif * U_dif) / (F_max + 1e-12));

        // March outward and switch from inner to outer at crossover
        bool in_outer = false;
        double max_mut = 0.0;
        for (int j = 0; j < nj; ++j) {
            const double rho = st.W(0, i, j);
            const double ratio = Ckleb * y_arr[j] / y_max;
            const double r2 = ratio * ratio;
            const double r6 = r2 * r2 * r2;
            const double F_kleb = 1.0 / (1.0 + 5.5 * r6);
            const double mut_out = Re * K_clauser * Ccp * rho * F_wake * F_kleb;

            if (!in_outer && mut_in[j] >= mut_out) in_outer = true;
            double mt = (in_outer ? mut_out : mut_in[j]) * tr_weight;
            mt = std::max(mt, 0.0);
            st.mu_t(i, j) = mt;
            max_mut = std::max(max_mut, mt);
        }

        // Original Baldwin-Lomax natural transition criterion
        if (tr_natural && max_mut < Cmutm) {
            for (int j = 0; j < nj; ++j) st.mu_t(i, j) = 0.0;
        }
    }

    // 2. Wake stations (C-grid only): process paired stations (i_lo, i_up) symmetrically
    if (g.type == GridType::CGrid) {
        // Compute TE reference mu_t profile for optional wake relaxation
        const int i_te_lo_wall = g.i_te_lo;
        const int i_te_up_wall = g.i_te_up - 1;

        #pragma omp parallel for schedule(static)
        for (int iw = 0; iw < g.n_wake; ++iw) {
            const int i_lo = g.i_te_lo - 1 - iw; // marches downstream from TE (i_te_lo-1 down to 0)
            const int i_up = g.i_te_up + iw;     // paired upper wake (i_te_up up to ni-1)

            // Determine j_end within y <= y_cut on wake
            int j_end = nj - 1;
            for (int j = 0; j < nj; ++j) {
                if (g.wall_dist(i_up, j) > y_cut) {
                    j_end = std::max(j - 1, 2);
                    break;
                }
            }

            // Build signed 1D profile across wake:
            //   k = 0..j_end              : lower side from j = j_end down to j = 0 (s < 0)
            //   k = j_end+1 .. 2*j_end+1  : upper side from j = 0 up to j = j_end   (s > 0)
            const int n_half = j_end + 1;
            const int n_tot = 2 * n_half;
            std::vector<double> s_prof(n_tot), U_prof(n_tot), om_prof(n_tot);

            double U_max_all = 0.0;
            for (int j = 0; j < n_half; ++j) {
                int kl = n_half - 1 - j;
                double rL = st.W(0, i_lo, j);
                double uL = st.W(1, i_lo, j) / rL;
                double vL = st.W(2, i_lo, j) / rL;
                s_prof[kl] = -g.wall_dist(i_lo, j);
                U_prof[kl] = std::hypot(uL, vL);
                om_prof[kl] = st.vort(i_lo, j);
                U_max_all = std::max(U_max_all, U_prof[kl]);

                int ku = n_half + j;
                double rU = st.W(0, i_up, j);
                double uU = st.W(1, i_up, j) / rU;
                double vU = st.W(2, i_up, j) / rU;
                s_prof[ku] = +g.wall_dist(i_up, j);
                U_prof[ku] = std::hypot(uU, vU);
                om_prof[ku] = st.vort(i_up, j);
                U_max_all = std::max(U_max_all, U_prof[ku]);
            }

            // Determine wake centerline s0 and U_min (strictly symmetric when U_lo == U_up!)
            double s0 = 0.0;
            double U_min = 0.5 * (U_prof[n_half - 1] + U_prof[n_half]);
            if (wake_min_vel) {
                double u_best = 1e300;
                for (int k = 0; k < n_tot; ++k) u_best = std::min(u_best, U_prof[k]);

                // Average s over all tied minima (at alpha=0, k=n_half-1 and k=n_half tie -> s0=0.0!)
                double s_sum = 0.0;
                int count = 0;
                int k_best = n_half;
                for (int k = 0; k < n_tot; ++k) {
                    if (U_prof[k] <= u_best + 1e-13 * std::max(1.0, u_best)) {
                        s_sum += s_prof[k];
                        ++count;
                        k_best = k;
                    }
                }
                U_min = u_best;
                if (count >= 2) {
                    s0 = s_sum / static_cast<double>(count);
                } else {
                    s0 = s_prof[k_best];
                    // Smooth 3-point quadratic minimum if strictly interior
                    if (cfg.bl_peak_interp && k_best > 0 && k_best < n_tot - 1) {
                        double h1 = s_prof[k_best] - s_prof[k_best - 1];
                        double h2 = s_prof[k_best + 1] - s_prof[k_best];
                        if (h1 > 1e-15 && h2 > 1e-15) {
                            double d1 = (U_prof[k_best] - U_prof[k_best - 1]) / h1;
                            double d2 = (U_prof[k_best + 1] - U_prof[k_best]) / h2;
                            double a = (d2 - d1) / (h1 + h2);
                            if (a > 1e-15) {
                                double b = (d1 * h2 + d2 * h1) / (h1 + h2);
                                double ds = std::clamp(-b / (2.0 * a), -0.5 * h1, 0.5 * h2);
                                s0 = s_prof[k_best] + ds;
                                U_min = std::max(0.0, U_prof[k_best] + b * ds + a * ds * ds);
                            }
                        }
                    }
                }
            }

            // Compute outer-only wake eddy viscosity symmetrically for each side of s0:
            //   Upper half (s >= s0) -> F_max_up, y_max_up, U_max_up
            //   Lower half (s <= s0) -> F_max_lo, y_max_lo, U_max_lo
            // Using global wake F_max & y_max per half-wake (D == 1 in wake)
            auto eval_half_wake = [&](bool upper_half, double& F_wake_out, double& y_max_out) {
                std::vector<double> y_side, F_side;
                y_side.reserve(n_tot);
                F_side.reserve(n_tot);
                double U_max_side = U_min;

                if (upper_half) {
                    for (int k = 0; k < n_tot; ++k) {
                        if (s_prof[k] >= s0) {
                            double y = s_prof[k] - s0;
                            y_side.push_back(y);
                            F_side.push_back(y * om_prof[k]);
                            U_max_side = std::max(U_max_side, U_prof[k]);
                        }
                    }
                } else {
                    for (int k = n_tot - 1; k >= 0; --k) {
                        if (s_prof[k] <= s0) {
                            double y = s0 - s_prof[k];
                            y_side.push_back(y);
                            F_side.push_back(y * om_prof[k]);
                            U_max_side = std::max(U_max_side, U_prof[k]);
                        }
                    }
                }

                if (y_side.size() < 2) {
                    F_wake_out = 0.0;
                    y_max_out = 1.0;
                    return;
                }

                int jp = 0;
                double Fp = -1.0;
                for (size_t m = 0; m < F_side.size(); ++m) {
                    if (F_side[m] > Fp) {
                        Fp = F_side[m];
                        jp = static_cast<int>(m);
                    }
                }

                double ym = y_side[jp], Fm = Fp;
                if (cfg.bl_peak_interp) {
                    refine_peak_quadratic(y_side.data(), F_side.data(), jp, static_cast<int>(F_side.size()), ym, Fm);
                }
                if (Fm <= 1e-12 || ym <= 1e-12) {
                    F_wake_out = 0.0;
                    y_max_out = 1.0;
                    return;
                }
                const double U_dif = std::max(0.0, U_max_side - U_min);
                F_wake_out = std::min(ym * Fm, Cwk * ym * (U_dif * U_dif) / (Fm + 1e-12));
                y_max_out = ym;
            };

            double Fw_up = 0.0, ym_up = 1.0;
            double Fw_lo = 0.0, ym_lo = 1.0;
            eval_half_wake(true, Fw_up, ym_up);
            eval_half_wake(false, Fw_lo, ym_lo);

            // Optional exponential wake relaxation from TE
            const double xw_wake = 0.5 * (g.xn(i_up, 0) + g.xn(i_up + 1, 0));
            const double relax_fac = (cfg.bl_wake_relax > 1e-12)
                                   ? (1.0 - std::exp(-std::max(0.0, xw_wake - 1.0) / cfg.bl_wake_relax))
                                   : 1.0;

            // Populate upper wake column i_up (s = +wall_dist) and lower wake column i_lo (s = -wall_dist)
            for (int j = 0; j < nj; ++j) {
                // Upper cell (i_up, j) at s = +wall_dist
                {
                    const double s = +g.wall_dist(i_up, j);
                    const bool on_up = (s >= s0);
                    const double y = std::abs(s - s0);
                    const double Fw = on_up ? Fw_up : Fw_lo;
                    const double ym = on_up ? ym_up : ym_lo;
                    const double ratio = Ckleb * y / ym;
                    const double r2 = ratio * ratio;
                    const double F_kleb = 1.0 / (1.0 + 5.5 * r2 * r2 * r2);
                    const double mt_eq = Re * K_clauser * Ccp * st.W(0, i_up, j) * Fw * F_kleb;
                    const double mt_te = st.mu_t(i_te_up_wall, j);
                    st.mu_t(i_up, j) = std::max(0.0, mt_te + (mt_eq - mt_te) * relax_fac);
                }
                // Lower cell (i_lo, j) at s = -wall_dist
                {
                    const double s = -g.wall_dist(i_lo, j);
                    const bool on_up = (s >= s0);
                    const double y = std::abs(s - s0);
                    const double Fw = on_up ? Fw_up : Fw_lo;
                    const double ym = on_up ? ym_up : ym_lo;
                    const double ratio = Ckleb * y / ym;
                    const double r2 = ratio * ratio;
                    const double F_kleb = 1.0 / (1.0 + 5.5 * r2 * r2 * r2);
                    const double mt_eq = Re * K_clauser * Ccp * st.W(0, i_lo, j) * Fw * F_kleb;
                    const double mt_te = st.mu_t(i_te_lo_wall, j);
                    st.mu_t(i_lo, j) = std::max(0.0, mt_te + (mt_eq - mt_te) * relax_fac);
                }
            }
        }
    }

    // Update ghost mu_t immediately
    sync_ghost_mu_t(g, st);
}

void sync_ghost_mu_t(const Grid& g, LevelState& st) {
    const int ni = g.ni;
    const int nj = g.nj;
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

} // namespace singh
