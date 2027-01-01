#include "stability.hpp"

#include "boundary.hpp"
#include "dissipation.hpp"
#include "flux.hpp"
#include "io.hpp"
#include "smoother.hpp"
#include "turbulence.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <vector>

#ifdef SINGH_HAVE_LAPACK
extern "C" {
void dgeev_(const char* jobvl, const char* jobvr, const int* n,
            double* a, const int* lda,
            double* wr, double* wi,
            double* vl, const int* ldvl,
            double* vr, const int* ldvr,
            double* work, const int* lwork, int* info);
}
#else
// Built without LAPACK: the reproduction is unaffected; only the extension's eigenvalue modes need it.
static void dgeev_(const char*, const char*, const int*, double*, const int*, double*, double*,
                   double*, const int*, double*, const int*, double*, const int*, int*) {
    throw std::runtime_error("this build has no LAPACK; install it and rebuild to use the Hopf-extension eigenvalue modes");
}
#endif

namespace fs = std::filesystem;

namespace singh {

namespace {

using Complex = std::complex<double>;

inline double vec_dot(const std::vector<double>& a, const std::vector<double>& b) {
    const size_t n = a.size();
    double s = 0.0;
    #pragma omp parallel for schedule(static) reduction(+:s)
    for (size_t i = 0; i < n; ++i) {
        s += a[i] * b[i];
    }
    return s;
}

inline double vec_norm2(const std::vector<double>& a) {
    return std::sqrt(vec_dot(a, a));
}

inline double vec_rms(const std::vector<double>& a) {
    if (a.empty()) return 0.0;
    return std::sqrt(vec_dot(a, a) / static_cast<double>(a.size()));
}

inline double vec_inf(const std::vector<double>& a) {
    double m = 0.0;
    for (double v : a) m = std::max(m, std::abs(v));
    return m;
}

inline double fd_step_for_dir(const std::vector<double>& v, double eps_base) {
    const double scale = std::max(vec_rms(v), 0.1 * vec_inf(v));
    if (scale <= 1e-300) return 0.0;
    return eps_base / scale;
}

inline Complex cvec_dot(const std::vector<Complex>& u, const std::vector<Complex>& v) {
    const size_t n = u.size();
    double sr = 0.0, si = 0.0;
    #pragma omp parallel for schedule(static) reduction(+:sr,si)
    for (size_t i = 0; i < n; ++i) {
        Complex prod = std::conj(u[i]) * v[i];
        sr += prod.real();
        si += prod.imag();
    }
    return Complex(sr, si);
}

inline double cvec_norm2(const std::vector<Complex>& u) {
    return std::sqrt(std::max(0.0, cvec_dot(u, u).real()));
}

// Solve dense real upper-triangular R * y = g of size m x m (R stored row-major m x m)
std::vector<double> solve_upper_triangular_real(int m, const std::vector<double>& R,
                                                const std::vector<double>& g) {
    std::vector<double> y(static_cast<size_t>(m), 0.0);
    for (int i = m - 1; i >= 0; --i) {
        double s = g[static_cast<size_t>(i)];
        for (int j = i + 1; j < m; ++j) {
            s -= R[static_cast<size_t>(i * m + j)] * y[static_cast<size_t>(j)];
        }
        double diag = R[static_cast<size_t>(i * m + i)];
        if (std::abs(diag) < 1e-30) diag = (diag >= 0.0 ? 1e-30 : -1e-30);
        y[static_cast<size_t>(i)] = s / diag;
    }
    return y;
}

std::vector<Complex> solve_upper_triangular_complex(int m, const std::vector<Complex>& R,
                                                    const std::vector<Complex>& g) {
    std::vector<Complex> y(static_cast<size_t>(m), Complex(0.0, 0.0));
    for (int i = m - 1; i >= 0; --i) {
        Complex s = g[static_cast<size_t>(i)];
        for (int j = i + 1; j < m; ++j) {
            s -= R[static_cast<size_t>(i * m + j)] * y[static_cast<size_t>(j)];
        }
        Complex diag = R[static_cast<size_t>(i * m + i)];
        if (std::abs(diag) < 1e-30) diag = Complex(1e-30, 0.0);
        y[static_cast<size_t>(i)] = s / diag;
    }
    return y;
}

// Compute LAPACK eigenvalues and right eigenvectors of m x m row-major real matrix G
struct DenseEigenDecomposition {
    std::vector<double> wr;
    std::vector<double> wi;
    // Column-major right eigenvectors vr[col * m + row]
    std::vector<double> vr;
};

DenseEigenDecomposition lapack_eigen_real(int m, const std::vector<double>& G_rowmajor) {
    std::vector<double> A_col(static_cast<size_t>(m * m));
    for (int r = 0; r < m; ++r) {
        for (int c = 0; c < m; ++c) {
            A_col[static_cast<size_t>(c * m + r)] = G_rowmajor[static_cast<size_t>(r * m + c)];
        }
    }
    DenseEigenDecomposition out;
    out.wr.assign(static_cast<size_t>(m), 0.0);
    out.wi.assign(static_cast<size_t>(m), 0.0);
    out.vr.assign(static_cast<size_t>(m * m), 0.0);
    std::vector<double> vl(1, 0.0);

    const char jobvl = 'N';
    const char jobvr = 'V';
    const int ldvl = 1;
    const int ldvr = m;
    int info = 0;
    double wk_opt = 0.0;
    int lwork = -1;
    dgeev_(&jobvl, &jobvr, &m, A_col.data(), &m,
           out.wr.data(), out.wi.data(), vl.data(), &ldvl, out.vr.data(), &ldvr,
           &wk_opt, &lwork, &info);
    lwork = std::max(8 * m, static_cast<int>(wk_opt) + 16);
    std::vector<double> work(static_cast<size_t>(lwork), 0.0);
    dgeev_(&jobvl, &jobvr, &m, A_col.data(), &m,
           out.wr.data(), out.wi.data(), vl.data(), &ldvl, out.vr.data(), &ldvr,
           work.data(), &lwork, &info);
    if (info != 0) {
        throw std::runtime_error("LAPACK dgeev failed with info = " + std::to_string(info));
    }
    return out;
}

// Compute complex eigenpairs of m x m complex row-major matrix G via 2m x 2m real embedding
// (using dgeev_ so no separate zgeev symbol dependency is required).
// Note: for G = A + i B, (A + i B)(x + i y) = (sr + i si)(x + i y)
// <=> [[A, -B], [B, A]] [x; y] = sr [x; y] - si [-y; x].
// Specifically, if M2 = [[A, -B], [B, A]] has real-matrix eigenpair M2 ([u_r; v_r] + i [u_i; v_i]) = (sr + i si)(...),
// projecting onto the +i eigenspace of J_rot = [[0, -I], [I, 0]]: w = (u_r - v_i) + i (v_r + u_i) satisfies G w = (sr + i si) w!
struct ComplexDenseEigenPair {
    Complex lambda;
    std::vector<Complex> vec;
};

std::vector<ComplexDenseEigenPair> lapack_eigen_complex(int m, const std::vector<Complex>& G_rowmajor) {
    const int m2 = 2 * m;
    std::vector<double> M_row(static_cast<size_t>(m2 * m2), 0.0);
    for (int r = 0; r < m; ++r) {
        for (int c = 0; c < m; ++c) {
            const Complex g = G_rowmajor[static_cast<size_t>(r * m + c)];
            M_row[static_cast<size_t>(r * m2 + c)] = g.real();
            M_row[static_cast<size_t>(r * m2 + (c + m))] = -g.imag();
            M_row[static_cast<size_t>((r + m) * m2 + c)] = g.imag();
            M_row[static_cast<size_t>((r + m) * m2 + (c + m))] = g.real();
        }
    }
    auto dec = lapack_eigen_real(m2, M_row);
    std::vector<ComplexDenseEigenPair> pairs;
    int col = 0;
    while (col < m2) {
        if (std::abs(dec.wi[static_cast<size_t>(col)]) < 1e-14) {
            // Real eigenvalue of G (appears with multiplicity 2 in M2)
            std::vector<Complex> w(static_cast<size_t>(m));
            double n2 = 0.0;
            for (int r = 0; r < m; ++r) {
                double ur = dec.vr[static_cast<size_t>(col * m2 + r)];
                double vr = dec.vr[static_cast<size_t>(col * m2 + (r + m))];
                w[static_cast<size_t>(r)] = Complex(ur, vr);
                n2 += ur * ur + vr * vr;
            }
            if (n2 > 1e-20) {
                double inv = 1.0 / std::sqrt(n2);
                for (auto& z : w) z *= inv;
                pairs.push_back({Complex(dec.wr[static_cast<size_t>(col)], 0.0), std::move(w)});
            }
            ++col;
        } else {
            // Complex pair (wr + i wi) at col, (wr - i wi) at col+1 (with wi > 0)
            const double sr = dec.wr[static_cast<size_t>(col)];
            const double si = dec.wi[static_cast<size_t>(col)];
            // Test both +si and -si projections onto C^m; keep whichever is non-zero!
            for (int sgn : {+1, -1}) {
                std::vector<Complex> w(static_cast<size_t>(m));
                double n2 = 0.0;
                for (int r = 0; r < m; ++r) {
                    double ur = dec.vr[static_cast<size_t>(col * m2 + r)];
                    double vr = dec.vr[static_cast<size_t>(col * m2 + (r + m))];
                    double ui = sgn * dec.vr[static_cast<size_t>((col + 1) * m2 + r)];
                    double vi = sgn * dec.vr[static_cast<size_t>((col + 1) * m2 + (r + m))];
                    // Project [u; v] onto v = -i u => w = u + i v_real_part: (ur - vi) + i (vr + ui)
                    Complex val(ur - vi, vr + ui);
                    w[static_cast<size_t>(r)] = val;
                    n2 += std::norm(val);
                }
                if (n2 > 1e-12) {
                    double inv = 1.0 / std::sqrt(n2);
                    for (auto& z : w) z *= inv;
                    pairs.push_back({Complex(sr, sgn * si), std::move(w)});
                }
            }
            col += 2;
        }
    }
    // Deduplicate near-identical eigenvalues (from the 2x real embedding)
    std::vector<ComplexDenseEigenPair> unique_pairs;
    for (const auto& p : pairs) {
        bool dup = false;
        for (const auto& q : unique_pairs) {
            if (std::abs(p.lambda - q.lambda) < 1e-9 * (1.0 + std::abs(p.lambda))) {
                // Check collinearity
                Complex d(0.0, 0.0);
                for (size_t i = 0; i < p.vec.size(); ++i) d += std::conj(q.vec[i]) * p.vec[i];
                if (std::abs(d) > 0.99) {
                    dup = true;
                    break;
                }
            }
        }
        if (!dup) unique_pairs.push_back(p);
    }
    return unique_pairs;
}

// Solve dense m x m complex linear system A * X = B (row-major m x m) via Gaussian elimination with partial pivoting
std::vector<Complex> solve_dense_complex_system(int m, std::vector<Complex> A, std::vector<Complex> B) {
    for (int k = 0; k < m; ++k) {
        int piv = k;
        double max_v = std::abs(A[static_cast<size_t>(k * m + k)]);
        for (int r = k + 1; r < m; ++r) {
            double v = std::abs(A[static_cast<size_t>(r * m + k)]);
            if (v > max_v) {
                max_v = v;
                piv = r;
            }
        }
        if (piv != k) {
            for (int c = 0; c < m; ++c) {
                std::swap(A[static_cast<size_t>(k * m + c)], A[static_cast<size_t>(piv * m + c)]);
                std::swap(B[static_cast<size_t>(k * m + c)], B[static_cast<size_t>(piv * m + c)]);
            }
        }
        Complex akk = A[static_cast<size_t>(k * m + k)];
        if (std::abs(akk) < 1e-28) akk = Complex(1e-28, 0.0);
        const Complex inv_akk = Complex(1.0, 0.0) / akk;
        for (int c = k; c < m; ++c) A[static_cast<size_t>(k * m + c)] *= inv_akk;
        for (int c = 0; c < m; ++c) B[static_cast<size_t>(k * m + c)] *= inv_akk;

        for (int r = 0; r < m; ++r) {
            if (r == k) continue;
            const Complex fac = A[static_cast<size_t>(r * m + k)];
            if (std::abs(fac) == 0.0) continue;
            for (int c = k; c < m; ++c) {
                A[static_cast<size_t>(r * m + c)] -= fac * A[static_cast<size_t>(k * m + c)];
            }
            for (int c = 0; c < m; ++c) {
                B[static_cast<size_t>(r * m + c)] -= fac * B[static_cast<size_t>(k * m + c)];
            }
        }
    }
    return B;
}

// Matrix-free Physical Jacobian context around a base flow W_star
// Uses strictly positive diagonal L^2(Omega_tilde) inner product (exact isospectral similarity transform
// J_hat = M^{1/2} J M^{-1/2}) so boundary-layer cells (y1 ~ 5e-6, vol ~ 2e-8) and shock cells are
// weighted physically without 1/vol^2 ~ 10^16 conditioning blowup or outer-ring area dominance.
struct LinearizedContext {
    MultigridSolver& mg;
    Config cfg;
    bool eval_bl = true;
    std::vector<double> W_star;
    std::vector<double> F_star;
    std::vector<double> vol_w;
    std::vector<double> vol_pure;
    Field2D frozen_mut;
    std::vector<double> W_pert_pos;
    std::vector<double> W_pert_neg;
    std::vector<double> F_pos;
    std::vector<double> F_neg;
    long long jv_evals = 0;
    long long prec_evals = 0;

    LinearizedContext(MultigridSolver& mg_, const Config& cfg_)
        : mg(mg_), cfg(cfg_) {
        eval_bl = (cfg.lin_bl_mode != "frozen");
        const Grid& g = mg.grids[0];
        pack_state(g, mg.levels[0].W, W_star);

        vol_w.resize(W_star.size(), 1.0);
        vol_pure.resize(W_star.size(), 1.0);
        double sum_w = 0.0, sum_pure = 0.0;
        for (int j = 0; j < g.nj; ++j) {
            for (int i = 0; i < g.ni; ++i) {
                const double v_raw = g.vol(i, j);
                const double v_cap = std::min(v_raw, 5.0e-3);
                sum_w += 4.0 * v_cap;
                sum_pure += 4.0 * v_raw;
                const size_t b = static_cast<size_t>((j * g.ni + i) * 4);
                for (int k = 0; k < 4; ++k) {
                    vol_w[b + static_cast<size_t>(k)] = v_cap;
                    vol_pure[b + static_cast<size_t>(k)] = v_raw;
                }
            }
        }
        const double inv_sw = 1.0 / std::max(sum_w, 1e-30);
        const double inv_sp = 1.0 / std::max(sum_pure, 1e-30);
        for (size_t q = 0; q < vol_w.size(); ++q) {
            vol_w[q] *= inv_sw;
            vol_pure[q] *= inv_sp;
        }

        // Compute base-flow mu_t and F_star once (with full BL active for base-flow consistency!)
        F_star.resize(W_star.size(), 0.0);
        eval_physical_rhs(mg, W_star, F_star, /*eval_bl=*/true, nullptr);
        frozen_mut = mg.levels[0].mu_t;

        W_pert_pos.resize(W_star.size(), 0.0);
        W_pert_neg.resize(W_star.size(), 0.0);
        F_pos.resize(W_star.size(), 0.0);
        F_neg.resize(W_star.size(), 0.0);
    }

    inline double w_dot(const std::vector<double>& a, const std::vector<double>& b) const {
        const size_t n = a.size();
        double s = 0.0;
        #pragma omp parallel for schedule(static) reduction(+:s)
        for (size_t i = 0; i < n; ++i) {
            s += vol_w[i] * a[i] * b[i];
        }
        return s;
    }

    inline double w_norm2(const std::vector<double>& a) const {
        return std::sqrt(std::max(0.0, w_dot(a, a)));
    }

    inline double pure_norm2(const std::vector<double>& a) const {
        const size_t n = a.size();
        double s = 0.0;
        #pragma omp parallel for schedule(static) reduction(+:s)
        for (size_t i = 0; i < n; ++i) {
            s += vol_pure[i] * a[i] * a[i];
        }
        return std::sqrt(std::max(0.0, s));
    }

    inline Complex cw_dot(const std::vector<Complex>& u, const std::vector<Complex>& v) const {
        const size_t n = u.size();
        double sr = 0.0, si = 0.0;
        #pragma omp parallel for schedule(static) reduction(+:sr,si)
        for (size_t i = 0; i < n; ++i) {
            Complex prod = std::conj(u[i]) * v[i];
            const double wt = vol_w[i];
            sr += wt * prod.real();
            si += wt * prod.imag();
        }
        return Complex(sr, si);
    }

    inline double cw_norm2(const std::vector<Complex>& u) const {
        return std::sqrt(std::max(0.0, cw_dot(u, u).real()));
    }

    void restore_base_state() {
        mg.cfg = cfg;
        unpack_state(mg.grids[0], W_star, mg.levels[0].W);
        mg.levels[0].mu_t = frozen_mut;
        for (int l = 0; l < mg.n_levels; ++l) {
            mg.levels[l].bdf_coeff = 0.0;
        }
        update_thermodynamics_interior(mg.grids[0], cfg, mg.levels[0]);
        double cl_v = cfg.farfield_vortex ? compute_forces(mg.grids[0], cfg, mg.levels[0]).CL : 0.0;
        apply_boundary_conditions(mg.grids[0], cfg, mg.levels[0], cl_v);
    }

    // Evaluate J * v = dF/dW(W_star) * v via 2nd-order central finite differences
    void apply_J(const std::vector<double>& v, std::vector<double>& Jv_out, double eps_override = -1.0) {
        const size_t n = W_star.size();
        Jv_out.assign(n, 0.0);
        const double eps_b = (eps_override > 0.0) ? eps_override : cfg.fd_eps;
        const double h = fd_step_for_dir(v, eps_b);
        if (h <= 0.0) return;

        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < n; ++i) {
            W_pert_pos[i] = W_star[i] + h * v[i];
            W_pert_neg[i] = W_star[i] - h * v[i];
        }

        eval_physical_rhs(mg, W_pert_pos, F_pos, eval_bl, &frozen_mut);
        eval_physical_rhs(mg, W_pert_neg, F_neg, eval_bl, &frozen_mut);

        const double inv_2h = 0.5 / h;
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < n; ++i) {
            Jv_out[i] = (F_pos[i] - F_neg[i]) * inv_2h;
        }
        ++jv_evals;
    }

    // Multigrid dual-time approximate inverse z ≈ (sigma_p I - J)^{-1} r
    void apply_preconditioner(double sigma_p, const std::vector<double>& r, std::vector<double>& z_out) {
        const size_t n = W_star.size();
        z_out.assign(n, 0.0);
        const double h_p = fd_step_for_dir(r, 1.0e-5);
        if (h_p <= 0.0) return;

        const Grid& fg = mg.grids[0];
        LevelState& fst = mg.levels[0];

        Config pcfg = cfg;
        pcfg.dual_time_dt = 1.0 / std::max(sigma_p, 1.0e-2);
        pcfg.mg_max_rel_change = 0.0;
        const double saved_wu = mg.total_wu;
        const double saved_wu_stage = mg.total_wu_stage;
        const int saved_cycles = mg.total_cycles;

        unpack_state(fg, W_star, fst.W);
        fst.mu_t = frozen_mut;
        sync_ghost_mu_t(fg, fst);
        fst.has_mut = true;
        if (!eval_bl) {
            mg.total_wu = 10.0;
            pcfg.bl_freeze_after_wu = 1.0;
        } else {
            pcfg.bl_freeze_after_wu = 0.0;
        }
        mg.cfg = pcfg;

        fst.bdf_coeff = 1.0;
        const double inv_sig = 1.0 / std::max(sigma_p, 1.0e-2);
        #pragma omp parallel for schedule(static)
        for (int j = 0; j < fg.nj; ++j) {
            for (int i = 0; i < fg.ni; ++i) {
                for (int k = 0; k < 4; ++k) {
                    const size_t id = static_cast<size_t>((j * fg.ni + i) * 4 + k);
                    fst.S_bdf(k, i, j) = -W_star[id] + (F_star[id] - h_p * r[id]) * inv_sig;
                }
            }
        }

        for (int ic = 0; ic < cfg.prec_cycles; ++ic) {
            double cl_v = 0.0;
            if (pcfg.farfield_vortex) {
                update_thermodynamics_interior(fg, pcfg, fst);
                cl_v = compute_forces(fg, pcfg, fst).CL;
            }
            mg.cycle(0, cl_v, /*track_wu=*/false);
        }

        pack_state(fg, fst.W, z_out);
        const double inv_hp = 1.0 / h_p;
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < n; ++i) {
            z_out[i] = (z_out[i] - W_star[i]) * inv_hp;
        }

        for (int l = 0; l < mg.n_levels; ++l) mg.levels[l].bdf_coeff = 0.0;
        mg.cfg = cfg;
        mg.total_wu = saved_wu;
        mg.total_wu_stage = saved_wu_stage;
        mg.total_cycles = saved_cycles;
        ++prec_evals;
    }

    // Matrix-free linearized BDF2 physical time-stepper propagator P_tau * v ≈ exp(tau * J) * v
    // over tau = n_steps * dt_phys using central finite differences around exact steady fixed point W_star.
    void apply_bdf2_propagator(double dt_phys, int n_steps, int n_inner,
                               const std::vector<double>& v, std::vector<double>& Pv_out) {
        const size_t n = W_star.size();
        Pv_out.assign(n, 0.0);
        const double h = fd_step_for_dir(v, cfg.fd_eps);
        if (h <= 0.0) return;

        const Grid& fg = mg.grids[0];
        LevelState& fst = mg.levels[0];

        Config pcfg = cfg;
        pcfg.dual_time_dt = dt_phys;
        pcfg.mg_max_rel_change = 0.0;
        const double saved_wu = mg.total_wu;
        const double saved_wu_stage = mg.total_wu_stage;
        const int saved_cycles = mg.total_cycles;

        auto run_traj = [&](double sign_h, std::vector<double>& out_vec) {
            #pragma omp parallel for schedule(static)
            for (size_t q = 0; q < n; ++q) {
                W_pert_pos[q] = W_star[q] + sign_h * v[q];
            }
            unpack_state(fg, W_pert_pos, fst.W);
            fst.W_n.copy_from(fst.W);
            fst.W_nm1.copy_from(fst.W);

            for (int l = 0; l < mg.n_levels; ++l) {
                mg.levels[l].bdf_coeff = 0.0;
                mg.levels[l].has_mut = false;
                mg.levels[l].bl_eval_cycles = 0;
            }
            fst.mu_t = frozen_mut;
            sync_ghost_mu_t(fg, fst);
            if (!eval_bl) {
                fst.has_mut = true;
                mg.total_wu = 10.0;
                pcfg.bl_freeze_after_wu = 1.0;
            } else {
                fst.has_mut = false;
                pcfg.bl_freeze_after_wu = 0.0;
            }
            mg.cfg = pcfg;

            for (int s = 1; s <= n_steps; ++s) {
                const bool use_bdf2 = (s >= 2);
                fst.bdf_coeff = use_bdf2 ? 1.5 : 1.0;
                #pragma omp parallel for schedule(static)
                for (int j = 0; j < fg.nj; ++j) {
                    for (int i = 0; i < fg.ni; ++i) {
                        for (int k = 0; k < 4; ++k) {
                            const size_t id = static_cast<size_t>((j * fg.ni + i) * 4 + k);
                            const double past = use_bdf2
                                ? (-2.0 * fst.W_n(k, i, j) + 0.5 * fst.W_nm1(k, i, j))
                                : (-fst.W_n(k, i, j));
                            fst.S_bdf(k, i, j) = past + dt_phys * F_star[id];
                            fst.W(k, i, j) = fst.W_n(k, i, j);
                        }
                    }
                }
                for (int ic = 0; ic < n_inner; ++ic) {
                    double cl_v = 0.0;
                    if (pcfg.farfield_vortex) {
                        update_thermodynamics_interior(fg, pcfg, fst);
                        cl_v = compute_forces(fg, pcfg, fst).CL;
                    }
                    mg.cycle(0, cl_v, /*track_wu=*/false);
                }
                fst.W_nm1.copy_from(fst.W_n);
                fst.W_n.copy_from(fst.W);
            }
            pack_state(fg, fst.W, out_vec);
        };

        std::vector<double> w_p, w_m;
        run_traj(+h, w_p);
        run_traj(-h, w_m);

        const double inv_2h = 0.5 / h;
        #pragma omp parallel for schedule(static)
        for (size_t q = 0; q < n; ++q) {
            Pv_out[q] = (w_p[q] - w_m[q]) * inv_2h;
        }

        for (int l = 0; l < mg.n_levels; ++l) mg.levels[l].bdf_coeff = 0.0;
        mg.cfg = cfg;
        mg.total_wu = saved_wu;
        mg.total_wu_stage = saved_wu_stage;
        mg.total_cycles = saved_cycles;
        prec_evals += 2LL * n_steps;
    }

    // Flexible GMRES solving (sigma_op * I - J) * x = rhs in L^2(Omega_tilde)
    double solve_shifted_real_fgmres(double sigma_op, double sigma_prec,
                                     const std::vector<double>& rhs,
                                     std::vector<double>& x_out,
                                     int max_m, double rel_tol) {
        const size_t n = W_star.size();
        x_out.assign(n, 0.0);
        const double beta = w_norm2(rhs);
        if (beta <= 1e-300) return 0.0;

        const int m = std::max(1, max_m);
        std::vector<std::vector<double>> V(static_cast<size_t>(m + 1), std::vector<double>(n, 0.0));
        std::vector<std::vector<double>> Z(static_cast<size_t>(m), std::vector<double>(n, 0.0));
        std::vector<double> H(static_cast<size_t>((m + 1) * m), 0.0);
        std::vector<double> cs(static_cast<size_t>(m), 0.0);
        std::vector<double> sn(static_cast<size_t>(m), 0.0);
        std::vector<double> g(static_cast<size_t>(m + 1), 0.0);
        g[0] = beta;

        const double inv_beta = 1.0 / beta;
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < n; ++i) V[0][i] = rhs[i] * inv_beta;

        std::vector<double> Jz(n, 0.0), w(n, 0.0);
        int k_done = 0;
        double rel_res = 1.0;

        for (int j = 0; j < m; ++j) {
            apply_preconditioner(sigma_prec, V[static_cast<size_t>(j)], Z[static_cast<size_t>(j)]);
            apply_J(Z[static_cast<size_t>(j)], Jz);
            #pragma omp parallel for schedule(static)
            for (size_t i = 0; i < n; ++i) {
                w[i] = sigma_op * Z[static_cast<size_t>(j)][i] - Jz[i];
            }

            // Two-pass Modified Gram-Schmidt in L^2(Omega_tilde)
            for (int pass = 0; pass < 2; ++pass) {
                for (int i = 0; i <= j; ++i) {
                    double hij = w_dot(V[static_cast<size_t>(i)], w);
                    H[static_cast<size_t>(i * m + j)] += hij;
                    const auto& vi = V[static_cast<size_t>(i)];
                    #pragma omp parallel for schedule(static)
                    for (size_t q = 0; q < n; ++q) w[q] -= hij * vi[q];
                }
            }
            double wn = w_norm2(w);
            H[static_cast<size_t>((j + 1) * m + j)] = wn;
            if (wn > 1e-30) {
                const double inv_wn = 1.0 / wn;
                #pragma omp parallel for schedule(static)
                for (size_t q = 0; q < n; ++q) V[static_cast<size_t>(j + 1)][q] = w[q] * inv_wn;
            }

            // Apply previous Givens rotations to column j of H
            for (int i = 0; i < j; ++i) {
                double h1 = H[static_cast<size_t>(i * m + j)];
                double h2 = H[static_cast<size_t>((i + 1) * m + j)];
                H[static_cast<size_t>(i * m + j)]       =  cs[static_cast<size_t>(i)] * h1 + sn[static_cast<size_t>(i)] * h2;
                H[static_cast<size_t>((i + 1) * m + j)] = -sn[static_cast<size_t>(i)] * h1 + cs[static_cast<size_t>(i)] * h2;
            }

            // Compute new Givens rotation
            double a = H[static_cast<size_t>(j * m + j)];
            double b = H[static_cast<size_t>((j + 1) * m + j)];
            double r_norm = std::hypot(a, b);
            if (r_norm < 1e-30) r_norm = 1e-30;
            cs[static_cast<size_t>(j)] = a / r_norm;
            sn[static_cast<size_t>(j)] = b / r_norm;
            H[static_cast<size_t>(j * m + j)] = r_norm;
            H[static_cast<size_t>((j + 1) * m + j)] = 0.0;

            double g_j = g[static_cast<size_t>(j)];
            g[static_cast<size_t>(j)]     =  cs[static_cast<size_t>(j)] * g_j;
            g[static_cast<size_t>(j + 1)] = -sn[static_cast<size_t>(j)] * g_j;

            k_done = j + 1;
            rel_res = std::abs(g[static_cast<size_t>(j + 1)]) / beta;
            if (rel_res <= rel_tol || wn <= 1e-28) break;
        }

        // Extract k_done x k_done upper triangular system
        std::vector<double> R_sub(static_cast<size_t>(k_done * k_done), 0.0);
        std::vector<double> g_sub(static_cast<size_t>(k_done), 0.0);
        for (int i = 0; i < k_done; ++i) {
            g_sub[static_cast<size_t>(i)] = g[static_cast<size_t>(i)];
            for (int j = i; j < k_done; ++j) {
                R_sub[static_cast<size_t>(i * k_done + j)] = H[static_cast<size_t>(i * m + j)];
            }
        }
        auto y = solve_upper_triangular_real(k_done, R_sub, g_sub);
        for (int j = 0; j < k_done; ++j) {
            const double yj = y[static_cast<size_t>(j)];
            const auto& zj = Z[static_cast<size_t>(j)];
            #pragma omp parallel for schedule(static)
            for (size_t q = 0; q < n; ++q) x_out[q] += yj * zj[q];
        }
        return rel_res;
    }

    // Complex Flexible GMRES solving ((sigma_s + i * omega_s) * I - J) * x = rhs in C^N with L^2(Omega_tilde)
    double solve_shifted_complex_fgmres(double sigma_s, double omega_s,
                                        const std::vector<Complex>& rhs,
                                        std::vector<Complex>& x_out,
                                        int max_m, double rel_tol) {
        const size_t n = W_star.size();
        x_out.assign(n, Complex(0.0, 0.0));
        const double beta = cw_norm2(rhs);
        if (beta <= 1e-300) return 0.0;

        const int m = std::max(1, max_m);
        const Complex shift(sigma_s, omega_s);
        const double sigma_p = std::max({sigma_s, 3.0, 0.8 * std::abs(omega_s)});

        std::vector<std::vector<Complex>> V(static_cast<size_t>(m + 1), std::vector<Complex>(n, Complex(0.0, 0.0)));
        std::vector<std::vector<Complex>> Z(static_cast<size_t>(m), std::vector<Complex>(n, Complex(0.0, 0.0)));
        std::vector<Complex> H(static_cast<size_t>((m + 1) * m), Complex(0.0, 0.0));
        std::vector<double> cs(static_cast<size_t>(m), 0.0);
        std::vector<Complex> sn(static_cast<size_t>(m), Complex(0.0, 0.0));
        std::vector<Complex> g(static_cast<size_t>(m + 1), Complex(0.0, 0.0));
        g[0] = Complex(beta, 0.0);

        const double inv_beta = 1.0 / beta;
        #pragma omp parallel for schedule(static)
        for (size_t i = 0; i < n; ++i) V[0][i] = rhs[i] * inv_beta;

        std::vector<double> vr(n), vi(n), zr1(n), zi1(n), zr2(n), rhs_r2(n), Jzr(n), Jzi(n);
        std::vector<Complex> w(n);
        int k_done = 0;
        double rel_res = 1.0;

        for (int j = 0; j < m; ++j) {
            #pragma omp parallel for schedule(static)
            for (size_t q = 0; q < n; ++q) {
                vr[q] = V[static_cast<size_t>(j)][q].real();
                vi[q] = V[static_cast<size_t>(j)][q].imag();
            }

            // Coupled 2-step block Gauss-Seidel complex preconditioner
            apply_preconditioner(sigma_p, vr, zr1);
            #pragma omp parallel for schedule(static)
            for (size_t q = 0; q < n; ++q) rhs_r2[q] = vi[q] - omega_s * zr1[q];
            apply_preconditioner(sigma_p, rhs_r2, zi1);
            #pragma omp parallel for schedule(static)
            for (size_t q = 0; q < n; ++q) rhs_r2[q] = vr[q] + omega_s * zi1[q];
            apply_preconditioner(sigma_p, rhs_r2, zr2);

            #pragma omp parallel for schedule(static)
            for (size_t q = 0; q < n; ++q) {
                Z[static_cast<size_t>(j)][q] = Complex(zr2[q], zi1[q]);
            }

            apply_J(zr2, Jzr);
            apply_J(zi1, Jzi);
            #pragma omp parallel for schedule(static)
            for (size_t q = 0; q < n; ++q) {
                w[q] = shift * Z[static_cast<size_t>(j)][q] - Complex(Jzr[q], Jzi[q]);
            }

            for (int pass = 0; pass < 2; ++pass) {
                for (int i = 0; i <= j; ++i) {
                    Complex hij = cw_dot(V[static_cast<size_t>(i)], w);
                    H[static_cast<size_t>(i * m + j)] += hij;
                    const auto& vi_vec = V[static_cast<size_t>(i)];
                    #pragma omp parallel for schedule(static)
                    for (size_t q = 0; q < n; ++q) w[q] -= hij * vi_vec[q];
                }
            }
            double wn = cw_norm2(w);
            H[static_cast<size_t>((j + 1) * m + j)] = Complex(wn, 0.0);
            if (wn > 1e-30) {
                const double inv_wn = 1.0 / wn;
                #pragma omp parallel for schedule(static)
                for (size_t q = 0; q < n; ++q) V[static_cast<size_t>(j + 1)][q] = w[q] * inv_wn;
            }

            // Complex Givens rotations
            for (int i = 0; i < j; ++i) {
                Complex h1 = H[static_cast<size_t>(i * m + j)];
                Complex h2 = H[static_cast<size_t>((i + 1) * m + j)];
                H[static_cast<size_t>(i * m + j)]       = cs[static_cast<size_t>(i)] * h1 + sn[static_cast<size_t>(i)] * h2;
                H[static_cast<size_t>((i + 1) * m + j)] = -std::conj(sn[static_cast<size_t>(i)]) * h1 + cs[static_cast<size_t>(i)] * h2;
            }
            Complex a = H[static_cast<size_t>(j * m + j)];
            double b = H[static_cast<size_t>((j + 1) * m + j)].real();
            double norm_ab = std::hypot(std::abs(a), b);
            if (norm_ab < 1e-30) norm_ab = 1e-30;
            if (std::abs(a) < 1e-30) {
                cs[static_cast<size_t>(j)] = 0.0;
                sn[static_cast<size_t>(j)] = Complex(1.0, 0.0);
                H[static_cast<size_t>(j * m + j)] = Complex(b, 0.0);
            } else {
                cs[static_cast<size_t>(j)] = std::abs(a) / norm_ab;
                Complex sign_a = a / std::abs(a);
                sn[static_cast<size_t>(j)] = sign_a * (b / norm_ab);
                H[static_cast<size_t>(j * m + j)] = sign_a * norm_ab;
            }
            H[static_cast<size_t>((j + 1) * m + j)] = Complex(0.0, 0.0);

            Complex g_j = g[static_cast<size_t>(j)];
            g[static_cast<size_t>(j)]     = cs[static_cast<size_t>(j)] * g_j;
            g[static_cast<size_t>(j + 1)] = -std::conj(sn[static_cast<size_t>(j)]) * g_j;

            k_done = j + 1;
            rel_res = std::abs(g[static_cast<size_t>(j + 1)]) / beta;
            if (rel_res <= rel_tol || wn <= 1e-28) break;
        }

        std::vector<Complex> R_sub(static_cast<size_t>(k_done * k_done), Complex(0.0, 0.0));
        std::vector<Complex> g_sub(static_cast<size_t>(k_done), Complex(0.0, 0.0));
        for (int i = 0; i < k_done; ++i) {
            g_sub[static_cast<size_t>(i)] = g[static_cast<size_t>(i)];
            for (int j = i; j < k_done; ++j) {
                R_sub[static_cast<size_t>(i * k_done + j)] = H[static_cast<size_t>(i * m + j)];
            }
        }
        auto y = solve_upper_triangular_complex(k_done, R_sub, g_sub);
        for (int j = 0; j < k_done; ++j) {
            const Complex yj = y[static_cast<size_t>(j)];
            const auto& zj = Z[static_cast<size_t>(j)];
            #pragma omp parallel for schedule(static)
            for (size_t q = 0; q < n; ++q) x_out[q] += yj * zj[q];
        }
        return rel_res;
    }
};

// Build deterministic smooth hydrodynamic seed vector localized near airfoil & near-wake
std::vector<double> build_smooth_seed_vector(const Grid& g) {
    const int ni = g.ni;
    const int nj = g.nj;
    std::vector<double> v(static_cast<size_t>(4 * ni * nj), 0.0);
    for (int j = 0; j < nj; ++j) {
        for (int i = 0; i < ni; ++i) {
            const double x = g.xc(i, j);
            const double y = g.yc(i, j);
            const double r2 = (x - 0.5) * (x - 0.5) + y * y;
            const double env = std::exp(-r2 / 1.8);
            const double s1 = std::sin(2.3 * x + 1.7 * y) + 0.6 * std::cos(4.1 * x - 2.9 * y);
            const double s2 = std::cos(3.1 * x + 2.2 * y) - 0.5 * std::sin(5.3 * x + 1.1 * y);
            const size_t base = static_cast<size_t>((j * ni + i) * 4);
            v[base + 0] = env * (0.4 * s1 + 0.2 * y * s2);
            v[base + 1] = env * (1.0 * s2 + 0.3 * s1);
            v[base + 2] = env * (0.7 * s1 - 0.4 * s2);
            v[base + 3] = env * (0.9 * s1 + 0.5 * s2);
        }
    }
    const double nrm = vec_norm2(v);
    if (nrm > 1e-30) {
        for (double& x : v) x /= nrm;
    }
    return v;
}

// Compute modal spatial localization & linearized lift amplitude for complex eigenvector (vr + i vi)
void analyze_eigenmode_physics(LinearizedContext& ctx,
                               const std::vector<double>& vr,
                               const std::vector<double>& vi,
                               double& nearfield_frac,
                               double& farfield_ratio,
                               bool& is_physical,
                               double& dCL_amp) {
    const Grid& g = ctx.mg.grids[0];
    const int ni = g.ni;
    const int nj = g.nj;

    double e_tot = 0.0, e_near = 0.0;
    double sum_far = 0.0;
    long long n_far = 0;
    double sum_near = 0.0;
    long long n_near = 0;

    for (int j = 0; j < nj; ++j) {
        for (int i = 0; i < ni; ++i) {
            const double x = g.xc(i, j);
            const double y = g.yc(i, j);
            const double rad = std::hypot(x - 0.5, y);
            const size_t base = static_cast<size_t>((j * ni + i) * 4);
            double cell_e = 0.0;
            for (int k = 0; k < 4; ++k) {
                double ar = vr[base + static_cast<size_t>(k)];
                double ai = vi[base + static_cast<size_t>(k)];
                cell_e += ar * ar + ai * ai;
            }
            e_tot += cell_e;
            if (rad <= 2.5) {
                e_near += cell_e;
                sum_near += cell_e;
                ++n_near;
            }
            if (j >= nj - 2 && !g.is_wake_cell(i)) {
                sum_far += cell_e;
                ++n_far;
            }
        }
    }

    nearfield_frac = (e_tot > 1e-30) ? (e_near / e_tot) : 0.0;
    const double rms_near = (n_near > 0) ? std::sqrt(sum_near / static_cast<double>(n_near)) : 1e-30;
    const double rms_far = (n_far > 0) ? std::sqrt(sum_far / static_cast<double>(n_far)) : 0.0;
    farfield_ratio = rms_far / std::max(rms_near, 1e-30);
    is_physical = (nearfield_frac >= 0.35 && farfield_ratio <= 0.25);

    // Linearized lift amplitude |delta C_L| for unit ||v||_2 = 1 mode via central difference
    auto eval_dCL = [&](const std::vector<double>& dir) -> double {
        const double h = fd_step_for_dir(dir, 1.0e-5);
        if (h <= 0.0) return 0.0;
        std::vector<double> wp(ctx.W_star.size()), wm(ctx.W_star.size());
        for (size_t q = 0; q < wp.size(); ++q) {
            wp[q] = ctx.W_star[q] + h * dir[q];
            wm[q] = ctx.W_star[q] - h * dir[q];
        }
        LevelState& st = ctx.mg.levels[0];
        unpack_state(g, wp, st.W);
        update_thermodynamics_interior(g, ctx.cfg, st);
        apply_boundary_conditions(g, ctx.cfg, st, 0.0);
        if (ctx.cfg.viscous) {
            if (ctx.eval_bl) {
                compute_pressure_switches(g, ctx.cfg, st);
                compute_baldwin_lomax(g, ctx.cfg, st);
            } else {
                st.mu_t = ctx.frozen_mut;
                sync_ghost_mu_t(g, st);
            }
            compute_viscous_flux(g, ctx.cfg, st);
        }
        double cl_p = compute_forces(g, ctx.cfg, st).CL;

        unpack_state(g, wm, st.W);
        update_thermodynamics_interior(g, ctx.cfg, st);
        apply_boundary_conditions(g, ctx.cfg, st, 0.0);
        if (ctx.cfg.viscous) {
            if (ctx.eval_bl) {
                compute_pressure_switches(g, ctx.cfg, st);
                compute_baldwin_lomax(g, ctx.cfg, st);
            } else {
                st.mu_t = ctx.frozen_mut;
                sync_ghost_mu_t(g, st);
            }
            compute_viscous_flux(g, ctx.cfg, st);
        }
        double cl_m = compute_forces(g, ctx.cfg, st).CL;
        return (cl_p - cl_m) / (2.0 * h);
    };

    double dcl_r = eval_dCL(vr);
    double dcl_i = (vec_norm2(vi) > 1e-14) ? eval_dCL(vi) : 0.0;
    dCL_amp = std::hypot(dcl_r, dcl_i);
    ctx.restore_base_state();
}

void write_eigenmode_outputs(const fs::path& out_dir,
                             const Grid& g,
                             const Config& cfg,
                             const std::vector<double>& W_star,
                             const std::vector<double>& vr,
                             const std::vector<double>& vi,
                             const EigenPairSummary& lead) {
    const int ni = g.ni;
    const int nj = g.nj;
    const double gm1 = cfg.gamma - 1.0;

    // 1. Binary 2D eigenmode field: magic SGHEIG01, int32 ni, nj, 10 fields:
    //    xc, yc, drho_r, du_r, dv_r, dp_r, drho_i, du_i, dv_i, dp_i
    {
        std::ofstream out(out_dir / "eigenmode_lead.bin", std::ios::binary);
        if (out) {
            const char magic[8] = {'S','G','H','E','I','G','0','1'};
            out.write(magic, 8);
            int32_t hdr[3] = {ni, nj, 10};
            out.write(reinterpret_cast<const char*>(hdr), sizeof(hdr));
            double meta[4] = {cfg.mach, cfg.alpha_deg, lead.sigma, lead.omega};
            out.write(reinterpret_cast<const char*>(meta), sizeof(meta));

            const size_t n = static_cast<size_t>(ni) * static_cast<size_t>(nj);
            std::vector<std::vector<double>> flds(10, std::vector<double>(n, 0.0));
            size_t pos = 0;
            for (int j = 0; j < nj; ++j) {
                for (int i = 0; i < ni; ++i) {
                    const size_t b = static_cast<size_t>((j * ni + i) * 4);
                    const double r0 = W_star[b + 0];
                    const double u0 = W_star[b + 1] / r0;
                    const double v0 = W_star[b + 2] / r0;

                    const double dr_r = vr[b + 0], dru_r = vr[b + 1], drv_r = vr[b + 2], drE_r = vr[b + 3];
                    const double du_r = (dru_r - u0 * dr_r) / r0;
                    const double dv_r = (drv_r - v0 * dr_r) / r0;
                    const double dp_r = gm1 * (drE_r - 0.5 * (u0 * u0 + v0 * v0) * dr_r - r0 * (u0 * du_r + v0 * dv_r));

                    const double dr_i = vi[b + 0], dru_i = vi[b + 1], drv_i = vi[b + 2], drE_i = vi[b + 3];
                    const double du_i = (dru_i - u0 * dr_i) / r0;
                    const double dv_i = (drv_i - v0 * dr_i) / r0;
                    const double dp_i = gm1 * (drE_i - 0.5 * (u0 * u0 + v0 * v0) * dr_i - r0 * (u0 * du_i + v0 * dv_i));

                    flds[0][pos] = g.xc(i, j);
                    flds[1][pos] = g.yc(i, j);
                    flds[2][pos] = dr_r;
                    flds[3][pos] = du_r;
                    flds[4][pos] = dv_r;
                    flds[5][pos] = dp_r;
                    flds[6][pos] = dr_i;
                    flds[7][pos] = du_i;
                    flds[8][pos] = dv_i;
                    flds[9][pos] = dp_i;
                    ++pos;
                }
            }
            for (int f = 0; f < 10; ++f) {
                out.write(reinterpret_cast<const char*>(flds[static_cast<size_t>(f)].data()),
                          static_cast<std::streamsize>(n * sizeof(double)));
            }
        }
    }

    // 2. Surface perturbation CSV along airfoil wall cells
    {
        std::ofstream sout(out_dir / "eigenmode_surface.csv");
        if (sout) {
            sout << std::setprecision(14);
            sout << "i,side,x,y,dp_real,dp_imag,dp_amp,dp_phase_rad,du_real,du_imag\n";
            for (int i = 0; i < ni; ++i) {
                if (!g.is_wall_cell(i)) continue;
                const char* side = (g.type == GridType::CGrid && i < g.i_le) ? "lower" : "upper";
                const double xf = 0.5 * (g.xn(i, 0) + g.xn(i + 1, 0));
                const double yf = 0.5 * (g.yn(i, 0) + g.yn(i + 1, 0));
                const size_t b = static_cast<size_t>(i * 4);
                const double r0 = W_star[b + 0];
                const double u0 = W_star[b + 1] / r0;
                const double v0 = W_star[b + 2] / r0;

                const double dr_r = vr[b + 0], dru_r = vr[b + 1], drv_r = vr[b + 2], drE_r = vr[b + 3];
                const double du_r = (dru_r - u0 * dr_r) / r0;
                const double dv_r = (drv_r - v0 * dr_r) / r0;
                const double dp_r = gm1 * (drE_r - 0.5 * (u0 * u0 + v0 * v0) * dr_r - r0 * (u0 * du_r + v0 * dv_r));

                const double dr_i = vi[b + 0], dru_i = vi[b + 1], drv_i = vi[b + 2], drE_i = vi[b + 3];
                const double du_i = (dru_i - u0 * dr_i) / r0;
                const double dv_i = (drv_i - v0 * dr_i) / r0;
                const double dp_i = gm1 * (drE_i - 0.5 * (u0 * u0 + v0 * v0) * dr_i - r0 * (u0 * du_i + v0 * dv_i));

                sout << i << "," << side << "," << xf << "," << yf << ","
                     << dp_r << "," << dp_i << "," << std::hypot(dp_r, dp_i) << ","
                     << std::atan2(dp_i, dp_r) << "," << du_r << "," << du_i << "\n";
            }
        }
    }
}

} // namespace

void pack_state(const Grid& g, const Field4& W, std::vector<double>& out) {
    const int ni = g.ni;
    const int nj = g.nj;
    out.resize(static_cast<size_t>(4 * ni * nj));
    #pragma omp parallel for schedule(static)
    for (int j = 0; j < nj; ++j) {
        for (int i = 0; i < ni; ++i) {
            const size_t base = static_cast<size_t>((j * ni + i) * 4);
            out[base + 0] = W(0, i, j);
            out[base + 1] = W(1, i, j);
            out[base + 2] = W(2, i, j);
            out[base + 3] = W(3, i, j);
        }
    }
}

void unpack_state(const Grid& g, const std::vector<double>& in, Field4& W) {
    const int ni = g.ni;
    const int nj = g.nj;
    #pragma omp parallel for schedule(static)
    for (int j = 0; j < nj; ++j) {
        for (int i = 0; i < ni; ++i) {
            const size_t base = static_cast<size_t>((j * ni + i) * 4);
            W(0, i, j) = in[base + 0];
            W(1, i, j) = in[base + 1];
            W(2, i, j) = in[base + 2];
            W(3, i, j) = in[base + 3];
        }
    }
}

double eval_physical_rhs(MultigridSolver& mg,
                         const std::vector<double>& W_vec,
                         std::vector<double>& F_out,
                         bool eval_bl,
                         const Field2D* frozen_mut) {
    const Grid& g = mg.grids[0];
    const Config& cfg = mg.cfg;
    LevelState& st = mg.levels[0];
    const int ni = g.ni;
    const int nj = g.nj;

    unpack_state(g, W_vec, st.W);
    update_thermodynamics_interior(g, cfg, st);

    double cl_v = 0.0;
    if (cfg.farfield_vortex) {
        cl_v = compute_forces(g, cfg, st).CL;
    }
    apply_boundary_conditions(g, cfg, st, cl_v);

    if (cfg.viscous && cfg.turbulent) {
        if (eval_bl || frozen_mut == nullptr) {
            compute_pressure_switches(g, cfg, st);
            compute_baldwin_lomax(g, cfg, st);
        } else {
            st.mu_t = *frozen_mut;
            sync_ghost_mu_t(g, st);
        }
    } else {
        st.mu_t.fill(0.0);
    }

    compute_convective_flux(g, cfg, st);
    if (cfg.viscous) {
        compute_viscous_flux(g, cfg, st);
    } else {
        st.Qv.fill(0.0);
    }
    compute_spectral_radii(g, cfg, st);
    compute_dissipation(g, cfg, st, st.D, /*fixed_2nd_coarse=*/false);

    F_out.resize(static_cast<size_t>(4 * ni * nj));
    double sum2 = 0.0;
    #pragma omp parallel for schedule(static) reduction(+:sum2)
    for (int j = 0; j < nj; ++j) {
        for (int i = 0; i < ni; ++i) {
            const double inv_vol = 1.0 / g.vol(i, j);
            const size_t base = static_cast<size_t>((j * ni + i) * 4);
            for (int k = 0; k < 4; ++k) {
                const double f = -(st.Qc(k, i, j) + st.Qv(k, i, j) - st.D(k, i, j)) * inv_vol;
                F_out[base + static_cast<size_t>(k)] = f;
                sum2 += f * f;
            }
        }
    }
    return std::sqrt(sum2 / static_cast<double>(F_out.size()));
}

double run_jfnk_polishing(MultigridSolver& mg, const Config& cfg, const std::string& out_dir) {
    if (cfg.jfnk_iters <= 0) {
        std::vector<double> W0, F0;
        pack_state(mg.grids[0], mg.levels[0].W, W0);
        return eval_physical_rhs(mg, W0, F0, true, nullptr);
    }

    fs::create_directories(out_dir);
    std::ofstream logf(fs::path(out_dir) / "jfnk_history.csv");
    logf << std::setprecision(14) << "iter,res_l2_vol,res_rms_unweighted,fgmres_rel,step_alpha,CL,CD\n";

    const Grid& g = mg.grids[0];
    std::vector<double> W_cur, F_cur;
    pack_state(g, mg.levels[0].W, W_cur);
    double res_rms_cur = eval_physical_rhs(mg, W_cur, F_cur, true, nullptr);

    Config lcfg0 = cfg;
    lcfg0.lin_bl_mode = "full";
    double res_cur = 0.0;
    {
        LinearizedContext ctx0(mg, lcfg0);
        res_cur = ctx0.w_norm2(F_cur);
    }

    for (int it = 1; it <= cfg.jfnk_iters; ++it) {
        auto forces = compute_forces(g, cfg, mg.levels[0]);
        if (it == 1) {
            logf << 0 << "," << res_cur << "," << res_rms_cur << ",1.0,0.0,"
                 << forces.CL << "," << forces.CD << "\n";
        }
        if (res_cur <= cfg.jfnk_tol) {
            std::cout << "  [JFNK] Already below tolerance (||F||_L2=" << std::scientific << res_cur << ")\n";
            break;
        }

        unpack_state(g, W_cur, mg.levels[0].W);
        Config lcfg = cfg;
        lcfg.lin_bl_mode = "full";
        LinearizedContext ctx(mg, lcfg);

        // Solve (0 * I - J) * dW = F_cur <=> J * dW = -F_cur (using dual-time stable prec shift 2.5)
        std::vector<double> dW;
        double gm_rel = ctx.solve_shifted_real_fgmres(/*sigma_op=*/0.0, /*sigma_prec=*/2.5,
                                                      F_cur, dW,
                                                      std::max(cfg.fgmres_iters, 30), 1e-3);

        // Backtracking Armijo line search in physical L^2(Omega_tilde) norm
        double step = 1.0;
        bool accepted = false;
        std::vector<double> W_try(W_cur.size()), F_try;
        double res_try = res_cur;
        double res_rms_try = res_rms_cur;
        const double gm1 = cfg.gamma - 1.0;

        for (int ls = 0; ls < 12; ++ls) {
            bool pos_ok = true;
            for (int j = 0; j < g.nj && pos_ok; ++j) {
                for (int i = 0; i < g.ni; ++i) {
                    const size_t b = static_cast<size_t>((j * g.ni + i) * 4);
                    double r = W_cur[b + 0] + step * dW[b + 0];
                    double ru = W_cur[b + 1] + step * dW[b + 1];
                    double rv = W_cur[b + 2] + step * dW[b + 2];
                    double rE = W_cur[b + 3] + step * dW[b + 3];
                    if (!std::isfinite(r) || r <= 1e-5) {
                        pos_ok = false;
                        break;
                    }
                    double p = gm1 * (rE - 0.5 * (ru * ru + rv * rv) / r);
                    if (!std::isfinite(p) || p <= 1e-5) {
                        pos_ok = false;
                        break;
                    }
                    W_try[b + 0] = r;
                    W_try[b + 1] = ru;
                    W_try[b + 2] = rv;
                    W_try[b + 3] = rE;
                }
            }
            if (pos_ok) {
                res_rms_try = eval_physical_rhs(mg, W_try, F_try, true, nullptr);
                res_try = ctx.w_norm2(F_try);
                if (std::isfinite(res_try) && res_try < (1.0 - 1e-4 * step) * res_cur) {
                    accepted = true;
                    break;
                }
            }
            step *= 0.5;
        }

        if (!accepted) {
            std::cout << "  [JFNK] Line search stalled at iter " << it
                      << " (||F||_L2=" << std::scientific << res_cur << ")\n";
            unpack_state(g, W_cur, mg.levels[0].W);
            eval_physical_rhs(mg, W_cur, F_cur, true, nullptr);
            break;
        }

        W_cur.swap(W_try);
        F_cur.swap(F_try);
        res_cur = res_try;
        res_rms_cur = res_rms_try;
        auto f_new = compute_forces(g, cfg, mg.levels[0]);
        logf << it << "," << res_cur << "," << res_rms_cur << "," << gm_rel << "," << step << ","
             << f_new.CL << "," << f_new.CD << "\n";
        std::cout << "  [JFNK] iter=" << std::setw(2) << it
                  << " ||F||_L2=" << std::scientific << std::setprecision(4) << res_cur
                  << " gmres_rel=" << gm_rel
                  << " step=" << std::fixed << std::setprecision(3) << step
                  << " CL=" << std::setprecision(6) << f_new.CL << "\n";
        if (res_cur <= cfg.jfnk_tol) break;
    }

    unpack_state(g, W_cur, mg.levels[0].W);
    eval_physical_rhs(mg, W_cur, F_cur, true, nullptr);
    return res_cur;
}

int run_epsilon_invariance_audit(MultigridSolver& mg, const Config& cfg, const std::string& out_dir) {
    fs::create_directories(out_dir);
    const Grid& g = mg.grids[0];
    std::vector<double> W_base;
    pack_state(g, mg.levels[0].W, W_base);

    // Build two test directions: (1) smooth physical global perturbation, (2) shock/BL-localized perturbation
    std::vector<double> v_smooth = build_smooth_seed_vector(g);
    std::vector<double> v_shock(W_base.size(), 0.0);
    for (int j = 0; j < g.nj; ++j) {
        for (int i = 0; i < g.ni; ++i) {
            const double x = g.xc(i, j);
            const double y = g.yc(i, j);
            if (y >= 0.0) {
                const double env = std::exp(-((x - 0.45) * (x - 0.45)) / 0.008 - (y * y) / 0.01);
                const size_t b = static_cast<size_t>((j * g.ni + i) * 4);
                v_shock[b + 0] = env * std::cos(8.0 * x);
                v_shock[b + 1] = -env * std::sin(8.0 * x);
                v_shock[b + 2] = 0.3 * env * std::cos(6.0 * y);
                v_shock[b + 3] = 1.5 * env * std::cos(8.0 * x);
            }
        }
    }
    double ns = vec_norm2(v_shock);
    if (ns > 1e-30) for (double& val : v_shock) val /= ns;

    const std::vector<double> eps_list = {
        1.0e-8, 3.0e-8, 1.0e-7, 3.0e-7, 1.0e-6, 3.0e-6, 1.0e-5
    };

    std::ofstream csv(fs::path(out_dir) / "epsilon_invariance.csv");
    csv << std::setprecision(15);
    csv << "smooth_c1,lin_bl_mode,direction,fd_type,eps,jv_norm2,rel_diff_vs_ref1e6,cos_angle_vs_ref1e6\n";

    for (bool sc1 : {false, true}) {
        for (const std::string& blm : {std::string("full"), std::string("frozen")}) {
            Config acfg = cfg;
            acfg.smooth_c1 = sc1;
            acfg.lin_bl_mode = blm;
            unpack_state(g, W_base, mg.levels[0].W);
            mg.cfg = acfg;
            LinearizedContext ctx(mg, acfg);

            for (int idir = 0; idir < 2; ++idir) {
                const std::string dname = (idir == 0) ? "global_smooth" : "shock_bl_local";
                const auto& vdir = (idir == 0) ? v_smooth : v_shock;

                std::vector<double> jv_ref;
                ctx.apply_J(vdir, jv_ref, 1.0e-6);
                const double ref_norm = std::max(vec_norm2(jv_ref), 1e-30);

                for (double eps : eps_list) {
                    // Central FD
                    std::vector<double> jv_c;
                    ctx.apply_J(vdir, jv_c, eps);
                    std::vector<double> diff(jv_c.size());
                    for (size_t q = 0; q < diff.size(); ++q) diff[q] = jv_c[q] - jv_ref[q];
                    double rel_c = vec_norm2(diff) / ref_norm;
                    double jn_c = vec_norm2(jv_c);
                    double cos_c = vec_dot(jv_c, jv_ref) / std::max(jn_c * ref_norm, 1e-30);
                    csv << (sc1 ? "true" : "false") << "," << blm << "," << dname << ",central,"
                        << eps << "," << jn_c << "," << rel_c << "," << cos_c << "\n";

                    // Forward FD for comparison against C^0 kinks
                    const double h = fd_step_for_dir(vdir, eps);
                    std::vector<double> wp(W_base.size()), fp;
                    for (size_t q = 0; q < wp.size(); ++q) wp[q] = ctx.W_star[q] + h * vdir[q];
                    eval_physical_rhs(mg, wp, fp, ctx.eval_bl, &ctx.frozen_mut);
                    std::vector<double> jv_f(W_base.size());
                    for (size_t q = 0; q < wp.size(); ++q) jv_f[q] = (fp[q] - ctx.F_star[q]) / h;
                    for (size_t q = 0; q < diff.size(); ++q) diff[q] = jv_f[q] - jv_ref[q];
                    double rel_f = vec_norm2(diff) / ref_norm;
                    double jn_f = vec_norm2(jv_f);
                    double cos_f = vec_dot(jv_f, jv_ref) / std::max(jn_f * ref_norm, 1e-30);
                    csv << (sc1 ? "true" : "false") << "," << blm << "," << dname << ",forward,"
                        << eps << "," << jn_f << "," << rel_f << "," << cos_f << "\n";
                }
            }
            ctx.restore_base_state();
        }
    }

    mg.cfg = cfg;
    unpack_state(g, W_base, mg.levels[0].W);
    std::cout << "Epsilon-invariance audit written to " << (fs::path(out_dir) / "epsilon_invariance.csv") << "\n";
    return 0;
}

std::vector<EigenPairSummary> run_physical_stability_analysis(MultigridSolver& mg,
                                                              const Config& cfg,
                                                              const std::string& out_dir) {
    auto t0 = std::chrono::steady_clock::now();
    fs::path odir(out_dir);
    fs::create_directories(odir);

    mg.cfg = cfg;
    LinearizedContext ctx(mg, cfg);
    const Grid& g = mg.grids[0];
    const size_t n = ctx.W_star.size();
    const double base_res_rms = vec_rms(ctx.F_star);
    const double base_res_l2_vol = ctx.w_norm2(ctx.F_star);
    const double base_res_l2_pure = ctx.pure_norm2(ctx.F_star);
    const auto base_forces = compute_forces(g, cfg, mg.levels[0]);

    std::cout << "=== Physical Global-Stability Analysis (M=" << cfg.mach
              << ", alpha=" << cfg.alpha_deg << " deg, smooth_c1=" << (cfg.smooth_c1 ? "on" : "off")
              << ", lin_bl=" << cfg.lin_bl_mode << ") ===\n"
              << "  Base flow: CL=" << std::fixed << std::setprecision(6) << base_forces.CL
              << ", CD=" << base_forces.CD
              << ", ||F(W*)||_L2=" << std::scientific << std::setprecision(3) << base_res_l2_vol
              << " (pure_L2=" << base_res_l2_pure << ", rms=" << base_res_rms << ")\n";

    struct CandidateMode {
        EigenPairSummary sum;
        double res_euclid = 0.0;
        double prop_sigma = 0.0;
        double prop_omega = 0.0;
        double prop_res_norm = 0.0;
        std::vector<double> vr;
        std::vector<double> vi;
    };
    std::vector<CandidateMode> modes;
    double cert_worst_gmres_rel = -1.0;   // worst FGMRES relative residual over all resolvent solves (-1: n/a)
    long long cert_lin_solves = 0;

    auto add_or_merge_candidate = [&](std::vector<double>&& vr,
                                      std::vector<double>&& vi,
                                      const std::vector<double>& jvr,
                                      const std::vector<double>& jvi,
                                      double p_sig = 0.0,
                                      double p_om = 0.0,
                                      double p_res = 0.0) {
        // Normalize complex eigenvector (vr + i*vi) in L^2(Omega_tilde)
        const double vnorm_w = std::sqrt(ctx.w_dot(vr, vr) + ctx.w_dot(vi, vi));
        if (vnorm_w < 1e-24) return;
        const double inv_vw = 1.0 / vnorm_w;

        // Optimal Rayleigh quotient lambda = <v, J v>_{Omega_tilde} / <v, v>_{Omega_tilde}
        const double rq_r = (ctx.w_dot(vr, jvr) + ctx.w_dot(vi, jvi)) * (inv_vw * inv_vw);
        double rq_i = (ctx.w_dot(vr, jvi) - ctx.w_dot(vi, jvr)) * (inv_vw * inv_vw);

        const double sgn = (rq_i < 0.0) ? -1.0 : 1.0;
        rq_i = std::abs(rq_i);
        if (rq_i < 1e-8) rq_i = 0.0;

        double res_w2 = 0.0;
        double res_e2 = 0.0, norm_e2 = 0.0;
        #pragma omp parallel for schedule(static) reduction(+:res_w2,res_e2,norm_e2)
        for (size_t q = 0; q < n; ++q) {
            const double vr_q = vr[q] * inv_vw;
            const double vi_q = sgn * vi[q] * inv_vw;
            const double jvr_q = jvr[q] * inv_vw;
            const double jvi_q = sgn * jvi[q] * inv_vw;
            const double dr = jvr_q - (rq_r * vr_q - rq_i * vi_q);
            const double di = jvi_q - (rq_i * vr_q + rq_r * vi_q);
            const double d2 = dr * dr + di * di;
            res_w2 += ctx.vol_w[q] * d2;
            res_e2 += d2;
            norm_e2 += vr_q * vr_q + vi_q * vi_q;
        }
        for (size_t q = 0; q < n; ++q) {
            vr[q] *= inv_vw;
            vi[q] *= (sgn * inv_vw);
        }

        const double res_w = std::sqrt(std::max(0.0, res_w2));
        const double res_e = std::sqrt(std::max(0.0, res_e2) / std::max(norm_e2, 1e-30));

        for (auto& ex : modes) {
            if (std::hypot(ex.sum.sigma - rq_r, ex.sum.omega - rq_i) < 3.0e-3 * (1.0 + std::hypot(rq_r, rq_i))) {
                if (res_w < ex.sum.res_norm) {
                    ex.sum.sigma = rq_r;
                    ex.sum.omega = rq_i;
                    ex.sum.res_norm = res_w;
                    ex.res_euclid = res_e;
                    ex.prop_sigma = p_sig;
                    ex.prop_omega = p_om;
                    ex.prop_res_norm = p_res;
                    analyze_eigenmode_physics(ctx, vr, vi, ex.sum.nearfield_frac, ex.sum.farfield_ratio,
                                              ex.sum.is_physical, ex.sum.dCL_amp);
                    ex.vr = std::move(vr);
                    ex.vi = std::move(vi);
                }
                return;
            }
        }

        CandidateMode cm;
        cm.sum.sigma = rq_r;
        cm.sum.omega = rq_i;
        cm.sum.res_norm = res_w;
        cm.res_euclid = res_e;
        cm.prop_sigma = p_sig;
        cm.prop_omega = p_om;
        cm.prop_res_norm = p_res;
        analyze_eigenmode_physics(ctx, vr, vi, cm.sum.nearfield_frac, cm.sum.farfield_ratio,
                                  cm.sum.is_physical, cm.sum.dCL_amp);
        cm.vr = std::move(vr);
        cm.vi = std::move(vi);
        modes.push_back(std::move(cm));
    };

    if (cfg.shift_omega > 0.0) {
        // Targeted Complex Shift-Invert Arnoldi in C^N around s = shift_sigma + i * shift_omega
        const int m = cfg.krylov_dim;
        std::cout << "  Running targeted complex shift-invert Arnoldi (m=" << m
                  << ", s=" << std::fixed << std::setprecision(4) << cfg.shift_sigma
                  << " + " << cfg.shift_omega << "i)...\n";

        std::vector<double> seed_real = build_smooth_seed_vector(g);
        const double sn0 = std::max(ctx.w_norm2(seed_real), 1e-30);
        std::vector<Complex> v0(n);
        for (size_t q = 0; q < n; ++q) v0[q] = Complex(seed_real[q] / sn0, 0.0);

        std::vector<std::vector<Complex>> V(static_cast<size_t>(m + 1), std::vector<Complex>(n, Complex(0.0, 0.0)));
        V[0] = v0;

        int m_eff = 0;
        for (int j = 0; j < m; ++j) {
            std::vector<Complex> w;
            double gm_rel = ctx.solve_shifted_complex_fgmres(
                cfg.shift_sigma, cfg.shift_omega, V[static_cast<size_t>(j)], w,
                cfg.fgmres_iters, cfg.fgmres_tol);

            for (int pass = 0; pass < 2; ++pass) {
                for (int i = 0; i <= j; ++i) {
                    Complex hij = ctx.cw_dot(V[static_cast<size_t>(i)], w);
                    const auto& vi_vec = V[static_cast<size_t>(i)];
                    #pragma omp parallel for schedule(static)
                    for (size_t q = 0; q < n; ++q) w[q] -= hij * vi_vec[q];
                }
            }
            double wn = ctx.cw_norm2(w);
            m_eff = j + 1;
            if ((j + 1) % 4 == 0 || j == 0 || j == m - 1) {
                std::cout << "    Arnoldi step " << std::setw(2) << (j + 1) << "/" << m
                          << " | fgmres_rel=" << std::scientific << std::setprecision(2) << gm_rel
                          << " | h_{j+1,j}=" << wn << "\n";
            }
            if (wn <= 1e-24) break;
            const double inv_wn = 1.0 / wn;
            #pragma omp parallel for schedule(static)
            for (size_t q = 0; q < n; ++q) V[static_cast<size_t>(j + 1)][q] = w[q] * inv_wn;
        }

        std::vector<std::vector<Complex>> JV(static_cast<size_t>(m_eff), std::vector<Complex>(n));
        std::vector<double> tmp_r(n), tmp_i(n), j_r(n), j_i(n);
        for (int j = 0; j < m_eff; ++j) {
            #pragma omp parallel for schedule(static)
            for (size_t q = 0; q < n; ++q) {
                tmp_r[q] = V[static_cast<size_t>(j)][q].real();
                tmp_i[q] = V[static_cast<size_t>(j)][q].imag();
            }
            ctx.apply_J(tmp_r, j_r);
            ctx.apply_J(tmp_i, j_i);
            #pragma omp parallel for schedule(static)
            for (size_t q = 0; q < n; ++q) JV[static_cast<size_t>(j)][q] = Complex(j_r[q], j_i[q]);
        }

        const Complex s_target(cfg.shift_sigma, cfg.shift_omega);
        std::vector<Complex> A_hr(static_cast<size_t>(m_eff * m_eff), Complex(0.0, 0.0));
        std::vector<Complex> B_hr(static_cast<size_t>(m_eff * m_eff), Complex(0.0, 0.0));
        double tr_A = 0.0;
        for (int r = 0; r < m_eff; ++r) {
            for (int c = 0; c < m_eff; ++c) {
                Complex mvj_rc = ctx.cw_dot(V[static_cast<size_t>(r)], JV[static_cast<size_t>(c)]);
                Complex mvj_cr = ctx.cw_dot(V[static_cast<size_t>(c)], JV[static_cast<size_t>(r)]);
                Complex mjj_rc = ctx.cw_dot(JV[static_cast<size_t>(r)], JV[static_cast<size_t>(c)]);
                Complex id_rc = (r == c) ? Complex(1.0, 0.0) : Complex(0.0, 0.0);
                A_hr[static_cast<size_t>(r * m_eff + c)] =
                    std::norm(s_target) * id_rc - std::conj(s_target) * mvj_rc - s_target * std::conj(mvj_cr) + mjj_rc;
                B_hr[static_cast<size_t>(r * m_eff + c)] =
                    std::conj(s_target) * id_rc - std::conj(mvj_cr);
                if (r == c) tr_A += A_hr[static_cast<size_t>(r * m_eff + c)].real();
            }
        }
        const double reg = 1.0e-13 * std::max(tr_A / std::max(m_eff, 1), 1.0);
        for (int r = 0; r < m_eff; ++r) A_hr[static_cast<size_t>(r * m_eff + r)] += Complex(reg, 0.0);

        auto C_hr = solve_dense_complex_system(m_eff, A_hr, B_hr);
        auto cpairs = lapack_eigen_complex(m_eff, C_hr);
        for (const auto& cp : cpairs) {
            if (std::abs(cp.lambda) < 1e-8) continue;
            std::vector<double> vr(n, 0.0), vi(n, 0.0), jvr(n, 0.0), jvi(n, 0.0);
            for (int j = 0; j < m_eff; ++j) {
                const Complex yj = cp.vec[static_cast<size_t>(j)];
                const auto& vj = V[static_cast<size_t>(j)];
                const auto& jvj = JV[static_cast<size_t>(j)];
                #pragma omp parallel for schedule(static)
                for (size_t q = 0; q < n; ++q) {
                    Complex vq = yj * vj[q];
                    Complex jvq = yj * jvj[q];
                    vr[q] += vq.real();
                    vi[q] += vq.imag();
                    jvr[q] += jvq.real();
                    jvi[q] += jvq.imag();
                }
            }
            add_or_merge_candidate(std::move(vr), std::move(vi), jvr, jvi);
        }
    } else {
        // Exact Matrix-Free Linearized BDF2 Time-Stepper Propagator Arnoldi (Barkley et al. 2002;
        // Tuckerman & Barkley 2000; Eriksson & Rizzi 1985):
        //   P_tau * v = dPsi_tau/dW(W*) * v  over physical horizon tau = K * dt*
        // Zero frequency bias, strictly linear operator, exponential damping of stiff sublayer/acoustic
        // modes, and exact continuous-J Rayleigh quotient + residual certification on every Ritz mode.
        const int m = cfg.krylov_dim;
        const double dt_p = std::max(cfg.resolvent_dt, 1e-3);
        const int K_p = std::max(cfg.resolvent_steps, 1);
        const int ic_p = std::max(cfg.prec_cycles, 1);
        const double tau_p = dt_p * static_cast<double>(K_p);

        std::cout << "  Running linearized BDF2 propagator Arnoldi (m=" << m
                  << ", dt*=" << std::fixed << std::setprecision(3) << dt_p
                  << ", K=" << K_p << " -> tau=" << tau_p
                  << ", ic=" << ic_p << ")...\n";

        // prop_mode == "resolvent": P = s^K (s I - J)^{-K} with s = 1/dt*, every solve by right-preconditioned
        // FGMRES on the exact matrix-free J to cfg.fgmres_tol.  Its eigenvalues are theta = (1 - lambda/s)^{-K}
        // exactly (no time-discretisation or inner-iteration bias); the worst FGMRES residual is reported.
        const bool use_resolvent = (cfg.prop_mode == "resolvent");
        const double s_shift = 1.0 / dt_p;
        double worst_gmres_rel = 0.0;
        long long n_lin_solves = 0;
        auto apply_P = [&](const std::vector<double>& vin, std::vector<double>& vout) {
            if (!use_resolvent) {
                ctx.apply_bdf2_propagator(dt_p, K_p, ic_p, vin, vout);
                return;
            }
            std::vector<double> cur = vin, nxt;
            for (int kk = 0; kk < K_p; ++kk) {
                const double rel = ctx.solve_shifted_real_fgmres(s_shift, s_shift, cur, nxt,
                                                                 cfg.fgmres_iters, cfg.fgmres_tol);
                worst_gmres_rel = std::max(worst_gmres_rel, rel);
                ++n_lin_solves;
                cert_worst_gmres_rel = worst_gmres_rel;
                cert_lin_solves = n_lin_solves;
                for (double& x : nxt) x *= s_shift;
                cur.swap(nxt);
            }
            vout = std::move(cur);
        };
        if (use_resolvent) {
            std::cout << "  prop_mode=resolvent: exact-J shift-invert, s=" << std::fixed << std::setprecision(4)
                      << s_shift << ", K=" << K_p << ", fgmres_iters=" << cfg.fgmres_iters
                      << ", fgmres_tol=" << std::scientific << std::setprecision(1) << cfg.fgmres_tol << "\n";
        }

        std::vector<double> seed = build_smooth_seed_vector(g);
        std::vector<double> v0(n, 0.0);
        // Pre-filter initial seed through P_tau once to project onto smooth slow hydrodynamic manifold
        apply_P(seed, v0);
        double n0 = ctx.w_norm2(v0);
        if (n0 <= 1e-30) {
            v0 = seed;
            n0 = ctx.w_norm2(v0);
        }
        for (double& x : v0) x /= n0;

        std::vector<std::vector<double>> V(static_cast<size_t>(m + 1), std::vector<double>(n, 0.0));
        V[0] = v0;
        std::vector<double> H_full(static_cast<size_t>((m + 1) * m), 0.0);

        int m_eff = 0;
        double h_tail = 0.0;
        for (int j = 0; j < m; ++j) {
            std::vector<double> w;
            apply_P(V[static_cast<size_t>(j)], w);

            for (int pass = 0; pass < 2; ++pass) {
                for (int i = 0; i <= j; ++i) {
                    double hij = ctx.w_dot(V[static_cast<size_t>(i)], w);
                    H_full[static_cast<size_t>(i * m + j)] += hij;
                    const auto& vi_vec = V[static_cast<size_t>(i)];
                    #pragma omp parallel for schedule(static)
                    for (size_t q = 0; q < n; ++q) w[q] -= hij * vi_vec[q];
                }
            }
            double wn = ctx.w_norm2(w);
            H_full[static_cast<size_t>((j + 1) * m + j)] = wn;
            m_eff = j + 1;
            h_tail = wn;
            if ((j + 1) % 4 == 0 || j == 0 || j == m - 1) {
                std::cout << "    Arnoldi step " << std::setw(2) << (j + 1) << "/" << m
                          << " | t*_span=" << std::fixed << std::setprecision(2) << ((j + 1) * tau_p)
                          << " | h_{j+1,j}=" << std::scientific << std::setprecision(3) << wn << "\n";
            }
            if (wn <= 1e-24) break;
            const double inv_wn = 1.0 / wn;
            #pragma omp parallel for schedule(static)
            for (size_t q = 0; q < n; ++q) V[static_cast<size_t>(j + 1)][q] = w[q] * inv_wn;
        }

        // Extract m_eff x m_eff row-major upper Hessenberg matrix H_m of P_tau
        std::vector<double> H_m(static_cast<size_t>(m_eff * m_eff), 0.0);
        for (int r = 0; r < m_eff; ++r) {
            for (int c = 0; c < m_eff; ++c) {
                H_m[static_cast<size_t>(r * m_eff + c)] = H_full[static_cast<size_t>(r * m + c)];
            }
        }
        auto dec = lapack_eigen_real(m_eff, H_m);

        int col = 0;
        while (col < m_eff) {
            const double mur = dec.wr[static_cast<size_t>(col)];
            const double mui = dec.wi[static_cast<size_t>(col)];
            const double abs_mu = std::hypot(mur, mui);

            std::vector<double> vr(n, 0.0), vi(n, 0.0);
            double yn2 = 0.0, y_last2 = 0.0;

            if (std::abs(mui) < 1e-14) {
                for (int j = 0; j < m_eff; ++j) {
                    const double yj = dec.vr[static_cast<size_t>(col * m_eff + j)];
                    yn2 += yj * yj;
                    if (j == m_eff - 1) y_last2 = yj * yj;
                    const auto& vj = V[static_cast<size_t>(j)];
                    #pragma omp parallel for schedule(static)
                    for (size_t q = 0; q < n; ++q) vr[q] += yj * vj[q];
                }
                ++col;
            } else {
                for (int j = 0; j < m_eff; ++j) {
                    const double yr = dec.vr[static_cast<size_t>(col * m_eff + j)];
                    const double yi = dec.vr[static_cast<size_t>((col + 1) * m_eff + j)];
                    yn2 += yr * yr + yi * yi;
                    if (j == m_eff - 1) y_last2 = yr * yr + yi * yi;
                    const auto& vj = V[static_cast<size_t>(j)];
                    #pragma omp parallel for schedule(static)
                    for (size_t q = 0; q < n; ++q) {
                        vr[q] += yr * vj[q];
                        vi[q] += yi * vj[q];
                    }
                }
                col += 2;
            }

            if (!use_resolvent && (abs_mu < 0.12 || yn2 < 1e-24)) continue; // skip deeply damped fast transients (Re(lambda) < -2.1/tau)
            if (use_resolvent && (abs_mu < 1e-3 || yn2 < 1e-24)) continue;   // |lambda - s| > ~1e3 s: stiff modes

            double prop_res = h_tail * std::sqrt(y_last2 / yn2);
            double p_sig = std::log(abs_mu) / tau_p;
            double p_om = std::abs(std::atan2(mui, mur)) / tau_p;
            if (use_resolvent) {
                // theta = (1 - lambda/s)^{-K}  =>  lambda = s * (1 - theta^{-1/K})   (principal branch)
                const Complex theta(mur, mui);
                const Complex root = std::pow(theta, -1.0 / static_cast<double>(K_p));
                const Complex lam = s_shift * (Complex(1.0, 0.0) - root);
                p_sig = lam.real();
                p_om = std::abs(lam.imag());
                prop_res = prop_res / abs_mu;  // Ritz residual relative to |theta|
            }

            if (use_resolvent) {
                // Ritz vectors of the exact resolvent are (approximate) eigenvectors of J itself: no filtering.
                std::vector<double> jvr(n, 0.0), jvi(n, 0.0);
                ctx.apply_J(vr, jvr);
                if (std::abs(mui) >= 1e-14) ctx.apply_J(vi, jvi);
                add_or_merge_candidate(std::move(vr), std::move(vi), jvr, jvi, p_sig, p_om, prop_res);
                continue;
            }

            // Apply 1 short smoothing filter (2 steps of dt*=0.04) to damp any residual 1e-5 sublayer
            // component by ~1e3x without altering true eigenvectors of J, then evaluate exact J*v!
            std::vector<double> vr_f, vi_f, jvr(n, 0.0), jvi(n, 0.0);
            ctx.apply_bdf2_propagator(0.04, 2, ic_p, vr, vr_f);
            ctx.apply_J(vr_f, jvr);
            if (std::abs(mui) >= 1e-14) {
                ctx.apply_bdf2_propagator(0.04, 2, ic_p, vi, vi_f);
                ctx.apply_J(vi_f, jvi);
            } else {
                vi_f.assign(n, 0.0);
            }

            add_or_merge_candidate(std::move(vr_f), std::move(vi_f), jvr, jvi, p_sig, p_om, prop_res);
        }
    }

    auto is_well_converged = [](const EigenPairSummary& s) -> bool {
        return s.res_norm <= 0.25 * (1.0 + std::hypot(s.sigma, s.omega));
    };

    auto mode_cmp = [&](const CandidateMode& a, const CandidateMode& b) {
        const bool ca = a.sum.is_physical && is_well_converged(a.sum);
        const bool cb = b.sum.is_physical && is_well_converged(b.sum);
        if (ca != cb) return ca > cb;
        if (a.sum.is_physical != b.sum.is_physical) return a.sum.is_physical > b.sum.is_physical;
        return a.sum.sigma > b.sum.sigma;
    };
    std::sort(modes.begin(), modes.end(), mode_cmp);

    // Optional safeguarded complex shift-invert Rayleigh-quotient polishing on leading physical mode(s)
    if (cfg.polish_iters > 0 && !modes.empty()) {
        std::vector<size_t> to_polish = {0};
        for (size_t k = 1; k < modes.size(); ++k) {
            if (modes[k].sum.is_physical && modes[k].sum.omega > 0.05) {
                if (modes[0].sum.omega <= 0.05) to_polish.push_back(k);
                break;
            }
        }

        for (size_t idx : to_polish) {
            auto& cm = modes[idx];
            std::vector<Complex> v_cur(n);
            for (size_t q = 0; q < n; ++q) v_cur[q] = Complex(cm.vr[q], cm.vi[q]);

            for (int pit = 0; pit < cfg.polish_iters; ++pit) {
                const double s_r = cm.sum.sigma + 0.02;
                const double s_i = cm.sum.omega;
                std::vector<Complex> w_new;
                ctx.solve_shifted_complex_fgmres(s_r, s_i, v_cur, w_new,
                                                 std::max(cfg.fgmres_iters, 20), 1e-3);
                double wn = ctx.cw_norm2(w_new);
                if (wn <= 1e-20) break;
                for (auto& z : w_new) z /= wn;

                std::vector<double> wr(n), wi(n), jwr(n), jwi(n);
                for (size_t q = 0; q < n; ++q) {
                    wr[q] = w_new[q].real();
                    wi[q] = w_new[q].imag();
                }
                ctx.apply_J(wr, jwr);
                ctx.apply_J(wi, jwi);
                std::vector<Complex> Jw(n);
                for (size_t q = 0; q < n; ++q) Jw[q] = Complex(jwr[q], jwi[q]);

                Complex rq = ctx.cw_dot(w_new, Jw);
                double res_w2 = 0.0, res_e2 = 0.0, norm_e2 = 0.0;
                #pragma omp parallel for schedule(static) reduction(+:res_w2,res_e2,norm_e2)
                for (size_t q = 0; q < n; ++q) {
                    double d2 = std::norm(Jw[q] - rq * w_new[q]);
                    res_w2 += ctx.vol_w[q] * d2;
                    res_e2 += d2;
                    norm_e2 += std::norm(w_new[q]);
                }
                double res_new = std::sqrt(std::max(0.0, res_w2));
                if (res_new < cm.sum.res_norm) {
                    cm.sum.sigma = rq.real();
                    cm.sum.omega = std::abs(rq.imag());
                    cm.sum.res_norm = res_new;
                    cm.res_euclid = std::sqrt(std::max(0.0, res_e2) / std::max(norm_e2, 1e-30));
                    if (rq.imag() < 0.0) {
                        for (size_t q = 0; q < n; ++q) wi[q] = -wi[q];
                    }
                    cm.vr = std::move(wr);
                    cm.vi = std::move(wi);
                    analyze_eigenmode_physics(ctx, cm.vr, cm.vi, cm.sum.nearfield_frac,
                                              cm.sum.farfield_ratio, cm.sum.is_physical, cm.sum.dCL_amp);
                    for (size_t q = 0; q < n; ++q) v_cur[q] = Complex(cm.vr[q], cm.vi[q]);
                } else {
                    break;
                }
            }
        }

        std::sort(modes.begin(), modes.end(), mode_cmp);
    }

    // Write spectrum.csv, eigenmode_lead.bin/eigenmode_surface.csv, and certificate.json
    std::vector<EigenPairSummary> summaries;
    {
        std::ofstream spec(odir / "spectrum.csv");
        spec << std::setprecision(15);
        spec << "rank,sigma,omega,freq_st,reduced_freq_bar,res_norm,res_norm_euclid,prop_sigma,prop_omega,prop_res_norm,nearfield_frac,farfield_ratio,is_physical,dCL_amp\n";
        for (size_t k = 0; k < modes.size(); ++k) {
            modes[k].sum.rank = static_cast<int>(k + 1);
            const auto& s = modes[k].sum;
            const double st_freq = s.omega / (2.0 * M_PI);
            spec << s.rank << "," << s.sigma << "," << s.omega << ","
                 << st_freq << "," << s.omega << "," << s.res_norm << ","
                 << modes[k].res_euclid << ","
                 << modes[k].prop_sigma << "," << modes[k].prop_omega << "," << modes[k].prop_res_norm << ","
                 << s.nearfield_frac << "," << s.farfield_ratio << ","
                 << (s.is_physical ? 1 : 0) << "," << s.dCL_amp << "\n";
            summaries.push_back(s);
        }
    }

    if (!modes.empty()) {
        size_t lead_idx = 0;
        for (size_t k = 0; k < modes.size(); ++k) {
            if (modes[k].sum.is_physical && is_well_converged(modes[k].sum) && modes[k].sum.omega > 0.02) {
                lead_idx = k;
                break;
            }
        }
        write_eigenmode_outputs(odir, g, cfg, ctx.W_star,
                                modes[lead_idx].vr, modes[lead_idx].vi, modes[lead_idx].sum);

        const auto& lead = modes[lead_idx].sum;
        std::ofstream cert(odir / "certificate.json");
        cert << std::setprecision(15)
             << "{\n"
             << "  \"mach\": " << cfg.mach << ",\n"
             << "  \"alpha_deg\": " << cfg.alpha_deg << ",\n"
             << "  \"reynolds\": " << cfg.reynolds << ",\n"
             << "  \"grid_ni\": " << g.ni << ",\n"
             << "  \"grid_nj\": " << g.nj << ",\n"
             << "  \"n_dof\": " << n << ",\n"
             << "  \"smooth_c1\": " << (cfg.smooth_c1 ? "true" : "false") << ",\n"
             << "  \"smooth_c1_width\": " << cfg.smooth_c1_width << ",\n"
             << "  \"lin_bl_mode\": \"" << cfg.lin_bl_mode << "\",\n"
             << "  \"bl_cwk\": " << cfg.bl_cwk << ",\n"
             << "  \"bl_ckleb\": " << cfg.bl_ckleb << ",\n"
             << "  \"sfd_chi\": " << cfg.sfd_chi << ",\n"
             << "  \"sfd_delta\": " << cfg.sfd_delta << ",\n"
             << "  \"fd_eps\": " << cfg.fd_eps << ",\n"
             << "  \"base_CL\": " << base_forces.CL << ",\n"
             << "  \"base_CD\": " << base_forces.CD << ",\n"
             << "  \"base_res_l2_vol\": " << base_res_l2_vol << ",\n"
             << "  \"base_res_l2_pure\": " << base_res_l2_pure << ",\n"
             << "  \"base_res_rms\": " << base_res_rms << ",\n"
             << "  \"lead_sigma\": " << lead.sigma << ",\n"
             << "  \"lead_omega\": " << lead.omega << ",\n"
             << "  \"lead_strouhal\": " << (lead.omega / (2.0 * M_PI)) << ",\n"
             << "  \"lead_res_norm_l2\": " << lead.res_norm << ",\n"
             << "  \"lead_res_norm_euclid\": " << modes[lead_idx].res_euclid << ",\n"
             << "  \"prop_sigma\": " << modes[lead_idx].prop_sigma << ",\n"
             << "  \"prop_omega\": " << modes[lead_idx].prop_omega << ",\n"
             << "  \"prop_res_norm\": " << modes[lead_idx].prop_res_norm << ",\n"
             << "  \"lead_nearfield_frac\": " << lead.nearfield_frac << ",\n"
             << "  \"lead_farfield_ratio\": " << lead.farfield_ratio << ",\n"
             << "  \"lead_dCL_amp\": " << lead.dCL_amp << ",\n"
             << "  \"prop_mode\": \"" << cfg.prop_mode << "\",\n"
             << "  \"mg_levels\": " << cfg.mg_levels << ",\n"
             << "  \"krylov_dim\": " << cfg.krylov_dim << ",\n"
             << "  \"resolvent_dt\": " << cfg.resolvent_dt << ",\n"
             << "  \"resolvent_steps\": " << cfg.resolvent_steps << ",\n"
             << "  \"prec_cycles\": " << cfg.prec_cycles << ",\n"
             << "  \"fgmres_iters\": " << cfg.fgmres_iters << ",\n"
             << "  \"fgmres_tol\": " << cfg.fgmres_tol << ",\n"
             << "  \"worst_fgmres_rel\": " << cert_worst_gmres_rel << ",\n"
             << "  \"lin_solves\": " << cert_lin_solves << ",\n"
             << "  \"jv_evals\": " << ctx.jv_evals << ",\n"
             << "  \"prec_evals\": " << ctx.prec_evals << "\n"
             << "}\n";

        auto t1 = std::chrono::steady_clock::now();
        double elapsed = std::chrono::duration<double>(t1 - t0).count();
        std::cout << "  Leading physical oscillatory mode: lambda = "
                  << std::showpos << std::fixed << std::setprecision(6) << lead.sigma
                  << " +/- " << std::noshowpos << lead.omega << " i"
                  << " (St=" << std::setprecision(4) << (lead.omega / (2.0 * M_PI))
                  << ", ||Jv-lv||_L2=" << std::scientific << std::setprecision(3) << lead.res_norm
                  << ", prop=" << std::showpos << std::fixed << std::setprecision(5) << modes[lead_idx].prop_sigma
                  << "+/-" << std::noshowpos << modes[lead_idx].prop_omega << "i"
                  << ", prop_res=" << std::scientific << std::setprecision(2) << modes[lead_idx].prop_res_norm
                  << ", near=" << std::fixed << std::setprecision(3) << lead.nearfield_frac
                  << ") in " << std::setprecision(1) << elapsed << " s\n";
    }

    ctx.restore_base_state();
    return summaries;
}

std::vector<EigenPairSummary> run_discrete_multiplier_analysis(MultigridSolver& mg,
                                                               const Config& cfg,
                                                               const std::string& out_dir) {
    fs::path odir(out_dir);
    fs::create_directories(odir);
    mg.cfg = cfg;
    const Grid& g = mg.grids[0];
    const size_t n = static_cast<size_t>(4 * g.ni * g.nj);

    std::vector<double> W_star;
    pack_state(g, mg.levels[0].W, W_star);
    std::vector<double> F_star;
    const double base_res_rms = eval_physical_rhs(mg, W_star, F_star, true, nullptr);
    const Field2D base_mut = mg.levels[0].mu_t;
    const bool eval_bl = (cfg.lin_bl_mode != "frozen");

    // Apply one discrete relaxation cycle M(W)
    auto apply_M = [&](const std::vector<double>& W_in, std::vector<double>& W_out) {
        Config mcfg = cfg;
        mcfg.dual_time_dt = 0.0;
        const double saved_wu = mg.total_wu;
        const double saved_wus = mg.total_wu_stage;
        const int saved_cyc = mg.total_cycles;

        unpack_state(g, W_in, mg.levels[0].W);
        for (int l = 0; l < mg.n_levels; ++l) {
            mg.levels[l].bdf_coeff = 0.0;
            mg.levels[l].has_mut = false;
            mg.levels[l].bl_eval_cycles = 0;
        }
        if (!eval_bl) {
            mg.levels[0].mu_t = base_mut;
            sync_ghost_mu_t(g, mg.levels[0]);
            mg.levels[0].has_mut = true;
            mg.total_wu = 10.0;
            mcfg.bl_freeze_after_wu = 1.0;
        } else {
            mcfg.bl_freeze_after_wu = 0.0;
        }
        mg.cfg = mcfg;
        update_thermodynamics_interior(g, mcfg, mg.levels[0]);
        double cl_v = mcfg.farfield_vortex ? compute_forces(g, mcfg, mg.levels[0]).CL : 0.0;
        mg.cycle(0, cl_v, /*track_wu=*/false);
        pack_state(g, mg.levels[0].W, W_out);

        mg.cfg = cfg;
        mg.total_wu = saved_wu;
        mg.total_wu_stage = saved_wus;
        mg.total_cycles = saved_cyc;
    };

    auto apply_DM = [&](const std::vector<double>& v, std::vector<double>& out) {
        const double h = fd_step_for_dir(v, cfg.fd_eps);
        out.assign(n, 0.0);
        if (h <= 0.0) return;
        std::vector<double> wp(n), wm(n), mp, mm;
        #pragma omp parallel for schedule(static)
        for (size_t q = 0; q < n; ++q) {
            wp[q] = W_star[q] + h * v[q];
            wm[q] = W_star[q] - h * v[q];
        }
        apply_M(wp, mp);
        apply_M(wm, mm);
        const double inv_2h = 0.5 / h;
        #pragma omp parallel for schedule(static)
        for (size_t q = 0; q < n; ++q) {
            out[q] = (mp[q] - mm[q]) * inv_2h;
        }
    };

    const int m = cfg.krylov_dim;
    std::cout << "=== Discrete Iteration-Map DM(W*) Multiplier Analysis (m=" << m
              << ", MG=" << cfg.mg_levels << "L-" << cfg.mg_cycle
              << ", ||F(W*)||_rms=" << std::scientific << std::setprecision(3) << base_res_rms << ") ===\n";

    std::vector<std::vector<double>> V(static_cast<size_t>(m + 1), std::vector<double>(n, 0.0));
    V[0] = build_smooth_seed_vector(g);
    std::vector<double> H_mat(static_cast<size_t>(m * m), 0.0);
    std::vector<std::vector<double>> DMV(static_cast<size_t>(m), std::vector<double>(n, 0.0));

    int m_eff = 0;
    for (int j = 0; j < m; ++j) {
        std::vector<double> w;
        apply_DM(V[static_cast<size_t>(j)], w);
        DMV[static_cast<size_t>(j)] = w;
        for (int pass = 0; pass < 2; ++pass) {
            for (int i = 0; i <= j; ++i) {
                double hij = vec_dot(V[static_cast<size_t>(i)], w);
                H_mat[static_cast<size_t>(i * m + j)] += hij;
                const auto& vi_vec = V[static_cast<size_t>(i)];
                #pragma omp parallel for schedule(static)
                for (size_t q = 0; q < n; ++q) w[q] -= hij * vi_vec[q];
            }
        }
        double wn = vec_norm2(w);
        m_eff = j + 1;
        if (j + 1 < m) H_mat[static_cast<size_t>((j + 1) * m + j)] = wn;
        if (wn <= 1e-24) break;
        const double inv_wn = 1.0 / wn;
        #pragma omp parallel for schedule(static)
        for (size_t q = 0; q < n; ++q) V[static_cast<size_t>(j + 1)][q] = w[q] * inv_wn;
    }

    std::vector<double> H_sub(static_cast<size_t>(m_eff * m_eff), 0.0);
    for (int r = 0; r < m_eff; ++r) {
        for (int c = 0; c < m_eff; ++c) {
            H_sub[static_cast<size_t>(r * m_eff + c)] = H_mat[static_cast<size_t>(r * m + c)];
        }
    }

    auto dec = lapack_eigen_real(m_eff, H_sub);
    std::vector<EigenPairSummary> mults;
    int col = 0;
    while (col < m_eff) {
        const double mr = dec.wr[static_cast<size_t>(col)];
        const double mi = dec.wi[static_cast<size_t>(col)];
        std::vector<double> vr(n, 0.0), vi(n, 0.0), dmvr(n, 0.0), dmvi(n, 0.0);
        if (std::abs(mi) < 1e-14) {
            for (int j = 0; j < m_eff; ++j) {
                double yj = dec.vr[static_cast<size_t>(col * m_eff + j)];
                for (size_t q = 0; q < n; ++q) {
                    vr[q] += yj * V[static_cast<size_t>(j)][q];
                    dmvr[q] += yj * DMV[static_cast<size_t>(j)][q];
                }
            }
            ++col;
        } else {
            for (int j = 0; j < m_eff; ++j) {
                double yr = dec.vr[static_cast<size_t>(col * m_eff + j)];
                double yi = dec.vr[static_cast<size_t>((col + 1) * m_eff + j)];
                for (size_t q = 0; q < n; ++q) {
                    vr[q] += yr * V[static_cast<size_t>(j)][q];
                    vi[q] += yi * V[static_cast<size_t>(j)][q];
                    dmvr[q] += yr * DMV[static_cast<size_t>(j)][q];
                    dmvi[q] += yi * DMV[static_cast<size_t>(j)][q];
                }
            }
            col += 2;
        }
        double vn = std::sqrt(vec_dot(vr, vr) + vec_dot(vi, vi));
        if (vn < 1e-20) continue;
        for (size_t q = 0; q < n; ++q) {
            vr[q] /= vn; vi[q] /= vn; dmvr[q] /= vn; dmvi[q] /= vn;
        }
        const double omi = std::abs(mi);
        double res2 = 0.0;
        for (size_t q = 0; q < n; ++q) {
            double dr = dmvr[q] - (mr * vr[q] - omi * vi[q]);
            double di = dmvi[q] - (omi * vr[q] + mr * vi[q]);
            res2 += dr * dr + di * di;
        }
        EigenPairSummary s;
        s.sigma = mr;       // Re(mu)
        s.omega = omi;      // |Im(mu)|
        s.res_norm = std::sqrt(res2);
        s.dCL_amp = std::hypot(mr, omi); // store |mu| in dCL_amp field for convenience
        mults.push_back(s);
    }

    std::sort(mults.begin(), mults.end(), [](const EigenPairSummary& a, const EigenPairSummary& b) {
        return std::hypot(a.sigma, a.omega) > std::hypot(b.sigma, b.omega);
    });

    std::ofstream out(odir / "dm_multipliers.csv");
    out << std::setprecision(15);
    out << "rank,mu_real,mu_imag,abs_mu,arg_mu_rad,res_norm\n";
    for (size_t k = 0; k < mults.size(); ++k) {
        mults[k].rank = static_cast<int>(k + 1);
        const double abs_mu = std::hypot(mults[k].sigma, mults[k].omega);
        const double arg_mu = std::atan2(mults[k].omega, mults[k].sigma);
        out << mults[k].rank << "," << mults[k].sigma << "," << mults[k].omega << ","
            << abs_mu << "," << arg_mu << "," << mults[k].res_norm << "\n";
    }
    if (!mults.empty()) {
        std::cout << "  Leading discrete multiplier: |mu_1| = " << std::fixed << std::setprecision(6)
                  << std::hypot(mults[0].sigma, mults[0].omega)
                  << " (mu = " << mults[0].sigma << " +/- " << mults[0].omega << " i, res="
                  << std::scientific << std::setprecision(2) << mults[0].res_norm << ")\n";
    }

    unpack_state(g, W_star, mg.levels[0].W);
    eval_physical_rhs(mg, W_star, F_star, true, nullptr);
    return mults;
}

int run_canonical_hopf_verification(const std::string& out_dir) {
    fs::create_directories(out_dir);
    std::cout << "=== Canonical Analytical Hopf, SFD & Non-D-Stable Verification ===\n";

    // 1. 4D Coupled Stuart-Landau Hopf + Stiff Mode System:
    //    dx1/dt = mu*x1 - w0*x2 - r^2*(x1 - beta*x2)
    //    dx2/dt = w0*x1 + mu*x2 - r^2*(beta*x1 + x2)
    //    dx3/dt = -50*x3 + 0.1*x1
    //    dx4/dt = -500*x4 + 0.1*x2
    const double mu_true = 0.06;
    const double w0_true = 0.32;
    const double beta_sl = 0.25;
    auto F_sl = [&](const std::array<double, 4>& x) -> std::array<double, 4> {
        const double r2 = x[0] * x[0] + x[1] * x[1];
        return {
            mu_true * x[0] - w0_true * x[1] - r2 * (x[0] - beta_sl * x[1]),
            w0_true * x[0] + mu_true * x[1] - r2 * (beta_sl * x[0] + x[1]),
            -50.0 * x[2] + 0.1 * x[0],
            -500.0 * x[3] + 0.1 * x[1]
        };
    };

    // Jameson 5-stage RK step with dt = 0.003 (so dt * 500 = 1.5 < 9.0 real RK5 stability bound!)
    auto rk5_4d = [&](const std::array<double, 4>& x0, double dt) -> std::array<double, 4> {
        static constexpr double ark[5] = {0.25, 1.0 / 6.0, 0.375, 0.5, 1.0};
        std::array<double, 4> x = x0;
        for (int s = 0; s < 5; ++s) {
            auto f = F_sl(x);
            for (int k = 0; k < 4; ++k) x[k] = x0[k] + ark[s] * dt * f[k];
        }
        return x;
    };

    // (a) Un-damped RK5 reaches exact Stuart-Landau limit cycle r* = sqrt(mu) = sqrt(0.06)
    std::array<double, 4> x_lc = {0.05, 0.0, 0.0, 0.0};
    const double dt_sl = 0.003;
    for (int step = 0; step < 80000; ++step) x_lc = rk5_4d(x_lc, dt_sl);
    const double r_lc = std::hypot(x_lc[0], x_lc[1]);
    const double r_lc_err = std::abs(r_lc - std::sqrt(mu_true));

    // (b) Encapsulated SFD (chi = 0.25, optimal Akervik filter width Delta = 2/w0 = 6.25 ->
    //     satisfies Theorem B: w^2(chi-mu) = 0.019456 > 0.06*(0.19+0.16)^2 = 0.00735, decay rate ~ -0.075)
    const double chi = 0.25, Delta = 6.25;
    const double e0 = std::exp(-(chi + 1.0 / Delta) * dt_sl);
    const double th_chi = chi / (chi + 1.0 / Delta);
    const double th_del = 1.0 - th_chi;
    std::array<double, 4> x_sfd = {0.20, -0.15, 0.05, -0.02};
    std::array<double, 4> x_bar = x_sfd;
    for (int step = 0; step < 400000; ++step) {
        auto xt = rk5_4d(x_sfd, dt_sl);
        for (int k = 0; k < 4; ++k) {
            double diff = xt[k] - x_bar[k];
            x_sfd[k] = xt[k] - th_chi * (1.0 - e0) * diff;
            x_bar[k] = x_bar[k] + th_del * (1.0 - e0) * diff;
        }
    }
    auto f_eq = F_sl(x_sfd);
    const double sfd_res = std::sqrt(f_eq[0]*f_eq[0] + f_eq[1]*f_eq[1] + f_eq[2]*f_eq[2] + f_eq[3]*f_eq[3]);

    // (c) Central-FD Jacobian + LAPACK Rayleigh-Ritz recovery of (+0.06 +/- 0.32i, -50, -500)
    std::vector<double> J_fd(16, 0.0);
    const double eps = 1e-6;
    for (int c = 0; c < 4; ++c) {
        auto xp = x_sfd, xm = x_sfd;
        xp[c] += eps; xm[c] -= eps;
        auto fp = F_sl(xp), fm = F_sl(xm);
        for (int r = 0; r < 4; ++r) J_fd[static_cast<size_t>(r * 4 + c)] = (fp[r] - fm[r]) / (2.0 * eps);
    }
    auto eig_sl = lapack_eigen_real(4, J_fd);
    double best_hopf_err = 1e300;
    for (int k = 0; k < 4; ++k) {
        if (eig_sl.wi[static_cast<size_t>(k)] > 0.0) {
            double err = std::hypot(eig_sl.wr[static_cast<size_t>(k)] - mu_true,
                                    eig_sl.wi[static_cast<size_t>(k)] - w0_true);
            best_hopf_err = std::min(best_hopf_err, err);
        }
    }

    // 2. Constructive 2x2 Hurwitz-stable, non-D-stable counterexample (matching Lean 4 Theorem A(iii)):
    //    J = [[1, -4], [1, -2]] -> eigenvalues -0.5 +/- i*sqrt(7)/2 (strictly Hurwitz stable!)
    //    Local dt D = 0.1 * diag(3, 1) -> D*J = [[0.3, -1.2], [0.1, -0.2]] -> +0.05 +/- i*0.05*sqrt(23) -> |p_RK5| > 1!
    std::vector<double> J_nds = {1.0, -4.0, 1.0, -2.0};
    auto eig_j = lapack_eigen_real(2, J_nds);
    const double max_re_J = std::max(eig_j.wr[0], eig_j.wr[1]);

    // Build p_RK5(A) for A = D * J = [[0.3, -1.2], [0.1, -0.2]]
    auto mat2_mul = [](const std::array<double, 4>& A, const std::array<double, 4>& B) -> std::array<double, 4> {
        return {
            A[0]*B[0] + A[1]*B[2], A[0]*B[1] + A[1]*B[3],
            A[2]*B[0] + A[3]*B[2], A[2]*B[1] + A[3]*B[3]
        };
    };
    std::array<double, 4> A1 = {0.3, -1.2, 0.1, -0.2};
    auto A2 = mat2_mul(A1, A1);
    auto A3 = mat2_mul(A2, A1);
    auto A4 = mat2_mul(A3, A1);
    auto A5 = mat2_mul(A4, A1);
    std::vector<double> M_rk5(4, 0.0);
    for (int k = 0; k < 4; ++k) {
        double id = (k == 0 || k == 3) ? 1.0 : 0.0;
        M_rk5[static_cast<size_t>(k)] = id + A1[k] + 0.5 * A2[k] + (3.0 / 16.0) * A3[k]
                                      + (1.0 / 32.0) * A4[k] + (1.0 / 128.0) * A5[k];
    }
    auto eig_m = lapack_eigen_real(2, M_rk5);
    const double abs_mu_nds = std::hypot(eig_m.wr[0], eig_m.wi[0]);

    std::ofstream jout(fs::path(out_dir) / "canonical_verification.json");
    jout << std::setprecision(15)
         << "{\n"
         << "  \"stuart_landau_limit_cycle_r_err\": " << r_lc_err << ",\n"
         << "  \"sfd_unstable_equilibrium_res_l2\": " << sfd_res << ",\n"
         << "  \"hopf_eigenvalue_err\": " << best_hopf_err << ",\n"
         << "  \"non_d_stable_physical_max_re\": " << max_re_J << ",\n"
         << "  \"non_d_stable_rk5_abs_mu\": " << abs_mu_nds << "\n"
         << "}\n";

    std::cout << "  1. Stuart-Landau limit-cycle radius err = " << std::scientific << r_lc_err << "\n"
              << "  2. Encapsulated SFD unstable equilibrium ||F(x*)||_2 = " << sfd_res << "\n"
              << "  3. Recovered Hopf eigenvalue error = " << best_hopf_err << "\n"
              << "  4. Non-D-stable counterexample: max Re(lambda(J)) = " << std::fixed << std::setprecision(6)
              << max_re_J << " (< 0), yet local-dt RK5 |mu| = " << abs_mu_nds << " (> 1)\n";

    if (r_lc_err > 1e-4 || sfd_res > 1e-12 || best_hopf_err > 1e-10 || max_re_J >= 0.0 || abs_mu_nds <= 1.0) {
        throw std::runtime_error("Canonical Hopf / non-D-stable verification gate FAILED");
    }
    std::cout << "CANONICAL_VERIFICATION_PASSED\n";
    return 0;
}

} // namespace singh
