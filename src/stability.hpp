#pragma once

#include "config.hpp"
#include "multigrid.hpp"

#include <complex>
#include <string>
#include <vector>

namespace singh {

struct EigenPairSummary {
    int rank = 0;
    double sigma = 0.0;            // Re(lambda) in physical convective units U_inf / c (or Re(mu) in DM mode)
    double omega = 0.0;            // Im(lambda) >= 0 (angular reduced frequency 2*pi*f*c/U_inf)
    double res_norm = 0.0;         // Exact ||J*v - lambda*v||_2 with ||v||_2 = 1
    double nearfield_frac = 0.0;   // Fraction of ||v||_2^2 inside r <= 2.5c
    double farfield_ratio = 0.0;   // Outer-boundary RMS / nearfield RMS
    bool is_physical = true;       // Localized physical global mode vs far-field continuous spectrum
    double dCL_amp = 0.0;          // Linearized modal lift perturbation amplitude |delta C_L|
};

// Flatten / restore fine-grid conservative state W (size 4 * ni * nj)
void pack_state(const Grid& g, const Field4& W, std::vector<double>& out);
void unpack_state(const Grid& g, const std::vector<double>& in, Field4& W);

// Evaluate volume-normalized continuous time-derivative F(W) = -Omega^{-1} R(W)
// Returns unweighted RMS(||F||_2 over all 4*ni*nj entries).
double eval_physical_rhs(MultigridSolver& mg,
                         const std::vector<double>& W_vec,
                         std::vector<double>& F_out,
                         bool eval_bl = true,
                         const Field2D* frozen_mut = nullptr);

// Optional Newton-FGMRES polishing of steady/unstable equilibrium R(W*) = 0 on mg.levels[0]
double run_jfnk_polishing(MultigridSolver& mg, const Config& cfg, const std::string& out_dir);

// Matrix-free finite-difference step-size epsilon-invariance audit (--mode eps_audit)
int run_epsilon_invariance_audit(MultigridSolver& mg, const Config& cfg, const std::string& out_dir);

// Continuous physical Jacobian J = -Omega^{-1} dR/dW Krylov-Schur / shift-invert eigensolver (--mode stability)
std::vector<EigenPairSummary> run_physical_stability_analysis(MultigridSolver& mg,
                                                              const Config& cfg,
                                                              const std::string& out_dir);

// Discrete pseudo-time iteration-map DM(W*) Arnoldi multiplier analysis (--mode dm_multipliers)
std::vector<EigenPairSummary> run_discrete_multiplier_analysis(MultigridSolver& mg,
                                                               const Config& cfg,
                                                               const std::string& out_dir);

// Self-contained canonical analytical Hopf & non-D-stable verification tests (--mode canonical_test)
int run_canonical_hopf_verification(const std::string& out_dir);

} // namespace singh
