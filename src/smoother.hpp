#pragma once

#include "config.hpp"
#include "grid.hpp"
#include "state.hpp"

#include <array>

namespace singh {

// Compute local time step dt (convective + viscous spectral radii) and
// Martinelli variable-coefficient IRS weights eps_xi, eps_eta.
void compute_timestep_and_irs(const Grid& g, const Config& cfg, LevelState& st,
                              bool is_coarse_level = false);

// Apply factored implicit residual smoothing:
//   (1 - eps_xi * d_xixi)(1 - eps_eta * d_etaeta) R_bar = R
// If const_eps > 0, uses constant eps_xi = eps_eta = const_eps (e.g. 0.2 for MG prolongation);
// otherwise uses variable st.eps_xi, st.eps_eta.
void apply_irs(const Grid& g, const Config& cfg, const LevelState& st,
               Field4& R, double const_eps = -1.0);

// Perform one 5-stage hybrid Runge-Kutta step on the given level.
//   is_coarse_level: if true, includes st.P_mg and uses coarse dissipation mode.
//   out_stage0_res_l2: optional pointer receiving L2 norms of unsmoothed stage-0 PDE residual (4 eqs).
void rk5_step(const Grid& g, const Config& cfg, LevelState& st,
              double cl_vortex, bool is_coarse_level,
              std::array<double, 4>* out_stage0_res_l2 = nullptr);

} // namespace singh
