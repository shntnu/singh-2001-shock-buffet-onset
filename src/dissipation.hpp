#pragma once

#include "config.hpp"
#include "grid.hpp"
#include "state.hpp"

namespace singh {

// Compute directional convective spectral radii lambda_xi, lambda_eta and
// Martinelli aspect-ratio scaled Lam_xi, Lam_eta (including 1 ghost layer).
void compute_spectral_radii(const Grid& g, const Config& cfg, LevelState& st);

// Compute pressure switches nu_xi, nu_eta (stored in st.nu_xi, st.nu_eta).
void compute_pressure_switches(const Grid& g, const Config& cfg, LevelState& st);

// Compute JST dissipation balance into out_D (using already-computed Lam_xi, Lam_eta).
// If fixed_2nd_coarse == true, uses Jameson/Martinelli fixed 2nd-difference coarse dissipation.
void compute_dissipation(const Grid& g, const Config& cfg, LevelState& st,
                         Field4& out_D, bool fixed_2nd_coarse = false);

} // namespace singh
