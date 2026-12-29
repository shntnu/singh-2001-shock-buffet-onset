#pragma once

#include "config.hpp"
#include "grid.hpp"
#include "state.hpp"

namespace singh {

// Compute integrated central convective flux balance Qc (stored in st.Qc).
// If freestream_all_faces == true, treats wall faces as standard interior/farfield average (for GCL audit).
void compute_convective_flux(const Grid& g, const Config& cfg, LevelState& st,
                             bool freestream_all_faces = false);

// Compute integrated full 2D Navier-Stokes viscous flux balance Qv (stored in st.Qv)
// via auxiliary dual-cell Green-Gauss (Martinelli et al. 1986; Swanson & Radespiel 1991).
// Also stores wall shear stress vectors st.tau_wx[i], st.tau_wy[i] for force & Cf output.
void compute_viscous_flux(const Grid& g, const Config& cfg, LevelState& st,
                          bool freestream_all_faces = false);

} // namespace singh
