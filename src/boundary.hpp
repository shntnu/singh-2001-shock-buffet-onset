#pragma once

#include "config.hpp"
#include "grid.hpp"
#include "state.hpp"

namespace singh {

// Initialize W to uniform freestream (including all ghost cells) and update p, mu_l.
void init_freestream(const Grid& g, const Config& cfg, LevelState& st);

// Update pressure p and laminar viscosity mu_l on interior cells (and ghosts after BC).
void update_thermodynamics_interior(const Grid& g, const Config& cfg, LevelState& st);

// Populate all 2 ghost layers (wall/sym, wake-cut, farfield/outflow Riemann + optional vortex)
// and refresh ghost p, mu_l. cl_vortex is used only when cfg.farfield_vortex == true.
void apply_boundary_conditions(const Grid& g, const Config& cfg, LevelState& st, double cl_vortex);

// Diagnostic helper for freestream preservation test: fill all ghost cells with exact freestream.
void apply_freestream_all_ghosts(const Grid& g, const Config& cfg, LevelState& st);

} // namespace singh
