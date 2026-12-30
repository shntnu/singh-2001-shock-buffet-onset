#pragma once

#include "config.hpp"
#include "grid.hpp"
#include "state.hpp"

namespace singh {

// Compute cell-centered vorticity magnitude |dv/dx - du/dy| via Green-Gauss
// with distance-weighted face interpolation (accurate on stretched BL meshes).
void compute_vorticity(const Grid& g, const Config& cfg, LevelState& st);

// Synchronize ghost-cell mu_t (wall zero, C-grid wake-cut pair, outer/outflow copy).
void sync_ghost_mu_t(const Grid& g, LevelState& st);

// Compute Baldwin-Lomax eddy viscosity mu_t on the grid (typically finest grid only;
// coarse grids receive restricted mu_t via 4-cell averaging).
void compute_baldwin_lomax(const Grid& g, const Config& cfg, LevelState& st);

} // namespace singh
