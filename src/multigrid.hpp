#pragma once

#include "config.hpp"
#include "grid.hpp"
#include "state.hpp"

#include <array>
#include <vector>

namespace singh {

struct MultigridSolver {
    Config cfg;
    std::vector<Grid> grids;
    std::vector<LevelState> levels;
    int n_levels = 1;

    // Cumulative work units on main fine-grid run
    double total_wu = 0.0;
    double total_wu_stage = 0.0;
    int total_cycles = 0;

    MultigridSolver(const Grid& fine_grid, const Config& cfg_);

    // Initialize all levels to freestream
    void init_all_freestream();

    // Run Full Multigrid (FMG) startup on levels (n_levels-1) down to 1, then prolongate to 0.
    // Returns WU spent during FMG startup.
    double run_fmg_startup();

    // Perform one multigrid cycle starting at finest_active (0 for normal fine-grid cycling).
    // Returns fine-level stage-0 unsmoothed PDE residual L2 norms (4 eqs).
    std::array<double, 4> cycle(int finest_active, double cl_vortex, bool track_wu = true);

private:
    void recursive_cycle(int l, int finest_active, double cl_vortex,
                         bool track_wu, std::array<double, 4>* out_res);
    void restrict_level(int fine_l, int coarse_l, int finest_active, double cl_vortex);
    void prolongate_correction(int coarse_l, int fine_l, double cl_vortex);
    void prolongate_state_fmg(int coarse_l, int fine_l, double cl_vortex);
};

} // namespace singh
