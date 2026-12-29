#pragma once

#include "config.hpp"
#include "grid.hpp"
#include "state.hpp"

#include <string>
#include <vector>

namespace singh {

struct ForceResult {
    double CL = 0.0;
    double CD = 0.0;
    double CDp = 0.0;
    double CDv = 0.0;
    double CM = 0.0;
    double Cx = 0.0;
    double Cy = 0.0;
};

// Integrate pressure and viscous shear forces over solid airfoil/plate surface.
ForceResult compute_forces(const Grid& g, const Config& cfg, const LevelState& st);

// Linearly interpolate upper-surface nondimensional local pressure p* = p/(rho_inf U_inf^2)
// at requested x/c probe coordinates.
std::vector<double> sample_upper_probes(const Grid& g, const Config& cfg, const LevelState& st);

// Write full airfoil/plate surface distribution (x, y, p*, Cp, Cf, y+, mu_t_max) to CSV.
void write_surface_csv(const std::string& path, const Grid& g, const Config& cfg, const LevelState& st);

// Binary restart I/O (.sav)
void write_restart(const std::string& path, const Grid& g, const Config& cfg,
                   const LevelState& st, int cycle, double wu);
void read_restart(const std::string& path, const Grid& g, LevelState& st);

// Optional full interior field snapshot (rho, u, v, p, mu_l, mu_t, vort) for verification tests
void write_field_binary(const std::string& path, const Grid& g, const LevelState& st);

} // namespace singh
