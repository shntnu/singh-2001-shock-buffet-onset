#pragma once

#include <cmath>
#include <string>
#include <vector>

namespace singh {

struct Config {
    // I/O paths
    std::string grid_file;
    std::string out_dir = "runs/default";
    std::string restart_file;      // optional binary .sav input
    std::string save_restart;      // optional binary .sav output (default out_dir/restart.sav)
    bool write_field = false;      // write binary field snapshot at end of run

    // Special diagnostic modes
    bool freestream_check = false; // run 1-step freestream preservation audit and exit

    // Flow physics (Singh 2001 defaults)
    double mach = 0.725;
    double alpha_deg = 3.5;
    double reynolds = 1.0e7;
    double gamma = 1.4;
    double prandtl = 0.72;
    double prandtl_t = 0.90;
    double t_inf = 288.15;         // K (Sutherland S* = 110.4 / t_inf = 0.383134)
    bool viscous = true;
    bool turbulent = true;
    bool inviscid_linear_pw = false; // for inviscid slip wall: p_w = 1.5*p0 - 0.5*p1 if true, else p0

    // Boundary conditions
    bool farfield_vortex = false;  // Thomas & Salas (1986) point-vortex BC (default false = literal Singh)

    // JST artificial dissipation + Martinelli scaling
    double k2 = 0.5;
    double k4 = 1.0 / 32.0;
    double sigma = 0.5;            // Martinelli aspect-ratio exponent (0.5 Singh, 2/3 M&J)
    std::string jst_wall = "B1";   // "B1" (default) or "B3"
    std::string jst_4th = "face";  // "face" (Eq. 7) or "cell" (Swanson-Turkel Eq. 15)
    std::string jst_sensor = "2pt";// "2pt" (default Singh) or "4pt" (Swanson-Radespiel)
    std::string jst_energy = "rhoH"; // "rhoH" (default Jameson) or "rhoE"

    // Time integration, local dt & variable-coefficient IRS
    double cfl = 5.0;
    double cfl_star = 2.5;         // effective 2D Martinelli-scaled RK5 unsmoothed limit (CFL/CFL*=2.0 -> eps~0.75)
    double cv_visc = 4.0;          // viscous spectral radius multiplier in local dt
    bool irs_enabled = true;
    bool irs_coupled_wake = true;
    double rk_beta = 0.56;         // JST stage-3 blending weight
    double rk_gamma = 0.44;        // JST stage-5 blending weight

    // Multigrid (FAS)
    int mg_levels = 4;             // 1 = single-grid, 3 or 4 = FAS multigrid
    std::string mg_cycle = "W";    // "W", "V", or "custom"
    int mg_fine_pre = 1;           // pre-sweeps on fine level 0
    int mg_coarse_pre = 1;         // pre-sweeps per leg on intermediate coarse levels
    int mg_coarsest_sweeps = 2;    // sweeps on coarsest level (Radespiel et al. 1990)
    int mg_post_sweeps = 0;        // post-sweeps on prolongation
    std::vector<int> mg_custom_sweeps; // e.g. 4,16,32 for custom V-cycle schedule
    std::string coarse_dissipation = "fixed_2nd"; // "fixed_2nd" (eps0) or "full_jst"
    double coarse_eps0 = 0.20;     // Jameson/Martinelli coarse 2nd-diff damping (rho_MG ~ 0.70/cycle)
    double mg_prolong_irs_eps = 0.2; // Swanson & Radespiel (1991) constant IRS on prolongation
    double mg_coarse_cfl = 0.0;    // optional coarse-level CFL override (0 = inherit fine cfl)
    double mg_prolong_relax = 1.0; // prolongation correction relaxation factor in (0, 1]
    double mg_max_rel_change = 0.0;// optional max relative rho/p change per coarse/prolong step (0 = off)
    bool mg_rel_guard_fine = false;// if true, also apply mg_max_rel_change on fine-grid RK stages (default false)
    bool mg_coarse_viscous = true; // WP3.1: evaluate viscous fluxes on coarse FAS levels >= 1 (false = Euler+JST coarse driving)
    bool fmg = true;               // Full Multigrid startup (auto-disabled if restart_file set)
    int fmg_cycles = 15;           // MG cycles per FMG level during startup

    // Baldwin-Lomax turbulence model
    std::string bl_tau_mode = "tau_max";     // "tau_max" (Swanson-Radespiel) or "tau_wall"
    std::string bl_fmax_mode = "degani_schiff"; // "degani_schiff" or "global"
    std::string bl_transition = "fully_turbulent"; // "fully_turbulent", "bl_natural", "forced"
    std::string bl_wake_y_mode = "min_vel";  // "min_vel" or "grid_cut"
    bool bl_peak_interp = true;              // 3-pt quadratic (y_max, F_max) fit vs discrete cell j_peak
    double bl_x_tr = 0.0;                    // forced transition x/c
    double bl_kappa = 0.4;
    double bl_aplus = 26.0;
    double bl_K = 0.0168;
    double bl_ccp = 1.6;
    double bl_ckleb = 0.3;
    double bl_cwk = 0.25;                    // 0.25 original BL; 1.0 Swanson-Radespiel fix
    double bl_cmutm = 14.0;
    double bl_fds = 0.9;                     // Degani-Schiff peak drop ratio
    double bl_y_cut = 0.20;                  // max normal search distance (chords)
    double bl_wake_relax = 0.0;              // optional TE exponential wake relaxation length
    int bl_update_every = 1;                 // WP3.2: update Baldwin-Lomax every K cycles (default 1)
    double bl_relax = 1.0;                   // WP3.2: mu_t under-relaxation factor omega in (0, 1] (default 1.0)
    double bl_freeze_after_wu = 0.0;         // WP3.2: if > 0, freeze mu_t once fine-grid WU >= threshold (default 0.0)

    // Physical dual-time stepping (WP4.2: Jameson 1991 / Melson-Sanetrik-Atkins 1993 BDF2)
    double dual_time_dt = 0.0;               // dimensionless physical step dt* = dt * U_inf / c (0 = pseudo-time mode)
    int physical_steps = 0;                  // number of physical time steps when dual_time_dt > 0
    int inner_cycles = 25;                   // max inner FAS/RK5 pseudo-time cycles per physical step
    double inner_res_tol = 1e-4;             // optional inner dual-residual relative convergence tolerance

    // Stopping & logging controls
    int max_cycles = 200;
    double max_wu = 0.0;                     // if > 0, stop once exact WU >= max_wu
    double res_tol = 1e-10;                  // stop if log10(res/res0) <= log10(res_tol)
    int print_every = 10;
    int history_every = 1;
    int snapshot_every = 0;                  // if > 0, dump surface_cycNNNNN.csv every N cycles
    std::vector<double> probes_x = {0.524, 0.630, 0.748};

    // Optional alpha continuation list (degrees): if non-empty, runs sequentially restarting from previous
    std::vector<double> alpha_sweep;

    // ---- Hopf extension (Issue #2), not part of the Singh (2001) reproduction. Everything below is off by
    // default and must stay so (tests/test_extension_isolation.py). C^1 operator smoothing, SFD/JFNK unstable base-flow & Krylov stability
    std::string mode = "steady";             // "steady", "stability", "dm_multipliers", "eps_audit", "canonical_test"
    bool smooth_c1 = false;                  // C^1/C^inf smoothing of piecewise-C^0 JST/BL/BC switches (default false)
    double smooth_bl_temp = 0.004;           // relative Boltzmann temperature for smooth BL peak localization
    double smooth_c1_width = 1.0;            // dimensionless multiplier scaling all smooth_c1 transition widths (default 1.0)
    double sfd_chi = 0.0;                    // Encapsulated SFD gain chi (0 = disabled)
    double sfd_delta = 150.0;                // Encapsulated SFD low-pass filter width Delta
    int jfnk_iters = 0;                      // Optional Newton-FGMRES polishing iterations after steady/SFD (0 = off)
    double jfnk_tol = 1e-11;                 // Target ||F(W*)||_L2 tolerance for JFNK polishing
    std::string lin_bl_mode = "full";        // "full" (perturb mu_t(W)) or "frozen" (hold mu_t fixed at base flow)
    double fd_eps = 1e-6;                    // Central finite-difference step size for matrix-free J*v and DM*v
    int krylov_dim = 28;                     // Arnoldi subspace dimension m
    double resolvent_dt = 0.12;              // Physical time step dt* in linearized BDF2 propagator
    int resolvent_steps = 8;                 // Physical steps K per Arnoldi vector (tau = K * dt* ~ 0.96)
    int fgmres_iters = 16;                   // Max FGMRES iterations per shifted linear solve
    double fgmres_tol = 1e-6;                // Relative residual tolerance for FGMRES linear solves
    int prec_cycles = 10;                    // Inner multigrid cycles per linearized BDF2 step / preconditioner
    std::string prop_mode = "trajectory";    // "trajectory": FD of fixed-inner-cycle dual-time BDF2 runs (inexact map);
                                             // "resolvent": exact-J real shift-invert (s I - J)^{-K}, s = 1/resolvent_dt, FGMRES to fgmres_tol
    double shift_sigma = 0.0;                // Optional complex shift real part sigma_s
    double shift_omega = 0.0;                // Optional complex shift imag part omega_s (>0 activates targeted shift-invert)
    int polish_iters = 0;                    // Optional post-Arnoldi complex shift-invert polishing iterations

    // Derived nondimensional freestream quantities (rho_inf=1, |U_inf|=1, T_inf=1)
    double alpha_rad() const { return alpha_deg * (M_PI / 180.0); }
    double u_inf() const { return std::cos(alpha_rad()); }
    double v_inf() const { return std::sin(alpha_rad()); }
    double p_inf() const { return 1.0 / (gamma * mach * mach); }
    double a_inf() const { return 1.0 / mach; }
    double rhoE_inf() const { return p_inf() / (gamma - 1.0) + 0.5; }
    double H_inf() const { return rhoE_inf() + p_inf(); }
    double suth_S() const { return 110.4 / t_inf; }
};

void load_config_file(const std::string& path, Config& cfg);
void parse_cli_args(int argc, char** argv, Config& cfg);
void print_config_summary(const Config& cfg);

} // namespace singh
