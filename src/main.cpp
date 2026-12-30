#include "boundary.hpp"
#include "config.hpp"
#include "dissipation.hpp"
#include "flux.hpp"
#include "grid.hpp"
#include "io.hpp"
#include "multigrid.hpp"
#include "smoother.hpp"
#include "turbulence.hpp"

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace fs = std::filesystem;

namespace {

using namespace singh;

struct ResidualNorms {
    double max_abs = 0.0;
    double l2 = 0.0;
};

ResidualNorms field_norms(const Grid& g, const Field4& F, int j_min = 0) {
    double max_a = 0.0;
    double sum2 = 0.0;
    long long count = 0;
    for (int j = j_min; j < g.nj; ++j) {
        for (int i = 0; i < g.ni; ++i) {
            for (int k = 0; k < 4; ++k) {
                double v = std::abs(F(k, i, j));
                max_a = std::max(max_a, v);
                sum2 += v * v;
                ++count;
            }
        }
    }
    return {max_a, std::sqrt(sum2 / std::max<long long>(count, 1))};
}

int run_freestream_check(const Grid& g, const Config& cfg) {
    LevelState st;
    st.allocate(g.ni, g.nj);

    // 1. Full-domain all-freestream audit (every cell & face evaluated on curved mesh)
    init_freestream(g, cfg, st);
    apply_freestream_all_ghosts(g, cfg, st);
    compute_convective_flux(g, cfg, st, /*freestream_all_faces=*/true);
    compute_viscous_flux(g, cfg, st, /*freestream_all_faces=*/true);
    compute_spectral_radii(g, cfg, st);
    compute_dissipation(g, cfg, st, st.D, false);

    Field4 R_tot;
    R_tot.resize(g.ni, g.nj);
    for (int j = 0; j < g.nj; ++j) {
        for (int i = 0; i < g.ni; ++i) {
            for (int k = 0; k < 4; ++k) {
                R_tot(k, i, j) = st.Qc(k, i, j) + st.Qv(k, i, j) - st.D(k, i, j);
            }
        }
    }

    auto n_qc = field_norms(g, st.Qc, 0);
    auto n_qv = field_norms(g, st.Qv, 0);
    auto n_d  = field_norms(g, st.D, 0);
    auto n_r  = field_norms(g, R_tot, 0);

    // 2. Standard BC interior check (j >= 2, outside wall-adjacent viscous layer)
    init_freestream(g, cfg, st);
    apply_boundary_conditions(g, cfg, st, 0.0);
    compute_convective_flux(g, cfg, st, false);
    compute_viscous_flux(g, cfg, st, false);
    compute_spectral_radii(g, cfg, st);
    compute_dissipation(g, cfg, st, st.D, false);
    for (int j = 0; j < g.nj; ++j) {
        for (int i = 0; i < g.ni; ++i) {
            for (int k = 0; k < 4; ++k) {
                R_tot(k, i, j) = st.Qc(k, i, j) + st.Qv(k, i, j) - st.D(k, i, j);
            }
        }
    }
    auto n_int = field_norms(g, R_tot, 2);

    std::cout << std::scientific << std::setprecision(6);
    std::cout << "FREESTREAM_CHECK"
              << " qc_max=" << n_qc.max_abs << " qc_l2=" << n_qc.l2
              << " qv_max=" << n_qv.max_abs << " qv_l2=" << n_qv.l2
              << " d_max="  << n_d.max_abs  << " d_l2="  << n_d.l2
              << " r_max="  << n_r.max_abs  << " r_l2="  << n_r.l2
              << " int_j2_max=" << n_int.max_abs << " int_j2_l2=" << n_int.l2
              << "\n";
    return 0;
}

void run_single_case(const Config& cfg, MultigridSolver& mg,
                     bool cold_start, const std::string& out_dir_str) {
    mg.cfg = cfg;
    fs::path out_dir(out_dir_str);
    fs::create_directories(out_dir);

    auto t0 = std::chrono::steady_clock::now();

    if (cold_start) {
        mg.init_all_freestream();
        if (!cfg.restart_file.empty()) {
            read_restart(cfg.restart_file, mg.grids[0], mg.levels[0]);
            update_thermodynamics_interior(mg.grids[0], cfg, mg.levels[0]);
            apply_boundary_conditions(mg.grids[0], cfg, mg.levels[0], 0.0);
            std::cout << "Loaded restart from: " << cfg.restart_file << "\n";
        } else if (cfg.fmg && mg.n_levels > 1) {
            double fmg_wu = mg.run_fmg_startup();
            std::cout << "FMG startup complete (" << std::fixed << std::setprecision(1)
                      << fmg_wu << " coarse WU)\n";
        }
    } else {
        // Continuation from existing fine-grid state in mg.levels[0]
        mg.total_wu = 0.0;
        mg.total_wu_stage = 0.0;
        mg.total_cycles = 0;
        update_thermodynamics_interior(mg.grids[0], cfg, mg.levels[0]);
        apply_boundary_conditions(mg.grids[0], cfg, mg.levels[0], 0.0);
    }

    for (int l = 0; l < mg.n_levels; ++l) {
        mg.levels[l].rel_clips = 0;
        mg.levels[l].prolong_clips = 0;
        mg.levels[l].has_mut = false;
        mg.levels[l].bl_eval_cycles = 0;
    }

    // Open history CSV
    std::ofstream hist(out_dir / "history.csv");
    if (!hist) throw std::runtime_error("Cannot open history.csv in " + out_dir_str);
    hist << "cycle,wu,wu_stage,log10_res_rho,res_rho,res_rhou,res_rhov,res_rhoE,CL,CD,CDp,CDv,CM";
    for (size_t ip = 0; ip < cfg.probes_x.size(); ++ip) {
        hist << ",p_x" << std::fixed << std::setprecision(3) << cfg.probes_x[ip];
    }
    hist << "\n";
    hist << std::setprecision(12);

    double res0 = -1.0;
    double final_log_drop = 0.0;
    ForceResult last_forces;

    for (int cyc = 1; cyc <= cfg.max_cycles; ++cyc) {
        double cl_v = 0.0;
        if (cfg.farfield_vortex) {
            auto f_pre = compute_forces(mg.grids[0], cfg, mg.levels[0]);
            cl_v = f_pre.CL;
        }

        auto res = mg.cycle(0, cl_v, true);
        const double res_mon = (res[0] > 1e-12 || res0 > 0.0) ? res[0] : std::max({res[0], res[1], res[2], res[3]});
        if (res0 < 0.0 && res_mon > 1e-12) {
            res0 = res_mon;
        } else if (cyc == 2 && res0 > 0.0 && res[0] > 10.0 * res0) {
            // Flat-plate cold start has res_rho=0 at cyc=1; re-anchor once acoustic transient enters cyc=2
            res0 = res[0];
        }
        const double denom = (res0 > 0.0) ? res0 : 1.0;
        const double rel_res = std::max(res_mon, 1e-30) / denom;
        double log_rel = std::log10(rel_res);
        final_log_drop = log_rel;

        // Refresh viscous wall shear for exact force/Cf logging
        if (cfg.viscous) {
            compute_viscous_flux(mg.grids[0], cfg, mg.levels[0]);
        }
        last_forces = compute_forces(mg.grids[0], cfg, mg.levels[0]);
        auto probes = sample_upper_probes(mg.grids[0], cfg, mg.levels[0]);

        if (cyc % cfg.history_every == 0 || cyc == 1 || cyc == cfg.max_cycles) {
            hist << cyc << "," << mg.total_wu << "," << mg.total_wu_stage << ","
                 << log_rel << "," << res[0] << "," << res[1] << "," << res[2] << "," << res[3] << ","
                 << last_forces.CL << "," << last_forces.CD << ","
                 << last_forces.CDp << "," << last_forces.CDv << "," << last_forces.CM;
            for (double pv : probes) hist << "," << pv;
            hist << "\n";
        }

        if (cfg.snapshot_every > 0 && (cyc % cfg.snapshot_every == 0)) {
            std::ostringstream sname;
            sname << "surface_cyc" << std::setw(5) << std::setfill('0') << cyc << ".csv";
            write_surface_csv((out_dir / sname.str()).string(), mg.grids[0], cfg, mg.levels[0]);
        }

        if (cfg.print_every > 0 && (cyc % cfg.print_every == 0 || cyc == 1 || cyc == cfg.max_cycles)) {
            std::cout << "cyc=" << std::setw(5) << cyc
                      << " wu=" << std::fixed << std::setprecision(1) << std::setw(7) << mg.total_wu
                      << " logR=" << std::setprecision(3) << std::setw(7) << log_rel
                      << " CL=" << std::setprecision(6) << std::setw(10) << last_forces.CL
                      << " CD=" << std::setprecision(6) << std::setw(9) << last_forces.CD
                      << " (CDp=" << last_forces.CDp << ", CDv=" << last_forces.CDv << ")";
            if (!probes.empty()) {
                std::cout << " p*(" << std::setprecision(3) << cfg.probes_x[0] << ")="
                          << std::setprecision(5) << probes[0];
            }
            std::cout << "\n";
        }

        if (cfg.res_tol > 0.0 && cyc >= 3 && res0 > 0.0 && rel_res <= cfg.res_tol) {
            std::cout << "Converged at cycle " << cyc << " (rel res=" << std::scientific << rel_res << ")\n";
            break;
        }
        if (cfg.max_wu > 0.0 && mg.total_wu >= cfg.max_wu) {
            break;
        }
    }

    // Final post-processing outputs
    if (cfg.viscous) {
        compute_viscous_flux(mg.grids[0], cfg, mg.levels[0]);
    }
    write_surface_csv((out_dir / "surface.csv").string(), mg.grids[0], cfg, mg.levels[0]);

    std::string sav_path = cfg.save_restart.empty() ? (out_dir / "restart.sav").string() : cfg.save_restart;
    write_restart(sav_path, mg.grids[0], cfg, mg.levels[0], mg.total_cycles, mg.total_wu);

    if (cfg.write_field) {
        if (cfg.viscous) compute_vorticity(mg.grids[0], cfg, mg.levels[0]);
        write_field_binary((out_dir / "field.bin").string(), mg.grids[0], mg.levels[0]);
    }

    long long rel_clips_fine = mg.levels[0].rel_clips;
    long long rel_clips_coarse = 0;
    long long rel_clips_prolong = 0;
    for (int l = 0; l < mg.n_levels; ++l) {
        if (l > 0) rel_clips_coarse += mg.levels[l].rel_clips;
        rel_clips_prolong += mg.levels[l].prolong_clips;
    }

    auto t1 = std::chrono::steady_clock::now();
    double elapsed = std::chrono::duration<double>(t1 - t0).count();
    std::cout << "Done in " << std::fixed << std::setprecision(2) << elapsed << " s"
              << " | cycles=" << mg.total_cycles << " wu=" << mg.total_wu
              << " | log10(R/R0)=" << std::setprecision(3) << final_log_drop
              << " | CL=" << std::setprecision(6) << last_forces.CL
              << " CD=" << last_forces.CD
              << " | rel_clips_fine=" << rel_clips_fine
              << " rel_clips_coarse=" << rel_clips_coarse
              << " rel_clips_prolong=" << rel_clips_prolong << "\n";
}

} // namespace

int main(int argc, char** argv) {
    try {
        Config cfg;
        parse_cli_args(argc, argv, cfg);
        if (cfg.grid_file.empty()) {
            throw std::runtime_error("Must specify --grid <path> or grid_file in config");
        }

        Grid fine_grid = load_binary_grid(cfg.grid_file);

        if (cfg.freestream_check) {
            return run_freestream_check(fine_grid, cfg);
        }

        print_config_summary(cfg);
        MultigridSolver mg(fine_grid, cfg);

        if (cfg.alpha_sweep.empty()) {
            run_single_case(cfg, mg, /*cold_start=*/true, cfg.out_dir);
        } else {
            Config run_cfg = cfg;
            for (size_t idx = 0; idx < cfg.alpha_sweep.size(); ++idx) {
                run_cfg.alpha_deg = cfg.alpha_sweep[idx];
                std::ostringstream tag;
                tag << "alpha_" << std::fixed << std::setprecision(2) << run_cfg.alpha_deg;
                std::string sub_dir = (fs::path(cfg.out_dir) / tag.str()).string();
                std::cout << "\n--- Continuation step " << (idx + 1) << "/" << cfg.alpha_sweep.size()
                          << ": alpha = " << run_cfg.alpha_deg << " deg ---\n";
                run_cfg.save_restart.clear();
                run_single_case(run_cfg, mg, /*cold_start=*/(idx == 0), sub_dir);
            }
        }
        return 0;
    } catch (const std::exception& ex) {
        std::cerr << "ERROR: " << ex.what() << "\n";
        return 1;
    }
}
