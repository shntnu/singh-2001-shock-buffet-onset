#include "boundary.hpp"
#include "config.hpp"
#include "dissipation.hpp"
#include "flux.hpp"
#include "grid.hpp"
#include "io.hpp"
#include "multigrid.hpp"
#include "smoother.hpp"
#include "stability.hpp"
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
        mg.levels[l].bdf_coeff = 0.0;
    }

    const bool dual_time_mode = (cfg.dual_time_dt > 0.0 && cfg.physical_steps > 0);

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

    const bool use_sfd = (cfg.sfd_chi > 0.0 && cfg.sfd_delta > 0.0);
    Field4 W_bar;
    if (use_sfd) {
        W_bar.resize(mg.grids[0].ni, mg.grids[0].nj);
        W_bar.copy_from(mg.levels[0].W);
    }

    if (dual_time_mode) {
        LevelState& fst = mg.levels[0];
        const Grid& fg = mg.grids[0];
        if (!cold_start || !fst.has_bdf_history || use_sfd) {
            fst.W_n.copy_from(fst.W);
            fst.W_nm1.copy_from(fst.W);
            fst.has_bdf_history = false;
            fst.bdf_step_offset = 0;
            fst.bdf_t_star = 0.0;
        }

        std::ofstream phist(out_dir / "phys_history.csv");
        if (!phist) throw std::runtime_error("Cannot open phys_history.csv in " + out_dir_str);
        phist << "phys_step,t_star,cum_wu,bdf_order,inner_cycles,inner_log10_drop,res_dual_init,res_dual_end,CL,CD,CDp,CDv,CM";
        for (size_t ip = 0; ip < cfg.probes_x.size(); ++ip) {
            phist << ",p_x" << std::fixed << std::setprecision(3) << cfg.probes_x[ip];
        }
        phist << "\n";
        phist << std::setprecision(12);

        const int step_offset = fst.bdf_step_offset;
        const double t_offset = fst.bdf_t_star;

        for (int s = 1; s <= cfg.physical_steps; ++s) {
            const int phys_step = step_offset + s;
            const double t_star = t_offset + static_cast<double>(s) * cfg.dual_time_dt;
            const bool use_bdf2 = (!use_sfd) && fst.has_bdf_history;
            const int bdf_order = use_bdf2 ? 2 : 1;
            fst.bdf_coeff = use_bdf2 ? 1.5 : 1.0;

            #pragma omp parallel for schedule(static)
            for (int j = 0; j < fg.nj; ++j) {
                for (int i = 0; i < fg.ni; ++i) {
                    for (int k = 0; k < 4; ++k) {
                        fst.S_bdf(k, i, j) = use_bdf2
                            ? (-2.0 * fst.W_n(k, i, j) + 0.5 * fst.W_nm1(k, i, j))
                            : (-fst.W_n(k, i, j));
                        fst.W(k, i, j) = fst.W_n(k, i, j);
                    }
                }
            }

            double inner_res0 = -1.0;
            double inner_res_end = 0.0;
            std::array<double, 4> last_res = {0.0, 0.0, 0.0, 0.0};
            int n_inner = 0;

            for (int ic = 1; ic <= cfg.inner_cycles; ++ic) {
                double cl_v = 0.0;
                if (cfg.farfield_vortex) {
                    auto f_pre = compute_forces(fg, cfg, fst);
                    cl_v = f_pre.CL;
                }
                last_res = mg.cycle(0, cl_v, true);
                const double r_mon = (last_res[0] > 1e-14 || inner_res0 > 0.0)
                    ? last_res[0]
                    : std::max({last_res[0], last_res[1], last_res[2], last_res[3]});
                if (ic == 1) inner_res0 = r_mon;
                inner_res_end = r_mon;
                n_inner = ic;

                if (cfg.inner_res_tol > 0.0 && ic >= 3 && inner_res0 > 1e-14) {
                    if (inner_res_end / inner_res0 <= cfg.inner_res_tol) {
                        break;
                    }
                }
            }

            double sfd_diff_rms = 0.0;
            double step_rate_rms = 0.0;
            if (use_sfd) {
                // Physical-time Encapsulated SFD over dt* = cfg.dual_time_dt:
                // Stabilizes true physical Hopf modes (sigma +/- i*omega) directly in physical convective time!
                const double inv_delta = 1.0 / cfg.sfd_delta;
                const double alpha_f = cfg.sfd_chi + inv_delta;
                const double one_minus_e = -std::expm1(-alpha_f * cfg.dual_time_dt);
                const double c_w = (cfg.sfd_chi / alpha_f) * one_minus_e;
                const double c_b = (inv_delta / alpha_f) * one_minus_e;

                double sum_d2 = 0.0, sum_r2 = 0.0, tot_vol = 0.0;
                #pragma omp parallel for schedule(static) reduction(+:sum_d2,sum_r2,tot_vol)
                for (int j = 0; j < fg.nj; ++j) {
                    for (int i = 0; i < fg.ni; ++i) {
                        const double vol = fg.vol(i, j);
                        tot_vol += 4.0 * vol;
                        for (int k = 0; k < 4; ++k) {
                            const double wt = fst.W(k, i, j);
                            const double wn_old = fst.W_n(k, i, j);
                            const double wb = W_bar(k, i, j);
                            const double diff = wt - wb;
                            fst.W(k, i, j) = wt - c_w * diff;
                            W_bar(k, i, j) = wb + c_b * diff;
                            const double d_new = fst.W(k, i, j) - W_bar(k, i, j);
                            const double r_step = (wt - wn_old) / cfg.dual_time_dt;
                            sum_d2 += vol * d_new * d_new;
                            sum_r2 += vol * r_step * r_step;
                        }
                    }
                }
                sfd_diff_rms = std::sqrt(sum_d2 / std::max(tot_vol, 1e-30));
                step_rate_rms = std::sqrt(sum_r2 / std::max(tot_vol, 1e-30));
                update_thermodynamics_interior(fg, cfg, fst);
                double cl_v = cfg.farfield_vortex ? compute_forces(fg, cfg, fst).CL : 0.0;
                apply_boundary_conditions(fg, cfg, fst, cl_v);
            }

            const double inner_drop = (inner_res0 > 1e-30)
                ? std::log10(std::max(inner_res_end, 1e-30) / inner_res0)
                : 0.0;
            final_log_drop = inner_drop;

            // Advance BDF physical states
            fst.W_nm1.copy_from(fst.W_n);
            fst.W_n.copy_from(fst.W);
            fst.has_bdf_history = !use_sfd;
            fst.bdf_step_offset = phys_step;
            fst.bdf_t_star = t_star;

            if (cfg.viscous) {
                compute_viscous_flux(fg, cfg, fst);
            }
            last_forces = compute_forces(fg, cfg, fst);
            auto probes = sample_upper_probes(fg, cfg, fst);

            phist << phys_step << "," << t_star << "," << mg.total_wu << ","
                  << bdf_order << "," << n_inner << "," << inner_drop << ","
                  << inner_res0 << "," << inner_res_end << ","
                  << last_forces.CL << "," << last_forces.CD << ","
                  << last_forces.CDp << "," << last_forces.CDv << "," << last_forces.CM;
            for (double pv : probes) phist << "," << pv;
            phist << "\n";

            if (s % cfg.history_every == 0 || s == 1 || s == cfg.physical_steps) {
                hist << phys_step << "," << mg.total_wu << "," << mg.total_wu_stage << ","
                     << inner_drop << "," << last_res[0] << "," << last_res[1] << ","
                     << last_res[2] << "," << last_res[3] << ","
                     << last_forces.CL << "," << last_forces.CD << ","
                     << last_forces.CDp << "," << last_forces.CDv << "," << last_forces.CM;
                for (double pv : probes) hist << "," << pv;
                hist << "\n";
            }

            if (cfg.snapshot_every > 0 && (phys_step % cfg.snapshot_every == 0)) {
                std::ostringstream sname;
                sname << "surface_step" << std::setw(5) << std::setfill('0') << phys_step << ".csv";
                write_surface_csv((out_dir / sname.str()).string(), fg, cfg, fst);
            }

            if (cfg.print_every > 0 && (s % cfg.print_every == 0 || s == 1 || s == cfg.physical_steps)) {
                std::cout << "step=" << std::setw(5) << phys_step
                          << " t*=" << std::fixed << std::setprecision(3) << std::setw(8) << t_star
                          << " ic=" << std::setw(2) << n_inner
                          << " dLogR=" << std::setprecision(3) << std::setw(7) << inner_drop
                          << " CL=" << std::setprecision(6) << std::setw(10) << last_forces.CL
                          << " CD=" << std::setprecision(6) << std::setw(9) << last_forces.CD;
                if (use_sfd) {
                    std::cout << " |W-Wb|=" << std::scientific << std::setprecision(2) << sfd_diff_rms
                              << " |dW/dt|=" << step_rate_rms << std::fixed;
                }
                if (!probes.empty()) {
                    std::cout << " p*(" << std::setprecision(3) << cfg.probes_x[0] << ")="
                              << std::setprecision(5) << probes[0];
                }
                std::cout << "\n";
            }

            if (use_sfd && cfg.res_tol > 0.0 && s >= 10
                && sfd_diff_rms <= cfg.res_tol && step_rate_rms <= cfg.res_tol) {
                std::cout << "Physical-SFD converged at step " << s
                          << " (|W-Wb|=" << std::scientific << sfd_diff_rms
                          << ", |dW/dt|=" << step_rate_rms << ")\n";
                break;
            }
        }

        for (int l = 0; l < mg.n_levels; ++l) {
            mg.levels[l].bdf_coeff = 0.0;
        }
    } else {

        for (int cyc = 1; cyc <= cfg.max_cycles; ++cyc) {
            double cl_v = 0.0;
            if (cfg.farfield_vortex) {
                auto f_pre = compute_forces(mg.grids[0], cfg, mg.levels[0]);
                cl_v = f_pre.CL;
            }

            const double wu_before = mg.total_wu;
            auto res = mg.cycle(0, cl_v, true);
            const double dtau_wu = std::max(mg.total_wu - wu_before, 1e-12);

            double sfd_diff_rms = 0.0;
            if (use_sfd) {
                // Exact 2x2 matrix-exponential Encapsulated SFD filter (Jordi, Cotter & Sherwin 2014):
                // Zero splitting error: fixed point satisfies W_bar* = W* and R(W*) = 0 for all dtau > 0.
                const Grid& fg = mg.grids[0];
                Field4& W = mg.levels[0].W;
                const double inv_delta = 1.0 / cfg.sfd_delta;
                const double alpha_f = cfg.sfd_chi + inv_delta;
                const double one_minus_e = -std::expm1(-alpha_f * dtau_wu);
                const double c_w = (cfg.sfd_chi / alpha_f) * one_minus_e;
                const double c_b = (inv_delta / alpha_f) * one_minus_e;

                double sum_d2 = 0.0;
                const long long n_dof = 4LL * fg.ni * fg.nj;
                #pragma omp parallel for schedule(static) reduction(+:sum_d2)
                for (int j = 0; j < fg.nj; ++j) {
                    for (int i = 0; i < fg.ni; ++i) {
                        for (int k = 0; k < 4; ++k) {
                            const double wt = W(k, i, j);
                            const double wb = W_bar(k, i, j);
                            const double diff = wt - wb;
                            W(k, i, j) = wt - c_w * diff;
                            W_bar(k, i, j) = wb + c_b * diff;
                            const double d_new = W(k, i, j) - W_bar(k, i, j);
                            sum_d2 += d_new * d_new;
                        }
                    }
                }
                sfd_diff_rms = std::sqrt(sum_d2 / std::max<long long>(n_dof, 1));
                update_thermodynamics_interior(fg, cfg, mg.levels[0]);
                if (cfg.farfield_vortex) {
                    cl_v = compute_forces(fg, cfg, mg.levels[0]).CL;
                }
                apply_boundary_conditions(fg, cfg, mg.levels[0], cl_v);
            }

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
                if (use_sfd) {
                    std::cout << " |W-Wb|=" << std::scientific << std::setprecision(2) << sfd_diff_rms
                              << std::fixed;
                }
                if (!probes.empty()) {
                    std::cout << " p*(" << std::setprecision(3) << cfg.probes_x[0] << ")="
                              << std::setprecision(5) << probes[0];
                }
                std::cout << "\n";
            }

            const bool sfd_converged = (!use_sfd) || (sfd_diff_rms <= std::max(10.0 * cfg.res_tol * denom, 1e-13));
            if (cfg.res_tol > 0.0 && cyc >= 3 && res0 > 0.0 && rel_res <= cfg.res_tol && sfd_converged) {
                std::cout << "Converged at cycle " << cyc << " (rel res=" << std::scientific << rel_res << ")\n";
                break;
            }
            if (cfg.max_wu > 0.0 && mg.total_wu >= cfg.max_wu) {
                break;
            }
        }
    }

    // Optional Newton-FGMRES (JFNK) equilibrium polishing of steady/unstable base flow R(W*) = 0
    if ((!dual_time_mode || use_sfd) && cfg.jfnk_iters > 0) {
        run_jfnk_polishing(mg, cfg, out_dir_str);
    }

    // Final post-processing outputs
    if (cfg.viscous) {
        compute_viscous_flux(mg.grids[0], cfg, mg.levels[0]);
    }
    last_forces = compute_forces(mg.grids[0], cfg, mg.levels[0]);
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

    // Optional post-equilibrium linear / discrete stability diagnostic modes
    if (cfg.mode == "eps_audit") {
        run_epsilon_invariance_audit(mg, cfg, out_dir_str);
    } else if (cfg.mode == "stability") {
        run_physical_stability_analysis(mg, cfg, out_dir_str);
    } else if (cfg.mode == "dm_multipliers") {
        run_discrete_multiplier_analysis(mg, cfg, out_dir_str);
    }
}

} // namespace

int main(int argc, char** argv) {
    try {
        Config cfg;
        parse_cli_args(argc, argv, cfg);

        if (cfg.mode == "canonical_test") {
            return run_canonical_hopf_verification(cfg.out_dir);
        }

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
