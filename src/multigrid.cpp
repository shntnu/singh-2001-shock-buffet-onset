#include "multigrid.hpp"

#include "boundary.hpp"
#include "dissipation.hpp"
#include "flux.hpp"
#include "io.hpp"
#include "smoother.hpp"
#include "turbulence.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>

namespace singh {

namespace {

// Cell-centered 2D bilinear interpolation from coarse field (ci, cj) to fine field (fi, fj).
// Handles wall/outflow/farfield clamping and exact wake-cut wrapping on C-grids.
void bilinear_prolongate_field(const Grid& cg, const Field4& src_c,
                               const Grid&, Field4& dst_f) {
    const int cni = cg.ni;
    const int cnj = cg.nj;
    const bool is_cgrid = (cg.type == GridType::CGrid);

    auto fetch_coarse = [&](int k, int I, int J) -> double {
        // Clamp I to [0, cni-1]
        if (I < 0) I = 0;
        if (I >= cni) I = cni - 1;
        // Clamp J top
        if (J >= cnj) J = cnj - 1;
        // Bottom J < 0: wrap across C-grid wake cut if wake cell, else clamp to 0
        if (J < 0) {
            if (is_cgrid && cg.is_wake_cell(I)) {
                return src_c(k, cg.wake_pair(I), 0);
            }
            J = 0;
        }
        return src_c(k, I, J);
    };

    #pragma omp parallel for schedule(static)
    for (int J = 0; J < cnj; ++J) {
        for (int I = 0; I < cni; ++I) {
            for (int q = 0; q < 2; ++q) {
                const int sj = (q == 0) ? -1 : +1;
                const int fj = 2 * J + q;
                for (int p = 0; p < 2; ++p) {
                    const int si = (p == 0) ? -1 : +1;
                    const int fi = 2 * I + p;

                    const int I_nb = I + si;
                    const int J_nb = J + sj;

                    // Corner cell (I+si, J+sj): if J_nb < 0 on wake, wrap only if I_nb is also wake
                    auto fetch_corner = [&](int k) -> double {
                        int Ic = std::clamp(I_nb, 0, cni - 1);
                        int Jc = J_nb;
                        if (Jc >= cnj) Jc = cnj - 1;
                        if (Jc < 0) {
                            if (is_cgrid && cg.is_wake_cell(I) && cg.is_wake_cell(Ic)) {
                                return src_c(k, cg.wake_pair(Ic), 0);
                            }
                            Jc = 0;
                        }
                        return src_c(k, Ic, Jc);
                    };

                    for (int k = 0; k < 4; ++k) {
                        const double v00 = src_c(k, I, J);
                        const double v10 = fetch_coarse(k, I_nb, J);
                        const double v01 = fetch_coarse(k, I, J_nb);
                        const double v11 = fetch_corner(k);
                        dst_f(k, fi, fj) = (9.0 * v00 + 3.0 * v10 + 3.0 * v01 + v11) * 0.0625;
                    }
                }
            }
        }
    }
}

} // namespace

MultigridSolver::MultigridSolver(const Grid& fine_grid, const Config& cfg_)
    : cfg(cfg_) {
    n_levels = std::max(1, cfg.mg_levels);
    grids = build_grid_hierarchy(fine_grid, n_levels);
    levels.resize(static_cast<size_t>(n_levels));
    for (int l = 0; l < n_levels; ++l) {
        levels[l].allocate(grids[l].ni, grids[l].nj);
    }
}

void MultigridSolver::init_all_freestream() {
    for (int l = 0; l < n_levels; ++l) {
        init_freestream(grids[l], cfg, levels[l]);
        levels[l].P_mg.fill(0.0);
        levels[l].has_mut = false;
        levels[l].bl_eval_cycles = 0;
    }
}

double MultigridSolver::run_fmg_startup() {
    if (!cfg.fmg || n_levels <= 1) return 0.0;

    double fmg_wu = 0.0;
    // Start at coarsest level n_levels - 1, march up to level 1, then prolongate to level 0
    init_freestream(grids[n_levels - 1], cfg, levels[n_levels - 1]);
    levels[n_levels - 1].P_mg.fill(0.0);
    levels[n_levels - 1].has_mut = false;
    levels[n_levels - 1].bl_eval_cycles = 0;

    for (int active = n_levels - 1; active >= 1; --active) {
        double wu_before = total_wu;
        for (int cyc = 0; cyc < cfg.fmg_cycles; ++cyc) {
            double cl_v = 0.0;
            if (cfg.farfield_vortex) {
                auto f = compute_forces(grids[active], cfg, levels[active]);
                cl_v = f.CL;
            }
            cycle(active, cl_v, true);
        }
        fmg_wu += (total_wu - wu_before);

        // Prolongate converged state from active -> active - 1
        double cl_v = 0.0;
        if (cfg.farfield_vortex) {
            auto f = compute_forces(grids[active], cfg, levels[active]);
            cl_v = f.CL;
        }
        prolongate_state_fmg(active, active - 1, cl_v);
        levels[active - 1].has_mut = false;
        levels[active - 1].bl_eval_cycles = 0;
    }

    // Reset main fine-grid counters so fine-grid history starts cleanly at cycle=0, wu=0
    total_wu = 0.0;
    total_wu_stage = 0.0;
    total_cycles = 0;
    return fmg_wu;
}

std::array<double, 4> MultigridSolver::cycle(int finest_active, double cl_vortex, bool track_wu) {
    // Update Baldwin-Lomax eddy viscosity on the finest active level at the start of the cycle
    // (supporting WP3.2 multi-cycle lag K, under-relaxation omega with first-cycle unrelaxed seeding, and WU freeze)
    update_thermodynamics_interior(grids[finest_active], cfg, levels[finest_active]);
    apply_boundary_conditions(grids[finest_active], cfg, levels[finest_active], cl_vortex);
    if (cfg.viscous && cfg.turbulent) {
        LevelState& fst = levels[finest_active];
        const Grid& fg = grids[finest_active];
        const int k_every = std::max(1, cfg.bl_update_every);
        const bool frozen = (finest_active == 0 && fst.has_mut
                             && cfg.bl_freeze_after_wu > 0.0
                             && total_wu >= cfg.bl_freeze_after_wu);
        const bool do_update = !fst.has_mut || (!frozen && (fst.bl_eval_cycles % k_every == 0));
        if (do_update) {
            const bool do_relax = fst.has_mut && (cfg.bl_relax > 0.0 && cfg.bl_relax < 1.0);
            if (do_relax) {
                fst.mu_t_prev = fst.mu_t;
            }
            // Ensure pressure switch nu_xi is fresh for Degani-Schiff shock-foot guard
            compute_pressure_switches(fg, cfg, fst);
            compute_baldwin_lomax(fg, cfg, fst);
            if (do_relax) {
                const double omega = cfg.bl_relax;
                const double om1 = 1.0 - omega;
                #pragma omp parallel for schedule(static)
                for (int j = 0; j < fg.nj; ++j) {
                    for (int i = 0; i < fg.ni; ++i) {
                        fst.mu_t(i, j) = om1 * fst.mu_t_prev(i, j) + omega * fst.mu_t(i, j);
                    }
                }
                sync_ghost_mu_t(fg, fst);
            }
            fst.has_mut = true;
        }
        ++fst.bl_eval_cycles;
    }

    levels[finest_active].P_mg.fill(0.0);
    std::array<double, 4> res_l2 = {0.0, 0.0, 0.0, 0.0};
    recursive_cycle(finest_active, finest_active, cl_vortex, track_wu, &res_l2);
    if (track_wu && finest_active == 0) {
        ++total_cycles;
    }
    return res_l2;
}

void MultigridSolver::recursive_cycle(int l, int finest_active, double cl_vortex,
                                      bool track_wu, std::array<double, 4>* out_res) {
    const double level_weight = std::pow(0.25, static_cast<double>(l));
    const bool is_coarse = (l > finest_active);
    const bool is_w = (cfg.mg_cycle == "W" || cfg.mg_cycle == "w");
    const bool is_custom = (cfg.mg_cycle == "custom" && !cfg.mg_custom_sweeps.empty());

    auto get_pre_sweeps = [&](int lvl) -> int {
        if (is_custom) {
            int idx = lvl - finest_active;
            if (idx >= 0 && idx < static_cast<int>(cfg.mg_custom_sweeps.size())) {
                return cfg.mg_custom_sweeps[idx];
            }
        }
        if (lvl == finest_active) return cfg.mg_fine_pre;
        if (lvl == n_levels - 1) return cfg.mg_coarsest_sweeps;
        return cfg.mg_coarse_pre;
    };

    auto do_sweeps = [&](int n_sw, bool record_first_res) {
        for (int s = 0; s < n_sw; ++s) {
            std::array<double, 4>* ptr = (record_first_res && s == 0) ? out_res : nullptr;
            rk5_step(grids[l], cfg, levels[l], cl_vortex, is_coarse, ptr);
            if (track_wu) {
                total_wu += level_weight;
                total_wu_stage += 5.0 * level_weight;
            }
        }
    };

    // Coarsest level base case
    if (l == n_levels - 1) {
        do_sweeps(get_pre_sweeps(l), l == finest_active);
        return;
    }

    // Leg 1: pre-smooth, restrict, recurse, prolongate
    do_sweeps(get_pre_sweeps(l), l == finest_active);
    restrict_level(l, l + 1, finest_active, cl_vortex);
    recursive_cycle(l + 1, finest_active, cl_vortex, track_wu, nullptr);
    prolongate_correction(l + 1, l, cl_vortex);

    // Leg 2 of Jameson-Martinelli W-cycle on intermediate coarse levels (finest_active < l < n_levels-1)
    if (is_w && l > finest_active) {
        do_sweeps(get_pre_sweeps(l), false);
        restrict_level(l, l + 1, finest_active, cl_vortex);
        recursive_cycle(l + 1, finest_active, cl_vortex, track_wu, nullptr);
        prolongate_correction(l + 1, l, cl_vortex);
    }

    // Optional post-smoothing
    if (cfg.mg_post_sweeps > 0) {
        do_sweeps(cfg.mg_post_sweeps, false);
    }
}

void MultigridSolver::restrict_level(int fine_l, int coarse_l, int finest_active, double cl_vortex) {
    const Grid& fg = grids[fine_l];
    LevelState& fst = levels[fine_l];
    const Grid& cg = grids[coarse_l];
    LevelState& cst = levels[coarse_l];

    const bool fine_is_coarse = (fine_l > finest_active);
    const bool fine_use_2nd = (fine_is_coarse && cfg.coarse_dissipation == "fixed_2nd");
    const bool coarse_use_2nd = (cfg.coarse_dissipation == "fixed_2nd");
    const bool fine_active_viscous = cfg.viscous && (!fine_is_coarse || cfg.mg_coarse_viscous);
    const bool coarse_active_viscous = cfg.viscous && cfg.mg_coarse_viscous;
    const bool dual_active = (cfg.dual_time_dt > 0.0 && fst.bdf_coeff > 0.0);
    const double inv_dt_phys = dual_active ? (1.0 / cfg.dual_time_dt) : 0.0;
    cst.bdf_coeff = dual_active ? fst.bdf_coeff : 0.0;

    // 1. Evaluate exact fine-grid total residual R_tot = Qc + Qv - D (+ P_mg) (+ Omega/dt* * (c_bdf*W + S_bdf))
    update_thermodynamics_interior(fg, cfg, fst);
    apply_boundary_conditions(fg, cfg, fst, cl_vortex);
    compute_convective_flux(fg, cfg, fst);
    if (fine_active_viscous) {
        compute_viscous_flux(fg, cfg, fst);
    } else {
        fst.Qv.fill(0.0);
    }
    compute_spectral_radii(fg, cfg, fst);
    compute_dissipation(fg, cfg, fst, fst.D, fine_use_2nd);

    #pragma omp parallel for schedule(static)
    for (int j = 0; j < fg.nj; ++j) {
        for (int i = 0; i < fg.ni; ++i) {
            const double vol_rate = fg.vol(i, j) * inv_dt_phys;
            for (int k = 0; k < 4; ++k) {
                double r = fst.Qc(k, i, j) + fst.Qv(k, i, j) - fst.D(k, i, j);
                if (fine_is_coarse) r += fst.P_mg(k, i, j);
                if (dual_active) r += vol_rate * (fst.bdf_coeff * fst.W(k, i, j) + fst.S_bdf(k, i, j));
                fst.R_tot(k, i, j) = r;
            }
        }
    }

    // 2. Volume-weighted state & S_bdf restriction, flux-integral residual summation, simple 4-cell mu_t avg
    #pragma omp parallel for schedule(static)
    for (int J = 0; J < cg.nj; ++J) {
        for (int I = 0; I < cg.ni; ++I) {
            const int fi0 = 2 * I, fj0 = 2 * J;
            const double v00 = fg.vol(fi0,     fj0);
            const double v10 = fg.vol(fi0 + 1, fj0);
            const double v01 = fg.vol(fi0,     fj0 + 1);
            const double v11 = fg.vol(fi0 + 1, fj0 + 1);
            const double inv_vc = 1.0 / (v00 + v10 + v01 + v11);

            for (int k = 0; k < 4; ++k) {
                const double w_avg = (v00 * fst.W(k, fi0, fj0) + v10 * fst.W(k, fi0 + 1, fj0)
                                    + v01 * fst.W(k, fi0, fj0 + 1) + v11 * fst.W(k, fi0 + 1, fj0 + 1)) * inv_vc;
                cst.W(k, I, J) = w_avg;
                cst.W_saved(k, I, J) = w_avg;

                cst.R_tot(k, I, J) = fst.R_tot(k, fi0, fj0) + fst.R_tot(k, fi0 + 1, fj0)
                                   + fst.R_tot(k, fi0, fj0 + 1) + fst.R_tot(k, fi0 + 1, fj0 + 1);
                if (dual_active) {
                    cst.S_bdf(k, I, J) = (v00 * fst.S_bdf(k, fi0, fj0) + v10 * fst.S_bdf(k, fi0 + 1, fj0)
                                        + v01 * fst.S_bdf(k, fi0, fj0 + 1) + v11 * fst.S_bdf(k, fi0 + 1, fj0 + 1)) * inv_vc;
                }
            }

            cst.mu_t(I, J) = 0.25 * (fst.mu_t(fi0, fj0) + fst.mu_t(fi0 + 1, fj0)
                                   + fst.mu_t(fi0, fj0 + 1) + fst.mu_t(fi0 + 1, fj0 + 1));
        }
    }
    sync_ghost_mu_t(cg, cst);

    // 3. Evaluate coarse residual R*_{2h}(W_{2h}^{(0)}) and form FAS forcing P_{2h} = R_restr - R*_{2h}(W_{2h}^{(0)})
    update_thermodynamics_interior(cg, cfg, cst);
    apply_boundary_conditions(cg, cfg, cst, cl_vortex);
    compute_convective_flux(cg, cfg, cst);
    if (coarse_active_viscous) {
        compute_viscous_flux(cg, cfg, cst);
    } else {
        cst.Qv.fill(0.0);
    }
    compute_spectral_radii(cg, cfg, cst);
    compute_dissipation(cg, cfg, cst, cst.D, coarse_use_2nd);

    #pragma omp parallel for schedule(static)
    for (int J = 0; J < cg.nj; ++J) {
        for (int I = 0; I < cg.ni; ++I) {
            const double vol_rate_c = cg.vol(I, J) * inv_dt_phys;
            for (int k = 0; k < 4; ++k) {
                double r_coarse0 = cst.Qc(k, I, J) + cst.Qv(k, I, J) - cst.D(k, I, J);
                if (dual_active) {
                    r_coarse0 += vol_rate_c * (cst.bdf_coeff * cst.W(k, I, J) + cst.S_bdf(k, I, J));
                }
                cst.P_mg(k, I, J) = cst.R_tot(k, I, J) - r_coarse0;
            }
        }
    }
}

void MultigridSolver::prolongate_correction(int coarse_l, int fine_l, double cl_vortex) {
    const Grid& cg = grids[coarse_l];
    LevelState& cst = levels[coarse_l];
    const Grid& fg = grids[fine_l];
    LevelState& fst = levels[fine_l];
    const double gm1 = cfg.gamma - 1.0;

    // 1. Coarse correction dW_{2h} = W_{2h}^{new} - W_{2h}^{(0)}
    #pragma omp parallel for schedule(static)
    for (int J = 0; J < cg.nj; ++J) {
        for (int I = 0; I < cg.ni; ++I) {
            for (int k = 0; k < 4; ++k) {
                cst.dW(k, I, J) = cst.W(k, I, J) - cst.W_saved(k, I, J);
            }
        }
    }

    // 2. Bilinear prolongation to fine grid
    bilinear_prolongate_field(cg, cst.dW, fg, fst.dW);

    // 3. Smooth prolongated correction with constant-coeff IRS (eps = 0.2, Swanson & Radespiel 1991)
    if (cfg.mg_prolong_irs_eps > 0.0) {
        apply_irs(fg, cfg, fst, fst.dW, cfg.mg_prolong_irs_eps);
    }

    // 4. Add smoothed correction to fine state with positivity guard
    const bool check_rel = (cfg.mg_max_rel_change > 0.0);
    const double max_rel = cfg.mg_max_rel_change;
    const int max_it = check_rel ? 12 : 8;
    int n_bad = 0;
    long long n_pclips = 0;
    #pragma omp parallel for schedule(static) reduction(+:n_bad,n_pclips)
    for (int j = 0; j < fg.nj; ++j) {
        for (int i = 0; i < fg.ni; ++i) {
            const double r0 = fst.W(0, i, j);
            const double ru0 = fst.W(1, i, j);
            const double rv0 = fst.W(2, i, j);
            const double rE0 = fst.W(3, i, j);
            const double u2_0 = (r0 > 1e-12) ? ((ru0 * ru0 + rv0 * rv0) / (r0 * r0)) : 0.0;
            const double u2_cap = std::max(16.0, 1.05 * u2_0);
            const double p0 = check_rel ? std::max(gm1 * (rE0 - 0.5 * (ru0 * ru0 + rv0 * rv0) / r0), 1e-6) : 1.0;
            const double r_min = check_rel ? std::max(1e-6, (1.0 - max_rel) * r0) : 1e-6;
            const double p_min = check_rel ? std::max(1e-6, (1.0 - max_rel) * p0) : 1e-6;
            const double r_max = check_rel ? ((1.0 + 2.0 * max_rel) * r0) : 1e300;
            const double p_max = check_rel ? ((1.0 + 2.0 * max_rel) * p0) : 1e300;

            double relax = cfg.mg_prolong_relax;
            bool ok = false;
            double r_new = r0, p_new = p0;
            for (int it = 0; it < max_it; ++it) {
                r_new  = r0  + relax * fst.dW(0, i, j);
                double ru_new = ru0 + relax * fst.dW(1, i, j);
                double rv_new = rv0 + relax * fst.dW(2, i, j);
                double rE_new = rE0 + relax * fst.dW(3, i, j);
                p_new = (r_new > 1e-6)
                      ? gm1 * (rE_new - 0.5 * (ru_new * ru_new + rv_new * rv_new) / r_new)
                      : -1.0;
                double u2_new = (r_new > 1e-6) ? ((ru_new * ru_new + rv_new * rv_new) / (r_new * r_new)) : 1e300;
                if (std::isfinite(p_new) && r_new > r_min && p_new > p_min
                    && r_new <= r_max && p_new <= p_max && (!check_rel || u2_new <= u2_cap)) {
                    fst.W(0, i, j) = r_new;
                    fst.W(1, i, j) = ru_new;
                    fst.W(2, i, j) = rv_new;
                    fst.W(3, i, j) = rE_new;
                    if (check_rel && it > 0) ++n_pclips;
                    ok = true;
                    break;
                }
                relax *= 0.5;
            }
            if (!ok) {
                if (check_rel) ++n_pclips;
                if (!std::isfinite(p_new) || r_new <= 1e-6 || p_new <= 1e-6) {
                    ++n_bad;
                }
            }
        }
    }
    fst.prolong_clips += n_pclips;
    if (n_bad > fg.ni * fg.nj / 10) {
        throw std::runtime_error("Solver diverged during prolongation: excessive non-positive cells (" + std::to_string(n_bad) + ")");
    }

    update_thermodynamics_interior(fg, cfg, fst);
    apply_boundary_conditions(fg, cfg, fst, cl_vortex);
}

void MultigridSolver::prolongate_state_fmg(int coarse_l, int fine_l, double cl_vortex) {
    const Grid& cg = grids[coarse_l];
    LevelState& cst = levels[coarse_l];
    const Grid& fg = grids[fine_l];
    LevelState& fst = levels[fine_l];

    bilinear_prolongate_field(cg, cst.W, fg, fst.W);
    update_thermodynamics_interior(fg, cfg, fst);
    apply_boundary_conditions(fg, cfg, fst, cl_vortex);
}

} // namespace singh
