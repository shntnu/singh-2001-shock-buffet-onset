#include "config.hpp"

#include <algorithm>
#include <cctype>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>

namespace singh {

namespace {

std::string trim(const std::string& s) {
    size_t b = 0;
    while (b < s.size() && std::isspace(static_cast<unsigned char>(s[b]))) ++b;
    size_t e = s.size();
    while (e > b && std::isspace(static_cast<unsigned char>(s[e - 1]))) --e;
    return s.substr(b, e - b);
}

bool parse_bool(const std::string& val) {
    std::string v = val;
    std::transform(v.begin(), v.end(), v.begin(), [](unsigned char c) { return std::tolower(c); });
    if (v == "1" || v == "true" || v == "yes" || v == "on") return true;
    if (v == "0" || v == "false" || v == "no" || v == "off") return false;
    throw std::runtime_error("Invalid boolean value: " + val);
}

std::vector<int> parse_int_list(const std::string& val) {
    std::vector<int> out;
    std::stringstream ss(val);
    std::string tok;
    while (std::getline(ss, tok, ',')) {
        tok = trim(tok);
        if (!tok.empty()) out.push_back(std::stoi(tok));
    }
    return out;
}

std::vector<double> parse_double_list(const std::string& val) {
    std::vector<double> out;
    std::stringstream ss(val);
    std::string tok;
    while (std::getline(ss, tok, ',')) {
        tok = trim(tok);
        if (!tok.empty()) out.push_back(std::stod(tok));
    }
    return out;
}

void set_kv(Config& cfg, const std::string& key, const std::string& val) {
    if (key == "grid_file" || key == "grid") cfg.grid_file = val;
    else if (key == "out_dir") cfg.out_dir = val;
    else if (key == "restart_file" || key == "restart") cfg.restart_file = val;
    else if (key == "save_restart") cfg.save_restart = val;
    else if (key == "write_field") cfg.write_field = parse_bool(val);
    else if (key == "freestream_check") cfg.freestream_check = parse_bool(val);
    else if (key == "mach") cfg.mach = std::stod(val);
    else if (key == "alpha_deg" || key == "alpha") cfg.alpha_deg = std::stod(val);
    else if (key == "reynolds" || key == "re") cfg.reynolds = std::stod(val);
    else if (key == "gamma") cfg.gamma = std::stod(val);
    else if (key == "prandtl") cfg.prandtl = std::stod(val);
    else if (key == "prandtl_t") cfg.prandtl_t = std::stod(val);
    else if (key == "t_inf") cfg.t_inf = std::stod(val);
    else if (key == "viscous") cfg.viscous = parse_bool(val);
    else if (key == "turbulent") cfg.turbulent = parse_bool(val);
    else if (key == "inviscid_linear_pw") cfg.inviscid_linear_pw = parse_bool(val);
    else if (key == "farfield_vortex") cfg.farfield_vortex = parse_bool(val);
    else if (key == "k2") cfg.k2 = std::stod(val);
    else if (key == "k4") cfg.k4 = std::stod(val);
    else if (key == "sigma") cfg.sigma = std::stod(val);
    else if (key == "jst_wall") cfg.jst_wall = val;
    else if (key == "jst_4th") cfg.jst_4th = val;
    else if (key == "jst_sensor") cfg.jst_sensor = val;
    else if (key == "jst_energy") cfg.jst_energy = val;
    else if (key == "cfl") cfg.cfl = std::stod(val);
    else if (key == "cfl_star") cfg.cfl_star = std::stod(val);
    else if (key == "cv_visc") cfg.cv_visc = std::stod(val);
    else if (key == "irs_enabled" || key == "irs") cfg.irs_enabled = parse_bool(val);
    else if (key == "irs_coupled_wake") cfg.irs_coupled_wake = parse_bool(val);
    else if (key == "rk_beta") cfg.rk_beta = std::stod(val);
    else if (key == "rk_gamma") cfg.rk_gamma = std::stod(val);
    else if (key == "mg_levels") cfg.mg_levels = std::stoi(val);
    else if (key == "mg_cycle") cfg.mg_cycle = val;
    else if (key == "mg_fine_pre") cfg.mg_fine_pre = std::stoi(val);
    else if (key == "mg_coarse_pre") cfg.mg_coarse_pre = std::stoi(val);
    else if (key == "mg_coarsest_sweeps") cfg.mg_coarsest_sweeps = std::stoi(val);
    else if (key == "mg_post_sweeps") cfg.mg_post_sweeps = std::stoi(val);
    else if (key == "mg_custom_sweeps") cfg.mg_custom_sweeps = parse_int_list(val);
    else if (key == "coarse_dissipation") cfg.coarse_dissipation = val;
    else if (key == "coarse_eps0") cfg.coarse_eps0 = std::stod(val);
    else if (key == "mg_prolong_irs_eps") cfg.mg_prolong_irs_eps = std::stod(val);
    else if (key == "mg_coarse_cfl") cfg.mg_coarse_cfl = std::stod(val);
    else if (key == "mg_prolong_relax") cfg.mg_prolong_relax = std::stod(val);
    else if (key == "mg_max_rel_change") cfg.mg_max_rel_change = std::stod(val);
    else if (key == "mg_rel_guard_fine") cfg.mg_rel_guard_fine = parse_bool(val);
    else if (key == "mg_coarse_viscous") cfg.mg_coarse_viscous = parse_bool(val);
    else if (key == "fmg") cfg.fmg = parse_bool(val);
    else if (key == "fmg_cycles") cfg.fmg_cycles = std::stoi(val);
    else if (key == "bl_tau_mode") cfg.bl_tau_mode = val;
    else if (key == "bl_fmax_mode") cfg.bl_fmax_mode = val;
    else if (key == "bl_transition") cfg.bl_transition = val;
    else if (key == "bl_wake_y_mode") cfg.bl_wake_y_mode = val;
    else if (key == "bl_peak_interp") cfg.bl_peak_interp = parse_bool(val);
    else if (key == "bl_x_tr") cfg.bl_x_tr = std::stod(val);
    else if (key == "bl_kappa") cfg.bl_kappa = std::stod(val);
    else if (key == "bl_aplus") cfg.bl_aplus = std::stod(val);
    else if (key == "bl_K") cfg.bl_K = std::stod(val);
    else if (key == "bl_ccp") cfg.bl_ccp = std::stod(val);
    else if (key == "bl_ckleb") cfg.bl_ckleb = std::stod(val);
    else if (key == "bl_cwk") cfg.bl_cwk = std::stod(val);
    else if (key == "bl_cmutm") cfg.bl_cmutm = std::stod(val);
    else if (key == "bl_fds") cfg.bl_fds = std::stod(val);
    else if (key == "bl_y_cut") cfg.bl_y_cut = std::stod(val);
    else if (key == "bl_wake_relax") cfg.bl_wake_relax = std::stod(val);
    else if (key == "bl_update_every") cfg.bl_update_every = std::max(1, std::stoi(val));
    else if (key == "bl_relax") cfg.bl_relax = std::stod(val);
    else if (key == "bl_freeze_after_wu") cfg.bl_freeze_after_wu = std::stod(val);
    else if (key == "dual_time_dt") cfg.dual_time_dt = std::stod(val);
    else if (key == "physical_steps") cfg.physical_steps = std::max(0, std::stoi(val));
    else if (key == "inner_cycles") cfg.inner_cycles = std::max(1, std::stoi(val));
    else if (key == "inner_res_tol") cfg.inner_res_tol = std::stod(val);
    else if (key == "max_cycles") cfg.max_cycles = std::stoi(val);
    else if (key == "max_wu") cfg.max_wu = std::stod(val);
    else if (key == "res_tol") cfg.res_tol = std::stod(val);
    else if (key == "print_every") cfg.print_every = std::stoi(val);
    else if (key == "history_every") cfg.history_every = std::stoi(val);
    else if (key == "snapshot_every") cfg.snapshot_every = std::stoi(val);
    else if (key == "probes_x") cfg.probes_x = parse_double_list(val);
    else if (key == "alpha_sweep") cfg.alpha_sweep = parse_double_list(val);
    else if (key == "mode") cfg.mode = val;
    else if (key == "smooth_c1") cfg.smooth_c1 = parse_bool(val);
    else if (key == "smooth_bl_temp") cfg.smooth_bl_temp = std::stod(val);
    else if (key == "smooth_c1_width") cfg.smooth_c1_width = std::max(1.0e-3, std::stod(val));
    else if (key == "sfd_chi") cfg.sfd_chi = std::stod(val);
    else if (key == "sfd_delta") cfg.sfd_delta = std::stod(val);
    else if (key == "jfnk_iters") cfg.jfnk_iters = std::max(0, std::stoi(val));
    else if (key == "jfnk_tol") cfg.jfnk_tol = std::stod(val);
    else if (key == "lin_bl_mode") cfg.lin_bl_mode = val;
    else if (key == "fd_eps") cfg.fd_eps = std::stod(val);
    else if (key == "krylov_dim") cfg.krylov_dim = std::max(4, std::stoi(val));
    else if (key == "resolvent_dt") cfg.resolvent_dt = std::stod(val);
    else if (key == "resolvent_steps") cfg.resolvent_steps = std::max(1, std::stoi(val));
    else if (key == "fgmres_iters") cfg.fgmres_iters = std::max(1, std::stoi(val));
    else if (key == "fgmres_tol") cfg.fgmres_tol = std::stod(val);
    else if (key == "prec_cycles") cfg.prec_cycles = std::max(1, std::stoi(val));
    else if (key == "prop_mode") cfg.prop_mode = val;
    else if (key == "shift_sigma") cfg.shift_sigma = std::stod(val);
    else if (key == "shift_omega") cfg.shift_omega = std::stod(val);
    else if (key == "polish_iters") cfg.polish_iters = std::max(0, std::stoi(val));
    else {
        throw std::runtime_error("Unknown config key: " + key);
    }
}

} // namespace

void load_config_file(const std::string& path, Config& cfg) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Failed to open config file: " + path);
    std::string line;
    int lineno = 0;
    while (std::getline(in, line)) {
        ++lineno;
        auto hash = line.find('#');
        if (hash != std::string::npos) line = line.substr(0, hash);
        line = trim(line);
        if (line.empty()) continue;
        auto eq = line.find('=');
        if (eq == std::string::npos) {
            throw std::runtime_error("Malformed config line " + std::to_string(lineno) + ": " + line);
        }
        std::string key = trim(line.substr(0, eq));
        std::string val = trim(line.substr(eq + 1));
        set_kv(cfg, key, val);
    }
}

void parse_cli_args(int argc, char** argv, Config& cfg) {
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--help" || arg == "-h") {
            std::cout
                << "Usage: singh_ns [--config <file.cfg>] [--key value ...]\n"
                << "Core options:\n"
                << "  --config <path>          Load key=value config file (CLI flags override file)\n"
                << "  --grid <path>            Binary C-grid or Plot3D ASCII grid path\n"
                << "  --out_dir <path>         Output directory for history.csv, surface.csv, restart.sav\n"
                << "  --restart <path>         Warm-start from binary restart.sav\n"
                << "  --mach <float>           Freestream Mach number (default 0.725)\n"
                << "  --alpha <deg>            Angle of attack in degrees (or --alpha_sweep a1,a2,...)\n"
                << "  --reynolds <float>       Chord Reynolds number (default 1.0e7)\n"
                << "  --max_cycles <int>       Cycles per angle (or --max_wu <float>, --res_tol <float>)\n"
                << "  --cfl <float>            Fine-grid CFL (default 5.0; --cfl_star 2.5)\n"
                << "  --mg_levels <1..4>       FAS multigrid levels (--mg_cycle V|W, --fmg true|false)\n"
                << "  --bl_cwk <float>         Baldwin-Lomax C_wk (0.25 physical buffet; 1.0 DLR/NAL steady)\n"
                << "  --bl_ckleb <float>       Baldwin-Lomax C_kleb (default 0.30; archival 0.52)\n"
                << "  --dual_time_dt <float>   BDF2 physical dual-time step dt* (with --physical_steps <N>)\n"
                << "See src/config.hpp and experiments/*/configs/*.cfg for all runtime keys.\n";
            std::exit(0);
        }
    }
    // First pass: load --config if present so CLI flags override file values
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--config" && i + 1 < argc) {
            load_config_file(argv[++i], cfg);
        }
    }
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--config") {
            ++i;
            continue;
        }
        if (arg.rfind("--", 0) != 0) {
            throw std::runtime_error("Unexpected positional argument: " + arg);
        }
        std::string key = arg.substr(2);
        std::string val;
        auto eq = key.find('=');
        if (eq != std::string::npos) {
            val = key.substr(eq + 1);
            key = key.substr(0, eq);
        } else if (key == "freestream_check" || key == "write_field") {
            if (i + 1 < argc && std::string(argv[i + 1]).rfind("--", 0) != 0) {
                val = argv[++i];
            } else {
                val = "true";
            }
        } else {
            if (i + 1 >= argc) throw std::runtime_error("Missing value for --" + key);
            val = argv[++i];
        }
        set_kv(cfg, key, val);
    }
}

void print_config_summary(const Config& cfg) {
    std::cout << "=== Singh (2001) 2D Compressible RANS Solver ===\n"
              << "  Grid:       " << cfg.grid_file << "\n"
              << "  Out dir:    " << cfg.out_dir << "\n"
              << "  Flow:       M=" << cfg.mach << ", alpha=" << cfg.alpha_deg
              << " deg, Re=" << cfg.reynolds
              << " (viscous=" << (cfg.viscous ? "on" : "off")
              << ", turb=" << (cfg.turbulent ? "BL" : "laminar") << ")\n"
              << "  Farfield:   vortex=" << (cfg.farfield_vortex ? "on" : "off") << "\n"
              << "  JST:        k2=" << cfg.k2 << ", k4=" << cfg.k4
              << ", sigma=" << cfg.sigma << ", wall=" << cfg.jst_wall
              << ", 4th=" << cfg.jst_4th << ", sensor=" << cfg.jst_sensor
              << ", energy=" << cfg.jst_energy << "\n"
              << "  Time/IRS:   CFL=" << cfg.cfl << " (CFL*=" << cfg.cfl_star
              << "), IRS=" << (cfg.irs_enabled ? "on" : "off")
              << ", MG=" << cfg.mg_levels << "L-" << cfg.mg_cycle
              << " (FMG=" << (cfg.fmg ? "on" : "off") << ")\n"
              << "  BL model:   tau=" << cfg.bl_tau_mode << ", fmax=" << cfg.bl_fmax_mode
              << ", tr=" << cfg.bl_transition << ", Cwk=" << cfg.bl_cwk
              << ", Ckleb=" << cfg.bl_ckleb << ", wake_y=" << cfg.bl_wake_y_mode
              << ", peak_interp=" << (cfg.bl_peak_interp ? "on" : "off") << "\n";
    if (cfg.dual_time_dt > 0.0 && cfg.physical_steps > 0) {
        std::cout << "  Dual-time:  BDF2 dt*=" << cfg.dual_time_dt
                  << ", physical_steps=" << cfg.physical_steps
                  << ", inner_cycles=" << cfg.inner_cycles
                  << ", inner_res_tol=" << cfg.inner_res_tol << "\n";
    }
}

} // namespace singh
