#include "io.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <stdexcept>

namespace singh {

ForceResult compute_forces(const Grid& g, const Config& cfg, const LevelState& st) {
    const double p_inf = cfg.p_inf();
    double Fpx = 0.0, Fpy = 0.0;
    double Fvx = 0.0, Fvy = 0.0;
    double M25 = 0.0;

    // Serial loop over wall cells for exact determinism and exact alpha=0 mirror cancellation
    for (int i = 0; i < g.ni; ++i) {
        if (!g.is_wall_cell(i)) continue;
        int fb = g.feta_idx(i, 0);
        double sx = g.seta_x[fb]; // points into fluid (+eta)
        double sy = g.seta_y[fb];
        double sm = g.seta_mag[fb];

        double pw = st.p(i, 0);
        if (!cfg.viscous && cfg.inviscid_linear_pw && g.nj > 1) {
            pw = std::max(1.5 * st.p(i, 0) - 0.5 * st.p(i, 1), 0.1 * st.p(i, 0));
        }

        // Force exerted BY fluid ON body:
        //   dF_p = -(pw - p_inf) * S_into_fluid
        //   dF_v = +tau_w * |S_into_fluid|
        double dFpx = -(pw - p_inf) * sx;
        double dFpy = -(pw - p_inf) * sy;
        double dFvx = cfg.viscous ? (st.tau_wx[i] * sm) : 0.0;
        double dFvy = cfg.viscous ? (st.tau_wy[i] * sm) : 0.0;

        Fpx += dFpx;
        Fpy += dFpy;
        Fvx += dFvx;
        Fvy += dFvy;

        double xf = 0.5 * (g.xn(i, 0) + g.xn(i + 1, 0));
        double yf = 0.5 * (g.yn(i, 0) + g.yn(i + 1, 0));
        // Nose-up pitching moment about quarter-chord (0.25, 0)
        M25 += yf * (dFpx + dFvx) - (xf - 0.25) * (dFpy + dFvy);
    }

    // Nondimensional dynamic pressure q_inf = 0.5 * rho_inf * U_inf^2 = 0.5 -> coeff = 2 * Force
    const double ca = std::cos(cfg.alpha_rad());
    const double sa = std::sin(cfg.alpha_rad());

    ForceResult res;
    res.Cx = 2.0 * (Fpx + Fvx);
    res.Cy = 2.0 * (Fpy + Fvy);
    res.CL = res.Cy * ca - res.Cx * sa;
    res.CDp = 2.0 * (Fpx * ca + Fpy * sa);
    res.CDv = 2.0 * (Fvx * ca + Fvy * sa);
    res.CD = res.CDp + res.CDv;
    res.CM = 2.0 * M25;
    return res;
}

std::vector<double> sample_upper_probes(const Grid& g, const Config& cfg, const LevelState& st) {
    std::vector<double> out(cfg.probes_x.size(), 0.0);
    if (cfg.probes_x.empty()) return out;

    // Upper surface cells: [i_le, i_te_up) on C-grid, or [n_wake, ni) on FlatPlate
    const int i_start = (g.type == GridType::CGrid) ? g.i_le : g.n_wake;
    const int i_end = (g.type == GridType::CGrid) ? g.i_te_up : g.ni;
    if (i_end <= i_start) return out;

    std::vector<double> xs;
    std::vector<double> ps;
    xs.reserve(i_end - i_start);
    ps.reserve(i_end - i_start);
    for (int i = i_start; i < i_end; ++i) {
        double xf = 0.5 * (g.xn(i, 0) + g.xn(i + 1, 0));
        double pw = st.p(i, 0);
        if (!cfg.viscous && cfg.inviscid_linear_pw && g.nj > 1) {
            pw = std::max(1.5 * st.p(i, 0) - 0.5 * st.p(i, 1), 0.1 * st.p(i, 0));
        }
        xs.push_back(xf);
        ps.push_back(pw);
    }

    for (size_t ip = 0; ip < cfg.probes_x.size(); ++ip) {
        double xp = cfg.probes_x[ip];
        if (xp <= xs.front()) {
            out[ip] = ps.front();
        } else if (xp >= xs.back()) {
            out[ip] = ps.back();
        } else {
            auto it = std::lower_bound(xs.begin(), xs.end(), xp);
            size_t hi = static_cast<size_t>(it - xs.begin());
            size_t lo = hi - 1;
            double t = (xp - xs[lo]) / std::max(xs[hi] - xs[lo], 1e-30);
            out[ip] = (1.0 - t) * ps[lo] + t * ps[hi];
        }
    }
    return out;
}

void write_surface_csv(const std::string& path, const Grid& g, const Config& cfg, const LevelState& st) {
    std::ofstream out(path);
    if (!out) throw std::runtime_error("Cannot open surface output: " + path);
    out << std::setprecision(15);
    out << "i,side,x,y,p_star,Cp,Cf,y_plus,mu_t_max\n";

    const double p_inf = cfg.p_inf();
    for (int i = 0; i < g.ni; ++i) {
        if (!g.is_wall_cell(i)) continue;
        const char* side = (g.type == GridType::CGrid && i < g.i_le) ? "lower" : "upper";
        const double xf = 0.5 * (g.xn(i, 0) + g.xn(i + 1, 0));
        const double yf = 0.5 * (g.yn(i, 0) + g.yn(i + 1, 0));

        double pw = st.p(i, 0);
        if (!cfg.viscous && cfg.inviscid_linear_pw && g.nj > 1) {
            pw = std::max(1.5 * st.p(i, 0) - 0.5 * st.p(i, 1), 0.1 * st.p(i, 0));
        }
        const double cp = 2.0 * (pw - p_inf);

        // Aft-pointing surface unit tangent (LE -> TE on both upper and lower surfaces)
        double dx = g.xn(i + 1, 0) - g.xn(i, 0);
        double dy = g.yn(i + 1, 0) - g.yn(i, 0);
        double ds = std::max(std::hypot(dx, dy), 1e-30);
        double tx = dx / ds;
        double ty = dy / ds;
        if (g.type == GridType::CGrid && i < g.i_le) {
            tx = -tx;
            ty = -ty;
        }

        const double tau_t = cfg.viscous ? (st.tau_wx[i] * tx + st.tau_wy[i] * ty) : 0.0;
        const double cf = 2.0 * tau_t;

        double yplus = 0.0;
        if (cfg.viscous) {
            const double rho_w = st.W(0, i, 0);
            const double mu_w = st.mu_l(i, 0);
            const double tau_mag = std::hypot(st.tau_wx[i], st.tau_wy[i]);
            yplus = cfg.reynolds * std::sqrt(std::max(rho_w * tau_mag, 0.0)) * g.wall_dist(i, 0) / mu_w;
        }

        double mt_max = 0.0;
        for (int j = 0; j < g.nj; ++j) mt_max = std::max(mt_max, st.mu_t(i, j));

        out << i << "," << side << "," << xf << "," << yf << ","
            << pw << "," << cp << "," << cf << "," << yplus << "," << mt_max << "\n";
    }
}

void write_restart(const std::string& path, const Grid& g, const Config& cfg,
                   const LevelState& st, int cycle, double wu) {
    std::ofstream out(path, std::ios::binary);
    if (!out) throw std::runtime_error("Cannot write restart file: " + path);
    const char magic[8] = {'S','G','H','S','A','V','0','1'};
    out.write(magic, 8);
    int32_t hdr[3] = {g.ni, g.nj, cycle};
    out.write(reinterpret_cast<const char*>(hdr), sizeof(hdr));
    double meta[4] = {cfg.mach, cfg.alpha_deg, cfg.reynolds, wu};
    out.write(reinterpret_cast<const char*>(meta), sizeof(meta));

    std::vector<double> buf(static_cast<size_t>(g.ni) * static_cast<size_t>(g.nj));
    for (int k = 0; k < 4; ++k) {
        size_t pos = 0;
        for (int j = 0; j < g.nj; ++j) {
            for (int i = 0; i < g.ni; ++i) {
                buf[pos++] = st.W(k, i, j);
            }
        }
        out.write(reinterpret_cast<const char*>(buf.data()), static_cast<std::streamsize>(buf.size() * sizeof(double)));
    }
    if (st.has_bdf_history && st.W_nm1.ni == g.ni && st.W_nm1.nj == g.nj) {
        const char bdf_magic[8] = {'S','G','H','B','D','F','0','2'};
        out.write(bdf_magic, 8);
        int32_t step_off = static_cast<int32_t>(st.bdf_step_offset);
        out.write(reinterpret_cast<const char*>(&step_off), sizeof(step_off));
        double t_star = st.bdf_t_star;
        out.write(reinterpret_cast<const char*>(&t_star), sizeof(t_star));
        for (int k = 0; k < 4; ++k) {
            size_t pos = 0;
            for (int j = 0; j < g.nj; ++j) {
                for (int i = 0; i < g.ni; ++i) {
                    buf[pos++] = st.W_nm1(k, i, j);
                }
            }
            out.write(reinterpret_cast<const char*>(buf.data()), static_cast<std::streamsize>(buf.size() * sizeof(double)));
        }
    }
}

void read_restart(const std::string& path, const Grid& g, LevelState& st) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("Cannot open restart file: " + path);
    char magic[8];
    in.read(magic, 8);
    if (std::memcmp(magic, "SGHSAV01", 8) != 0) {
        throw std::runtime_error("Invalid restart file magic: " + path);
    }
    int32_t hdr[3];
    in.read(reinterpret_cast<char*>(hdr), sizeof(hdr));
    if (hdr[0] != g.ni || hdr[1] != g.nj) {
        throw std::runtime_error("Restart grid mismatch: file has " + std::to_string(hdr[0]) + "x"
                               + std::to_string(hdr[1]) + " vs grid " + std::to_string(g.ni) + "x"
                               + std::to_string(g.nj));
    }
    double meta[4];
    in.read(reinterpret_cast<char*>(meta), sizeof(meta));

    std::vector<double> buf(static_cast<size_t>(g.ni) * static_cast<size_t>(g.nj));
    for (int k = 0; k < 4; ++k) {
        in.read(reinterpret_cast<char*>(buf.data()), static_cast<std::streamsize>(buf.size() * sizeof(double)));
        if (!in) throw std::runtime_error("Truncated restart file: " + path);
        size_t pos = 0;
        for (int j = 0; j < g.nj; ++j) {
            for (int i = 0; i < g.ni; ++i) {
                st.W(k, i, j) = buf[pos++];
            }
        }
    }

    st.has_bdf_history = false;
    st.bdf_step_offset = 0;
    st.bdf_t_star = 0.0;
    char bdf_magic[8];
    if (in.read(bdf_magic, 8) && std::memcmp(bdf_magic, "SGHBDF02", 8) == 0) {
        int32_t step_off = 0;
        double t_star = 0.0;
        in.read(reinterpret_cast<char*>(&step_off), sizeof(step_off));
        in.read(reinterpret_cast<char*>(&t_star), sizeof(t_star));
        st.W_nm1.resize(g.ni, g.nj);
        for (int k = 0; k < 4; ++k) {
            in.read(reinterpret_cast<char*>(buf.data()), static_cast<std::streamsize>(buf.size() * sizeof(double)));
            if (!in) throw std::runtime_error("Truncated SGHBDF02 trailer in restart file: " + path);
            size_t pos = 0;
            for (int j = 0; j < g.nj; ++j) {
                for (int i = 0; i < g.ni; ++i) {
                    st.W_nm1(k, i, j) = buf[pos++];
                }
            }
        }
        st.W_n.copy_from(st.W);
        st.has_bdf_history = true;
        st.bdf_step_offset = step_off;
        st.bdf_t_star = t_star;
    }
}

void write_field_binary(const std::string& path, const Grid& g, const LevelState& st) {
    std::ofstream out(path, std::ios::binary);
    if (!out) throw std::runtime_error("Cannot write field file: " + path);
    const char magic[8] = {'S','G','H','F','L','D','0','1'};
    out.write(magic, 8);
    int32_t hdr[3] = {g.ni, g.nj, 9}; // 9 fields: xc, yc, rho, u, v, p, mu_l, mu_t, vort
    out.write(reinterpret_cast<const char*>(hdr), sizeof(hdr));

    const size_t n = static_cast<size_t>(g.ni) * static_cast<size_t>(g.nj);
    std::vector<double> buf(n);
    auto write_arr = [&](auto getter) {
        size_t pos = 0;
        for (int j = 0; j < g.nj; ++j) {
            for (int i = 0; i < g.ni; ++i) {
                buf[pos++] = getter(i, j);
            }
        }
        out.write(reinterpret_cast<const char*>(buf.data()), static_cast<std::streamsize>(n * sizeof(double)));
    };

    write_arr([&](int i, int j) { return g.xc(i, j); });
    write_arr([&](int i, int j) { return g.yc(i, j); });
    write_arr([&](int i, int j) { return st.W(0, i, j); });
    write_arr([&](int i, int j) { return st.W(1, i, j) / st.W(0, i, j); });
    write_arr([&](int i, int j) { return st.W(2, i, j) / st.W(0, i, j); });
    write_arr([&](int i, int j) { return st.p(i, j); });
    write_arr([&](int i, int j) { return st.mu_l(i, j); });
    write_arr([&](int i, int j) { return st.mu_t(i, j); });
    write_arr([&](int i, int j) { return st.vort(i, j); });
}

} // namespace singh
