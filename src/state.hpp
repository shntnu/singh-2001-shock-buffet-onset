#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace singh {

constexpr int NG = 2; // 2 ghost cell layers on all 4 sides

// Contiguous 2D scalar array over cells (including NG ghost cells on each side).
// Index i in [-NG, ni + NG - 1], j in [-NG, nj + NG - 1], with i fastest.
struct Field2D {
    int ni = 0;
    int nj = 0;
    int stride = 0;
    std::vector<double> data;

    void resize(int ni_, int nj_, double val = 0.0) {
        ni = ni_;
        nj = nj_;
        stride = ni + 2 * NG;
        data.assign(static_cast<size_t>(stride) * static_cast<size_t>(nj + 2 * NG), val);
    }

    inline int idx(int i, int j) const {
        return (j + NG) * stride + (i + NG);
    }

    inline double& operator()(int i, int j) { return data[idx(i, j)]; }
    inline double operator()(int i, int j) const { return data[idx(i, j)]; }

    void fill(double val) { std::fill(data.begin(), data.end(), val); }
};

// Structure-of-Arrays 4-component conservative/residual field with 2 ghost layers.
struct Field4 {
    int ni = 0;
    int nj = 0;
    int stride = 0;
    std::array<std::vector<double>, 4> c;

    void resize(int ni_, int nj_, double val = 0.0) {
        ni = ni_;
        nj = nj_;
        stride = ni + 2 * NG;
        size_t n = static_cast<size_t>(stride) * static_cast<size_t>(nj + 2 * NG);
        for (int k = 0; k < 4; ++k) c[k].assign(n, val);
    }

    inline int idx(int i, int j) const {
        return (j + NG) * stride + (i + NG);
    }

    inline double& operator()(int k, int i, int j) { return c[k][idx(i, j)]; }
    inline double operator()(int k, int i, int j) const { return c[k][idx(i, j)]; }

    void fill(double val) {
        for (int k = 0; k < 4; ++k) std::fill(c[k].begin(), c[k].end(), val);
    }

    void copy_from(const Field4& other) {
        ni = other.ni;
        nj = other.nj;
        stride = other.stride;
        for (int k = 0; k < 4; ++k) c[k] = other.c[k];
    }
};

// Face-centered 4-component array of shape (nf_i, nf_j), i fastest (no ghost padding).
struct FaceField4 {
    int nf_i = 0;
    int nf_j = 0;
    std::array<std::vector<double>, 4> c;

    void resize(int nf_i_, int nf_j_, double val = 0.0) {
        nf_i = nf_i_;
        nf_j = nf_j_;
        size_t n = static_cast<size_t>(nf_i) * static_cast<size_t>(nf_j);
        for (int k = 0; k < 4; ++k) c[k].assign(n, val);
    }

    inline int idx(int i, int j) const { return j * nf_i + i; }
    inline double& operator()(int k, int i, int j) { return c[k][idx(i, j)]; }
    inline double operator()(int k, int i, int j) const { return c[k][idx(i, j)]; }
};

struct Prim {
    double rho;
    double u;
    double v;
    double p;
    double H;
    double a;
};

inline Prim cons_to_prim(double r, double ru, double rv, double rE, double gamma) {
    const double inv_r = 1.0 / r;
    const double u = ru * inv_r;
    const double v = rv * inv_r;
    const double ke = 0.5 * (u * u + v * v);
    const double p = (gamma - 1.0) * (rE - r * ke);
    const double H = (rE + p) * inv_r;
    const double a = std::sqrt(std::max(gamma * p * inv_r, 1e-30));
    return {r, u, v, p, H, a};
}

inline double sutherland_mu(double T, double S_star) {
    // Nondimensional Sutherland law: mu_l(T) = T^(3/2) * (1 + S*) / (T + S*)
    const double Tc = std::max(T, 1e-4);
    return Tc * std::sqrt(Tc) * (1.0 + S_star) / (Tc + S_star);
}

// Per-multigrid-level state and pre-allocated scratch buffers
struct LevelState {
    Field4 W;         // Conservative state (rho, rho*u, rho*v, rho*E)
    Field4 W0;        // RK stage-0 state
    Field4 W_saved;   // Saved restricted state W_{2h}^{(0)} for FAS correction
    Field4 Qc;        // Integrated convective flux balance
    Field4 Qv;        // Integrated viscous flux balance (stage 1 only)
    Field4 D;         // Blended JST dissipation balance
    Field4 D_tmp;     // Temporary JST evaluation for stage 3/5 blending
    Field4 P_mg;      // FAS multigrid forcing function (0 on level 0)
    Field4 dW;        // Scaled RK increment / smoothed update / prolongated correction
    Field4 R_tot;     // Stored total residual for restriction

    // Physical dual-time BDF1/BDF2 history fields (WP4.2)
    Field4 W_n;       // Previous physical step W^n (allocated on fine level 0 when needed)
    Field4 W_nm1;     // Two-steps-ago state W^{n-1}
    Field4 S_bdf;     // Cell-wise BDF source (-W^n for BDF1; -2*W^n + 0.5*W^{n-1} for BDF2)
    double bdf_coeff = 0.0;      // 0.0 = steady/pseudo-time, 1.0 = BDF1, 1.5 = BDF2
    bool has_bdf_history = false;// true once W_n and W_nm1 hold valid two-step BDF2 states
    int bdf_step_offset = 0;     // physical step index restored from .sav trailer
    double bdf_t_star = 0.0;     // physical time t* restored from .sav trailer

    // Face buffers for race-free OpenMP flux assembly
    FaceField4 F_xi;  // (ni + 1) x nj
    FaceField4 F_eta; // ni x (nj + 1)

    // Scalar per-cell fields
    Field2D p;
    Field2D mu_l;
    Field2D mu_t;
    Field2D mu_t_prev; // WP3.2: previous eddy-viscosity field for under-relaxation blending
    Field2D lam_xi;
    Field2D lam_eta;
    Field2D Lam_xi;   // Martinelli scaled spectral radius
    Field2D Lam_eta;
    Field2D nu_xi;    // Pressure switch (also shared with Degani-Schiff shock guard)
    Field2D nu_eta;
    Field2D dt;
    Field2D eps_xi;
    Field2D eps_eta;

    // Node-centered scratch for auxiliary-cell viscous gradients: (ni+1) x (nj+1)
    std::vector<double> node_u;
    std::vector<double> node_v;
    std::vector<double> node_th; // p / rho

    // Cell-centered vorticity magnitude for Baldwin-Lomax
    Field2D vort;
    // Wall shear diagnostics (airfoil cells)
    std::vector<double> tau_wx;
    std::vector<double> tau_wy;

    // Diagnostic counters for relative-change limiter hits (WP1 / [B2]) and BL update seeding (WP3.2)
    long long rel_clips = 0;
    long long prolong_clips = 0;
    bool has_mut = false;
    long long bl_eval_cycles = 0;

    void allocate(int ni, int nj) {
        W.resize(ni, nj);
        W0.resize(ni, nj);
        W_saved.resize(ni, nj);
        Qc.resize(ni, nj);
        Qv.resize(ni, nj);
        D.resize(ni, nj);
        D_tmp.resize(ni, nj);
        P_mg.resize(ni, nj);
        dW.resize(ni, nj);
        R_tot.resize(ni, nj);
        S_bdf.resize(ni, nj);
        bdf_coeff = 0.0;
        has_bdf_history = false;
        bdf_step_offset = 0;
        bdf_t_star = 0.0;

        F_xi.resize(ni + 1, nj);
        F_eta.resize(ni, nj + 1);

        p.resize(ni, nj);
        mu_l.resize(ni, nj, 1.0);
        mu_t.resize(ni, nj, 0.0);
        mu_t_prev.resize(ni, nj, 0.0);
        lam_xi.resize(ni, nj);
        lam_eta.resize(ni, nj);
        Lam_xi.resize(ni, nj);
        Lam_eta.resize(ni, nj);
        nu_xi.resize(ni, nj);
        nu_eta.resize(ni, nj);
        dt.resize(ni, nj);
        eps_xi.resize(ni, nj);
        eps_eta.resize(ni, nj);

        size_t nn = static_cast<size_t>(ni + 1) * static_cast<size_t>(nj + 1);
        node_u.assign(nn, 0.0);
        node_v.assign(nn, 0.0);
        node_th.assign(nn, 0.0);

        vort.resize(ni, nj);
        tau_wx.assign(static_cast<size_t>(ni), 0.0);
        tau_wy.assign(static_cast<size_t>(ni), 0.0);
        rel_clips = 0;
        prolong_clips = 0;
        has_mut = false;
        bl_eval_cycles = 0;
    }
};

} // namespace singh
