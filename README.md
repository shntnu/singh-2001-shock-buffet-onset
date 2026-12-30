# singh-2001-shock-buffet-onset

A from-scratch 2D numerical reproduction and scientific audit of:

> **J. P. Singh (2001)**, *"Estimation of shock-induced buffet onset"*, *Acta Mechanica* **151**(3–4), 245–253, National Aerospace Laboratories, Bangalore.  
> DOI: [10.1007/BF01246921](https://doi.org/10.1007/BF01246921) · Local PDF: [`paper/singh-2001-shock-buffet-onset.pdf`](paper/singh-2001-shock-buffet-onset.pdf) · Archival Supplement: [`paper/supplement/`](paper/supplement/README.md)

---

## Overview & Mission

This repository implements from scratch a C++20 cell-centered finite-volume 2D compressible Reynolds-Averaged Navier-Stokes (RANS) solver (`src/`) and $321 \times 65$ algebraic NACA 0012 C-grid generator (`grids/`) following the NAL–DLR / Jameson–Martinelli formulation cited by Singh (1995, 1996, 1999, 2001), and evaluates Singh's steady-solver pseudo-time buffet-onset criterion across **Figures 1–8** ($Re_c = 10^7$, $M_\infty \in [0.70, 0.80]$) without ad-hoc parameter tuning.

### Summary of Reproduction Status (Phases 0–3 Complete)

| Phase | Scope | Status & Headline Findings | Report |
| :--- | :--- | :--- | :--- |
| **Phase 0** | Literature & mathematical spec lock-in | Resolved unspecified NAL–DLR / Jameson–Martinelli details (pressure scaling $p^* = p/(\rho_\infty U_\infty^2)$, Eq. 2 $+Q_v$ typo, $321\times 65$ C-grid topology, JST/IRS/FAS rules, preprint-recovered Figs. 6c–d). | [`docs/repro-targets.md`](docs/repro-targets.md)<br>[`docs/solver-spec.md`](docs/solver-spec.md) |
| **Phase 1** | Grid & solver fundamental gates | Positive cell volumes across all 4 MG levels, freestream preservation $< 10^{-14}$, $\alpha = 0^\circ$ turbulent symmetry $|C_L| = 0$, Blasius $C_f$ within $1.88\%$, Thomas–Salas inviscid & Swanson–Turkel $Re=5000$ laminar benchmarks, 5–7 order MG/SG equivalence. | [`docs/phase1-verification.md`](docs/phase1-verification.md) |
| **Phase 2** | Steady pre-onset baselines & 99-run OFAT audit | Martinelli & Jameson (1988) `CCS-B` matched to $+1.80\%, +0.41\%, -0.10\%$ on $C_L$; steady local pressures matched to **`+1.63%`** ($M=0.775, 2.5^\circ, x=0.524$) and **`+0.21%`** ($M=0.800, 1.4^\circ, x=0.748$); uniform $+0.033\text{–}0.036$ ($\sim 0.18^\circ$) lift offset vs. Singh attributed via 99-run OFAT matrix while matching McDevitt & Okuno free-air $C_n$. | [`docs/phase2-validation.md`](docs/phase2-validation.md) |
| **Phase 3** | Mechanism resolution, Figs. 1–8 & operator invariance | Showed Swanson–Radespiel $C_{wk}=1.0$ suppresses buffet completely across all Mach numbers while original BL $C_{wk}=0.25$ (`2L-V` & `1L-SG`) reproduces monotonic onset across $M_\infty \in [0.70, 0.80]$ (**exact $4.8^\circ$ at $M=0.725$**, $3.0^\circ\text{–}3.1^\circ$ vs. $2.9^\circ$ at $0.775$, $2.0^\circ\text{–}2.2^\circ$ inside exp. $[1.46^\circ, 2.26^\circ]$ vs. $1.6^\circ$ at $0.800$); audited discrete vs. parabolic BL peak chattering and operator invariance. | [`docs/phase3-buffet-reproduction.md`](docs/phase3-buffet-reproduction.md) |
| **Supplement** | Original NAL archive, Fortran 77 solver & reference runs | Preserves verbatim NAL `ns2d_mg` (`cod1.f`), archived `321×65` NACA 0012 grid (`c7.inp`), Word manuscripts & 20 high-res figure plates; documents all recovered numerical details (`RD-*` & `repo-crosswalk.csv`), including `C_kleb = 0.52`, `C_wk = 1.00` wake smoothing/cap, and `32/16/4` V-cycles; unmodified `cod1.f` reproduces all 13 Figs. 1–7 cases within `0.37%` on $C_L$ at Singh's `~10⁻³` oscillation scale. | [`paper/supplement/README.md`](paper/supplement/README.md)<br>[`paper/supplement/recovered-details.md`](paper/supplement/recovered-details.md) |
| **Ongoing** | Independent audits & follow-up investigations | Active multi-session scientific reviews, bug tracking, and follow-up work packages are coordinated on **[GitHub Issues](https://github.com/shntnu/singh-2001-shock-buffet-onset/issues)**. | [Open Issues](https://github.com/shntnu/singh-2001-shock-buffet-onset/issues) |

---

## Quickstart (Build, Test & Inspect Active Issues)

Requires `cmake`, a C++20 compiler (`g++` with OpenMP), and [`uv`](https://docs.astral.sh/uv/):

```bash
# 1. Sync Python dependencies
uv sync

# 2. Build the C++20 RANS solver into gitignored build/singh_ns
cmake -S src -B build && cmake --build build -j4

# 3. Run all automated verification tests
OMP_NUM_THREADS=4 uv run pytest -v

# 4. List open review/work issues and dump an active thread <N> to file (avoids stdout top-truncation)
gh issue list -R shntnu/singh-2001-shock-buffet-onset --state open
mkdir -p build && gh issue view <N> -R shntnu/singh-2001-shock-buffet-onset --comments > build/issue_<N>.md
```

To re-run the full CFD campaigns from scratch into `build/` and regenerate all figures:

```bash
uv run python experiments/phase2_steady/run_phase2.py --stage all
uv run python experiments/phase3_buffet/run_mechanism_audit.py
uv run python experiments/phase3_buffet/run_phase3_sweeps.py
uv run python figures/plot_phase2_validation.py
uv run python figures/plot_phase3_singh_figures.py
```

---

## Reproduced Figures Index (`figures/`)

- **Singh (2001) Figures 1–8:**
  - [`figures/fig1_m0725_preonset_steady.png`](figures/fig1_m0725_preonset_steady.png) — Fig. 1: $M_\infty = 0.725$ pre-onset lift histories ($\alpha = 3.5^\circ, 4.5^\circ, 4.7^\circ$) + magnified pre-onset wiggles at $4.7^\circ$.
  - [`figures/fig2_m0725_buffet_onset.png`](figures/fig2_m0725_buffet_onset.png) — Fig. 2: $M_\infty = 0.725$ exact onset bifurcation at $\alpha = 4.8^\circ$ (`2L-V` & `1L-SG`) alongside discrete $j_{\text{peak}}$ BL cell-switching waveform contrast.
  - [`figures/fig3_m0725_postonset_buffet.png`](figures/fig3_m0725_postonset_buffet.png) — Figs. 3a–d: $M_\infty = 0.725$ post-onset $C_L$ and local pressure $p^*$ at $\alpha = 5.0^\circ$ ($x/c=0.524$) & $5.4^\circ$ ($x/c=0.630$), plus cycle-resolved $-C_p/C_f$ and 2D Mach/sonic/separation contours verifying one-sided shock buffet (no Karman TE vortex street).
  - [`figures/fig4_m0775_preonset_steady.png`](figures/fig4_m0775_preonset_steady.png) — Figs. 4a–b: $M_\infty = 0.775, \alpha = 2.5^\circ$ steady $C_L$ and pre-shock $p^*(0.524)$.
  - [`figures/fig5_m0800_preonset_steady.png`](figures/fig5_m0800_preonset_steady.png) — Figs. 5a–b: $M_\infty = 0.800, \alpha = 1.4^\circ$ steady $C_L$ and post-shock $p^*(0.748)$.
  - [`figures/fig6_m0775_buffet_onset.png`](figures/fig6_m0775_buffet_onset.png) — Figs. 6a–d: $M_\infty = 0.775$ onset ($\alpha = 2.9^\circ$ vs. exact $3.0^\circ\text{–}3.1^\circ$) and preprint-recovered post-onset $\alpha = 3.5^\circ$.
  - [`figures/fig7_m0800_buffet_onset.png`](figures/fig7_m0800_buffet_onset.png) — Figs. 7a–e: $M_\infty = 0.800$ histories at $\alpha = 1.6^\circ, 2.0^\circ, 2.2^\circ, 3.0^\circ$ and upper shock/TE separation-merger diagnostic.
  - [`figures/fig8_buffet_onset_boundary.png`](figures/fig8_buffet_onset_boundary.png) — Fig. 8: Multi-Mach buffet-onset boundary across $M_\infty \in [0.70, 0.80]$ plotted in **both** $(M_\infty, \alpha_{\text{onset}})$ and $(M_\infty, C_{L,\text{onset}})$ against McDevitt & Okuno (1985), Bartels (1998), Girodroux-Lavigne & Le Balleur (1988/1993), Edwards (1993), and Singh (2001).
- **Validation, Diagnostic & Archival Reference Figures:**
  - [`figures/phase2_martinelli_jameson_1988.png`](figures/phase2_martinelli_jameson_1988.png), [`figures/phase2_mcdevitt_okuno_cp.png`](figures/phase2_mcdevitt_okuno_cp.png), [`figures/phase2_singh_s1_s5_steady.png`](figures/phase2_singh_s1_s5_steady.png), [`figures/phase2_ofat_sensitivity.png`](figures/phase2_ofat_sensitivity.png)
  - [`figures/phase3_pilot_m0725.png`](figures/phase3_pilot_m0725.png), [`figures/phase3_operator_and_mechanism_audit.png`](figures/phase3_operator_and_mechanism_audit.png)
  - [`figures/nal_reference_cl_histories.png`](figures/nal_reference_cl_histories.png), [`figures/nal_reference_onset_and_amplitude.png`](figures/nal_reference_onset_and_amplitude.png) — Original NAL Fortran 77 (`cod1.f`) reference runs vs. Singh (2001) Figs. 1–7 and C++ Phase 3 sweeps.

---

## Repository Layout

```text
.
├── AGENTS.md                   # Scientific & verification discipline rules
├── README.md                   # Project overview, status, quickstart & figure index
├── paper/                      # Singh (2001) Acta Mechanica PDF & archival supplement/
│   └── supplement/             # Verbatim NAL Fortran 77 solver, manuscripts, 20 figure plates, RD-* catalog & crosswalk
├── docs/
│   ├── repro-targets.md        # Equations, figure-by-figure targets & experimental tables
│   ├── solver-spec.md          # Mathematical & numerical solver specification
│   ├── phase1-verification.md  # Grid & solver fundamental verification report
│   ├── phase2-validation.md    # Steady validation, cross-checks & 99-run OFAT report
│   └── phase3-buffet-reproduction.md # Mechanism resolution, Figs. 1-8 & operator-invariance report
├── grids/                      # 321x65 algebraic C-grid generator & mesh inspection tools
├── src/                        # From-scratch C++20 2D compressible RANS + BL + FAS MG solver
├── experiments/
│   ├── nal_reference/          # Original NAL Fortran 77 reference runner & compact CSVs (13 cases)
│   ├── phase2_steady/          # Steady validation & OFAT runner, reference taps, CSVs
│   └── phase3_buffet/          # Mechanism audit & multi-Mach sweep runners, .cfg files, CSVs
├── figures/                    # Plotting scripts & verified PNG figures (Figs. 1-8 + diagnostics)
└── tests/                      # 28 automated pytest verification tests (Phases 1-3)
```
