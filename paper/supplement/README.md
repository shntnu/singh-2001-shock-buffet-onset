# Archival Supplement to Singh (2001)

This directory is a primary-source **archival supplement** to:

> J. P. Singh (2001), *"Estimation of shock-induced buffet onset"*, **Acta Mechanica** 151, 245–253. DOI: `10.1007/BF01246921`.

It documents and preserves the original National Aerospace Laboratories (NAL, Bangalore) Fortran 77 Navier–Stokes multigrid solver (`ns2d_mg` / `cod1.f`), archived 321×65 NACA 0012 C-grid (`c7.inp`), input decks, submitted Word manuscripts, and 20 original high-resolution figure plates recovered from J. P. Singh's NAL workstation archive (`transfer from NAL PC.zip`, contributed by his family in December 2026).

## Why This Supplement Exists

Singh (2001) is a compact 9-page engineering note that omits several numerical details required for exact code-level reproduction (such as the Baldwin–Lomax Klebanoff constant `0.52`, the `C_wk = 1.00` wake formula with streamwise relaxation and `3000` cap, the 3-level V-cycle `32/16/4` sweep schedule, the `h8 = 4` effective CFL scaling vs. `cfl = 1.2` in IRS, single-precision `REAL*4` arithmetic, and the absence of a far-field point-vortex correction).

During our from-scratch C++20 rebuild (`src/`), these ambiguities produced two central discrepancies tracked in GitHub Issue #1:
- Steady pre-onset lift `C_L` was 6–13.5% higher than Singh (2001) on `R = 15c` grids; and
- Post-onset lift oscillation amplitude was 15–100× larger (`ΔC_L ~ 0.05–0.20` with mean-lift stall vs. Singh's `ΔC_L ~ 0.001–0.008` on a rising polar).

Compiling and running the **unmodified archived Fortran solver** (`nal-code/src/cod1.f` on `nal-code/cases/archive_validation_m080/c7.inp`) reproduces Singh's published steady lift targets (`0.5430`, `0.6624`, `0.6825`, `0.4319`, `0.2644`), onset angles (`4.8°`, `2.9°`, `1.6°`), mean lift polars, and `~10⁻³` oscillation amplitudes across all three Mach numbers (`M = 0.725, 0.775, 0.800`).

## Directory Structure

```text
paper/supplement/
├── README.md                      # This overview, naming & provenance policy
├── sources.md                     # SRC-* primary source registry, SHA-256 hashes, Drive IDs, archive inventory
├── recovered-details.md           # RD-<AREA>-nn catalog (TS, DISS, IRS, MG, BL, GRID, BC, RUN)
├── manuscript-vs-published.md     # Submitted manuscript vs. published PDF, figure plate map, correspondence & RAE 2822 companion
├── repo-crosswalk.csv             # Machine-readable crosswalk against src/ (C++20 rebuild) & Issue #1 tags
├── nal-code/
│   ├── build.sh                   # Reproducible gfortran build script -> build/nal/nsmg
│   ├── src/                       # Verbatim Fortran 77 sources & headers from conv/ (cod1.f, edd.f, etc.)
│   └── cases/
│       ├── archive_validation_m080/  # Verbatim conv/{input, rdc7.inp, c7.inp} (321x65 NACA 0012)
│       └── archive_saxena_m080/      # Verbatim conv/workarea/input (NACA 0012 M=0.80 Re=9e6)
└── nal-manuscript/
    ├── acta_buff.doc              # Submitted Acta Mechanica manuscript (Word 97-2003, Aug 2001 copy)
    ├── buffet.doc                 # Near-identical earlier Word copy (Aug 17, 2001)
    ├── acta_buff.txt              # Plain-text extraction of acta_buff.doc
    └── figures/                   # 20 original high-resolution PNG plates extracted from acta_buff.doc (Figs. 1–8)
```

Related executable reference outputs live outside `paper/supplement/` following repository hygiene (`AGENTS.md`):
- Runner script & compact CSVs: [`experiments/nal_reference/`](../../experiments/nal_reference/) (`run_nal_cases.py`, `summary.csv`, `histories/*.csv`, `surface/*.csv`)
- Verification figures: [`figures/plot_nal_reference.py`](../../figures/plot_nal_reference.py), [`figures/nal_reference_cl_histories.png`](../../figures/nal_reference_cl_histories.png), [`figures/nal_reference_onset_and_amplitude.png`](../../figures/nal_reference_onset_and_amplitude.png)

## Identifiers & Epistemic Tags

Every recovered implementation detail has a stable ID `RD-<AREA>-nn` and cites one or more registered sources `SRC-*` (defined in [`sources.md`](sources.md)):

| Area | Scope |
|---|---|
| `TS` | Time stepping, RK5 coefficients, local `Δt`, Sutherland viscosity, floating-point precision |
| `DISS` | Jameson–Schmidt–Turkel artificial dissipation, Martinelli scaling, boundary stencils |
| `IRS` | Implicit residual smoothing (`coefsm_old`, `avgres`, wake/boundary handling) |
| `MG` | FAS multigrid hierarchy, sweep schedule, restriction, prolongation, smoothing, work units |
| `BL` | Baldwin–Lomax turbulence model (`eddys` vs. `edd.f`, Klebanoff constant, wake treatment, caps) |
| `GRID` | Archived `c7.inp` 321×65 NACA 0012 mesh topology, spacing, and outer extent |
| `BC` | Far-field characteristic BC (absence of point vortex), wall, and wake cut (`rdc7.inp`) |
| `RUN` | Executable reference runs (`RUN-01`–`RUN-03`) of unmodified `cod1.f` and `C_kleb` sensitivity |

Each `RD-*` entry carries a confidence tag:
- `[C]` — Directly read from archived Fortran source or input deck (`SRC-NAL-CODE`, `SRC-NAL-INP`).
- `[M]` — Directly stated in the submitted manuscript or editorial correspondence (`SRC-NAL-MS`, `SRC-NAL-EMAIL`).
- `[I]` — Inferred from run behavior, geometry inspection, or comparison against `SRC-PUB`.
- `[v?]` — Added where file timestamps (`Aug–Oct 2001`) postdate initial manuscript receipt (`May 2000`), noting whether executable testing resolves version provenance.

## Provenance & Preservation Policy

1. **Verbatim archival copies:** Files under `nal-code/src/`, `nal-code/cases/`, and `nal-manuscript/` are preserved byte-for-byte from `transfer from NAL PC.zip` (SHA-256 checksums recorded in [`sources.md`](sources.md)). They must not be modified to fix bugs, modernize Fortran, or tune parameters.
2. **Excluded personal / binary files:** Compiled SGI/MIPS binary `conv/cod` and unrelated personal/administrative documents from the workstation zip (e.g., personal correspondence, email address lists, unrelated administrative forms) are excluded from the repository. Editorial correspondence (`acta_mech.doc`) is summarized without reproducing private residential phone/address details.
3. **Separation from C++ rebuild:** The modern C++20 solver in `src/` remains an independent clean-room implementation. Discrepancies between `src/` and `nal-code/` are logged objectively in [`repo-crosswalk.csv`](repo-crosswalk.csv).

## Reproducing the Original Fortran Reference Runs

```bash
# 1. Build the unmodified Fortran 77 solver into gitignored build/nal/nsmg
paper/supplement/nal-code/build.sh

# 2. Run all 13 Singh (2001) Figs. 1-7 conditions (400 V-cycles each, ~4-5 min on 4 cores)
OMP_NUM_THREADS=1 uv run python experiments/nal_reference/run_nal_cases.py --cycles 400 --jobs 4

# 3. Regenerate comparison figures
uv run python figures/plot_nal_reference.py
```

## How to Cite

When referencing this supplement alongside the original paper:

> Singh, J. P. (2001). Estimation of shock-induced buffet onset. *Acta Mechanica*, 151(3–4), 245–253. Archival code, manuscript, and reference-run supplement preserved in `shntnu/singh-2001-shock-buffet-onset`, `paper/supplement/` (2026).
