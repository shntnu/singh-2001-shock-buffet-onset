# Makefile — Single-command build, verification, and reproduction entrypoints
# for J. P. Singh (2001), "Estimation of shock-induced buffet onset"

SHELL := /bin/bash
JOBS ?= 4
OMP_THREADS ?= 4
FIG_DIR ?= figures
HOPF_FIG_DIR ?= figures/extension-hopf
CFG ?= experiments/phase2_steady/configs/s1_m0725_a35.cfg
ARGS ?=
MARIMO_PORT ?= 2718

DEFAULT_GRID_NAME := cgrid_321x65_y5.0e-6_R15_mod_x4_vinokur.x
P2_GRID := build/phase2_grids/$(DEFAULT_GRID_NAME)
P3_GRID := build/phase3_grids/$(DEFAULT_GRID_NAME)

.PHONY: help build build-cpp build-nal grids verify test figures \
        run-cfg quick-buffet-m0725 nal-reference steady-baselines buffet-sweeps \
        campaign-phase2 campaign-phase3 campaign-phase4 reproduce-all \
        hopf-verify hopf-figures hopf-formal campaign-hopf-stage2 campaign-hopf-audit \
        explainer explainer-app explainer-check clean

help:
	@echo "Singh (2001) Shock-Buffet Reproduction — Single-Command Targets (4-vCPU VM timings):"
	@echo ""
	@echo "  Fast Setup, Verification & Plotting:"
	@echo "    make build               Build C++20 solver (build/singh_ns) + NAL F77 if gfortran present (~4s)"
	@echo "    make build-nal           Ensure gfortran & compile verbatim NAL F77 solver (build/nal/nsmg) (~3s)"
	@echo "    make grids               Generate default 321x65 NACA 0012 C-grids for all .cfg files (~1s)"
	@echo "    make verify              Build solver & run the reproduction pytest gates (~80s) [alias: make test]"
	@echo "    make figures             Regenerate all 18 reproduction PNGs from tracked data caches (~20s; override FIG_DIR=...)"
	@echo ""
	@echo "  Interactive Marimo Scientific Explainer & Live CFD Workbench (notebooks/scientific_explainer.py):"
	@echo "    make explainer           Open interactive Marimo notebook in edit/inspect mode (MARIMO_PORT=2718)"
	@echo "    make explainer-app       Serve Marimo explainer in app mode with inspectable code (--include-code)"
	@echo "    make explainer-check     Run marimo check --strict + top-to-bottom Python execution (~12s)"
	@echo ""
	@echo "  Quick CFD Runs:"
	@echo "    make run-cfg CFG=<path> [ARGS='...']  Build + stage grids + run any .cfg (default: S1 M=0.725, a=3.5)"
	@echo "    make quick-buffet-m0725  Warm-started M=0.725 3.5..4.8 deg onset bifurcation check (~38s)"
	@echo "    make nal-reference       Build & run all 13 verbatim NAL Fortran 77 Figs. 1-7 cases (~3.3m)"
	@echo "    make steady-baselines    Re-run Phase 2 Martinelli-Jameson + McDevitt + Singh S1-S5 (~6.5m)"
	@echo "    make buffet-sweeps       Re-run primary multi-Mach C++ buffet-onset sweeps M=0.70..0.80 (~25m)"
	@echo ""
	@echo "  Exhaustive Multi-Hour Campaigns (recomputes all CSVs into experiments/ via build/):"
	@echo "    make campaign-phase2     Full Phase 2 validation + 99-run OFAT sensitivity matrix"
	@echo "    make campaign-phase3     Full Phase 3 118-run mechanism audit + multi-Mach + 56-run operator study"
	@echo "    make campaign-phase4     Full Phase 4 WP2-WP5 audits (R_far, hysteresis, 641x129, BDF2 URANS, ablation)"
	@echo "    make reproduce-all       Execute all C++ & NAL F77 campaigns, regenerate 18 figures, and run verify"
	@echo ""
	@echo "  Extension: Hopf stability analysis, NOT part of the Singh (2001) reproduction (docs/extension-hopf/):"
	@echo "    make hopf-verify         Build solver & run the extension pytest gates (includes the Lean build if installed)"
	@echo "    make hopf-figures        Regenerate the 7 extension PNGs (~10s; override HOPF_FIG_DIR=...)"
	@echo "    make hopf-formal         Check the Lean 4 proofs in formal/ (lake build)"
	@echo "    make campaign-hopf-stage2  Re-run M=0.725 Hopf tracking, c7.inp comparison, URANS & multiplicity (multi-hour)"
	@echo "    make campaign-hopf-audit   Re-run the independent M=0.725 audit (~3h)"
	@echo ""
	@echo "    make clean               Remove gitignored build/ directory"

build-cpp:
	cmake -S src -B build && cmake --build build -j$(JOBS)

build-nal:
	@if ! command -v gfortran >/dev/null 2>&1; then \
		if command -v apt-get >/dev/null 2>&1 && command -v sudo >/dev/null 2>&1; then \
			sudo -n apt-get update -qq && DEBIAN_FRONTEND=noninteractive sudo -n apt-get install -y -qq gfortran; \
		else \
			echo "ERROR: gfortran not found on PATH; install gfortran to build paper/supplement/nal-code." >&2; \
			exit 1; \
		fi; \
	fi
	paper/supplement/nal-code/build.sh

build: build-cpp
	@if command -v gfortran >/dev/null 2>&1; then \
		paper/supplement/nal-code/build.sh; \
	fi

grids: $(P2_GRID) $(P3_GRID)

$(P2_GRID): grids/generate_cgrid.py
	uv run python grids/generate_cgrid.py --out $(P2_GRID) >/dev/null

$(P3_GRID): $(P2_GRID)
	@mkdir -p $(dir $(P3_GRID))
	cp -f $(P2_GRID) $(P3_GRID)
	cp -f $(P2_GRID:.x=.diag.json) $(P3_GRID:.x=.diag.json)

verify: build-cpp
	OMP_NUM_THREADS=$(OMP_THREADS) uv run pytest -v --ignore=tests/extension_hopf

test: verify

figures:
	uv run python figures/plot_phase2_validation.py --fig-dir $(FIG_DIR)
	uv run python figures/plot_phase3_singh_figures.py --fig-dir $(FIG_DIR)
	uv run python experiments/phase3_buffet/analyze_pilot_m0725.py --fig-dir $(FIG_DIR)
	uv run python figures/plot_phase4_synthesis.py --fig-dir $(FIG_DIR)
	uv run python figures/plot_wp5_archival_ablation.py --fig-dir $(FIG_DIR)
	uv run python figures/plot_nal_reference.py --fig-dir $(FIG_DIR)

run-cfg: build-cpp grids
	OMP_NUM_THREADS=$(OMP_THREADS) ./build/singh_ns --config $(CFG) $(ARGS)

quick-buffet-m0725: build-cpp grids
	OMP_NUM_THREADS=$(OMP_THREADS) ./build/singh_ns --config experiments/phase3_buffet/configs/m0725_2lv_cwk025.cfg \
		--alpha_sweep 3.5,3.8,4.1,4.4,4.6,4.7,4.8 --max_cycles 600 --out_dir build/quick_m0725

steady-baselines: build-cpp
	uv run python experiments/phase2_steady/run_phase2.py --stage cross_checks --workers 2 --omp-threads 2
	uv run python experiments/phase2_steady/run_phase2.py --stage singh_s1_s5 --workers 2 --omp-threads 2

nal-reference: build-nal
	OMP_NUM_THREADS=1 uv run python experiments/nal_reference/run_nal_cases.py --cycles 400 --jobs $(JOBS)

buffet-sweeps: build-cpp
	uv run python experiments/phase3_buffet/run_phase3_sweeps.py --stage mach_sweeps --workers 2 --omp 2

campaign-phase2: build-cpp
	uv run python experiments/phase2_steady/run_phase2.py --stage all --workers 2 --omp-threads 2

campaign-phase3: build-cpp
	uv run python experiments/phase3_buffet/run_mechanism_audit.py --workers 2 --omp 2
	uv run python experiments/phase3_buffet/run_phase3_sweeps.py --stage all --workers 2 --omp 2

campaign-phase4: build-nal build-cpp
	uv run python experiments/phase3_buffet/run_wp2_audits.py --stage all --workers 2 --omp 2
	uv run python experiments/phase3_buffet/run_wp3_mechanism.py --stage all --workers 2 --omp 2
	uv run python experiments/phase3_buffet/run_wp4_urans_and_finegrid.py --stage all --omp $(OMP_THREADS)
	OMP_NUM_THREADS=1 uv run python experiments/phase3_buffet/run_wp5_archival_ablation.py --stage all --jobs $(JOBS)

reproduce-all: campaign-phase2 campaign-phase3 campaign-phase4 nal-reference figures verify

# ---------------------------------------------------------------------------
# Extension (Issue #2): Hopf stability analysis. Not part of the reproduction;
# no reproduction target above depends on anything below.
# ---------------------------------------------------------------------------
hopf-verify: build-cpp
	OMP_NUM_THREADS=$(OMP_THREADS) uv run pytest -v tests/extension_hopf

hopf-figures:
	uv run python figures/extension-hopf/plot_hopf_extension.py --fig-dir $(HOPF_FIG_DIR)
	uv run python figures/extension-hopf/plot_hopf_audit.py --fig-dir $(HOPF_FIG_DIR)
	uv run python figures/extension-hopf/plot_m0725_multiplicity.py --fig-dir $(HOPF_FIG_DIR)

# `lake exe cache get` fetches prebuilt Mathlib oleans first; without it a clean checkout compiles all of
# Mathlib from source (hours).  Issue #2 Stage 2.5 requires the cache.
hopf-formal:
	@lake="$$(command -v lake || true)"; \
	if [ -z "$$lake" ] && [ -x "$${HOME}/.elan/bin/lake" ]; then lake="$${HOME}/.elan/bin/lake"; fi; \
	if [ -z "$$lake" ]; then echo "ERROR: Lean 4 'lake' not found on PATH or ~/.elan/bin/lake; install elan to run make hopf-formal" >&2; exit 1; fi; \
	case "$$lake" in /*) ;; */*) lake="$$(cd "$${lake%/*}" && pwd)/$${lake##*/}" ;; esac; \
	cd formal && "$$lake" exe cache get && "$$lake" build

campaign-hopf-stage2: build-cpp
	uv run python experiments/hopf_extension/run_stage2_hopf_naca0012.py --stage all
	uv run python experiments/hopf_extension/run_m0725_multiplicity_study.py --task smooth_abc_seeds
	uv run python experiments/hopf_extension/run_m0725_multiplicity_study.py --task smooth_sweeps
	uv run python experiments/hopf_extension/run_m0725_multiplicity_study.py --task smooth_stability
	uv run python experiments/hopf_extension/run_m0725_multiplicity_study.py --task fine641_branches
	uv run python experiments/hopf_extension/run_m0725_multiplicity_study.py --task fine641_stability
	uv run python experiments/hopf_extension/run_m0725_multiplicity_study.py --task assemble

campaign-hopf-audit: build-cpp
	uv run python experiments/hopf_extension/run_audit_m0725_branches.py --stage all

# ---------------------------------------------------------------------------
# Interactive Marimo Scientific Explainer & Research Workbench
# ---------------------------------------------------------------------------
explainer: build
	uv run marimo edit notebooks/scientific_explainer.py --port $(MARIMO_PORT)

explainer-app: build
	uv run marimo run notebooks/scientific_explainer.py --port $(MARIMO_PORT) --include-code

explainer-check:
	uv run marimo check --strict notebooks/scientific_explainer.py
	uv run python notebooks/scientific_explainer.py

clean:
	rm -rf build
