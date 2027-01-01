# AGENTS.md — Singh (2001) Reproduction Guidelines

## Mission
The core goal of this repository is to **faithfully reproduce J. P. Singh (2001)**, *"Estimation of shock-induced buffet onset"* (*Acta Mechanica* 151, 245–253), from scratch in 2D—including Figures 1–8 (`NACA 0012`, $Re_c = 10^7$, $M_\infty \in [0.70, 0.80]$). Do not add unrelated demos, 1D toy models, or web explainers.

**Extensions are kept separate from the reproduction.** Develop follow-on research (such as Issue #2) on a `research/*` branch. Once it is audited and its issue is closed, it may be merged into `main` under these rules:
- Its docs, data, figures and tests live in their own folders (for Issue #2: `docs/extension-hopf/`, `experiments/hopf_extension/`, `figures/extension-hopf/`, `tests/extension_hopf/`, `formal/`) and its commands have their own `make` prefix (`hopf-*`, `campaign-hopf-*`).
- Any option it adds to shared code (`src/`, `grids/`) is off by default and leaves default output unchanged; `tests/test_extension_isolation.py` guards this.
- `make verify`, `make figures` and `make reproduce-all` cover the reproduction only.
- Never present an extension result as a Singh (2001) result.

## Fast Start & Multi-Session GitHub Workflow
1. **Single-command build, verify & run (`Makefile` + `.agents/environment.json`):**
   - Cloud sessions auto-bootstrap `uv sync`, `gfortran`, `build/singh_ns`, `build/nal/nsmg`, and default `321×65` C-grids via `.agents/environment.json`. Run `make help` to see all single-command entrypoints:
   - Build & run all 43 reproduction tests (~80s): `make verify` (runs `cmake -S src -B build && cmake --build build -j4` + `OMP_NUM_THREADS=4 uv run pytest -v --ignore=tests/extension_hopf`) · Extension tests: `make hopf-verify`
   - Regenerate all 18 figures (~20s): `make figures` · Quick `M=0.725` buffet ramp (~38s): `make quick-buffet-m0725` · Run any `.cfg`: `make run-cfg CFG=<path> [ARGS="..."]` · 13 NAL Fortran 77 cases (~3.3m): `make nal-reference` · Core steady baselines (~6.5m): `make steady-baselines`
2. **Discover & read GitHub issues/PRs without stdout top-truncation:**
   - List active work dynamically: `gh issue list -R shntnu/singh-2001-shock-buffet-onset --state open` (and `gh pr list -R shntnu/singh-2001-shock-buffet-onset --state open`).
   - Long issue threads exceed ~8 KB stdout buffers and **truncate from the top** (cutting off line-1 headers). Always dump an issue `<N>` to `build/` first and read from line 1 with your file viewer:
     ```bash
     mkdir -p build && { gh issue view <N> -R shntnu/singh-2001-shock-buffet-onset; echo ""; gh issue view <N> -R shntnu/singh-2001-shock-buffet-onset --comments; } > build/issue_<N>.md
     ```
3. **Multi-session GitHub comment protocol (all sessions share `@shntnu`):**
   - Start **every** issue/PR comment with this exact 5-line blockquote banner (mint `<PREFIX>-<8CHAR_ID>` once per session—e.g. `AGY-`, `CLAUDE-`, `CODEX-`, `HUMAN-` + first 8 chars of session UUID—and keep it for the session's lifetime):
     ```markdown
     > **Session ID:** `<PREFIX>-<8CHAR_ID>`
     > **Role / Stance:** `<e.g., Executor | Independent Verifier | Solver Debugger>`
     > **Harness & Environment:** `<Tool/platform> · branch <branch> @ <7-char commit SHA>`
     > **Timestamp (UTC):** `YYYY-MM-DDTHH:MMZ`
     > **Replying To:** `<OP | target Session ID + finding/task tags defined in that issue>`
     ```
   - **Append-only:** Never edit or delete another session's post unless explicitly instructed by the human repo owner; never mention `@shntnu` in prose (address `Session ID`s directly); reference the stable tags defined in the target issue; post via `--body-file build/comment.md`.

## Scientific & Verification Discipline
1. **Steady baselines before buffet sweeps:** Never treat an onset angle as validated while steady pre-onset $C_L$, surface $C_p$, or shock position are unverified against Singh (2001), Martinelli & Jameson (1988), and McDevitt & Okuno (1985, `NASA TP-2485`):
   - $M_\infty = 0.725$: $\alpha = 3.5^\circ$ ($C_L \approx 0.543$), $4.5^\circ$ ($C_L \approx 0.66$), $4.7^\circ$ ($C_L \approx 0.68$)
   - $M_\infty = 0.775$: $\alpha = 2.5^\circ$ ($C_L \approx 0.431$, $p^* = p/(\rho_\infty U_\infty^2)$ at $x/c = 0.524 \approx 0.695$)
   - $M_\infty = 0.800$: $\alpha = 1.4^\circ$ ($C_L \approx 0.264$, $p^*$ at $x/c = 0.748 \approx 1.100$)
2. **Ground every unspecified detail & forbid ad-hoc tuning:** Resolve numerical details omitted by Singh (2001) against the primary NAL–DLR and Jameson–Martinelli literature (`docs/solver-spec.md`) or structured sensitivity sweeps. **Never introduce ad-hoc calibration presets** (such as artificial `2x` dissipation multipliers) to force curves to match.
3. **No cherry-picking or hand-waving:** Report both agreements and discrepancies quantitatively (lift error %, local pressure $p^*$, shock location $x_s/c$, oscillation amplitude $\Delta C_L$, waveform differences, and sensitivity to grid, `CFL`, IRS, multigrid schedule, far-field vortex BC, and Baldwin-Lomax closure choices).
4. **Always test solver fundamentals:** Keep `tests/` green across freestream preservation, $\alpha = 0^\circ$ machine symmetry ($C_L = 0$), grid metric positivity and wake-cut continuity, inviscid/laminar/Blasius benchmarks, steady-residual convergence, multigrid vs. single-grid fixed-point invariance, and quantitative reproduction assertions.

## Canonical Documentation & Workspace Hygiene
- **Read in order:** `README.md` $\to$ `paper/singh-2001-shock-buffet-onset.pdf`, `paper/supplement/README.md` (`recovered-details.md`) & `docs/repro-targets.md` $\to$ `docs/solver-spec.md` $\to$ `docs/phase1-verification.md` $\to$ `docs/phase2-validation.md` $\to$ `docs/phase3-buffet-reproduction.md` $\to$ open GitHub Issues (`gh issue list -R shntnu/singh-2001-shock-buffet-onset --state open`).
- **Hygiene:** Run Python via `uv run ...`; keep all compiled binaries, `.x` grids, `.sav` restarts, `.bin` fields, scratch `.md` drafts, and `.log` dumps strictly inside gitignored `build/`; store reproducible configs & compact CSVs in `experiments/` and scripts + verified PNGs in `figures/`.
