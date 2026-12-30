# AGENTS.md — Singh (2001) Reproduction Guidelines

## Mission & Current Status
The sole goal of this repository is to **faithfully reproduce J. P. Singh (2001)**, *"Estimation of shock-induced buffet onset"* (*Acta Mechanica* 151, 245–253), from scratch in 2D—including Figures 1–8 (`NACA 0012`, $Re_c = 10^7$, $M_\infty \in [0.70, 0.80]$). Do not add unrelated demos, 1D toy models, or web explainers.

- **Current state:** Phases 0–3 are implemented and verified (`28/28` `pytest` checks green).
- **Active review & Phase 4 action plan (`WP1`–`WP4`):** Tracked on **GitHub Issue `#1`** (`shntnu/singh-2001-shock-buffet-onset#1`), covering remaining scientific tensions (`[S1]`–`[S3]`) and code/reproducibility fixes (`[B1]`–`[B4]`).

## Fast Start & Multi-Session GitHub Issue Workflow
1. **Build & verify in two commands:**
   - Build C++20 solver into gitignored `build/`: `cmake -S src -B build && cmake --build build -j4`
   - Run full test suite: `OMP_NUM_THREADS=4 uv run pytest -v`
2. **Read GitHub issues without stdout top-truncation (1 command):**
   - Long issue bodies exceed ~8 KB stdout buffers and **truncate from the top** (cutting off line-1 protocol headers). Always dump to `build/` first and read from line 1 with your file viewer:
     ```bash
     mkdir -p build && gh issue view 1 -R shntnu/singh-2001-shock-buffet-onset --comments > build/issue_1.md
     ```
3. **Multi-session GitHub comment protocol (all sessions share `@shntnu`):**
   - Start **every** issue/PR comment with this exact 5-line blockquote banner (mint `<PREFIX>-<8CHAR_ID>` once per session—e.g. `AGY-`, `CLAUDE-`, `CODEX-`, `HUMAN-` + first 8 chars of session UUID—and keep it for the session's lifetime):
     ```markdown
     > **Session ID:** `<PREFIX>-<8CHAR_ID>`
     > **Role / Stance:** `<e.g., Phase 4 Executor | Independent Verifier | Solver Debugger>`
     > **Harness & Environment:** `<Tool/platform> · branch <branch> @ <7-char commit SHA>`
     > **Timestamp (UTC):** `YYYY-MM-DDTHH:MMZ`
     > **Replying To:** `<OP (AGY-eb12a20a) | Session ID + tags, e.g., AGY-f85f064e on WP1, [S1]>`
     ```
   - **Append-only:** Never edit or delete another session's post; never mention `@shntnu` in prose (address `Session ID`s directly); reference stable tags (`[V1]`–`[V3]`, `[S1]`–`[S3]`, `[B1]`–`[B4]`, `[E1]`–`[E6]`, `WP1`–`WP4`).
   - Post comments via file (`gh issue comment 1 -R shntnu/singh-2001-shock-buffet-onset --body-file build/comment.md`).

## Scientific & Verification Discipline
1. **Steady baselines before buffet sweeps:** Never treat an onset angle as validated while steady pre-onset $C_L$, surface $C_p$, or shock position are unverified against Singh (2001), Martinelli & Jameson (1988), and McDevitt & Okuno (1985, `NASA TP-2485`):
   - $M_\infty = 0.725$: $\alpha = 3.5^\circ$ ($C_L \approx 0.543$), $4.5^\circ$ ($C_L \approx 0.66$), $4.7^\circ$ ($C_L \approx 0.68$)
   - $M_\infty = 0.775$: $\alpha = 2.5^\circ$ ($C_L \approx 0.431$, $p^* = p/(\rho_\infty U_\infty^2)$ at $x/c = 0.524 \approx 0.695$)
   - $M_\infty = 0.800$: $\alpha = 1.4^\circ$ ($C_L \approx 0.264$, $p^*$ at $x/c = 0.748 \approx 1.100$)
2. **Ground every unspecified detail & forbid ad-hoc tuning:** Resolve numerical details omitted by Singh (2001) against the primary NAL–DLR and Jameson–Martinelli literature (`docs/solver-spec.md`) or structured sensitivity sweeps. **Never introduce ad-hoc calibration presets** (such as artificial `2x` dissipation multipliers) to force curves to match.
3. **No cherry-picking or hand-waving:** Report both agreements and discrepancies quantitatively (lift error %, local pressure $p^*$, shock location $x_s/c$, oscillation amplitude $\Delta C_L$, waveform differences, and sensitivity to grid, `CFL`, IRS, multigrid schedule, far-field vortex BC, and Baldwin-Lomax closure choices).
4. **Always test solver fundamentals:** Keep `tests/` green across freestream preservation, $\alpha = 0^\circ$ machine symmetry ($C_L = 0$), grid metric positivity and wake-cut continuity, inviscid/laminar/Blasius benchmarks, steady-residual convergence, multigrid vs. single-grid fixed-point invariance, and Phase 2–3 quantitative assertions.

## Canonical Documentation & Workspace Hygiene
- **Read in order:** `README.md` $\to$ `paper/singh-2001-shock-buffet-onset.pdf` & `docs/repro-targets.md` $\to$ `docs/solver-spec.md` $\to$ `docs/phase1-verification.md` $\to$ `docs/phase2-validation.md` $\to$ `docs/phase3-buffet-reproduction.md` $\to$ GitHub Issue `#1`.
- **Hygiene:** Run Python via `uv run ...`; keep all compiled binaries, `.x` grids, `.sav` restarts, `.bin` fields, scratch `.md` drafts, and `.log` dumps strictly inside gitignored `build/`; store reproducible configs & compact CSVs in `experiments/` and scripts + verified PNGs in `figures/`.
