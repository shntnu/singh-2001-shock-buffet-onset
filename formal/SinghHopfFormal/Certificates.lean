import Mathlib.Topology.Order.IntermediateValue
import SinghHopfFormal.JamesonRK5
import SinghHopfFormal.SFD
import SinghHopfFormal.SpectralEnclosure

/-!
# Numerical Certificate Instantiation: NACA 0012 (`M_∞ = 0.725, Re_c = 10⁷`, `321 × 65` C-Grid)

This module instantiates **Theorems A, B, and C** on the actual rationalized numerical certificates
exported by `experiments/hopf_extension/run_stage2_hopf_naca0012.py` to
`experiments/hopf_extension/naca0012_m0725_certificates.json` on the `81,920`-DOF (`321 × 65 × 4`)
`C¹`-smooth Navier–Stokes + full linearized Baldwin–Lomax system:

- **Pre-onset `α = 4.70°` (`47/10`) & `α = 4.76°` (`119/25`):**
  `σ(4.70°) = -62825095 / 811126376 < 0`, `ω(4.70°) = 188732299 / 542480454 > 0`;
  `σ(4.76°) = -4545214 / 22346775 < 0`, `ω(4.76°) = 460837283 / 677210702 > 0`,
  `η_P(4.76°) = 62223469 / 877361081`.
- **Post-onset `α = 4.80°` (`24/5`) & `α = 4.90°` (`49/10`):**
  `σ(4.80°) = 124128837 / 720435875 > 0`, `ω(4.80°) = 587552414 / 872804489 > 0`,
  `η_P(4.80°) = 112656 / 466907719 ≈ 2.41 × 10⁻⁴`;
  `σ(4.90°) = 74051557 / 331842932 > 0`, `ω(4.90°) = 457413505 / 913252514 > 0`,
  `η_P(4.90°) = 129083 / 987922704 ≈ 1.31 × 10⁻⁴`.

Machine-checked results in this file:
1. **Bracketing, Transversality & Intermediate-Value Hopf Crossing (`m0725_hopf_crossing_ivt`):**
   Certifies opposite signs across `[4.76°, 4.80°] ⊂ [4.70°, 4.80°]`, secant transversality slope
   `9 < (σ(4.80°) - σ(4.76°)) / (4.80 - 4.76) < 10`, and existence of `α_c ∈ (4.76, 4.80)` with
   `σ(α_c) = 0` for every continuous eigenvalue branch matching the endpoint certificates.
2. **Theorem A Instantiation (`m0725_post_onset_rk5_amplifies`):**
   Certifies strict discrete RK5 amplification `|pRK5(Δt · λ)|² > 1` on the post-onset `M_∞ = 0.725`
   Hopf eigenvalues for concrete positive step bounds (`0 < Δt ≤ 1/8` at `4.80°`, `0 < Δt ≤ 1/6` at `4.90°`).
3. **Theorem B Instantiation (`m0725_sfd_stabilizes_a480_and_a490`):**
   Certifies that `(χ = 1/4, Δ = 6)` stabilizes `λ(4.80°)` and our upgraded physical-time SFD
   parameters `(χ = 9/20, Δ = 8)` strictly stabilize both `λ(4.80°)` and `λ(4.90°)` (and every
   unstable Hopf mode in `0 ≤ σ ≤ 7/20, |ω| ≥ 9/20`) into the open Hurwitz left half-plane.
4. **Theorem C Instantiation on `ℂ⁸¹⁹²⁰` (`m0725_a480_certified_propagator_unstable_81920`,
   `m0725_a490_certified_propagator_unstable_81920`):** conditional post-onset propagator instability
   (`1 < |λ_{P,k}|²`) on the `81,920`-dimensional state space for eigenvector condition numbers
   `κ(X) ≤ 590` at `α = 4.80°` and `κ(X) ≤ 1490` at `α = 4.90°`.

## Scope (read before citing these theorems)

Every statement here is an implication. The hypotheses that tie it to the CFD operator are *assumed*,
not checked by Lean:

* `m0725_hopf_crossing_ivt` assumes a growth-rate function that is continuous on `[4.76°, 4.80°]` and
  takes the two tabulated endpoint values. The audit found that the tabulated `4.76°` and `4.80°` states
  lie on different coexisting steady-solution branches, so no such continuous branch has been
  exhibited; the theorem is retained as the correct logical step once one is.
* The `ℂ⁸¹⁹²⁰` theorems assume a diagonalisation `P = X Λ X⁻¹` with `κ(X)` below the stated bound and a
  residual bound `‖P v - μ v‖ ≤ η_P`. Neither is verified; `κ(X)` of a strongly non-normal buffet
  Jacobian is unknown and may far exceed the bounds. `P` is the map the solver actually iterates
  (finite-differenced dual-time BDF2 steps with a fixed number of inner cycles), which equals the exact
  BDF2 propagator of `J` only in the limit of converged inner iterations.
* The tabulated rationals are those exported by the Stage 2 campaign. The audit's independently
  converged values are instantiated separately in the `Audit` section at the end of this file.
-/

namespace SinghHopfFormal

/-- State-space dimension `N = 321 × 65 × 4 = 81,920` of the primary `321 × 65` NACA 0012 C-grid
(with `320 × 64 × 4` interior cell DOFs embedded in `81,920`). -/
abbrev NACA321DOF : ℕ := 81920

/-- Rationalized continuous-time leading buffet growth rates `σ(α)` at `M_∞ = 0.725`
from `experiments/hopf_extension/naca0012_m0725_certificates.json`. -/
noncomputable def sigma_m0725_a470 : ℝ := -62825095 / 811126376
noncomputable def omega_m0725_a470 : ℝ := 188732299 / 542480454

noncomputable def sigma_m0725_a476 : ℝ := -4545214 / 22346775
noncomputable def omega_m0725_a476 : ℝ := 460837283 / 677210702
noncomputable def propRes_m0725_a476 : ℝ := 62223469 / 877361081

noncomputable def sigma_m0725_a480 : ℝ := 124128837 / 720435875
noncomputable def omega_m0725_a480 : ℝ := 587552414 / 872804489
noncomputable def propRes_m0725_a480 : ℝ := 112656 / 466907719

noncomputable def sigma_m0725_a490 : ℝ := 74051557 / 331842932
noncomputable def omega_m0725_a490 : ℝ := 457413505 / 913252514
noncomputable def propRes_m0725_a490 : ℝ := 129083 / 987922704

/-- Rationalized discrete BDF2 propagator (`τ = 6 × 0.14 = 0.84`) complex Ritz values
`μ_P = exp(τ σ_P) (cos(τ ω_P) + i sin(τ ω_P))` at `α = 4.80°` and `α = 4.90°`. -/
noncomputable def muProp_m0725_a480 : ℂ := ⟨97082985 / 100000000, 60461001 / 100000000⟩
noncomputable def muProp_m0725_a490 : ℂ := ⟨109376912 / 100000000, 48224604 / 100000000⟩

/-- Certificate 1(a): Exact sign change, positive frequency bounds, and secant transversality
(`9 < Δσ / Δα < 10 deg⁻¹`) across the `M_∞ = 0.725` Hopf bracket `[4.76°, 4.80°] ⊂ [4.70°, 4.80°]`. -/
theorem m0725_hopf_bracket_and_transversality :
    sigma_m0725_a470 < 0 ∧
    sigma_m0725_a476 < 0 ∧
    0 < sigma_m0725_a480 ∧
    sigma_m0725_a480 < sigma_m0725_a490 ∧
    (3 / 5 : ℝ) < omega_m0725_a476 ∧
    (3 / 5 : ℝ) < omega_m0725_a480 ∧
    (1 / 2 : ℝ) < omega_m0725_a490 ∧
    (9 : ℝ) < (sigma_m0725_a480 - sigma_m0725_a476) / ((24 / 5 : ℝ) - (119 / 25 : ℝ)) ∧
    (sigma_m0725_a480 - sigma_m0725_a476) / ((24 / 5 : ℝ) - (119 / 25 : ℝ)) < 10 := by
  unfold sigma_m0725_a470 sigma_m0725_a476 sigma_m0725_a480 sigma_m0725_a490
    omega_m0725_a476 omega_m0725_a480 omega_m0725_a490
  norm_num

/-- Certificate 1(b): Intermediate-Value Hopf Crossing Theorem on `[4.76°, 4.80°] ⊂ (4.70°, 4.80°]`.
Every continuous growth-rate curve `σ : ℝ → ℝ` matching the rationalized certificates at
`α₀ = 119/25` (`4.76°`) and `α₁ = 24/5` (`4.80°`) vanishes strictly inside `(4.76°, 4.80°)`. -/
theorem m0725_hopf_crossing_ivt (σ : ℝ → ℝ)
    (hcont : ContinuousOn σ (Set.Icc (119 / 25 : ℝ) (24 / 5 : ℝ)))
    (h476 : σ (119 / 25 : ℝ) = sigma_m0725_a476)
    (h480 : σ (24 / 5 : ℝ) = sigma_m0725_a480) :
    ∃ αc : ℝ, (119 / 25 : ℝ) < αc ∧ αc < (24 / 5 : ℝ) ∧ σ αc = 0 := by
  have hab : (119 / 25 : ℝ) ≤ (24 / 5 : ℝ) := by norm_num
  have hs0 : σ (119 / 25 : ℝ) < 0 := by
    rw [h476]; unfold sigma_m0725_a476; norm_num
  have hs1 : 0 < σ (24 / 5 : ℝ) := by
    rw [h480]; unfold sigma_m0725_a480; norm_num
  have hmem : (0 : ℝ) ∈ Set.Icc (σ (119 / 25 : ℝ)) (σ (24 / 5 : ℝ)) :=
    ⟨le_of_lt hs0, le_of_lt hs1⟩
  obtain ⟨αc, hαc_mem, hαc_zero⟩ := intermediate_value_Icc hab hcont hmem
  rcases hαc_mem with ⟨hlo, hhi⟩
  have hne_lo : αc ≠ (119 / 25 : ℝ) := by
    intro heq; rw [heq] at hαc_zero; linarith
  have hne_hi : αc ≠ (24 / 5 : ℝ) := by
    intro heq; rw [heq] at hαc_zero; linarith
  exact ⟨αc, lt_of_le_of_ne hlo (Ne.symm hne_lo), lt_of_le_of_ne hhi hne_hi, hαc_zero⟩

/-- Certificate 2: Instantiation of Theorem A (`rk5_unstable_hopf_amplifies`) on the post-onset
`M_∞ = 0.725` Hopf modes at `α = 4.80°` (`0 < Δt ≤ 1/8`) and `α = 4.90°` (`0 < Δt ≤ 1/6`). -/
theorem m0725_post_onset_rk5_amplifies :
    (∀ dt : ℝ, 0 < dt → dt ≤ (1 / 8 : ℝ) →
      1 < Complex.normSq (pRK5 ⟨dt * sigma_m0725_a480, dt * omega_m0725_a480⟩)) ∧
    (∀ dt : ℝ, 0 < dt → dt ≤ (1 / 6 : ℝ) →
      1 < Complex.normSq (pRK5 ⟨dt * sigma_m0725_a490, dt * omega_m0725_a490⟩)) := by
  constructor
  · intro dt hpos hle
    have hσ : 0 < sigma_m0725_a480 := by unfold sigma_m0725_a480; norm_num
    have hbound : (1 / 8 : ℝ) ≤ rk5HopfStepBound sigma_m0725_a480 omega_m0725_a480 := by
      unfold rk5HopfStepBound sigma_m0725_a480 omega_m0725_a480
      rw [abs_of_pos (by norm_num)]
      apply le_min <;> norm_num
    exact rk5_unstable_hopf_amplifies hσ hpos (le_trans hle hbound)
  · intro dt hpos hle
    have hσ : 0 < sigma_m0725_a490 := by unfold sigma_m0725_a490; norm_num
    have hbound : (1 / 6 : ℝ) ≤ rk5HopfStepBound sigma_m0725_a490 omega_m0725_a490 := by
      unfold rk5HopfStepBound sigma_m0725_a490 omega_m0725_a490
      rw [abs_of_pos (by norm_num)]
      apply le_min <;> norm_num
    exact rk5_unstable_hopf_amplifies hσ hpos (le_trans hle hbound)

/-- Certificate 3: Instantiation of Theorem B (`sfd_roots_hurwitz_iff`) confirming that:
1. `(χ = 1/4, Δ = 6)` strictly stabilizes the `α = 4.80°` unstable Hopf mode into the Hurwitz left half-plane;
2. `(χ = 9/20, Δ = 8)` (`0.45, 8.0`, used in our C++20 deep post-onset continuation) strictly stabilizes
   BOTH `α = 4.80°` and `α = 4.90°` into the Hurwitz left half-plane. -/
theorem m0725_sfd_stabilizes_a480_and_a490 :
    (∀ s₁ s₂ : ℂ,
      (∀ s : ℂ, sfdCharPoly ⟨sigma_m0725_a480, omega_m0725_a480⟩ (1 / 4) 6 s = (s - s₁) * (s - s₂)) →
      s₁.re < 0 ∧ s₂.re < 0) ∧
    (∀ s₁ s₂ : ℂ,
      (∀ s : ℂ, sfdCharPoly ⟨sigma_m0725_a480, omega_m0725_a480⟩ (9 / 20) 8 s = (s - s₁) * (s - s₂)) →
      s₁.re < 0 ∧ s₂.re < 0) ∧
    (∀ s₁ s₂ : ℂ,
      (∀ s : ℂ, sfdCharPoly ⟨sigma_m0725_a490, omega_m0725_a490⟩ (9 / 20) 8 s = (s - s₁) * (s - s₂)) →
      s₁.re < 0 ∧ s₂.re < 0) := by
  refine ⟨?_, ?_, ?_⟩
  · intro s₁ s₂ hroots
    apply cpp_phys_sfd_certifies_hopf_window (by unfold sigma_m0725_a480; norm_num)
      (by unfold sigma_m0725_a480; norm_num) _ hroots
    unfold omega_m0725_a480
    rw [abs_of_pos (by norm_num)]
    norm_num
  · intro s₁ s₂ hroots
    rw [sfd_roots_hurwitz_iff (by unfold sigma_m0725_a480; norm_num) (by norm_num : (0 : ℝ) < 8) hroots]
    unfold sigma_m0725_a480 omega_m0725_a480
    norm_num
  · intro s₁ s₂ hroots
    rw [sfd_roots_hurwitz_iff (by unfold sigma_m0725_a490; norm_num) (by norm_num : (0 : ℝ) < 8) hroots]
    unfold sigma_m0725_a490 omega_m0725_a490
    norm_num

/-!
### Removed: former Certificate 4(a) (`m0725_a476_certified_stable_81920`)

The audit of 2026-12-31 (session `CLAUDE-39175c0a`, Issue #2 finding C10) removed this theorem. It took
`propRes_m0725_a476` — the Arnoldi residual of the *time-stepping propagator* — as a bound on the
residual `‖J v - λ v‖` of the *continuous* Jacobian. The exported data contradict that hypothesis: the
measured continuous residual at `α = 4.76°` is `1.52`, not `0.0709`, so the theorem, while a valid
implication, was instantiated on a premise known to be false and certified nothing about the CFD
operator. No replacement is stated because no enclosure radius smaller than `|σ|` is available there.
-/

/-- Certificate 4(b): Instantiation of Theorem C (`bauer_fike_enclosure` +
`certified_propagator_outside_unit_disk`) on `ℂ⁸¹⁹²⁰` for the `M_∞ = 0.725, α = 4.80°`
linearized BDF2 physical-time propagator `P(τ = 0.84)`.
Because the measured Krylov residual is `η_P = 112656 / 466907719 ≈ 2.41 × 10⁻⁴`,
ANY diagonalizable propagator with eigenvector condition number `κ(X) = nX · nXinv ≤ 590`
is machine-certified to possess an exact eigenvalue strictly outside the unit circle (`1 < |λ_{P,k}|²`). -/
theorem m0725_a480_certified_propagator_unstable_81920
    (P X Xinv : Matrix (Fin NACA321DOF) (Fin NACA321DOF) ℂ)
    (lamP : Fin NACA321DOF → ℂ) (v : Fin NACA321DOF → ℂ)
    (nX nXinv : ℝ)
    (hP : X * Matrix.diagonal lamP * Xinv = P)
    (hXXinv : X * Xinv = 1) (hXinvX : Xinv * X = 1)
    (hnX : 0 ≤ nX) (hnXinv : 0 ≤ nXinv)
    (hκ : nX * nXinv ≤ 590)
    (hX_b : ∀ w, l2NormSq (X.mulVec w) ≤ nX ^ 2 * l2NormSq w)
    (hXinv_b : ∀ w, l2NormSq (Xinv.mulVec w) ≤ nXinv ^ 2 * l2NormSq w)
    (hv : l2NormSq v = 1)
    (hres : l2NormSq (P.mulVec v - muProp_m0725_a480 • v) ≤ propRes_m0725_a480 ^ 2) :
    ∃ k : Fin NACA321DOF, 1 < Complex.normSq (lamP k) := by
  obtain ⟨k, hk⟩ := bauer_fike_enclosure P X Xinv lamP muProp_m0725_a480
    nX nXinv hP hXXinv hXinvX hnX hnXinv hX_b hXinv_b v hv
  refine ⟨k, ?_⟩
  let rad : ℝ := 590 * propRes_m0725_a480
  have hrad_nn : 0 ≤ rad := by dsimp [rad]; unfold propRes_m0725_a480; norm_num
  have hκ_nn : 0 ≤ nX * nXinv := mul_nonneg hnX hnXinv
  have hκ_sq : (nX * nXinv) ^ 2 ≤ (590 : ℝ) ^ 2 :=
    sq_le_sq' (by linarith) hκ
  have hencl : Complex.normSq (lamP k - muProp_m0725_a480) ≤ rad ^ 2 := by
    calc
      Complex.normSq (lamP k - muProp_m0725_a480)
          ≤ (nX * nXinv) ^ 2 * l2NormSq (P.mulVec v - muProp_m0725_a480 • v) := hk
      _ ≤ (590 : ℝ) ^ 2 * propRes_m0725_a480 ^ 2 :=
            mul_le_mul hκ_sq hres (l2NormSq_nonneg _) (by norm_num)
      _ = rad ^ 2 := by dsimp [rad]; ring
  apply certified_propagator_outside_unit_disk hrad_nn hencl
  dsimp [rad]
  unfold propRes_m0725_a480 muProp_m0725_a480
  rw [Complex.normSq_apply]
  norm_num

/-- Certificate 4(c): Instantiation of Theorem C on `ℂ⁸¹⁹²⁰` for the `M_∞ = 0.725, α = 4.90°`
linearized BDF2 propagator (`η_P = 129083 / 987922704 ≈ 1.31 × 10⁻⁴`), certifying `1 < |λ_{P,k}|²`
for every eigenvector condition number `κ(X) = nX · nXinv ≤ 1490`. -/
theorem m0725_a490_certified_propagator_unstable_81920
    (P X Xinv : Matrix (Fin NACA321DOF) (Fin NACA321DOF) ℂ)
    (lamP : Fin NACA321DOF → ℂ) (v : Fin NACA321DOF → ℂ)
    (nX nXinv : ℝ)
    (hP : X * Matrix.diagonal lamP * Xinv = P)
    (hXXinv : X * Xinv = 1) (hXinvX : Xinv * X = 1)
    (hnX : 0 ≤ nX) (hnXinv : 0 ≤ nXinv)
    (hκ : nX * nXinv ≤ 1490)
    (hX_b : ∀ w, l2NormSq (X.mulVec w) ≤ nX ^ 2 * l2NormSq w)
    (hXinv_b : ∀ w, l2NormSq (Xinv.mulVec w) ≤ nXinv ^ 2 * l2NormSq w)
    (hv : l2NormSq v = 1)
    (hres : l2NormSq (P.mulVec v - muProp_m0725_a490 • v) ≤ propRes_m0725_a490 ^ 2) :
    ∃ k : Fin NACA321DOF, 1 < Complex.normSq (lamP k) := by
  obtain ⟨k, hk⟩ := bauer_fike_enclosure P X Xinv lamP muProp_m0725_a490
    nX nXinv hP hXXinv hXinvX hnX hnXinv hX_b hXinv_b v hv
  refine ⟨k, ?_⟩
  let rad : ℝ := 1490 * propRes_m0725_a490
  have hrad_nn : 0 ≤ rad := by dsimp [rad]; unfold propRes_m0725_a490; norm_num
  have hκ_nn : 0 ≤ nX * nXinv := mul_nonneg hnX hnXinv
  have hκ_sq : (nX * nXinv) ^ 2 ≤ (1490 : ℝ) ^ 2 :=
    sq_le_sq' (by linarith) hκ
  have hencl : Complex.normSq (lamP k - muProp_m0725_a490) ≤ rad ^ 2 := by
    calc
      Complex.normSq (lamP k - muProp_m0725_a490)
          ≤ (nX * nXinv) ^ 2 * l2NormSq (P.mulVec v - muProp_m0725_a490 • v) := hk
      _ ≤ (1490 : ℝ) ^ 2 * propRes_m0725_a490 ^ 2 :=
            mul_le_mul hκ_sq hres (l2NormSq_nonneg _) (by norm_num)
      _ = rad ^ 2 := by dsimp [rad]; ring
  apply certified_propagator_outside_unit_disk hrad_nn hencl
  dsimp [rad]
  unfold propRes_m0725_a490 muProp_m0725_a490
  rw [Complex.normSq_apply]
  norm_num

/-!
## Audit section (independently converged values, session `CLAUDE-39175c0a`, 2026-12-31)

Constants below are exported by `experiments/hopf_extension/run_audit_m0725_branches.py` to
`experiments/hopf_extension/audit_m0725_certificates.json` from the run
`M_∞ = 0.725, α = 4.80°`, base flow `C_L = 0.64264`, `‖F(W*)‖ = 9.2 × 10⁻⁸`, propagator
`τ = 6 × 0.14`, **40 four-level W inner cycles per step** (inner-converged: 30 vs 60 cycles agree to
0.3 %), Krylov dimension 36:

* propagator Ritz value `μ_P = 0.96165857 + 0.60523442 i` (`|μ_P| = 1.13626`, i.e.
  `σ_P = 0.152078`, `ω_P = 0.668729`), Arnoldi residual `6.80 × 10⁻⁷` (rounded up to `7 × 10⁻⁷`);
* exact-Jacobian Rayleigh quotient on the same vector: `0.160688 ± 0.666915 i`.

The same scope caveat applies: the diagonalisation and residual hypotheses are assumed, not verified.
What changes relative to Certificates 4(b)/(c) is the input data (inner-converged, reproducible from the
committed script) and the admissible condition number (`κ(X) ≤ 10⁵` instead of `590`).
-/

noncomputable def muProp_audit_a480 : ℂ := ⟨96165857 / 100000000, 60523442 / 100000000⟩
noncomputable def propRes_audit_a480 : ℝ := 7 / 10000000
noncomputable def sigma_audit_a480 : ℝ := 152078 / 1000000
noncomputable def omega_audit_a480 : ℝ := 668729 / 1000000

/-- Audit certificate (a): the inner-converged propagator Ritz value lies outside the unit disk with
margin, `|μ_P|² > (1 + 10⁵ η_P)²`. -/
theorem audit_m0725_a480_ritz_value_outside_unit_disk :
    (1 + 100000 * propRes_audit_a480) ^ 2 < Complex.normSq muProp_audit_a480 := by
  unfold propRes_audit_a480 muProp_audit_a480
  rw [Complex.normSq_apply]
  norm_num

/-- Audit certificate (b): instantiation of Theorem C on `ℂ⁸¹⁹²⁰` with the inner-converged data. Any
diagonalisable `P` with `κ(X) ≤ 10⁵` that satisfies the residual bound has an eigenvalue strictly
outside the unit circle. -/
theorem audit_m0725_a480_certified_propagator_unstable_81920
    (P X Xinv : Matrix (Fin NACA321DOF) (Fin NACA321DOF) ℂ)
    (lamP : Fin NACA321DOF → ℂ) (v : Fin NACA321DOF → ℂ)
    (nX nXinv : ℝ)
    (hP : X * Matrix.diagonal lamP * Xinv = P)
    (hXXinv : X * Xinv = 1) (hXinvX : Xinv * X = 1)
    (hnX : 0 ≤ nX) (hnXinv : 0 ≤ nXinv)
    (hκ : nX * nXinv ≤ 100000)
    (hX_b : ∀ w, l2NormSq (X.mulVec w) ≤ nX ^ 2 * l2NormSq w)
    (hXinv_b : ∀ w, l2NormSq (Xinv.mulVec w) ≤ nXinv ^ 2 * l2NormSq w)
    (hv : l2NormSq v = 1)
    (hres : l2NormSq (P.mulVec v - muProp_audit_a480 • v) ≤ propRes_audit_a480 ^ 2) :
    ∃ k : Fin NACA321DOF, 1 < Complex.normSq (lamP k) := by
  obtain ⟨k, hk⟩ := bauer_fike_enclosure P X Xinv lamP muProp_audit_a480
    nX nXinv hP hXXinv hXinvX hnX hnXinv hX_b hXinv_b v hv
  refine ⟨k, ?_⟩
  let rad : ℝ := 100000 * propRes_audit_a480
  have hrad_nn : 0 ≤ rad := by dsimp [rad]; unfold propRes_audit_a480; norm_num
  have hκ_nn : 0 ≤ nX * nXinv := mul_nonneg hnX hnXinv
  have hκ_sq : (nX * nXinv) ^ 2 ≤ (100000 : ℝ) ^ 2 :=
    sq_le_sq' (by linarith) hκ
  have hencl : Complex.normSq (lamP k - muProp_audit_a480) ≤ rad ^ 2 := by
    calc
      Complex.normSq (lamP k - muProp_audit_a480)
          ≤ (nX * nXinv) ^ 2 * l2NormSq (P.mulVec v - muProp_audit_a480 • v) := hk
      _ ≤ (100000 : ℝ) ^ 2 * propRes_audit_a480 ^ 2 :=
            mul_le_mul hκ_sq hres (l2NormSq_nonneg _) (by norm_num)
      _ = rad ^ 2 := by dsimp [rad]; ring
  apply certified_propagator_outside_unit_disk hrad_nn hencl
  dsimp [rad]
  exact audit_m0725_a480_ritz_value_outside_unit_disk

/-- Audit certificate (c): the physical-time SFD parameters `(χ = 9/20, Δ = 8)` used for base-flow
continuation move the audited `α = 4.80°` mode into the open left half-plane (Theorem B). -/
theorem audit_m0725_a480_sfd_stabilizes :
    ∀ s₁ s₂ : ℂ,
      (∀ s : ℂ, sfdCharPoly ⟨sigma_audit_a480, omega_audit_a480⟩ (9 / 20) 8 s = (s - s₁) * (s - s₂)) →
      s₁.re < 0 ∧ s₂.re < 0 := by
  intro s₁ s₂ hroots
  rw [sfd_roots_hurwitz_iff (by unfold sigma_audit_a480; norm_num) (by norm_num : (0 : ℝ) < 8) hroots]
  unfold sigma_audit_a480 omega_audit_a480
  norm_num

end SinghHopfFormal
