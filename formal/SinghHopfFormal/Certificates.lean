import Mathlib.Topology.Order.IntermediateValue
import SinghHopfFormal.JamesonRK5
import SinghHopfFormal.SFD
import SinghHopfFormal.SpectralEnclosure

/-!
# Numerical Certificate Instantiation: NACA 0012 (`M_∞ = 0.725, Re_c = 10⁷`, `321 × 65` C-Grid)

This module instantiates **Theorems A, B, and C** on the inner-converged (`4L-W × 40`) rationalized
numerical certificates exported to:
* `experiments/hopf_extension/audit_m0725_certificates.json` by
  `experiments/hopf_extension/run_audit_m0725_branches.py` (`α = 4.80°` Branch C, Krylov dimension 36,
  Arnoldi residual `6.80 × 10⁻⁷`), and
* `experiments/hopf_extension/naca0012_m0725_certificates.json` by
  `experiments/hopf_extension/run_stage2_hopf_naca0012.py` (`α = 4.66°` and `4.68°` on Branch B, and
  `α = 4.90°` on Branch C, Krylov dimension 18)

on the `81,920`-DOF (`321 × 65 × 4`) `C¹`-smooth Navier–Stokes + full linearized Baldwin–Lomax system.

Machine-checked results in this file:
1. **Audit `α = 4.80°` Propagator Enclosure on `ℂ⁸¹⁹²⁰`, SFD Stabilization & RK5 Amplification
   (`audit_m0725_a480_ritz_value_outside_unit_disk`,
   `audit_m0725_a480_certified_propagator_unstable_81920`,
   `audit_m0725_a480_sfd_stabilizes`, `m0725_audit_a480_rk5_amplifies`):**
   From the inner-converged `m = 36` audit run (`σ_P = 152078 / 1000000`, `ω_P = 668729 / 1000000`,
   `η_P ≤ 7 × 10⁻⁷`), certifies conditional propagator instability `1 < |λ_{P,k}|²` on `ℂ⁸¹⁹²⁰` for any
   diagonalisable propagator with eigenvector condition number `κ(X) ≤ 10⁵`, Hurwitz stabilization by
   physical-time SFD `(χ = 9/20, Δ = 8)`, and strict discrete RK5 amplification `|pRK5(Δt · λ)|² > 1`
   for `0 < Δt ≤ 1/8`.
2. **Same-Branch Sign-Change Bracket & Conditional IVT Crossing on Branch B
   (`m0725_branchB_bracket`, `m0725_branchB_crossing_ivt`):**
   Certifies `σ_P(4.66°, B) = -34015433 / 891660711 < 0 < 11037623 / 173336970 = σ_P(4.68°, B)` with
   `ω_P > 67/100` at both endpoints, and proves that *if* a growth-rate curve `σ` is continuous on
   `[4.66°, 4.68°]` and matches those two endpoint values, then `σ(α_c) = 0` for some
   `α_c ∈ (4.66°, 4.68°)`.
3. **SFD Hurwitz Stabilization of Post-Onset Branch B (`4.68°`) and Branch C (`4.90°`) Modes
   (`m0725_sfd_stabilizes_B468_and_C490`):**
   Certifies that `(χ = 9/20, Δ = 8)` moves both `(σ_P, ω_P)` pairs into the open Hurwitz left
   half-plane.

## Scope (read before citing these theorems)

Every statement here is an implication. The hypotheses that tie it to the CFD operator are *assumed*,
not checked by Lean:

* `m0725_branchB_crossing_ivt` assumes a growth-rate function `σ` that is continuous on
  `[4.66°, 4.68°]` (`[233/50, 117/25]`) and takes the two tabulated Branch B endpoint values. Backward
  continuation from `4.68°` to `4.66°` supports that both endpoints lie on the same steady lift branch,
  but does not prove continuity of `σ` across the interval (and steady solutions on this discretisation
  are not unique over `4.62°–4.78°`, so `[4.66°, 4.68°]` is a sign change on Branch B, not a unique
  grid-independent onset angle).
* `audit_m0725_a480_certified_propagator_unstable_81920` assumes a diagonalisation `P = X Λ X⁻¹` with
  `κ(X) ≤ 10⁵` and a residual bound `‖P v - μ v‖ ≤ η_P`. Neither is verified in Lean; `κ(X)` of a
  strongly non-normal buffet operator is unknown and may exceed `10⁵`. `P` is the map the solver
  actually iterates (finite-differenced dual-time BDF2 steps with 40 four-level W inner cycles per
  step), which approximates the exact BDF2 propagator of `J` to the inner-iteration convergence level
  documented in `docs/extension-hopf/stage2-3-independent-audit.md` §2.
* Earlier pre-audit certificates on `[4.76°, 4.80°]` (which joined two distinct steady branches and
  used under-converged inner iterations) and a false-premise continuous-`J` certificate at `4.76°`
  (finding `C10`) have been removed.
-/

namespace SinghHopfFormal

/-- State-space dimension `N = 321 × 65 × 4 = 81,920` of the primary `321 × 65` NACA 0012 C-grid
(with `320 × 64 × 4` interior cell DOFs embedded in `81,920`). -/
abbrev NACA321DOF : ℕ := 81920

/-!
## Audit section (independently converged values, session `CLAUDE-39175c0a`, 2026-12-31)

Constants below are exported by `experiments/hopf_extension/run_audit_m0725_branches.py` to
`experiments/hopf_extension/audit_m0725_certificates.json` from the run
`M_∞ = 0.725, α = 4.80°` (Branch C), base flow `C_L = 0.64264`, `‖F(W*)‖ = 9.2 × 10⁻⁸`, propagator
`τ = 6 × 0.14`, **40 four-level W inner cycles per step** (inner-converged: 30 vs 60 cycles agree to
0.3 %), Krylov dimension 36:

* propagator Ritz value `μ_P = 0.96165857 + 0.60523442 i` (`|μ_P| = 1.13626`, i.e.
  `σ_P = 0.152078`, `ω_P = 0.668729`), Arnoldi residual `6.80 × 10⁻⁷` (rounded up to `7 × 10⁻⁷`);
* exact-Jacobian Rayleigh quotient on the same vector: `0.160688 ± 0.666915 i`.

The scope caveat above applies: the diagonalisation (`κ(X) ≤ 10⁵`) and residual hypotheses are assumed,
not verified in Lean.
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

/-!
## Per-branch `CONVERGED_INNER` (`4L-W × 40`) certificates (`naca0012_m0725_certificates.json`)

Rationals below match `rat_osc_sigma` and `rat_osc_omega` in
`experiments/hopf_extension/naca0012_m0725_certificates.json` for Branch B at `α = 4.66°` (`233/50`)
and `α = 4.68°` (`117/25`) and Branch C at `α = 4.90°` (`49/10`).
-/

noncomputable def sigma_m0725_B466 : ℝ := -34015433 / 891660711
noncomputable def omega_m0725_B466 : ℝ := 421948014 / 622795777
noncomputable def sigma_m0725_B468 : ℝ := 11037623 / 173336970
noncomputable def omega_m0725_B468 : ℝ := 646621687 / 932028694
noncomputable def sigma_m0725_C490 : ℝ := 16696531 / 79561172
noncomputable def omega_m0725_C490 : ℝ := 90253363 / 180800163

theorem m0725_branchB_bracket :
    sigma_m0725_B466 < 0 ∧ 0 < sigma_m0725_B468 ∧
    (67 / 100 : ℝ) < omega_m0725_B466 ∧ (67 / 100 : ℝ) < omega_m0725_B468 := by
  unfold sigma_m0725_B466 sigma_m0725_B468 omega_m0725_B466 omega_m0725_B468
  norm_num

theorem m0725_branchB_crossing_ivt (σ : ℝ → ℝ)
    (hcont : ContinuousOn σ (Set.Icc (233 / 50 : ℝ) (117 / 25 : ℝ)))
    (h466 : σ (233 / 50 : ℝ) = sigma_m0725_B466)
    (h468 : σ (117 / 25 : ℝ) = sigma_m0725_B468) :
    ∃ αc ∈ Set.Ioo (233 / 50 : ℝ) (117 / 25 : ℝ), σ αc = 0 := by
  have h0 : σ (233 / 50 : ℝ) < 0 := by rw [h466]; unfold sigma_m0725_B466; norm_num
  have h1 : 0 < σ (117 / 25 : ℝ) := by rw [h468]; unfold sigma_m0725_B468; norm_num
  exact intermediate_value_Ioo (by norm_num) hcont ⟨h0, h1⟩

theorem m0725_sfd_stabilizes_B468_and_C490 :
    (∀ s₁ s₂ : ℂ,
      (∀ s : ℂ, sfdCharPoly ⟨sigma_m0725_B468, omega_m0725_B468⟩ (9 / 20) 8 s = (s - s₁) * (s - s₂)) →
      s₁.re < 0 ∧ s₂.re < 0) ∧
    (∀ s₁ s₂ : ℂ,
      (∀ s : ℂ, sfdCharPoly ⟨sigma_m0725_C490, omega_m0725_C490⟩ (9 / 20) 8 s = (s - s₁) * (s - s₂)) →
      s₁.re < 0 ∧ s₂.re < 0) := by
  refine ⟨?_, ?_⟩
  · intro s₁ s₂ hroots
    rw [sfd_roots_hurwitz_iff (by unfold sigma_m0725_B468; norm_num) (by norm_num : (0 : ℝ) < 8) hroots]
    unfold sigma_m0725_B468 omega_m0725_B468
    norm_num
  · intro s₁ s₂ hroots
    rw [sfd_roots_hurwitz_iff (by unfold sigma_m0725_C490; norm_num) (by norm_num : (0 : ℝ) < 8) hroots]
    unfold sigma_m0725_C490 omega_m0725_C490
    norm_num

theorem m0725_audit_a480_rk5_amplifies :
    ∀ dt : ℝ, 0 < dt → dt ≤ (1 / 8 : ℝ) →
      1 < Complex.normSq (pRK5 ⟨dt * sigma_audit_a480, dt * omega_audit_a480⟩) := by
  intro dt hpos hle
  have hσ : 0 < sigma_audit_a480 := by unfold sigma_audit_a480; norm_num
  have hbound : (1 / 8 : ℝ) ≤ rk5HopfStepBound sigma_audit_a480 omega_audit_a480 := by
    unfold rk5HopfStepBound sigma_audit_a480 omega_audit_a480
    rw [abs_of_pos (by norm_num)]
    apply le_min <;> norm_num
  exact rk5_unstable_hopf_amplifies hσ hpos (le_trans hle hbound)

end SinghHopfFormal
