import Mathlib.Data.Complex.Basic
import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Tactic

/-!
# Theorem B: Selective Frequency Damping (SFD) Equilibrium Bijection & Exact Routh–Hurwitz Hopf Stabilization

This module formalizes both the continuous Åkervik et al. (2006) SFD system and the discrete
Jordi, Cotter & Sherwin (2014) Encapsulated SFD wrapper implemented in our C++20 RANS solver:

1. **Continuous SFD Equilibrium Bijection (`sfd_continuous_equilibrium_iff`):**
   `(F(w) - χ(w - w̄), Δ⁻¹(w - w̄)) = (0, 0) ↔ F(w) = 0 ∧ w̄ = w` for all `Δ > 0`.
2. **Encapsulated SFD Zero-Splitting-Error Bijection (`encapsulated_sfd_fixed_point_iff`):**
   For any solver step map `M : V → V` and any `χ > 0, Δ > 0, Δτ > 0`, the exact `2 × 2`
   exponential SFD filter preserves fixed points identically:
   `S_SFD(w*, w̄*) = (w*, w̄*) ↔ M(w*) = w* ∧ w̄* = w*`.
3. **Exact Complex-Quadratic Routh–Hurwitz Hopf Stabilization (`sfd_roots_hurwitz_iff`):**
   For any mode `λ = σ + i ω` (`σ ≥ 0`) of `J` and filter width `Δ > 0`, the characteristic
   roots `(s₁, s₂)` of the `2 × 2` block SFD mode matrix `B(λ, χ, Δ)` both lie strictly in the
   open left half-plane (`Re s₁ < 0 ∧ Re s₂ < 0`) **if and only if**:
   `σ < χ ∧ σ (χ + Δ⁻¹ - σ)² < ω² (χ - σ)`.
4. **Real-Mode No-Go Theorem (`sfd_real_mode_not_stabilizable`):**
   When `ω = 0` and `σ ≥ 0`, no `(χ, Δ > 0)` can stabilize both roots of `B(σ, χ, Δ)` into the
   open left half-plane, explaining why oscillatory Hopf modes (`ω > 0`) are stabilized by SFD
   whereas static pitchfork/transcritical folds (`ω = 0`) require Newton–Krylov (`JFNK`).
5. **C++20 Physical-Time SFD Parameter Certification (`cpp_phys_sfd_certifies_hopf_window`):**
   Certifies that our C++20 physical-time SFD parameters `(χ = 1/4, Δ = 6)` strictly stabilize
   every unstable shock-buffet Hopf eigenvalue in `0 ≤ σ ≤ 1/5`, `|ω| ≥ 3/5`.
-/

namespace SinghHopfFormal

section EquilibriumBijection

variable {V : Type*} [AddCommGroup V] [Module ℝ V]

/-- Continuous Selective Frequency Damping vector field on `(w, w̄) ∈ V × V`. -/
noncomputable def sfdContinuousRHS (F : V → V) (χ Δ : ℝ) (w wBar : V) : V × V :=
  (F w - χ • (w - wBar), (1 / Δ) • (w - wBar))

/-- Theorem B(i-a): Continuous SFD equilibria correspond bijectively to steady solutions `F(w*) = 0`
with `w̄* = w*`, independent of `χ` and for every `Δ ≠ 0`. -/
theorem sfd_continuous_equilibrium_iff (F : V → V) (χ Δ : ℝ) (hΔ : Δ ≠ 0) (w wBar : V) :
    sfdContinuousRHS F χ Δ w wBar = (0, 0) ↔ F w = 0 ∧ wBar = w := by
  unfold sfdContinuousRHS
  rw [Prod.mk.injEq]
  have hinv : (1 / Δ : ℝ) ≠ 0 := one_div_ne_zero hΔ
  constructor
  · rintro ⟨h1, h2⟩
    have hdiff : w - wBar = 0 := (smul_eq_zero.mp h2).resolve_left hinv
    have heq : wBar = w := (sub_eq_zero.mp hdiff).symm
    rw [hdiff, smul_zero, sub_zero] at h1
    exact ⟨h1, heq⟩
  · rintro ⟨hF, heq⟩
    subst heq
    simp [hF]

/-- Discrete Encapsulated SFD step (Jordi, Cotter & Sherwin 2014) wrapping any solver step map
`M : V → V` over pseudo-time or physical-time increment `dtau > 0`. -/
noncomputable def encapsulatedSFDStep (M : V → V) (χ Δ dtau : ℝ) (state : V × V) : V × V :=
  let w := state.1
  let wBar := state.2
  let wTilde := M w
  let sumRate := χ + 1 / Δ
  let e0 := Real.exp (-sumRate * dtau)
  let θχ := χ / sumRate
  let θΔ := (1 / Δ) / sumRate
  (wTilde - (θχ * (1 - e0)) • (wTilde - wBar),
   wBar + (θΔ * (1 - e0)) • (wTilde - wBar))

/-- Theorem B(i-b): Discrete Encapsulated SFD has zero time-splitting error—for every
`χ > 0, Δ > 0, dtau > 0`, fixed points of `encapsulatedSFDStep` are identically fixed points of `M`
paired with `w̄* = w*`. -/
theorem encapsulated_sfd_fixed_point_iff (M : V → V) {χ Δ dtau : ℝ}
    (hχ : 0 < χ) (hΔ : 0 < Δ) (hdt : 0 < dtau) (w wBar : V) :
    encapsulatedSFDStep M χ Δ dtau (w, wBar) = (w, wBar) ↔ M w = w ∧ wBar = w := by
  unfold encapsulatedSFDStep
  dsimp only
  rw [Prod.mk.injEq]
  have hinvΔ : 0 < 1 / Δ := one_div_pos.mpr hΔ
  have hsum : 0 < χ + 1 / Δ := add_pos hχ hinvΔ
  have hexp_lt : Real.exp (-(χ + 1 / Δ) * dtau) < 1 := by
    rw [Real.exp_lt_one_iff]
    nlinarith
  have h1me0 : 0 < 1 - Real.exp (-(χ + 1 / Δ) * dtau) := sub_pos.mpr hexp_lt
  have hθΔ_pos : 0 < (1 / Δ) / (χ + 1 / Δ) := div_pos hinvΔ hsum
  have hcΔ_ne : ((1 / Δ) / (χ + 1 / Δ) * (1 - Real.exp (-(χ + 1 / Δ) * dtau))) ≠ 0 :=
    ne_of_gt (mul_pos hθΔ_pos h1me0)
  constructor
  · rintro ⟨h1, h2⟩
    have h2' : ((1 / Δ) / (χ + 1 / Δ) * (1 - Real.exp (-(χ + 1 / Δ) * dtau))) • (M w - wBar) = 0 := by
      have := congr_arg (fun x => x - wBar) h2
      simpa [add_sub_cancel_left] using this
    have hdiff : M w - wBar = 0 := (smul_eq_zero.mp h2').resolve_left hcΔ_ne
    rw [hdiff, smul_zero, sub_zero] at h1
    have hwBar : wBar = M w := (sub_eq_zero.mp hdiff).symm
    rw [h1] at hwBar
    exact ⟨h1, hwBar⟩
  · rintro ⟨hM, hwBar⟩
    rw [hM, hwBar]
    simp

end EquilibriumBijection

/-- Block `2 × 2` continuous SFD matrix acting on an eigenspace `J v = λ v`. -/
noncomputable def sfdModeMatrix (lam : ℂ) (χ Δ : ℝ) : Matrix (Fin 2) (Fin 2) ℂ :=
  !![lam - (χ : ℂ), (χ : ℂ);
     (1 / Δ : ℝ), (-(1 / Δ : ℝ) : ℂ)]

/-- Characteristic polynomial `s² + (χ + Δ⁻¹ - λ) s - Δ⁻¹ λ` of `sfdModeMatrix`. -/
noncomputable def sfdCharPoly (lam : ℂ) (χ Δ : ℝ) (s : ℂ) : ℂ :=
  s ^ 2 + (((χ + 1 / Δ : ℝ) : ℂ) - lam) * s - ((1 / Δ : ℝ) : ℂ) * lam

/-- Determinant identity confirming `sfdCharPoly` is the exact characteristic polynomial of `sfdModeMatrix`. -/
theorem det_sub_sfdModeMatrix (lam : ℂ) (χ Δ : ℝ) (s : ℂ) :
    (s • (1 : Matrix (Fin 2) (Fin 2) ℂ) - sfdModeMatrix lam χ Δ).det =
      sfdCharPoly lam χ Δ s := by
  unfold sfdModeMatrix sfdCharPoly
  simp [Matrix.det_fin_two]
  ring

/-- Elementary constructive complex square root via `Real.sqrt`, avoiding heavy Galois imports. -/
noncomputable def complexSqrt (z : ℂ) : ℂ :=
  let r := Real.sqrt (z.re ^ 2 + z.im ^ 2)
  let u := Real.sqrt ((r + z.re) / 2)
  let v := (if 0 ≤ z.im then (1 : ℝ) else -1) * Real.sqrt ((r - z.re) / 2)
  ⟨u, v⟩

theorem complexSqrt_sq (z : ℂ) : (complexSqrt z) ^ 2 = z := by
  unfold complexSqrt
  dsimp only
  set r := Real.sqrt (z.re ^ 2 + z.im ^ 2) with hr_def
  have hr_sq : r ^ 2 = z.re ^ 2 + z.im ^ 2 := Real.sq_sqrt (by positivity)
  have h_abs_le : |z.re| ≤ r := by
    rw [← Real.sqrt_sq_eq_abs]
    apply Real.sqrt_le_sqrt
    linarith [sq_nonneg z.im]
  have h_plus : 0 ≤ (r + z.re) / 2 := by
    have := neg_abs_le z.re
    linarith
  have h_minus : 0 ≤ (r - z.re) / 2 := by
    have := le_abs_self z.re
    linarith
  have hu_sq : (Real.sqrt ((r + z.re) / 2)) ^ 2 = (r + z.re) / 2 := Real.sq_sqrt h_plus
  have hv0_sq : (Real.sqrt ((r - z.re) / 2)) ^ 2 = (r - z.re) / 2 := Real.sq_sqrt h_minus
  have hprod : Real.sqrt ((r + z.re) / 2) * Real.sqrt ((r - z.re) / 2) = |z.im| / 2 := by
    rw [← Real.sqrt_mul h_plus]
    have hmul : ((r + z.re) / 2) * ((r - z.re) / 2) = (z.im / 2) ^ 2 := by
      nlinarith [hr_sq]
    rw [hmul, Real.sqrt_sq_eq_abs, abs_div, abs_of_pos (by norm_num : (0 : ℝ) < 2)]
  apply Complex.ext
  · rw [sq, Complex.mul_re]
    dsimp only
    by_cases h : 0 ≤ z.im
    · rw [if_pos h]
      nlinarith [hu_sq, hv0_sq]
    · rw [if_neg h]
      nlinarith [hu_sq, hv0_sq]
  · rw [sq, Complex.mul_im]
    dsimp only
    by_cases h : 0 ≤ z.im
    · rw [if_pos h]
      have habs : |z.im| = z.im := abs_of_nonneg h
      linarith [hprod, habs]
    · rw [if_neg h]
      have hlt : z.im < 0 := not_le.mp h
      have habs : |z.im| = -z.im := abs_of_neg hlt
      linarith [hprod, habs]

/-- Every SFD characteristic polynomial factors over `ℂ` into two linear factors `(s - s₁)(s - s₂)`. -/
theorem sfdCharPoly_exists_roots (lam : ℂ) (χ Δ : ℝ) :
    ∃ s₁ s₂ : ℂ, ∀ s : ℂ, sfdCharPoly lam χ Δ s = (s - s₁) * (s - s₂) := by
  let b : ℂ := ((χ + 1 / Δ : ℝ) : ℂ) - lam
  let c : ℂ := -((1 / Δ : ℝ) : ℂ) * lam
  let d : ℂ := complexSqrt (b ^ 2 - 4 * c)
  have hd : d ^ 2 = b ^ 2 - 4 * c := complexSqrt_sq (b ^ 2 - 4 * c)
  refine ⟨(-b + d) / 2, (-b - d) / 2, ?_⟩
  intro s
  unfold sfdCharPoly
  have hkey : (s - (-b + d) / 2) * (s - (-b - d) / 2) = s ^ 2 + b * s + (b ^ 2 - d ^ 2) / 4 := by
    ring
  rw [hkey, hd]
  dsimp only [b, c]
  ring

/-- Theorem B(ii): Exact necessary and sufficient Routh–Hurwitz Hopf-stabilization conditions for SFD.
For any neutral or unstable physical eigenvalue `λ = σ + i ω` (`σ ≥ 0`), any filter width `Δ > 0`,
and any complex roots `(s₁, s₂)` of `sfdCharPoly ⟨σ, ω⟩ χ Δ`, both SFD eigenvalues lie strictly in
the Hurwitz left half-plane (`Re s₁ < 0 ∧ Re s₂ < 0`) **if and only if**:
`σ < χ ∧ σ * (χ + 1 / Δ - σ)² < ω² * (χ - σ)`. -/
theorem sfd_roots_hurwitz_iff {σ ω χ Δ : ℝ} {s₁ s₂ : ℂ}
    (hσ : 0 ≤ σ) (hΔ : 0 < Δ)
    (hroots : ∀ s : ℂ, sfdCharPoly ⟨σ, ω⟩ χ Δ s = (s - s₁) * (s - s₂)) :
    (s₁.re < 0 ∧ s₂.re < 0) ↔
      (σ < χ ∧ σ * (χ + 1 / Δ - σ) ^ 2 < ω ^ 2 * (χ - σ)) := by
  have h0 := hroots 0
  have h1 := hroots 1
  unfold sfdCharPoly at h0 h1
  set u₁ : ℝ := -s₁.re
  set v₁ : ℝ := s₁.im
  set u₂ : ℝ := -s₂.re
  set v₂ : ℝ := s₂.im
  have hs1 : s₁ = ⟨-u₁, v₁⟩ := by apply Complex.ext <;> simp [u₁, v₁]
  have hs2 : s₂ = ⟨-u₂, v₂⟩ := by apply Complex.ext <;> simp [u₂, v₂]
  have h0_re := congr_arg Complex.re h0
  have h0_im := congr_arg Complex.im h0
  have h1_re := congr_arg Complex.re h1
  have h1_im := congr_arg Complex.im h1
  rw [hs1, hs2] at h0_re h0_im h1_re h1_im
  simp [Complex.mul_re, Complex.mul_im] at h0_re h0_im h1_re h1_im
  have hv_sum_re : u₁ + u₂ = χ + Δ⁻¹ - σ := by linarith
  have hv_sum_im : v₁ + v₂ = ω := by linarith
  have hv_prod_re : u₁ * u₂ - v₁ * v₂ = -(Δ⁻¹ * σ) := by linarith
  have hv_prod_im : u₁ * v₂ + u₂ * v₁ = Δ⁻¹ * ω := by linarith
  have h_bilharz :
      u₁ * u₂ * ((u₁ + u₂) ^ 2 + (v₁ - v₂) ^ 2) =
        (1 / Δ) * (ω ^ 2 * (χ - σ) - σ * (χ + 1 / Δ - σ) ^ 2) := by
    simp only [one_div]
    calc
      u₁ * u₂ * ((u₁ + u₂) ^ 2 + (v₁ - v₂) ^ 2)
          = (u₁ + u₂) ^ 2 * (u₁ * u₂ - v₁ * v₂) +
            (u₁ + u₂) * (v₁ + v₂) * (u₁ * v₂ + u₂ * v₁) -
            (u₁ * v₂ + u₂ * v₁) ^ 2 := by ring
      _ = (χ + Δ⁻¹ - σ) ^ 2 * (-(Δ⁻¹ * σ)) +
            (χ + Δ⁻¹ - σ) * ω * (Δ⁻¹ * ω) -
            (Δ⁻¹ * ω) ^ 2 := by
          rw [hv_sum_re, hv_sum_im, hv_prod_re, hv_prod_im]
      _ = Δ⁻¹ * (ω ^ 2 * (χ - σ) - σ * (χ + Δ⁻¹ - σ) ^ 2) := by ring
  have hinvΔ : 0 < 1 / Δ := one_div_pos.mpr hΔ
  constructor
  · rintro ⟨hr1, hr2⟩
    have hu1 : 0 < u₁ := neg_pos.mpr hr1
    have hu2 : 0 < u₂ := neg_pos.mpr hr2
    have h_lhs_pos : 0 < u₁ * u₂ * ((u₁ + u₂) ^ 2 + (v₁ - v₂) ^ 2) := by
      have h_sq_pos : 0 < (u₁ + u₂) ^ 2 + (v₁ - v₂) ^ 2 := by
        have : 0 < u₁ + u₂ := add_pos hu1 hu2
        positivity
      exact mul_pos (mul_pos hu1 hu2) h_sq_pos
    rw [h_bilharz] at h_lhs_pos
    have h_diff_pos : 0 < ω ^ 2 * (χ - σ) - σ * (χ + 1 / Δ - σ) ^ 2 :=
      (mul_pos_iff_of_pos_left hinvΔ).mp h_lhs_pos
    have h_ineq : σ * (χ + 1 / Δ - σ) ^ 2 < ω ^ 2 * (χ - σ) := sub_pos.mp h_diff_pos
    have h_nonneg_lhs : 0 ≤ σ * (χ + 1 / Δ - σ) ^ 2 := by positivity
    have h_om_chi_pos : 0 < ω ^ 2 * (χ - σ) := lt_of_le_of_lt h_nonneg_lhs h_ineq
    have h_chi_gt : σ < χ := by
      by_contra hle
      push_neg at hle
      have h_nonpos : ω ^ 2 * (χ - σ) ≤ 0 :=
        mul_nonpos_of_nonneg_of_nonpos (sq_nonneg ω) (by linarith)
      linarith
    exact ⟨h_chi_gt, h_ineq⟩
  · rintro ⟨h_chi_gt, h_ineq⟩
    have h_sum_pos : 0 < u₁ + u₂ := by
      have hinv' : 0 < Δ⁻¹ := inv_pos.mpr hΔ
      rw [hv_sum_re]
      linarith
    have h_rhs_pos : 0 < (1 / Δ) * (ω ^ 2 * (χ - σ) - σ * (χ + 1 / Δ - σ) ^ 2) :=
      mul_pos hinvΔ (sub_pos.mpr h_ineq)
    rw [← h_bilharz] at h_rhs_pos
    have h_sq_pos : 0 < (u₁ + u₂) ^ 2 + (v₁ - v₂) ^ 2 := by positivity
    have h_prod_pos : 0 < u₁ * u₂ := (mul_pos_iff_of_pos_right h_sq_pos).mp h_rhs_pos
    have hu1 : 0 < u₁ := by
      by_contra hle
      push_neg at hle
      have hu2 : 0 < u₂ := by linarith
      have : u₁ * u₂ ≤ 0 := mul_nonpos_of_nonpos_of_nonneg hle (le_of_lt hu2)
      linarith
    have hu2 : 0 < u₂ := by
      by_contra hle
      push_neg at hle
      have : u₁ * u₂ ≤ 0 := mul_nonpos_of_nonneg_of_nonpos (le_of_lt hu1) hle
      linarith
    exact ⟨by dsimp [u₁] at hu1; linarith, by dsimp [u₂] at hu2; linarith⟩

/-- Theorem B(iii): Real-Mode No-Go Corollary.
No SFD parameters `(χ, Δ > 0)` can stabilize a purely real neutral or unstable eigenvalue
(`ω = 0, σ ≥ 0`) into the open left half-plane. -/
theorem sfd_real_mode_not_stabilizable {σ χ Δ : ℝ} {s₁ s₂ : ℂ}
    (hσ : 0 ≤ σ) (hΔ : 0 < Δ)
    (hroots : ∀ s : ℂ, sfdCharPoly ⟨σ, 0⟩ χ Δ s = (s - s₁) * (s - s₂)) :
    ¬ (s₁.re < 0 ∧ s₂.re < 0) := by
  rw [sfd_roots_hurwitz_iff hσ hΔ hroots]
  rintro ⟨_, hineq⟩
  have h0 : (0 : ℝ) ^ 2 * (χ - σ) = 0 := by ring
  rw [h0] at hineq
  have hnonneg : 0 ≤ σ * (χ + 1 / Δ - σ) ^ 2 := by positivity
  linarith

/-- Theorem B(iv): Machine-checked certification of our C++20 physical-time SFD parameters
`(χ = 1/4, Δ = 6)` across the NACA 0012 transonic shock-buffet Hopf window
(`0 ≤ σ ≤ 1/5`, `|ω| ≥ 3/5`, covering `M = 0.725, α = 4.80°` where `σ ≈ 0.168, ω ≈ 0.671`). -/
theorem cpp_phys_sfd_certifies_hopf_window {σ ω : ℝ} {s₁ s₂ : ℂ}
    (hσ0 : 0 ≤ σ) (hσ1 : σ ≤ 1 / 5) (hω : 3 / 5 ≤ |ω|)
    (hroots : ∀ s : ℂ, sfdCharPoly ⟨σ, ω⟩ (1 / 4) 6 s = (s - s₁) * (s - s₂)) :
    s₁.re < 0 ∧ s₂.re < 0 := by
  rw [sfd_roots_hurwitz_iff hσ0 (by norm_num : (0 : ℝ) < 6) hroots]
  refine ⟨by linarith, ?_⟩
  have hω2 : (9 / 25 : ℝ) ≤ ω ^ 2 := by
    have hsq : (3 / 5 : ℝ) ^ 2 ≤ |ω| ^ 2 := sq_le_sq' (by linarith [abs_nonneg ω]) hω
    rw [sq_abs] at hsq
    linarith
  have h_chi_sub : (1 / 20 : ℝ) ≤ 1 / 4 - σ := by linarith
  have h_rhs_lb : (9 / 500 : ℝ) ≤ ω ^ 2 * (1 / 4 - σ) := by nlinarith
  have h_cubic :
      (125 / 11664 : ℝ) - σ * (1 / 4 + 1 / (6 : ℝ) - σ) ^ 2 =
        (σ - 5 / 36) ^ 2 * (5 / 9 - σ) := by
    ring
  have h_cubic_nn : 0 ≤ (σ - 5 / 36) ^ 2 * (5 / 9 - σ) :=
    mul_nonneg (sq_nonneg _) (by linarith)
  linarith

end SinghHopfFormal
