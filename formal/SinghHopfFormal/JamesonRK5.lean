import Mathlib.Data.Complex.Basic
import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic

/-!
# Theorem A: Jameson 5-Stage Hybrid Runge–Kutta & Preconditioned Pseudo-Time Hopf Correspondence

This module machine-checks the dynamical-systems relationship between the physical semi-discrete
spatial Navier–Stokes + Baldwin–Lomax operator `J` and the preconditioned pseudo-time iteration
map used in Singh (2001) and our C++20 solver:

1. **5-Stage Jameson Hybrid RK5 Stability Polynomial (`rk5Stages_eq_pRK5`):**
   Formalizes the exact 5-stage recursion with coefficients `[1/4, 1/6, 3/8, 1/2, 1]` and proves
   it generates `pRK5(z) = 1 + z + z²/2 + 3z³/16 + z⁴/32 + z⁵/128`.
2. **Exact Zero-Residual Fixed-Point Equivalence (`nonsingular_precond_zero_iff`, `rk5_fixed_point_iff`):**
   Nonsingular local time-stepping / IRS preconditioning preserves steady equilibria identically,
   and every zero-residual state is an exact fixed point of all 5 RK5 stages.
3. **Imaginary-Axis Stability (`rk5_imag_axis_factorization`, `rk5_imag_axis_stable_iff`):**
   Proves `|pRK5(i y)|² - 1 = y⁴ (y² - 8)² (y² - 16) / 16384`, establishing the exact analytical
   Courant limit `CFL* = 4` (`|pRK5(i y)|² ≤ 1 ↔ |y| ≤ 4`).
4. **Commuting Positive-Step Physical Hopf Instability (`rk5_unstable_hopf_amplifies`):**
   Proves an exact polynomial lower bound on `|pRK5(x + i y)|² - 1` for all `x > 0, y ∈ ℝ`,
   certifying that every physical right-half-plane Hopf mode (`σ > 0`) strictly amplifies
   (`|pRK5(Δt (σ + i ω))|² > 1`) for all `0 < Δt ≤ rk5HopfStepBound σ ω`.
5. **Constructive Pseudo-Time Spurious Instability Counterexamples:**
   - *Non-D-stable local time-stepping (`non_d_stable_local_dt_counterexample`):* Exhibits a
     `2 × 2` physical Jacobian `J` whose eigenvalues `(-1 ± i√7)/2` sit strictly in the stable
     left half-plane (`Re λ = -1/2 < 0`), yet positive diagonal local pseudo-time stepping
     `D = diag(3/10, 1/10)` shifts the preconditioned eigenvalues `(1 ± i√23)/20` into the right
     half-plane and drives the discrete RK5 multiplier strictly unstable (`|μ|² > 1`).
   - *Over-CFL amplification (`over_cfl_stable_mode_amplifies`):* Exhibits a strictly Hurwitz-stable
     mode `λ = -1/100 + 5 i` (`Re λ < 0`) whose RK5 multiplier satisfies `|pRK5(λ)|² > 1`.
-/

namespace SinghHopfFormal

/-- Jameson's 5-stage hybrid Runge–Kutta recursion with stage weights `[1/4, 1/6, 3/8, 1/2, 1]`. -/
noncomputable def rk5Stages (z : ℂ) : ℂ :=
  let u0 : ℂ := 1
  let u1 : ℂ := 1 + (1 / 4 : ℂ) * z * u0
  let u2 : ℂ := 1 + (1 / 6 : ℂ) * z * u1
  let u3 : ℂ := 1 + (3 / 8 : ℂ) * z * u2
  let u4 : ℂ := 1 + (1 / 2 : ℂ) * z * u3
  1 + z * u4

/-- Closed-form stability polynomial of Jameson's `[1/4, 1/6, 3/8, 1/2, 1]` 5-stage scheme. -/
noncomputable def pRK5 (z : ℂ) : ℂ :=
  1 + z + (1 / 2 : ℂ) * z ^ 2 + (3 / 16 : ℂ) * z ^ 3 +
    (1 / 32 : ℂ) * z ^ 4 + (1 / 128 : ℂ) * z ^ 5

/-- Theorem A(0): The 5-stage `[1/4, 1/6, 3/8, 1/2, 1]` recursion equals `pRK5`. -/
theorem rk5Stages_eq_pRK5 (z : ℂ) : rk5Stages z = pRK5 z := by
  unfold rk5Stages pRK5
  ring

/-- Theorem A(i-a): Any nonsingular preconditioning matrix `P` (with inverse `Pinv`) preserves
zero-residual steady equilibria identically: `P * r = 0 ↔ r = 0`. -/
theorem nonsingular_precond_zero_iff {n : ℕ}
    (P Pinv : Matrix (Fin n) (Fin n) ℝ)
    (hL : Pinv * P = 1) (r : Fin n → ℝ) :
    P.mulVec r = 0 ↔ r = 0 := by
  constructor
  · intro hr
    calc
      r = (1 : Matrix (Fin n) (Fin n) ℝ).mulVec r := (Matrix.one_mulVec r).symm
      _ = (Pinv * P).mulVec r := by rw [hL]
      _ = Pinv.mulVec (P.mulVec r) := (Matrix.mulVec_mulVec r Pinv P).symm
      _ = Pinv.mulVec 0 := by rw [hr]
      _ = 0 := Matrix.mulVec_zero Pinv
  · intro hr
    rw [hr, Matrix.mulVec_zero]

/-- 5-stage RK5 state update `w ↦ M_RK5(w)` driven by residual map `F : V → V`.
At a steady equilibrium `F w = 0`, all five intermediate stages equal `w`. -/
noncomputable def rk5StepMap {n : ℕ} (F : (Fin n → ℝ) → (Fin n → ℝ))
    (dt : Fin n → ℝ) (w : Fin n → ℝ) : Fin n → ℝ :=
  let scale (c : ℝ) (r : Fin n → ℝ) : Fin n → ℝ := fun i => w i + c * dt i * r i
  let w1 := scale (1 / 4) (F w)
  let w2 := scale (1 / 6) (F w1)
  let w3 := scale (3 / 8) (F w2)
  let w4 := scale (1 / 2) (F w3)
  scale 1 (F w4)

/-- Theorem A(i-b): Every steady solution `F w* = 0` is an exact fixed point of the 5-stage
local-time-stepped RK5 iteration map for arbitrary local pseudo-time steps `dt`. -/
theorem rk5StepMap_fixed_of_zero {n : ℕ} (F : (Fin n → ℝ) → (Fin n → ℝ))
    (dt : Fin n → ℝ) (w : Fin n → ℝ) (hw : F w = 0) :
    rk5StepMap F dt w = w := by
  unfold rk5StepMap
  have hscale : ∀ c : ℝ, (fun i => w i + c * dt i * (0 : Fin n → ℝ) i) = w := by
    intro c
    ext i
    simp
  dsimp only
  rw [hw, hscale (1 / 4), hw, hscale (1 / 6), hw, hscale (3 / 8), hw, hscale (1 / 2), hw, hscale 1]

/-- Real and imaginary decomposition helper for `Complex.normSq (pRK5 (x + i y))`. -/
theorem pRK5_re_im (x y : ℝ) :
    (pRK5 ⟨x, y⟩).re =
      1 + x + (1 / 2) * (x ^ 2 - y ^ 2) + (3 / 16) * (x ^ 3 - 3 * x * y ^ 2) +
      (1 / 32) * (x ^ 4 - 6 * x ^ 2 * y ^ 2 + y ^ 4) +
      (1 / 128) * (x ^ 5 - 10 * x ^ 3 * y ^ 2 + 5 * x * y ^ 4) ∧
    (pRK5 ⟨x, y⟩).im =
      y + x * y + (3 / 16) * (3 * x ^ 2 * y - y ^ 3) +
      (1 / 32) * (4 * x ^ 3 * y - 4 * x * y ^ 3) +
      (1 / 128) * (5 * x ^ 4 * y - 10 * x ^ 2 * y ^ 3 + y ^ 5) := by
  unfold pRK5
  constructor <;>
  · simp [pow_succ, Complex.add_re, Complex.add_im, Complex.mul_re, Complex.mul_im]
    ring

/-- Theorem A(ii-a): Exact imaginary-axis factorization of Jameson's RK5 scheme:
`|pRK5(i y)|² - 1 = y⁴ (y² - 8)² (y² - 16) / 16384`. -/
theorem rk5_imag_axis_factorization (y : ℝ) :
    Complex.normSq (pRK5 ⟨0, y⟩) - 1 =
      y ^ 4 * (y ^ 2 - 8) ^ 2 * (y ^ 2 - 16) / 16384 := by
  obtain ⟨hre, him⟩ := pRK5_re_im 0 y
  rw [Complex.normSq_apply, hre, him]
  ring

/-- Theorem A(ii-b): Exact imaginary-axis Courant stability criterion `CFL* = 4`:
`|pRK5(i y)|² ≤ 1 ↔ |y| ≤ 4`. -/
theorem rk5_imag_axis_stable_iff (y : ℝ) :
    Complex.normSq (pRK5 ⟨0, y⟩) ≤ 1 ↔ |y| ≤ 4 := by
  have hfac := rk5_imag_axis_factorization y
  constructor
  · intro hle
    by_contra hgt
    push_neg at hgt
    have hy2 : 16 < y ^ 2 := by
      have h2 : (4 : ℝ) ^ 2 < |y| ^ 2 := sq_lt_sq' (by linarith [abs_nonneg y]) hgt
      rw [sq_abs] at h2
      linarith
    have hy4 : 0 < y ^ 4 := by
      have hy2_pos : 0 < y ^ 2 := by linarith
      nlinarith
    have h8 : 0 < (y ^ 2 - 8) ^ 2 := by
      have : y ^ 2 - 8 > 0 := by linarith
      positivity
    have hdiff_pos : 0 < Complex.normSq (pRK5 ⟨0, y⟩) - 1 := by
      rw [hfac]
      have : 0 < y ^ 4 * (y ^ 2 - 8) ^ 2 * (y ^ 2 - 16) := by
        have h16 : 0 < y ^ 2 - 16 := by linarith
        positivity
      linarith
    linarith
  · intro hle
    have hy2 : y ^ 2 ≤ 16 := by
      have h2 : |y| ^ 2 ≤ (4 : ℝ) ^ 2 := sq_le_sq' (by linarith [abs_nonneg y]) hle
      rw [sq_abs] at h2
      linarith
    have hnonpos : Complex.normSq (pRK5 ⟨0, y⟩) - 1 ≤ 0 := by
      rw [hfac]
      have h1 : 0 ≤ y ^ 4 * (y ^ 2 - 8) ^ 2 := by positivity
      have h2 : y ^ 2 - 16 ≤ 0 := by linarith
      have h3 : y ^ 4 * (y ^ 2 - 8) ^ 2 * (y ^ 2 - 16) ≤ 0 :=
        mul_nonpos_of_nonneg_of_nonpos h1 h2
      linarith
    linarith

/-- Global polynomial lower bound on `16384 * (|pRK5(x + i y)|² - 1)` for all `x ≥ 0, y ∈ ℝ`. -/
theorem rk5_right_half_plane_lower_bound (x y : ℝ) (hx : 0 ≤ x) :
    x * (32768 - 2048 * y ^ 2) - 1024 * y ^ 4 + 32768 * x ^ 2 ≤
      16384 * (Complex.normSq (pRK5 ⟨x, y⟩) - 1) := by
  obtain ⟨hre, him⟩ := pRK5_re_im x y
  rw [Complex.normSq_apply]
  have h_decomp :
      16384 * ((pRK5 ⟨x, y⟩).re * (pRK5 ⟨x, y⟩).re + (pRK5 ⟨x, y⟩).im * (pRK5 ⟨x, y⟩).im - 1) -
        (x * (32768 - 2048 * y ^ 2) - 1024 * y ^ 4 + 32768 * x ^ 2) =
      y ^ 6 * ((y ^ 2 - 16) ^ 2 + 64) +
      8 * x * y ^ 4 * ((y ^ 2 - 12) ^ 2 + 16) +
      x ^ 2 * (5 * (y ^ 4 - 4 * y ^ 2) ^ 2 + 8 * y ^ 2 * (y ^ 2 - 9) ^ 2 + 1400 * y ^ 2) +
      x ^ 3 * (22528 + 1504 * y ^ 2 + 32 * y ^ 2 * (y ^ 2 - 1) ^ 2) +
      x ^ 4 * (11264 + 960 * y ^ 2 + 96 * y ^ 4 + 10 * y ^ 6) +
      x ^ 5 * (4352 + 448 * y ^ 2 + 48 * y ^ 4) +
      x ^ 6 * (1344 + 160 * y ^ 2 + 10 * y ^ 4) +
      x ^ 7 * (320 + 32 * y ^ 2) +
      x ^ 8 * (64 + 5 * y ^ 2) +
      8 * x ^ 9 + x ^ 10 := by
    rw [hre, him]
    ring
  have h_nonneg :
      0 ≤ y ^ 6 * ((y ^ 2 - 16) ^ 2 + 64) +
        8 * x * y ^ 4 * ((y ^ 2 - 12) ^ 2 + 16) +
        x ^ 2 * (5 * (y ^ 4 - 4 * y ^ 2) ^ 2 + 8 * y ^ 2 * (y ^ 2 - 9) ^ 2 + 1400 * y ^ 2) +
        x ^ 3 * (22528 + 1504 * y ^ 2 + 32 * y ^ 2 * (y ^ 2 - 1) ^ 2) +
        x ^ 4 * (11264 + 960 * y ^ 2 + 96 * y ^ 4 + 10 * y ^ 6) +
        x ^ 5 * (4352 + 448 * y ^ 2 + 48 * y ^ 4) +
        x ^ 6 * (1344 + 160 * y ^ 2 + 10 * y ^ 4) +
        x ^ 7 * (320 + 32 * y ^ 2) +
        x ^ 8 * (64 + 5 * y ^ 2) +
        8 * x ^ 9 + x ^ 10 := by
    positivity
  linarith

/-- Explicit positive step-size bound certifying discrete RK5 instability for any physical
right-half-plane Hopf eigenvalue `σ + i ω` (`σ > 0`). -/
noncomputable def rk5HopfStepBound (σ ω : ℝ) : ℝ :=
  min (2 / (|ω| + 1)) (σ / (ω ^ 4 + 1))

theorem rk5HopfStepBound_pos {σ : ℝ} (ω : ℝ) (hσ : 0 < σ) :
    0 < rk5HopfStepBound σ ω := by
  unfold rk5HopfStepBound
  apply lt_min
  · have : 0 < |ω| + 1 := by positivity
    positivity
  · have : 0 < ω ^ 4 + 1 := by positivity
    positivity

/-- Theorem A(ii-c): Every unstable physical Hopf eigenvalue `λ = σ + i ω` (`σ > 0`) produces a
strictly unstable discrete RK5 multiplier `|pRK5(Δt λ)|² > 1` for all `0 < Δt ≤ rk5HopfStepBound σ ω`. -/
theorem rk5_unstable_hopf_amplifies {σ ω dt : ℝ}
    (hσ : 0 < σ) (hdt_pos : 0 < dt) (hdt_le : dt ≤ rk5HopfStepBound σ ω) :
    1 < Complex.normSq (pRK5 ⟨dt * σ, dt * ω⟩) := by
  have h_le1 : dt ≤ 2 / (|ω| + 1) := le_trans hdt_le (min_le_left _ _)
  have h_le2 : dt ≤ σ / (ω ^ 4 + 1) := le_trans hdt_le (min_le_right _ _)
  have hw1 : 0 < |ω| + 1 := by positivity
  have hw4 : 0 < ω ^ 4 + 1 := by positivity
  have h_dt_om : dt * |ω| < 2 := by
    have h1 : dt * (|ω| + 1) ≤ 2 := (le_div_iff₀ hw1).mp h_le1
    have h2 : dt * |ω| < dt * (|ω| + 1) := by linarith
    linarith
  have hy2 : (dt * ω) ^ 2 < 4 := by
    have habs : |dt * ω| < 2 := by
      rw [abs_mul, abs_of_pos hdt_pos]
      exact h_dt_om
    have hsq : |dt * ω| ^ 2 < (2 : ℝ) ^ 2 := sq_lt_sq' (by linarith [abs_nonneg (dt * ω)]) habs
    rw [sq_abs] at hsq
    linarith
  have h_dt_om4 : dt * ω ^ 4 < σ := by
    have h1 : dt * (ω ^ 4 + 1) ≤ σ := (le_div_iff₀ hw4).mp h_le2
    have h2 : dt * ω ^ 4 < dt * (ω ^ 4 + 1) := by linarith
    linarith
  have hdt_sq : dt ^ 2 ≤ 4 := by
    have hdt2 : dt ≤ 2 := by
      have h_mul : dt * 1 ≤ dt * (|ω| + 1) :=
        mul_le_mul_of_nonneg_left (by linarith [abs_nonneg ω]) (le_of_lt hdt_pos)
      have h1 : dt * (|ω| + 1) ≤ 2 := (le_div_iff₀ hw1).mp h_le1
      linarith
    nlinarith
  have hy4_bound : 1024 * (dt * ω) ^ 4 ≤ 4096 * (dt * σ) := by
    have h_prod1 : dt ^ 2 * (dt * ω ^ 4) ≤ 4 * σ :=
      mul_le_mul hdt_sq (le_of_lt h_dt_om4) (by positivity) (by norm_num)
    have h_prod2 : dt * (dt ^ 2 * (dt * ω ^ 4)) ≤ dt * (4 * σ) :=
      mul_le_mul_of_nonneg_left h_prod1 (le_of_lt hdt_pos)
    have h_alg : (dt * ω) ^ 4 = dt * (dt ^ 2 * (dt * ω ^ 4)) := by ring
    linarith
  have hx_nonneg : 0 ≤ dt * σ := by positivity
  have h_lb := rk5_right_half_plane_lower_bound (dt * σ) (dt * ω) hx_nonneg
  have h_pos : 0 < (dt * σ) * (32768 - 2048 * (dt * ω) ^ 2) -
      1024 * (dt * ω) ^ 4 + 32768 * (dt * σ) ^ 2 := by
    have hx_pos : 0 < dt * σ := mul_pos hdt_pos hσ
    have h_coef : 24576 < 32768 - 2048 * (dt * ω) ^ 2 := by linarith
    nlinarith
  linarith

/-- Physical `2 × 2` Jacobian `J = [[1, -4], [1, -2]]` for the non-D-stable local-`Δτ` theorem. -/
def nonDStableJ : Matrix (Fin 2) (Fin 2) ℂ :=
  !![(1 : ℂ), -4; 1, -2]

/-- Strictly positive diagonal local pseudo-time step matrix `D_Δτ = diag(3/10, 1/10)`. -/
noncomputable def localDtDiag : Matrix (Fin 2) (Fin 2) ℂ :=
  !![(3 / 10 : ℂ), 0; 0, (1 / 10 : ℂ)]

/-- Matrix RK5 polynomial `M_RK5(A) = I + A + A²/2 + 3A³/16 + A⁴/32 + A⁵/128`. -/
noncomputable def matrixPRK5 {n : ℕ} [DecidableEq (Fin n)] (A : Matrix (Fin n) (Fin n) ℂ) :
    Matrix (Fin n) (Fin n) ℂ :=
  1 + A + (1 / 2 : ℂ) • A ^ 2 + (3 / 16 : ℂ) • A ^ 3 +
    (1 / 32 : ℂ) • A ^ 4 + (1 / 128 : ℂ) • A ^ 5

/-- Any eigenpair `A v = λ v` is an eigenpair of `matrixPRK5 A` with multiplier `pRK5 λ`. -/
theorem matrixPRK5_mulVec_eigenvector {n : ℕ} [DecidableEq (Fin n)]
    (A : Matrix (Fin n) (Fin n) ℂ) (v : Fin n → ℂ) (lam : ℂ)
    (heig : A.mulVec v = lam • v) :
    (matrixPRK5 A).mulVec v = (pRK5 lam) • v := by
  have hsmul : ∀ (c : ℂ) (M : Matrix (Fin n) (Fin n) ℂ), (c • M).mulVec v = c • M.mulVec v := by
    intro c M
    ext i
    simp [Matrix.mulVec, dotProduct, Finset.mul_sum, mul_assoc]
  have h2 : (A ^ 2).mulVec v = (lam ^ 2) • v := by
    rw [sq, ← Matrix.mulVec_mulVec, heig, Matrix.mulVec_smul, heig, smul_smul, ← sq]
  have h3 : (A ^ 3).mulVec v = (lam ^ 3) • v := by
    rw [pow_succ', ← Matrix.mulVec_mulVec, h2, Matrix.mulVec_smul, heig, smul_smul, ← pow_succ]
  have h4 : (A ^ 4).mulVec v = (lam ^ 4) • v := by
    rw [pow_succ', ← Matrix.mulVec_mulVec, h3, Matrix.mulVec_smul, heig, smul_smul, ← pow_succ]
  have h5 : (A ^ 5).mulVec v = (lam ^ 5) • v := by
    rw [pow_succ', ← Matrix.mulVec_mulVec, h4, Matrix.mulVec_smul, heig, smul_smul, ← pow_succ]
  unfold matrixPRK5 pRK5
  ext i
  simp only [Matrix.add_mulVec, Matrix.one_mulVec, hsmul, heig, h2, h3, h4, h5,
    Pi.add_apply, Pi.smul_apply, smul_eq_mul]
  ring

/-- Theorem A(iii-a): Constructive Hurwitz-stable, non-D-stable local-time-stepping counterexample.
The physical Jacobian `nonDStableJ` has complex-conjugate eigenvalues `λ± = (-1 ± i√7)/2` strictly
in the stable left half-plane (`Re λ± = -1/2 < 0`), yet positive diagonal local pseudo-time stepping
`localDtDiag = diag(3/10, 1/10) > 0` yields an eigenpair `(μ_dt, v_dt)` of the discrete RK5 iteration
operator `matrixPRK5 (localDtDiag * nonDStableJ)` with `|μ_dt|² > 1` (spurious pseudo-time instability). -/
theorem non_d_stable_local_dt_counterexample :
    let lam_phys_plus : ℂ := ⟨-1 / 2, Real.sqrt 7 / 2⟩
    let lam_phys_minus : ℂ := ⟨-1 / 2, -Real.sqrt 7 / 2⟩
    let v_phys_plus : Fin 2 → ℂ := ![(4 : ℂ), ⟨3 / 2, -Real.sqrt 7 / 2⟩]
    let v_phys_minus : Fin 2 → ℂ := ![(4 : ℂ), ⟨3 / 2, Real.sqrt 7 / 2⟩]
    let lam_prec : ℂ := ⟨1 / 20, Real.sqrt 23 / 20⟩
    let v_prec : Fin 2 → ℂ := ![(12 : ℂ), ⟨5 / 2, -Real.sqrt 23 / 2⟩]
    nonDStableJ.mulVec v_phys_plus = lam_phys_plus • v_phys_plus ∧
    nonDStableJ.mulVec v_phys_minus = lam_phys_minus • v_phys_minus ∧
    lam_phys_plus.re < 0 ∧ lam_phys_minus.re < 0 ∧
    (0 : ℝ) < (localDtDiag 0 0).re ∧ (0 : ℝ) < (localDtDiag 1 1).re ∧
    v_prec ≠ 0 ∧
    (matrixPRK5 (localDtDiag * nonDStableJ)).mulVec v_prec = (pRK5 lam_prec) • v_prec ∧
    1 < Complex.normSq (pRK5 lam_prec) := by
  dsimp only
  have hs7 : (Real.sqrt 7) ^ 2 = 7 := Real.sq_sqrt (by norm_num)
  have hs23 : (Real.sqrt 23) ^ 2 = 23 := Real.sq_sqrt (by norm_num)
  have heig_plus :
      nonDStableJ.mulVec ![(4 : ℂ), ⟨3 / 2, -Real.sqrt 7 / 2⟩] =
        (⟨-1 / 2, Real.sqrt 7 / 2⟩ : ℂ) • ![(4 : ℂ), ⟨3 / 2, -Real.sqrt 7 / 2⟩] := by
    ext i
    fin_cases i <;>
    · simp [nonDStableJ, Matrix.mulVec, dotProduct, Fin.sum_univ_two, Complex.ext_iff]
      constructor <;> nlinarith [hs7]
  have heig_minus :
      nonDStableJ.mulVec ![(4 : ℂ), ⟨3 / 2, Real.sqrt 7 / 2⟩] =
        (⟨-1 / 2, -Real.sqrt 7 / 2⟩ : ℂ) • ![(4 : ℂ), ⟨3 / 2, Real.sqrt 7 / 2⟩] := by
    ext i
    fin_cases i <;>
    · simp [nonDStableJ, Matrix.mulVec, dotProduct, Fin.sum_univ_two, Complex.ext_iff]
      constructor <;> nlinarith [hs7]
  have heig_prec :
      (localDtDiag * nonDStableJ).mulVec ![(12 : ℂ), ⟨5 / 2, -Real.sqrt 23 / 2⟩] =
        (⟨1 / 20, Real.sqrt 23 / 20⟩ : ℂ) • ![(12 : ℂ), ⟨5 / 2, -Real.sqrt 23 / 2⟩] := by
    ext i
    fin_cases i <;>
    · simp [localDtDiag, nonDStableJ, Matrix.mul_apply, Matrix.mulVec, dotProduct,
        Fin.sum_univ_two, Complex.ext_iff]
      constructor <;> nlinarith [hs23]
  refine ⟨heig_plus, heig_minus, by norm_num, by norm_num, ?_, ?_, ?_, ?_, ?_⟩
  · simp [localDtDiag]
  · simp [localDtDiag]
  · intro hzero
    have h0 := congr_fun hzero 0
    norm_num at h0
  · exact matrixPRK5_mulVec_eigenvector (localDtDiag * nonDStableJ) _ _ heig_prec
  · have h_lb := rk5_right_half_plane_lower_bound (1 / 20) (Real.sqrt 23 / 20) (by norm_num)
    have hy2 : (Real.sqrt 23 / 20) ^ 2 = 23 / 400 := by
      calc
        (Real.sqrt 23 / 20) ^ 2 = (Real.sqrt 23) ^ 2 / 400 := by ring
        _ = 23 / 400 := by rw [hs23]
    have hy4 : (Real.sqrt 23 / 20) ^ 4 = 529 / 160000 := by
      calc
        (Real.sqrt 23 / 20) ^ 4 = ((Real.sqrt 23 / 20) ^ 2) ^ 2 := by ring
        _ = 529 / 160000 := by rw [hy2]; norm_num
    nlinarith [h_lb, hy2, hy4]

/-- Theorem A(iii-b): Constructive over-CFL pseudo-time instability counterexample.
Even with uniform scalar step `Δt = 1`, the strictly Hurwitz-stable physical mode
`λ = -1/100 + 5 i` (`Re λ = -0.01 < 0`, `|Im λ| = 5 > CFL* = 4`) produces `|pRK5(λ)|² > 1`. -/
theorem over_cfl_stable_mode_amplifies :
    let lam : ℂ := ⟨-1 / 100, 5⟩
    lam.re < 0 ∧ 1 < Complex.normSq (pRK5 lam) := by
  dsimp only
  refine ⟨by norm_num, ?_⟩
  obtain ⟨hre, him⟩ := pRK5_re_im (-1 / 100) 5
  rw [Complex.normSq_apply, hre, him]
  norm_num

end SinghHopfFormal
