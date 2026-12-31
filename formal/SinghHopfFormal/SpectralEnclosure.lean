import Mathlib.Data.Complex.Basic
import Mathlib.Data.Matrix.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic

/-!
# Theorem C: Finite-Dimensional A-Posteriori Krylov Spectral Enclosure & Backward-Error Theory

This module machine-checks rigorous finite-dimensional spectral enclosure theorems in `ℂⁿ`
(arbitrary `n : ℕ`, including `n = 81,920` and `n = 327,680` for our `321 × 65` and `641 × 129`
Navier–Stokes grids) connecting computed Krylov residual norms `η = ‖A v - μ v‖₂` to true
spectra and pseudospectra:

1. **Exact Rank-1 Backward-Error Theorem (`backward_error_perturbation`):**
   For any `A ∈ ℂ^{n×n}`, unit vector `v` (`‖v‖₂² = 1`), and residual `r = A v - μ v`, the explicit
   rank-1 matrix `E = -r vᴴ` satisfies `(A + E) v = μ v`, `‖E w‖₂² ≤ ‖r‖₂² ‖w‖₂²` for all `w ∈ ℂⁿ`
   (with equality at `w = v`), and `‖E‖_F² = ‖r‖₂²`.
2. **Resolvent / Pseudospectral Lower Bound (`resolvent_lower_bound`):**
   Whenever `R = (A - μ I)⁻¹` has operator norm bound `‖R‖₂ ≤ M`, `1 ≤ M² ‖A v - μ v‖₂²`, placing
   `μ` inside the `η`-pseudospectrum `Λ_η(A)`.
3. **Bauer–Fike Eigenvalue Enclosure Theorem (`bauer_fike_enclosure`):**
   For any diagonalizable `A = X diag(λ) X⁻¹` (`n ≥ 1`) with eigenvector basis bounds `‖X‖₂ ≤ nX`
   and `‖X⁻¹‖₂ ≤ nXinv` (`κ = nX · nXinv`), there exists `k : Fin n` such that
   `|λ_k - μ|² ≤ (nX · nXinv)² ‖A v - μ v‖₂²` (reducing to `|λ_k - μ|² ≤ ‖A v - μ v‖₂²` when `κ = 1`).
4. **Sign-Preservation & Unit-Disk Instability Certification (`certified_right_half_plane_instability`,
   `certified_left_half_plane_stability`, `certified_propagator_outside_unit_disk`):**
   Converts spectral enclosure radii into strict certificates `Re(λ_k) > 0`, `Re(λ_k) < 0`, and
   `|μ_{P,k}|² > 1`.
-/

namespace SinghHopfFormal

open scoped BigOperators

/-- Euclidean `ℓ₂` norm-squared on `Fin n → ℂ`. -/
noncomputable def l2NormSq {n : ℕ} (x : Fin n → ℂ) : ℝ :=
  ∑ i : Fin n, Complex.normSq (x i)

/-- Conjugate-linear-first Hermitian inner product `⟨x, y⟩ = ∑ i, conj(x_i) y_i` on `Fin n → ℂ`. -/
noncomputable def l2Inner {n : ℕ} (x y : Fin n → ℂ) : ℂ :=
  ∑ i : Fin n, (starRingEnd ℂ) (x i) * y i

theorem l2NormSq_nonneg {n : ℕ} (x : Fin n → ℂ) : 0 ≤ l2NormSq x :=
  Finset.sum_nonneg (fun i _ => Complex.normSq_nonneg (x i))

theorem l2NormSq_eq_zero_iff {n : ℕ} (x : Fin n → ℂ) :
    l2NormSq x = 0 ↔ x = 0 := by
  unfold l2NormSq
  rw [Finset.sum_eq_zero_iff_of_nonneg (fun i _ => Complex.normSq_nonneg (x i))]
  constructor
  · intro h
    ext i
    exact Complex.normSq_eq_zero.mp (h i (Finset.mem_univ i))
  · intro hx i _
    rw [hx]
    simp

theorem normSq_sub_complex (a b : ℂ) :
    Complex.normSq (a - b) =
      Complex.normSq a + Complex.normSq b - 2 * ((starRingEnd ℂ) b * a).re := by
  simp [Complex.normSq_apply, Complex.sub_re, Complex.sub_im, Complex.mul_re,
    Complex.conj_re, Complex.conj_im]
  ring

theorem l2Inner_conj_symm {n : ℕ} (x y : Fin n → ℂ) :
    (starRingEnd ℂ) (l2Inner x y) = l2Inner y x := by
  unfold l2Inner
  rw [map_sum]
  apply Finset.sum_congr rfl
  intro i _
  simp [mul_comm]

/-- Complex Cauchy–Schwarz inequality on `Fin n → ℂ`: `|⟨x, y⟩|² ≤ ‖x‖₂² ‖y‖₂²`. -/
theorem normSq_l2Inner_le {n : ℕ} (x y : Fin n → ℂ) :
    Complex.normSq (l2Inner x y) ≤ l2NormSq x * l2NormSq y := by
  by_cases hy : l2NormSq y = 0
  · have hy0 : y = 0 := (l2NormSq_eq_zero_iff y).mp hy
    subst hy0
    simp [l2Inner, l2NormSq]
  · have hy_pos : 0 < l2NormSq y := lt_of_le_of_ne (l2NormSq_nonneg y) (Ne.symm hy)
    let ny : ℝ := l2NormSq y
    let S : ℂ := l2Inner y x
    let c : ℂ := S / (ny : ℂ)
    have h_quad : 0 ≤ l2NormSq (fun i => x i - c * y i) := l2NormSq_nonneg _
    have h_expand :
        l2NormSq (fun i => x i - c * y i) =
          l2NormSq x + Complex.normSq c * ny - 2 * ((starRingEnd ℂ) c * S).re := by
      unfold l2NormSq
      have h_pt : ∀ i : Fin n,
          Complex.normSq (x i - c * y i) =
            Complex.normSq (x i) + Complex.normSq c * Complex.normSq (y i) -
              2 * ((starRingEnd ℂ) c * ((starRingEnd ℂ) (y i) * x i)).re := by
        intro i
        rw [normSq_sub_complex (x i) (c * y i), Complex.normSq_mul]
        have hmul : (starRingEnd ℂ) (c * y i) * x i =
            (starRingEnd ℂ) c * ((starRingEnd ℂ) (y i) * x i) := by
          simp [mul_assoc]
        rw [hmul]
      simp_rw [h_pt, Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum]
      have h_re_sum :
          (∑ i : Fin n, ((starRingEnd ℂ) c * ((starRingEnd ℂ) (y i) * x i)).re) =
            ((starRingEnd ℂ) c * S).re := by
        dsimp only [S, l2Inner]
        rw [Finset.mul_sum, Complex.re_sum]
      rw [h_re_sum]
      dsimp only [ny, l2NormSq]
    have hc_norm : Complex.normSq c * ny = Complex.normSq S / ny := by
      dsimp only [c]
      rw [Complex.normSq_div, Complex.normSq_ofReal]
      have hny_ne : ny ≠ 0 := ne_of_gt hy_pos
      field_simp [hny_ne]
      ring
    have hconj_self : ∀ z : ℂ, (starRingEnd ℂ) z * z = (Complex.normSq z : ℂ) := by
      intro z
      apply Complex.ext
      · simp [Complex.normSq_apply]
      · simp [Complex.normSq_apply]; ring
    have hc_inner : ((starRingEnd ℂ) c * S).re = Complex.normSq S / ny := by
      dsimp only [c]
      have h1 : (starRingEnd ℂ) (S / (ny : ℂ)) * S = ((starRingEnd ℂ) S * S) / (ny : ℂ) := by
        simp [div_mul_eq_mul_div]
      rw [h1, hconj_self S]
      norm_cast
    rw [h_expand, hc_norm, hc_inner] at h_quad
    have h_S_norm : Complex.normSq S = Complex.normSq (l2Inner x y) := by
      dsimp only [S]
      rw [← l2Inner_conj_symm x y, Complex.normSq_conj]
    rw [h_S_norm] at h_quad
    have h_sub : 0 ≤ l2NormSq x - Complex.normSq (l2Inner x y) / ny := by
      linarith
    have h_mul := mul_nonneg h_sub (le_of_lt hy_pos)
    have hny_ne : ny ≠ 0 := ne_of_gt hy_pos
    have h_alg : (l2NormSq x - Complex.normSq (l2Inner x y) / ny) * ny =
        l2NormSq x * ny - Complex.normSq (l2Inner x y) := by
      field_simp [hny_ne]
    rw [h_alg] at h_mul
    dsimp only [ny] at h_mul
    linarith

/-- Explicit rank-1 backward-error perturbation matrix `E = -r vᴴ`. -/
noncomputable def backwardPerturbation {n : ℕ} (r v : Fin n → ℂ) : Matrix (Fin n) (Fin n) ℂ :=
  fun i j => - r i * (starRingEnd ℂ) (v j)

/-- Theorem C(i): Exact Rank-1 Backward-Error Theorem.
For any matrix `A ∈ ℂ^{n×n}`, candidate eigenvalue `μ ∈ ℂ`, and unit vector `v` (`‖v‖₂² = 1`)
with residual `r = A v - μ v`, the perturbation `E = backwardPerturbation r v` makes `(μ, v)` an
exact eigenpair of `A + E`, has operator `ℓ₂`-norm squared bounded by `‖r‖₂²` (achieved at `v`),
and has Frobenius norm squared equal to `‖r‖₂²`. -/
theorem backward_error_perturbation {n : ℕ}
    (A : Matrix (Fin n) (Fin n) ℂ) (μ : ℂ) (v : Fin n → ℂ) (hv : l2NormSq v = 1) :
    let r := A.mulVec v - μ • v
    let E := backwardPerturbation r v
    (A + E).mulVec v = μ • v ∧
    (∀ w : Fin n → ℂ, l2NormSq (E.mulVec w) ≤ l2NormSq r * l2NormSq w) ∧
    l2NormSq (E.mulVec v) = l2NormSq r ∧
    (∑ i : Fin n, ∑ j : Fin n, Complex.normSq (E i j)) = l2NormSq r := by
  dsimp only
  set r := A.mulVec v - μ • v
  set E := backwardPerturbation r v
  have hEv_mul : ∀ w : Fin n → ℂ, E.mulVec w = fun i => - r i * l2Inner v w := by
    intro w
    ext i
    simp [E, backwardPerturbation, Matrix.mulVec, dotProduct, l2Inner, Finset.mul_sum, mul_assoc]
  have hvv : l2Inner v v = 1 := by
    unfold l2Inner
    have hpt : ∀ i : Fin n, (starRingEnd ℂ) (v i) * v i = (Complex.normSq (v i) : ℂ) := by
      intro i
      apply Complex.ext
      · simp [Complex.normSq_apply]
      · simp [Complex.normSq_apply]; ring
    simp_rw [hpt, ← Complex.ofReal_sum]
    change ((l2NormSq v : ℝ) : ℂ) = 1
    rw [hv]
    norm_num
  have hEv : E.mulVec v = -r := by
    rw [hEv_mul v, hvv]
    ext i
    simp
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [Matrix.add_mulVec, hEv]
    ext i
    simp [r]
  · intro w
    rw [hEv_mul w]
    unfold l2NormSq
    have hpt : ∀ i : Fin n,
        Complex.normSq (-r i * l2Inner v w) =
          Complex.normSq (r i) * Complex.normSq (l2Inner v w) := by
      intro i
      rw [Complex.normSq_mul, Complex.normSq_neg]
    simp_rw [hpt, ← Finset.sum_mul]
    have hcs := normSq_l2Inner_le v w
    rw [hv, one_mul] at hcs
    exact mul_le_mul_of_nonneg_left hcs (l2NormSq_nonneg r)
  · rw [hEv]
    unfold l2NormSq
    simp
  · have hpt : ∀ i j : Fin n,
        Complex.normSq (E i j) = Complex.normSq (r i) * Complex.normSq (v j) := by
      intro i j
      dsimp only [E, backwardPerturbation]
      rw [Complex.normSq_mul, Complex.normSq_neg, Complex.normSq_conj]
    simp_rw [hpt, ← Finset.mul_sum, ← Finset.sum_mul]
    change l2NormSq r * l2NormSq v = l2NormSq r
    rw [hv, mul_one]

/-- Theorem C(ii): Resolvent / Pseudospectral Lower Bound.
If `R` is a left inverse of `A - μ I` (`R * (A - μ I) = I`) with operator `ℓ₂`-norm bound `M`,
then any unit vector `v` certifies `1 ≤ M² ‖A v - μ v‖₂²`. -/
theorem resolvent_lower_bound {n : ℕ} [DecidableEq (Fin n)]
    (A R : Matrix (Fin n) (Fin n) ℂ) (μ : ℂ) (M : ℝ)
    (hinv : R * (A - μ • (1 : Matrix (Fin n) (Fin n) ℂ)) = 1)
    (hR : ∀ w : Fin n → ℂ, l2NormSq (R.mulVec w) ≤ M ^ 2 * l2NormSq w)
    (v : Fin n → ℂ) (hv : l2NormSq v = 1) :
    1 ≤ M ^ 2 * l2NormSq (A.mulVec v - μ • v) := by
  have hsmul1 : (μ • (1 : Matrix (Fin n) (Fin n) ℂ)).mulVec v = μ • v := by
    ext i
    simp [Matrix.mulVec, dotProduct, Matrix.one_apply]
  have hsub : (A - μ • (1 : Matrix (Fin n) (Fin n) ℂ)).mulVec v = A.mulVec v - μ • v := by
    rw [Matrix.sub_mulVec, hsmul1]
  have hv_eq : R.mulVec (A.mulVec v - μ • v) = v := by
    rw [← hsub, Matrix.mulVec_mulVec, hinv, Matrix.one_mulVec]
  have hbound := hR (A.mulVec v - μ • v)
  rw [hv_eq, hv] at hbound
  exact hbound

/-- Theorem C(iii): Bauer–Fike Eigenvalue Enclosure Theorem for diagonalizable `A = X diag(λ) X⁻¹`.
For any `n ≥ 1`, unit vector `v` (`‖v‖₂² = 1`), and residual `r = A v - μ v`, there exists an exact
eigenvalue `λ_k` (`k : Fin n`) of `A` satisfying `|λ_k - μ|² ≤ (nX · nXinv)² ‖r‖₂²`. -/
theorem bauer_fike_enclosure {n : ℕ} [DecidableEq (Fin n)] [NeZero n]
    (A X Xinv : Matrix (Fin n) (Fin n) ℂ) (lam : Fin n → ℂ)
    (μ : ℂ) (nX nXinv : ℝ)
    (hA : X * Matrix.diagonal lam * Xinv = A)
    (hXXinv : X * Xinv = 1) (hXinvX : Xinv * X = 1)
    (_hnX : 0 ≤ nX) (_hnXinv : 0 ≤ nXinv)
    (hX_bound : ∀ w : Fin n → ℂ, l2NormSq (X.mulVec w) ≤ nX ^ 2 * l2NormSq w)
    (hXinv_bound : ∀ w : Fin n → ℂ, l2NormSq (Xinv.mulVec w) ≤ nXinv ^ 2 * l2NormSq w)
    (v : Fin n → ℂ) (hv : l2NormSq v = 1) :
    ∃ k : Fin n,
      Complex.normSq (lam k - μ) ≤ (nX * nXinv) ^ 2 * l2NormSq (A.mulVec v - μ • v) := by
  have h_nonempty : (Finset.univ : Finset (Fin n)).Nonempty := Finset.univ_nonempty
  obtain ⟨k₀, _, hk₀_min⟩ :=
    Finset.exists_min_image (Finset.univ : Finset (Fin n)) (fun k => Complex.normSq (lam k - μ)) h_nonempty
  refine ⟨k₀, ?_⟩
  let r := A.mulVec v - μ • v
  let y := Xinv.mulVec v
  have hXy : X.mulVec y = v := by
    dsimp only [y]
    rw [Matrix.mulVec_mulVec, hXXinv, Matrix.one_mulVec]
  have hy_lb : 1 ≤ nX ^ 2 * l2NormSq y := by
    have h1 := hX_bound y
    rw [hXy, hv] at h1
    exact h1
  have hXinv_r : Xinv.mulVec r = fun k => (lam k - μ) * y k := by
    have hXinvA : Xinv * A = Matrix.diagonal lam * Xinv := by
      calc
        Xinv * A = Xinv * (X * Matrix.diagonal lam * Xinv) := by rw [← hA]
        _ = (Xinv * X) * Matrix.diagonal lam * Xinv := by simp [Matrix.mul_assoc]
        _ = Matrix.diagonal lam * Xinv := by rw [hXinvX, Matrix.one_mul]
    dsimp only [r]
    rw [Matrix.mulVec_sub, Matrix.mulVec_mulVec, hXinvA, ← Matrix.mulVec_mulVec, Matrix.mulVec_smul]
    change (Matrix.diagonal lam).mulVec y - μ • y = fun k => (lam k - μ) * y k
    ext k
    simp [Matrix.mulVec_diagonal, sub_mul]
  have h_min_sum :
      Complex.normSq (lam k₀ - μ) * l2NormSq y ≤ l2NormSq (Xinv.mulVec r) := by
    rw [hXinv_r]
    unfold l2NormSq
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro k _
    rw [Complex.normSq_mul]
    exact mul_le_mul_of_nonneg_right (hk₀_min k (Finset.mem_univ k)) (Complex.normSq_nonneg (y k))
  have h_chain :
      Complex.normSq (lam k₀ - μ) * l2NormSq y ≤ nXinv ^ 2 * l2NormSq r :=
    le_trans h_min_sum (hXinv_bound r)
  have h_m_nonneg : 0 ≤ Complex.normSq (lam k₀ - μ) := Complex.normSq_nonneg _
  calc
    Complex.normSq (lam k₀ - μ)
        ≤ Complex.normSq (lam k₀ - μ) * (nX ^ 2 * l2NormSq y) :=
          le_mul_of_one_le_right h_m_nonneg hy_lb
    _ = nX ^ 2 * (Complex.normSq (lam k₀ - μ) * l2NormSq y) := by ring
    _ ≤ nX ^ 2 * (nXinv ^ 2 * l2NormSq r) :=
          mul_le_mul_of_nonneg_left h_chain (sq_nonneg nX)
    _ = (nX * nXinv) ^ 2 * l2NormSq r := by ring

/-- Normal / unitary-basis (`κ = 1`) corollary of Bauer–Fike: `|λ_k - μ|² ≤ ‖A v - μ v‖₂²`. -/
theorem normal_eigenvalue_enclosure {n : ℕ} [DecidableEq (Fin n)] [NeZero n]
    (A U Uinv : Matrix (Fin n) (Fin n) ℂ) (lam : Fin n → ℂ) (μ : ℂ)
    (hA : U * Matrix.diagonal lam * Uinv = A)
    (hUUinv : U * Uinv = 1) (hUinvU : Uinv * U = 1)
    (hU_iso : ∀ w : Fin n → ℂ, l2NormSq (U.mulVec w) ≤ l2NormSq w)
    (hUinv_iso : ∀ w : Fin n → ℂ, l2NormSq (Uinv.mulVec w) ≤ l2NormSq w)
    (v : Fin n → ℂ) (hv : l2NormSq v = 1) :
    ∃ k : Fin n, Complex.normSq (lam k - μ) ≤ l2NormSq (A.mulVec v - μ • v) := by
  have h1 : ∀ w : Fin n → ℂ, l2NormSq (U.mulVec w) ≤ (1 : ℝ) ^ 2 * l2NormSq w := by
    intro w; simpa using hU_iso w
  have h2 : ∀ w : Fin n → ℂ, l2NormSq (Uinv.mulVec w) ≤ (1 : ℝ) ^ 2 * l2NormSq w := by
    intro w; simpa using hUinv_iso w
  obtain ⟨k, hk⟩ := bauer_fike_enclosure A U Uinv lam μ 1 1 hA hUUinv hUinvU
    (by norm_num) (by norm_num) h1 h2 v hv
  exact ⟨k, by simpa using hk⟩

/-- Theorem C(iv-a): Certified strict right-half-plane Hopf instability (`0 < Re λ ∧ Im λ ≠ 0`)
whenever the spectral enclosure radius `rad` satisfies `rad < Re μ` and `rad < |Im μ|`. -/
theorem certified_right_half_plane_hopf {lam μ : ℂ} {rad : ℝ}
    (hrad : 0 ≤ rad)
    (hencl : Complex.normSq (lam - μ) ≤ rad ^ 2)
    (hre : rad < μ.re) (him : rad < |μ.im|) :
    0 < lam.re ∧ lam.im ≠ 0 := by
  rw [Complex.normSq_apply, Complex.sub_re, Complex.sub_im] at hencl
  have h_re_sq : (lam.re - μ.re) ^ 2 ≤ rad ^ 2 := by
    nlinarith [sq_nonneg (lam.im - μ.im)]
  have h_im_sq : (lam.im - μ.im) ^ 2 ≤ rad ^ 2 := by
    nlinarith [sq_nonneg (lam.re - μ.re)]
  have h_re_abs : |lam.re - μ.re| ≤ rad := by
    have := Real.sqrt_le_sqrt h_re_sq
    rwa [Real.sqrt_sq_eq_abs, Real.sqrt_sq hrad] at this
  have h_im_abs : |lam.im - μ.im| ≤ rad := by
    have := Real.sqrt_le_sqrt h_im_sq
    rwa [Real.sqrt_sq_eq_abs, Real.sqrt_sq hrad] at this
  constructor
  · have hlb := neg_le_of_abs_le h_re_abs
    linarith
  · intro him0
    rw [him0, zero_sub, abs_neg] at h_im_abs
    linarith

/-- Theorem C(iv-b): Certified strict left-half-plane oscillatory stability (`Re λ < 0 ∧ Im λ ≠ 0`)
whenever `μ.re < -rad` and `rad < |Im μ|`. -/
theorem certified_left_half_plane_hopf {lam μ : ℂ} {rad : ℝ}
    (hrad : 0 ≤ rad)
    (hencl : Complex.normSq (lam - μ) ≤ rad ^ 2)
    (hre : μ.re < -rad) (him : rad < |μ.im|) :
    lam.re < 0 ∧ lam.im ≠ 0 := by
  rw [Complex.normSq_apply, Complex.sub_re, Complex.sub_im] at hencl
  have h_re_sq : (lam.re - μ.re) ^ 2 ≤ rad ^ 2 := by
    nlinarith [sq_nonneg (lam.im - μ.im)]
  have h_im_sq : (lam.im - μ.im) ^ 2 ≤ rad ^ 2 := by
    nlinarith [sq_nonneg (lam.re - μ.re)]
  have h_re_abs : |lam.re - μ.re| ≤ rad := by
    have := Real.sqrt_le_sqrt h_re_sq
    rwa [Real.sqrt_sq_eq_abs, Real.sqrt_sq hrad] at this
  have h_im_abs : |lam.im - μ.im| ≤ rad := by
    have := Real.sqrt_le_sqrt h_im_sq
    rwa [Real.sqrt_sq_eq_abs, Real.sqrt_sq hrad] at this
  constructor
  · have hub := le_of_abs_le h_re_abs
    linarith
  · intro him0
    rw [him0, zero_sub, abs_neg] at h_im_abs
    linarith

/-- Theorem C(iv-c): Certified discrete propagator instability outside the unit circle (`1 < |λ_P|²`)
whenever `|λ_P - μ_P|² ≤ rad²` and `(1 + rad)² < |μ_P|²`. -/
theorem certified_propagator_outside_unit_disk {lamP muP : ℂ} {rad : ℝ}
    (hrad : 0 ≤ rad)
    (hencl : Complex.normSq (lamP - muP) ≤ rad ^ 2)
    (hout : (1 + rad) ^ 2 < Complex.normSq muP) :
    1 < Complex.normSq lamP := by
  -- Triangle inequality in ℝ²: √(|muP|²) ≤ √(|lamP|²) + √(|lamP - muP|²)
  let nMu := Real.sqrt (Complex.normSq muP)
  let nLam := Real.sqrt (Complex.normSq lamP)
  let nDiff := Real.sqrt (Complex.normSq (lamP - muP))
  have hMu_gt : 1 + rad < nMu := by
    have hpos : 0 ≤ 1 + rad := by linarith
    have := Real.sqrt_lt_sqrt (sq_nonneg (1 + rad)) hout
    rwa [Real.sqrt_sq hpos] at this
  have hDiff_le : nDiff ≤ rad := by
    have := Real.sqrt_le_sqrt hencl
    rwa [Real.sqrt_sq hrad] at this
  have h_tri_sq : Complex.normSq muP ≤ (nLam + nDiff) ^ 2 := by
    have h_cs :
        (lamP.re * (muP.re - lamP.re) + lamP.im * (muP.im - lamP.im)) ^ 2 ≤
          Complex.normSq lamP * Complex.normSq (lamP - muP) := by
      simp only [Complex.normSq_apply, Complex.sub_re, Complex.sub_im]
      nlinarith [sq_nonneg (lamP.re * (lamP.im - muP.im) - lamP.im * (lamP.re - muP.re))]
    have h_dot_le :
        lamP.re * (muP.re - lamP.re) + lamP.im * (muP.im - lamP.im) ≤ nLam * nDiff := by
      have hprod : nLam * nDiff = Real.sqrt (Complex.normSq lamP * Complex.normSq (lamP - muP)) :=
        (Real.sqrt_mul (Complex.normSq_nonneg lamP) _).symm
      rw [hprod]
      exact le_trans (le_abs_self _) (by
        rw [← Real.sqrt_sq_eq_abs]
        exact Real.sqrt_le_sqrt h_cs)
    have h_expand :
        (nLam + nDiff) ^ 2 =
          Complex.normSq lamP + Complex.normSq (lamP - muP) + 2 * (nLam * nDiff) := by
      dsimp only [nLam, nDiff]
      have h1 : (Real.sqrt (Complex.normSq lamP)) ^ 2 = Complex.normSq lamP :=
        Real.sq_sqrt (Complex.normSq_nonneg lamP)
      have h2 : (Real.sqrt (Complex.normSq (lamP - muP))) ^ 2 = Complex.normSq (lamP - muP) :=
        Real.sq_sqrt (Complex.normSq_nonneg (lamP - muP))
      nlinarith
    have h_mu_eq :
        Complex.normSq muP =
          Complex.normSq lamP + Complex.normSq (lamP - muP) +
            2 * (lamP.re * (muP.re - lamP.re) + lamP.im * (muP.im - lamP.im)) := by
      simp only [Complex.normSq_apply, Complex.sub_re, Complex.sub_im]
      ring
    linarith
  have hMu_le : nMu ≤ nLam + nDiff := by
    have h_nn : 0 ≤ nLam + nDiff := add_nonneg (Real.sqrt_nonneg _) (Real.sqrt_nonneg _)
    have := Real.sqrt_le_sqrt h_tri_sq
    rwa [Real.sqrt_sq h_nn] at this
  have hnLam_gt : 1 < nLam := by linarith
  have h_sq := sq_lt_sq' (by linarith [Real.sqrt_nonneg (Complex.normSq lamP)]) hnLam_gt
  rwa [one_pow, Real.sq_sqrt (Complex.normSq_nonneg lamP)] at h_sq

end SinghHopfFormal
