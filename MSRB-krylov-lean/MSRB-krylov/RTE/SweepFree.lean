module

public import Mathlib.LinearAlgebra.Matrix.PosDef
public import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/-! Lemma 3.4 and Theorem 3.5 — Enclose the angular average and bound the defect through spatial
solves with the total cross-section matrix. -/

public section

/-! # Weighted enclosure and sweep-free defect estimate, manuscript §3.3.
Real matrices, arbitrary finite spatial and angular index types.
T = Σₜ, S = Σₛ. The Euclidean norm is explicit to avoid the Pi sup norm.
-/
noncomputable section
open Matrix
namespace «MSRB-krylov».RTE
variable {I J : Type*} [Fintype I] [DecidableEq I] [Fintype J]
/-- Real square matrix on the spatial degrees of freedom. -/
abbrev Mat (I : Type*) := Matrix I I ℝ
/-- Spatial vector in the coordinates of the discrete transport problem. -/
abbrev Vec (I : Type*) := I → ℝ
variable {T M : Mat I} {L : J → Mat I} {ω : J → ℝ}

/-- Norm induced by a positive definite weight matrix T. -/
@[expose] def weighted (T : Mat I) (x : Vec I) := Real.sqrt (x ⬝ᵥ (T *ᵥ x))
/-- Euclidean norm of the vector of spatial coefficients. -/
@[expose] def l2 (x : Vec I) := ‖WithLp.toLp 2 x‖
/-- Center of the ellipsoid enclosing all directional solutions for source g. -/
@[expose] def center (T : Mat I) (g : Vec I) := (1/2 : ℝ) • (T⁻¹ *ᵥ g)
/-- Angular quadrature sum of directional vectors. -/
@[expose] def average (ω : J → ℝ) (ψ : J → Vec I) := ∑ j, ω j • ψ j
/-- Directional inverse actions on a common isotropic source. -/
@[expose] def solutions (L : J → Mat I) (g : Vec I) (j : J) := (L j)⁻¹ *ᵥ g

/-- Quadratic form version of sym(M) ≥ T. -/
@[expose] def Coercive (T M : Mat I) : Prop := ∀ x : Vec I, x ⬝ᵥ (T *ᵥ x) ≤ x ⬝ᵥ (M *ᵥ x)

omit [DecidableEq I] in
theorem sym_form (M : Mat I) (x : Vec I) :
    x ⬝ᵥ (((1/2 : ℝ) • (M + Mᵀ)) *ᵥ x) = x ⬝ᵥ (M *ᵥ x) := by
  rw [smul_mulVec, add_mulVec, dotProduct_smul, smul_eq_mul, dotProduct_add,
    mulVec_transpose, dotProduct_comm x (x ᵥ* M), ← dotProduct_mulVec]
  ring

omit [DecidableEq I] in
theorem l2_sq (x : Vec I) : l2 x ^ 2 = x ⬝ᵥ x := by
  rw [l2, EuclideanSpace.norm_sq_eq, dotProduct]
  simp [Real.norm_eq_abs, pow_two]

omit [DecidableEq I] in
theorem quad_nonneg (hT : T.PosDef) (x : Vec I) : 0 ≤ x ⬝ᵥ (T *ᵥ x) := by
  simpa using hT.posSemidef.dotProduct_mulVec_nonneg x

omit [DecidableEq I] in
theorem weighted_sq (hT : T.PosDef) (x : Vec I) :
    weighted T x ^ 2 = x ⬝ᵥ (T *ᵥ x) := Real.sq_sqrt (quad_nonneg hT x)

omit [DecidableEq I] in
theorem symmetry (hT : T.PosDef) (x y : Vec I) :
    x ⬝ᵥ (T *ᵥ y) = y ⬝ᵥ (T *ᵥ x) := by
  have ht : Tᵀ = T := by simpa using hT.isHermitian.eq
  rw [dotProduct_mulVec, ← mulVec_transpose, ht, dotProduct_comm]

omit [DecidableEq I] in
theorem quad_sub (hT : T.PosDef) (x y : Vec I) :
    (x-y) ⬝ᵥ (T *ᵥ (x-y)) = x ⬝ᵥ (T *ᵥ x) - 2 * (x ⬝ᵥ (T *ᵥ y)) + y ⬝ᵥ (T *ᵥ y) := by
  rw [mulVec_sub, sub_dotProduct, dotProduct_sub, dotProduct_sub, symmetry hT y x]
  ring

theorem transport_isUnit (hT : T.PosDef) (hc : Coercive T M) : IsUnit M := by
  apply mulVec_injective_iff_isUnit.mp
  intro x y he
  by_contra h
  have hp : 0 < (x-y) ⬝ᵥ (T *ᵥ (x-y)) := by simpa using hT.dotProduct_mulVec_pos (sub_ne_zero.mpr h)
  have hz := hp.trans_le (hc (x-y))
  simp [mulVec_sub, he] at hz

theorem solve (hm : IsUnit M) (g : Vec I) : M *ᵥ (M⁻¹ *ᵥ g) = g := by
  rw [mulVec_mulVec, mul_nonsing_inv M ((isUnit_iff_isUnit_det M).mp hm), one_mulVec]

theorem center_eq (hT : T.PosDef) (g : Vec I) :
    T *ᵥ center T g = (1/2 : ℝ) • g := by
  rw [center, mulVec_smul, solve hT.isUnit]

/-- (37), including the justification of the directional solve. -/
theorem directional (hT : T.PosDef) (hc : Coercive T M) (g : Vec I) :
    weighted T (M⁻¹ *ᵥ g - center T g) ≤ weighted T (center T g) := by
  apply Real.sqrt_le_sqrt
  have h := hc (M⁻¹ *ᵥ g)
  rw [solve (transport_isUnit hT hc)] at h
  rw [quad_sub hT, center_eq hT, dotProduct_smul, smul_eq_mul]
  linarith

omit [DecidableEq I] in
/-- Convexity via the nonnegative weighted variance. -/
theorem average_bound (hT : T.PosDef) (hw : ∀ j, 0 ≤ ω j) (hs : ∑ j, ω j = 1)
    (ψ : J → Vec I) (h : Vec I) (he : ∀ j, weighted T (ψ j - h) ≤ weighted T h) :
    weighted T (average ω ψ - h) ≤ weighted T h := by
  let u := fun j => ψ j - h
  let v := average ω ψ - h
  have hv : ∑ j, ω j • u j = v := by
    simp only [u, smul_sub, Finset.sum_sub_distrib, ← Finset.sum_smul, hs, one_smul]
    rfl
  have hi (j : J) : ω j * (2 * (u j ⬝ᵥ (T *ᵥ v))) ≤
      ω j * (h ⬝ᵥ (T *ᵥ h) + v ⬝ᵥ (T *ᵥ v)) := by
    apply mul_le_mul_of_nonneg_left _ (hw j)
    have hq := quad_nonneg hT (u j - v)
    rw [quad_sub hT] at hq
    have hb := pow_le_pow_left₀ (show 0 ≤ weighted T (u j) from Real.sqrt_nonneg _) (he j) 2
    rw [weighted_sq hT, weighted_sq hT] at hb
    linarith
  have hsum := Finset.sum_le_sum (s := Finset.univ) (fun j _ => hi j)
  have hd : ∑ j, ω j * (u j ⬝ᵥ (T *ᵥ v)) = v ⬝ᵥ (T *ᵥ v) := by
    simpa only [sum_dotProduct, smul_dotProduct, smul_eq_mul] using
      congrArg (fun a => a ⬝ᵥ (T *ᵥ v)) hv
  simp_rw [mul_left_comm (ω _) (2 : ℝ)] at hsum
  rw [← Finset.mul_sum, hd, ← Finset.sum_mul, hs] at hsum
  apply Real.sqrt_le_sqrt
  change v ⬝ᵥ (T *ᵥ v) ≤ _
  linarith

/-- Lemma 3.4, (37) and (38). -/
theorem weighted_enclosure (hT : T.PosDef) (hc : ∀ j, Coercive T (L j))
    (hw : ∀ j, 0 ≤ ω j) (hs : ∑ j, ω j = 1) (g : Vec I) :
    (∀ j, weighted T (solutions L g j - center T g) ≤ weighted T (center T g)) ∧
    weighted T (average ω (solutions L g) - center T g) ≤ weighted T (center T g) := by
  have he : ∀ j, weighted T (solutions L g j - center T g) ≤ weighted T (center T g) :=
    fun j => directional hT (hc j) g
  exact ⟨he, average_bound hT hw hs _ _ he⟩

/-- (47), proved by the discriminant of the weighted quadratic. -/
theorem dual_cauchy (hT : T.PosDef) (x y : Vec I) :
    |x ⬝ᵥ y| ≤ weighted T⁻¹ x * weighted T y := by
  have hpoly (a : ℝ) : 0 ≤ (y ⬝ᵥ (T *ᵥ y)) * (a*a) +
      (-2 * (x ⬝ᵥ y)) * a + x ⬝ᵥ (T⁻¹ *ᵥ x) := by
    have hn := quad_nonneg hT (a • y - T⁻¹ *ᵥ x)
    rw [quad_sub hT, solve hT.isUnit, mulVec_smul, smul_dotProduct,
      dotProduct_smul, smul_dotProduct, dotProduct_comm y x,
      dotProduct_comm (T⁻¹ *ᵥ x) x] at hn
    simp only [smul_eq_mul] at hn
    linarith
  have hd := discrim_le_zero hpoly
  unfold discrim at hd
  unfold weighted
  rw [← Real.sqrt_mul (quad_nonneg hT.inv x)]
  apply Real.le_sqrt_of_sq_le
  rw [sq_abs]
  linarith

omit [DecidableEq I] in
/-- (42) and (48). -/
theorem euclidean_bound {σ : ℝ} (hT : T.PosDef) (hσ : 0 < σ)
    (hlower : ∀ x : Vec I, σ * (x ⬝ᵥ x) ≤ x ⬝ᵥ (T *ᵥ x))
    {y h : Vec I} (he : weighted T y ≤ weighted T h) :
    l2 y ^ 2 ≤ weighted T h ^ 2 / σ := by
  apply (le_div_iff₀ hσ).mpr
  rw [mul_comm, l2_sq]
  apply (hlower y).trans
  rw [← weighted_sq hT]
  exact pow_le_pow_left₀ (Real.sqrt_nonneg _) he 2

/-- The expression under the square root in (44). -/
@[expose] def radicand (T : Mat I) (σ : ℝ) (e h : Vec I) : ℝ :=
  l2 (e-h) ^ 2 + 2 * weighted T h * weighted T⁻¹ (e-h) + weighted T h ^ 2 / σ

theorem distance_sq {σ : ℝ} (hT : T.PosDef) (hσ : 0 < σ)
    (hlower : ∀ x : Vec I, σ * (x ⬝ᵥ x) ≤ x ⬝ᵥ (T *ᵥ x))
    (e y h : Vec I) (he : weighted T (y-h) ≤ weighted T h) :
    l2 (e-y) ^ 2 ≤ radicand T σ e h := by
  have hd := (neg_le_abs ((e-h) ⬝ᵥ (y-h))).trans ((dual_cauchy hT (e-h) (y-h)).trans
    (mul_le_mul_of_nonneg_left he (Real.sqrt_nonneg _)))
  have hu := euclidean_bound hT hσ hlower he
  have hex : l2 (e-y) ^ 2 =
      l2 (e-h) ^ 2 - 2 * ((e-h) ⬝ᵥ (y-h)) + l2 (y-h) ^ 2 := by
    rw [← sub_sub_sub_cancel_right e y h, l2_sq, l2_sq, l2_sq,
      sub_dotProduct, dotProduct_sub (e-h) (e-h) (y-h), dotProduct_sub (y-h) (e-h) (y-h),
        dotProduct_comm (y-h) (e-h)]
    ring
  rw [hex, radicand]
  linarith

/-- Sweep-free estimator, depending only on e, T, S and σ. -/
@[expose] def delta (T S : Mat I) (σ : ℝ) (e : Vec I) :=
  Real.sqrt (radicand T σ e (center T (S *ᵥ e)))

/-- Scalar-flux operator (28). -/
@[expose] def flux (L : J → Mat I) (ω : J → ℝ) (S : Mat I) (x : Vec I) :=
  x - average ω (solutions L (S *ᵥ x))

theorem flux_sub (S : Mat I) (x y : Vec I) :
    flux L ω S (x-y) = flux L ω S x - flux L ω S y := by
  simp only [flux, average, solutions, mulVec_sub, smul_sub, Finset.sum_sub_distrib]
  abel

/-- (33)–(34) with u the ROM inverse action. -/
theorem defect_eq (S : Mat I) {η q : Vec I} (hη : flux L ω S η = q) (u : Vec I) :
    l2 (flux L ω S u - q) = l2 (flux L ω S (η-u)) := by
  rw [flux_sub, hη, ← neg_sub q, l2, WithLp.toLp_neg, norm_neg]
  rfl

/-- Theorem 3.5, (44). No sign or commutation restriction on S. -/
theorem sweep_free_bound {σ : ℝ} (hT : T.PosDef) (hc : ∀ j, Coercive T (L j))
    (hσ : 0 < σ) (hlower : ∀ x : Vec I, σ * (x ⬝ᵥ x) ≤ x ⬝ᵥ (T *ᵥ x))
    (hw : ∀ j, 0 ≤ ω j) (hs : ∑ j, ω j = 1)
    (S : Mat I) {η q : Vec I} (hη : flux L ω S η = q) (u : Vec I) :
    l2 (flux L ω S u - q) ≤ delta T S σ (η-u) := by
  rw [defect_eq S hη u]
  apply Real.le_sqrt_of_sq_le
  exact distance_sq hT hσ hlower (η-u) _ _
    (weighted_enclosure hT hc hw hs (S *ᵥ (η-u))).2

/-- (50). Both squared weighted norms require only solves with T. -/
theorem two_solves (hT : T.PosDef) (S : Mat I) (e : Vec I) :
    let h := center T (S *ᵥ e)
    let z := T⁻¹ *ᵥ (e-h)
    T *ᵥ h = (1/2 : ℝ) • (S *ᵥ e) ∧ T *ᵥ z = e-h ∧
    weighted T h ^ 2 = (1/2 : ℝ) * (h ⬝ᵥ (S *ᵥ e)) ∧
    weighted T⁻¹ (e-h) ^ 2 = (e-h) ⬝ᵥ z := by
  intro h z
  refine ⟨center_eq hT _, solve hT.isUnit _, ?_, weighted_sq hT.inv _⟩
  rw [weighted_sq hT, show T *ᵥ h = _ from center_eq hT (S *ᵥ e), dotProduct_smul, smul_eq_mul]

theorem delta_zero (T S : Mat I) (σ : ℝ) : delta T S σ 0 = 0 := by
  simp [delta, radicand, center, weighted, l2]

/-- Matrix representation of the scalar-flux operator (28). -/
@[expose] def fluxMatrix (L : J → Mat I) (ω : J → ℝ) (S : Mat I) : Mat I :=
  1 - ∑ j, ω j • ((L j)⁻¹ * S)

theorem flux_apply (S : Mat I) (x : Vec I) :
    fluxMatrix L ω S *ᵥ x = flux L ω S x := by
  simp only [fluxMatrix, flux, average, solutions, sub_mulVec, one_mulVec,
    sum_mulVec, smul_mulVec, mulVec_mulVec]

variable {K : Type*} [Fintype K] [DecidableEq K]

/-- (30)–(31). G is the assembled reduced Galerkin matrix Wᵀ Aμ W.
The test factor uses the unweighted sum, the reconstruction uses the weighted sum. -/
def coeff (G : Mat K) (W : J → Matrix I K ℝ) (S : Mat I) (q : Vec I) :=
  G⁻¹ *ᵥ ((∑ j, W j)ᵀ *ᵥ (S *ᵥ q))

omit [DecidableEq I] in
theorem coeff_solve {G : Mat K} (hG : IsUnit G) (W : J → Matrix I K ℝ)
    (S : Mat I) (q : Vec I) :
    G *ᵥ coeff G W S q = (∑ j, W j)ᵀ *ᵥ (S *ᵥ q) := solve hG _

/-- Scalar-flux inverse approximation reconstructed from the reduced solve in (30). -/
def romAction (ω : J → ℝ) (G : Mat K) (W : J → Matrix I K ℝ) (S : Mat I) (q : Vec I) :=
  q + (∑ j, ω j • W j) *ᵥ coeff G W S q

/-- Full matrix version of Theorem 3.5, including the reduced equation.
The scalar error is η - u, where u is the ROM inverse action. -/
theorem sweep_free_rom {σ : ℝ} (hT : T.PosDef) (hc : ∀ j, Coercive T (L j))
    (hσ : 0 < σ) (hlower : ∀ x : Vec I, σ * (x ⬝ᵥ x) ≤ x ⬝ᵥ (T *ᵥ x))
    (hw : ∀ j, 0 ≤ ω j) (hs : ∑ j, ω j = 1)
    (S : Mat I) (hA : IsUnit (fluxMatrix L ω S)) {G : Mat K} (hG : IsUnit G)
    (W : J → Matrix I K ℝ) (q : Vec I) :
    let A := fluxMatrix L ω S
    let η := A⁻¹ *ᵥ q
    let u := romAction ω G W S q
    G *ᵥ coeff G W S q = (∑ j, W j)ᵀ *ᵥ (S *ᵥ q) ∧
    l2 (A *ᵥ u - q) ≤ delta T S σ (η-u) := by
  intro A η u
  refine ⟨coeff_solve hG W S q, ?_⟩
  have hη : flux L ω S η = q := by rw [← flux_apply]; exact solve hA _
  unfold A
  rw [flux_apply]
  exact sweep_free_bound hT hc hσ hlower hw hs S hη u

omit [DecidableEq I] in
/-- Convert the matrix inequality sym(M) - T ⪰ 0 to the form used above. -/
theorem coercive_of_psd
    (hc : ((1/2 : ℝ) • (M + Mᵀ) - T).PosSemidef) : Coercive T M := by
  intro x
  have hn : 0 ≤ x ⬝ᵥ (((1/2 : ℝ) • (M + Mᵀ) - T) *ᵥ x) := by
    simpa using hc.dotProduct_mulVec_nonneg x
  rw [sub_mulVec, dotProduct_sub, sym_form] at hn
  exact sub_nonneg.mp hn

theorem lower_of_psd {σ : ℝ} (hl : (T - σ • (1 : Mat I)).PosSemidef) (x : Vec I) :
    σ * (x ⬝ᵥ x) ≤ x ⬝ᵥ (T *ᵥ x) := by
  have hn : 0 ≤ x ⬝ᵥ ((T - σ • (1 : Mat I)) *ᵥ x) := by simpa using hl.dotProduct_mulVec_nonneg x
  rw [sub_mulVec, smul_mulVec, one_mulVec, dotProduct_sub, dotProduct_smul, smul_eq_mul] at hn
  exact sub_nonneg.mp hn

/-- Lemma 3.4 in the paper's matrix order notation. -/
theorem weighted_enclosure_matrix (hT : T.PosDef)
    (hc : ∀ j, ((1/2 : ℝ) • (L j + (L j)ᵀ) - T).PosSemidef)
    (hw : ∀ j, 0 ≤ ω j) (hs : ∑ j, ω j = 1) (g : Vec I) :
    (∀ j, weighted T (solutions L g j - center T g) ≤ weighted T (center T g)) ∧
    weighted T (average ω (solutions L g) - center T g) ≤ weighted T (center T g) :=
  weighted_enclosure hT (fun j => coercive_of_psd (hc j)) hw hs g

/-- Theorem 3.5, stated directly using (35) and the two nonsingularity assumptions. -/
theorem sweep_free_bound_matrix {σ : ℝ} (hT : T.PosDef)
    (hc : ∀ j, ((1/2 : ℝ) • (L j + (L j)ᵀ) - T).PosSemidef)
    (hσ : 0 < σ) (hl : (T - σ • (1 : Mat I)).PosSemidef)
    (hw : ∀ j, 0 ≤ ω j) (hs : ∑ j, ω j = 1)
    (S : Mat I) (hA : IsUnit (fluxMatrix L ω S)) {G : Mat K} (hG : IsUnit G)
    (W : J → Matrix I K ℝ) (q : Vec I) :
    let A := fluxMatrix L ω S
    let η := A⁻¹ *ᵥ q
    let u := romAction ω G W S q
    l2 (A *ᵥ u - q) ≤ delta T S σ (η-u) :=
  (sweep_free_rom hT (fun j => coercive_of_psd (hc j)) hσ (lower_of_psd hl)
    hw hs S hA hG W q).2

end «MSRB-krylov».RTE


end
