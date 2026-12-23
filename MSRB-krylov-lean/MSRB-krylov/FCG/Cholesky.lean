module

public import «MSRB-krylov».FCG.Galerkin
public import Mathlib.Analysis.InnerProductSpace.PiL2

/-! Corollary 4.4, (72)–(76) — Convert the correction energy to a squared forward-solve norm.
The second part extends the factor while keeping the old basis columns fixed. -/

public section

noncomputable section
namespace «MSRB-krylov».FCG
open Matrix
variable {n p s : Type*} [Fintype n] [DecidableEq n] [Fintype p] [DecidableEq p]
  [Fintype s] [DecidableEq s]
variable {A : Matrix n n ℝ} {W : Matrix n p ℝ} {L G : Matrix p p ℝ}

/-- Squared Euclidean norm, in coordinates. -/
@[expose] def sqNorm (y : p → ℝ) : ℝ := y ⬝ᵥ y

omit [DecidableEq p] in
theorem sqNorm_eq (y : p → ℝ) : sqNorm y = ‖WithLp.toLp 2 y‖ ^ 2 := by
  rw [EuclideanSpace.norm_sq_eq, sqNorm, dotProduct]
  simp [Real.norm_eq_abs, pow_two]

omit [DecidableEq p] in
theorem sqNorm_pos_iff (y : p → ℝ) : 0 < sqNorm y ↔ y ≠ 0 := by
  have hn : 0 ≤ sqNorm y := by rw [sqNorm_eq]; exact sq_nonneg _
  rw [lt_iff_le_and_ne, and_iff_right hn, ne_comm, ne_eq, sqNorm, dotProduct_self_eq_zero]

theorem denominator_pos (hA : A.PosDef) {e : n → ℝ} (he : e ≠ 0) :
    0 < (A *ᵥ e) ⬝ᵥ e := by
  rw [dotProduct_comm, ← energyForm_apply]
  exact (energyForm_isSPD hA).2 _ he

theorem factor_unit (hG : G.PosDef) (hL : G = L * Lᵀ) : IsUnit L := by
  have hd := (isUnit_iff_isUnit_det G).mp hG.isUnit
  rw [hL, det_mul] at hd
  exact (isUnit_iff_isUnit_det L).mpr (isUnit_of_mul_isUnit_left hd)

theorem inv_solve (hG : IsUnit G) (g : p → ℝ) : G *ᵥ (G⁻¹ *ᵥ g) = g := by
  rw [mulVec_mulVec, mul_nonsing_inv G ((isUnit_iff_isUnit_det G).mp hG), one_mulVec]

/-- The second equality in (74). -/
theorem forward_energy (hG : G.PosDef) (hL : G = L * Lᵀ) (g : p → ℝ) :
    g ⬝ᵥ (G⁻¹ *ᵥ g) = sqNorm (L⁻¹ *ᵥ g) := by
  have hu := factor_unit hG hL
  have hy : Lᵀ *ᵥ (G⁻¹ *ᵥ g) = L⁻¹ *ᵥ g := by
    apply (mulVec_injective_iff_isUnit.mpr hu)
    rw [inv_solve hu, mulVec_mulVec, ← hL, inv_solve hG.isUnit]
  calc
    _ = (L *ᵥ (L⁻¹ *ᵥ g)) ⬝ᵥ (G⁻¹ *ᵥ g) := by rw [inv_solve hu]
    _ = _ := by rw [← vecMul_transpose, ← dotProduct_mulVec, hy, sqNorm]

/-- The first equality in (74), without assuming a nonzero correction. -/
theorem correction_energy (hA : A.PosDef) (hW : Function.Injective W.mulVec)
    (e : n → ℝ) :
    let g := Wᵀ *ᵥ (A *ᵥ e)
    let w := romPrecond A W *ᵥ (A *ᵥ e)
    energyNorm (energyForm A) w ^ 2 = g ⬝ᵥ ((Wᵀ * A * W)⁻¹ *ᵥ g) := by
  intro g w
  let c := (Wᵀ * A * W)⁻¹ *ᵥ g
  have hc : (Wᵀ * A * W) *ᵥ c = g := inv_solve (gram_posDef hA W hW).isUnit g
  have hw : w = W *ᵥ c := by
    unfold w romPrecond
    rw [← mulVec_mulVec, ← mulVec_mulVec]
  have hleft : (W *ᵥ c) ⬝ᵥ (A *ᵥ (W *ᵥ c)) = c ⬝ᵥ (Wᵀ *ᵥ (A *ᵥ (W *ᵥ c))) := by
    rw [dotProduct_mulVec c Wᵀ, vecMul_transpose]
  rw [hw, energyNorm_sq _ (energyForm_isSPD hA), energyForm_apply, hleft,
    mulVec_mulVec (W *ᵥ c) Wᵀ A, mulVec_mulVec c (Wᵀ * A) W, hc, dotProduct_comm]

theorem galerkin_pythagoras (hA : A.PosDef) (hW : Function.Injective W.mulVec)
    (e : n → ℝ) :
    let w := romPrecond A W *ᵥ (A *ᵥ e)
    energyNorm (energyForm A) (e-w) ^ 2 =
      (A *ᵥ e) ⬝ᵥ e - energyNorm (energyForm A) w ^ 2 := by
  intro w
  obtain ⟨c,hw,hc⟩ := rom_reduced hA W hW (A *ᵥ e)
  have ho : energyForm A (e-w) w = 0 := by
    unfold w
    rw [hw]
    exact galerkin_test hA W e c hc c
  have hb := energyForm_isSPD hA
  rw [energyNorm_sq _ hb, energyNorm_sq _ hb, dotProduct_comm, ← energyForm_apply]
  rw [map_sub, LinearMap.sub_apply] at ho
  simp only [map_sub, LinearMap.sub_apply, hb.1 w e]
  linarith

/-- Corollary 4.4. The factorization is supplied. Invertibility is derived. -/
theorem cholesky_evaluation (hA : A.PosDef) (hW : Function.Injective W.mulVec)
    (hL : Wᵀ * A * W = L * Lᵀ) {e : n → ℝ} (he : e ≠ 0) :
    romError A W e ^ 2 =
      1 - sqNorm (L⁻¹ *ᵥ (Wᵀ *ᵥ (A *ᵥ e))) / ((A *ᵥ e) ⬝ᵥ e) := by
  have hp := denominator_pos hA he
  have hw := correction_energy hA hW e
  have hpy := galerkin_pythagoras hA hW e
  dsimp only at hw hpy
  rw [romError, ite_eq_right he, relativeError, div_pow, hpy, hw,
    forward_energy (gram_posDef hA W hW) hL,
    energyNorm_sq _ (energyForm_isSPD hA), energyForm_apply, dotProduct_comm e,
    sub_div, div_self hp.ne']

/-! ## Adding s POD columns, preserving the old coordinates. -/
variable {U : Matrix n s ℝ} {B : Matrix s p ℝ} {C : Matrix s s ℝ}

/-- Concatenate the old basis and the new columns using a disjoint union of indices. -/
def appendBasis (W : Matrix n p ℝ) (U : Matrix n s ℝ) : Matrix n (p ⊕ s) ℝ :=
  Matrix.of fun i => Sum.elim (W i) (U i)

omit [DecidableEq n] [DecidableEq p] [DecidableEq s] [Fintype p] [Fintype s] in
theorem append_rhs (W : Matrix n p ℝ) (U : Matrix n s ℝ) (r : n → ℝ) :
    (appendBasis W U)ᵀ *ᵥ r = Sum.elim (Wᵀ *ᵥ r) (Uᵀ *ᵥ r) := by
  funext i
  cases i <;> rfl

omit [DecidableEq n] [DecidableEq p] [DecidableEq s] [Fintype p] [Fintype s] in
theorem append_gram (A : Matrix n n ℝ) (W : Matrix n p ℝ) (U : Matrix n s ℝ) :
    (appendBasis W U)ᵀ * A * appendBasis W U =
      fromBlocks (Wᵀ * A * W) (Wᵀ * A * U) (Uᵀ * A * W) (Uᵀ * A * U) := by
  ext i j
  cases i <;> cases j <;> rfl

omit [DecidableEq n] [DecidableEq p] [DecidableEq s] in
/-- Compute the off-diagonal block by B Lᵀ = Uᵀ A W, then factor the Schur complement. -/
theorem extend_factor (hA : A.PosDef) (hL : Wᵀ * A * W = L * Lᵀ)
    (hB : B * Lᵀ = Uᵀ * A * W) (hC : C * Cᵀ = Uᵀ * A * U - B * Bᵀ) :
    (appendBasis W U)ᵀ * A * appendBasis W U =
      fromBlocks L 0 B C * (fromBlocks L 0 B C)ᵀ := by
  have ht : Aᵀ = A := (conjTranspose_eq_transpose_of_trivial A).symm.trans hA.1.eq
  have hb := congrArg Matrix.transpose hB
  simp only [transpose_mul, transpose_transpose, ht, ← Matrix.mul_assoc] at hb
  rw [append_gram, fromBlocks_transpose, fromBlocks_multiply]
  simp only [transpose_zero, Matrix.zero_mul, Matrix.mul_zero, add_zero,
    hL, hb, hB, hC, add_sub_cancel]

theorem new_block_unit (h : IsUnit (fromBlocks L 0 B C)) : IsUnit C := by
  rw [isUnit_iff_isUnit_det, det_fromBlocks_zero₁₂] at h
  exact (isUnit_iff_isUnit_det C).mpr (isUnit_of_mul_isUnit_right h)

/-- New part of the forward solution after subtracting the old block's contribution. -/
def newForward (B : Matrix s p ℝ) (C : Matrix s s ℝ) (y : p → ℝ) (gNew : s → ℝ) :=
  C⁻¹ *ᵥ (gNew - B *ᵥ y)

/-- (75) as a block forward solve. -/
theorem block_forward (hL : IsUnit L) (hC : IsUnit C) (B : Matrix s p ℝ)
    (g : p → ℝ) (gNew : s → ℝ) :
    fromBlocks L 0 B C *ᵥ Sum.elim (L⁻¹ *ᵥ g) (newForward B C (L⁻¹ *ᵥ g) gNew) =
      Sum.elim g gNew := by
  rw [fromBlocks_mulVec]
  simp only [Sum.elim_comp_inl, Sum.elim_comp_inr, zero_mulVec, add_zero,
    newForward, inv_solve hL, inv_solve hC, add_sub_cancel]

omit [DecidableEq p] [DecidableEq s] in
theorem sqNorm_append (y : p → ℝ) (z : s → ℝ) :
    sqNorm (Sum.elim y z) = sqNorm y + sqNorm z := by
  unfold sqNorm dotProduct
  rw [Fintype.sum_sum_type]
  rfl

omit [DecidableEq n] [DecidableEq s] in
/-- The new Schur complement is SPD before choosing C. -/
theorem schur_posDef (hA : A.PosDef) (hW : Function.Injective W.mulVec)
    (hFull : Function.Injective (appendBasis W U).mulVec)
    (hL : Wᵀ * A * W = L * Lᵀ) (hB : B * Lᵀ = Uᵀ * A * W) :
    (Uᵀ * A * U - B * Bᵀ).PosDef := by
  have ht : Aᵀ = A := (conjTranspose_eq_transpose_of_trivial A).symm.trans hA.1.eq
  have hb := congrArg Matrix.transpose hB
  simp only [transpose_mul, transpose_transpose, ht, ← Matrix.mul_assoc] at hb
  have hu := (isUnit_transpose L).mpr (factor_unit (gram_posDef hA W hW) hL)
  apply posDef_iff_dotProduct_mulVec.mpr; constructor
  · unfold IsHermitian
    rw [conjTranspose_eq_transpose_of_trivial, transpose_sub, transpose_mul,
      transpose_mul, transpose_mul, transpose_transpose, transpose_transpose, ht,
        ← Matrix.mul_assoc]
  intro y hy
  let x := (Lᵀ)⁻¹ *ᵥ (-(Bᵀ *ᵥ y))
  have hx : Lᵀ *ᵥ x = -(Bᵀ *ᵥ y) := inv_solve hu _
  have hv : Sum.elim x y ≠ 0 := by
    intro h
    exact hy (funext fun i => congrFun h (Sum.inr i))
  have hpos := (gram_posDef hA _ hFull).dotProduct_mulVec_pos hv
  rw [append_gram, hL, ← hb, ← hB, fromBlocks_mulVec] at hpos
  simp only [Sum.elim_comp_inl, Sum.elim_comp_inr, ← mulVec_mulVec, hx, mulVec_neg,
    neg_add_cancel, star_trivial] at hpos
  rw [star_trivial, sub_mulVec, ← mulVec_mulVec y B Bᵀ]
  unfold dotProduct at hpos
  rw [Fintype.sum_sum_type] at hpos
  unfold dotProduct
  simp only [← mulVec_mulVec, Pi.sub_apply, sub_eq_add_neg]
  simpa only [Sum.elim_inl, Sum.elim_inr, Pi.zero_apply, mul_zero, Finset.sum_const_zero,
    zero_add, Pi.add_apply, Pi.neg_apply, neg_add_eq_sub, sub_eq_add_neg, add_comm] using hpos

/-- Actual relative ROM error squared, independent of any choice of factor. -/
def romErrorSq (A : Matrix n n ℝ) (W : Matrix n p ℝ) (e : n → ℝ) :=
  romError A W e ^ 2

/-- (76), with arbitrary old and new block sizes. -/
theorem incremental_update (hA : A.PosDef) (hW : Function.Injective W.mulVec)
    (hFull : Function.Injective (appendBasis W U).mulVec)
    (hL : Wᵀ * A * W = L * Lᵀ) (hB : B * Lᵀ = Uᵀ * A * W)
    (hC : C * Cᵀ = Uᵀ * A * U - B * Bᵀ) {e : n → ℝ} (he : e ≠ 0) :
    let r := A *ᵥ e
    let y := L⁻¹ *ᵥ (Wᵀ *ᵥ r)
    let yNew := newForward B C y (Uᵀ *ᵥ r)
    romErrorSq A (appendBasis W U) e = romErrorSq A W e - sqNorm yNew / (r ⬝ᵥ e) := by
  intro r y yNew
  have hf := extend_factor hA hL hB hC
  have hu := factor_unit (gram_posDef hA _ hFull) hf
  have hl := factor_unit (gram_posDef hA W hW) hL
  have hc := new_block_unit hu
  have hy : (fromBlocks L 0 B C)⁻¹ *ᵥ ((appendBasis W U)ᵀ *ᵥ r) = Sum.elim y yNew := by
    apply (mulVec_injective_iff_isUnit.mpr hu)
    rw [inv_solve hu, append_rhs]
    exact (block_forward hl hc B (Wᵀ *ᵥ r) (Uᵀ *ᵥ r)).symm
  unfold romErrorSq
  rw [cholesky_evaluation hA hFull hf he, cholesky_evaluation hA hW hL he, hy, sqNorm_append]
  change 1 - (sqNorm y + sqNorm yNew) / (r ⬝ᵥ e) =
    1 - sqNorm y / (r ⬝ᵥ e) - sqNorm yNew / (r ⬝ᵥ e)
  rw [add_div, sub_add_eq_sub_sub]

/-- Enlargement cannot increase the relative error. Strict gain is equivalent
to a nonzero residual in the new triangular equations. -/
theorem incremental_gain (hA : A.PosDef) (hW : Function.Injective W.mulVec)
    (hFull : Function.Injective (appendBasis W U).mulVec)
    (hL : Wᵀ * A * W = L * Lᵀ) (hB : B * Lᵀ = Uᵀ * A * W)
    (hC : C * Cᵀ = Uᵀ * A * U - B * Bᵀ) {e : n → ℝ} (he : e ≠ 0) :
    let r := A *ᵥ e
    let y := L⁻¹ *ᵥ (Wᵀ *ᵥ r)
    let gNew := Uᵀ *ᵥ r
    romErrorSq A (appendBasis W U) e ≤ romErrorSq A W e ∧
    (romErrorSq A (appendBasis W U) e < romErrorSq A W e ↔
      gNew ≠ B *ᵥ y) := by
  intro r y gNew
  let z := newForward B C y gNew
  have hp : 0 < r ⬝ᵥ e := denominator_pos hA he
  have hc := new_block_unit (factor_unit (gram_posDef hA _ hFull) (extend_factor hA hL hB hC))
  have hz : C *ᵥ z = gNew - B *ᵥ y := inv_solve hc _
  have heq : z = 0 ↔ gNew = B *ᵥ y := by
    calc
      z = 0 ↔ C *ᵥ z = C *ᵥ 0 :=
        (mulVec_injective_iff_isUnit.mpr hc).eq_iff.symm
      _ ↔ gNew = B *ᵥ y := by rw [hz, mulVec_zero, sub_eq_zero]
  have hu : romErrorSq A (appendBasis W U) e = romErrorSq A W e - sqNorm z / (r ⬝ᵥ e) :=
    incremental_update hA hW hFull hL hB hC he
  rw [hu]
  have hn : 0 ≤ sqNorm z := by rw [sqNorm_eq]; exact sq_nonneg _
  refine ⟨sub_le_self _ (div_nonneg hn hp.le), ?_⟩
  rw [sub_lt_self_iff, lt_div_iff₀ hp, zero_mul, sqNorm_pos_iff, ne_eq, heq]

/-- The amount captured by the reduced basis cannot exceed the full energy. -/
theorem captured_le_total (hA : A.PosDef) (hW : Function.Injective W.mulVec)
    (hL : Wᵀ * A * W = L * Lᵀ) (e : n → ℝ) :
    sqNorm (L⁻¹ *ᵥ (Wᵀ *ᵥ (A *ᵥ e))) ≤ (A *ᵥ e) ⬝ᵥ e := by
  have hpy := galerkin_pythagoras hA hW e
  have hw := correction_energy hA hW e
  dsimp only at hw hpy
  rw [hw, forward_energy (gram_posDef hA W hW) hL] at hpy
  exact sub_nonneg.mp ((sq_nonneg _).trans_eq hpy)

end «MSRB-krylov».FCG
end
