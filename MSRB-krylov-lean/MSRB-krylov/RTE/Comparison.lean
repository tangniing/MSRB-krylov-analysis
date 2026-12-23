module

public import «MSRB-krylov».RTE.SweepFree

/-! Remark 3.6 — Characterize equality and strict gain over the triangle bound. -/

public section

noncomputable section
open Matrix
/-! ## Remark 3.6. Sharp comparison, including all equality cases.
The scalar σ is any certified positive lower bound, not necessarily optimal.
-/
namespace «MSRB-krylov».RTE
variable {I : Type*} [Fintype I] [DecidableEq I] {T : Mat I} {σ : ℝ}

/-- One-solve estimate obtained by bounding the two distances to the center. -/
@[expose] def triangleBound (T S : Mat I) (σ : ℝ) (e : Vec I) :=
  let h := center T (S *ᵥ e)
  l2 (e-h) + weighted T h / Real.sqrt σ

/-- A sum of two nonnegative terms, with z = T⁻¹ x. -/
theorem inverse_gap (hT : T.PosDef) (σ : ℝ) (x : Vec I) :
    let z := T⁻¹ *ᵥ x
    l2 x ^ 2 - σ * weighted T⁻¹ x ^ 2 =
      l2 (x - σ • z) ^ 2 + σ * (z ⬝ᵥ (T *ᵥ z) - σ * (z ⬝ᵥ z)) := by
  intro z
  have hz : T *ᵥ z = x := solve hT.isUnit _
  rw [l2_sq, l2_sq, weighted_sq hT.inv, hz, sub_dotProduct,
    dotProduct_sub, dotProduct_sub, dotProduct_smul, smul_dotProduct,
    smul_dotProduct, dotProduct_smul, dotProduct_comm z x]
  simp only [smul_eq_mul, z]
  ring

theorem inverse_comparison (hT : T.PosDef) (hσ : 0 < σ)
    (hl : (T - σ • (1 : Mat I)).PosSemidef) (x : Vec I) :
    weighted T⁻¹ x ≤ l2 x / Real.sqrt σ ∧
    (weighted T⁻¹ x < l2 x / Real.sqrt σ ↔ T *ᵥ x ≠ σ • x) := by
  let z := T⁻¹ *ᵥ x
  have hz : T *ᵥ z = x := solve hT.isUnit _
  have hgap : 0 ≤ l2 x ^ 2 - σ * weighted T⁻¹ x ^ 2 := by
    rw [inverse_gap hT]
    exact add_nonneg (sq_nonneg _) (mul_nonneg hσ.le (sub_nonneg.mpr (lower_of_psd hl z)))
  have heq : l2 x ^ 2 - σ * weighted T⁻¹ x ^ 2 = 0 ↔ T *ᵥ x = σ • x := by
    constructor
    · intro he
      have he' := inverse_gap hT σ x
      change _ = l2 (x - σ • z) ^ 2 + σ * (z ⬝ᵥ (T *ᵥ z) - σ * (z ⬝ᵥ z)) at he'
      have hn := mul_nonneg hσ.le (sub_nonneg.mpr (lower_of_psd hl z))
      have hzero : l2 (x - σ • z) ^ 2 = 0 := by linarith [sq_nonneg (l2 (x - σ • z))]
      rw [l2_sq, dotProduct_self_eq_zero, sub_eq_zero] at hzero
      calc
        T *ᵥ x = T *ᵥ (σ • z) := by rw [← hzero]
        _ = σ • x := by rw [mulVec_smul, hz]
    · intro he
      have he' : x = σ • z := by
        apply (mulVec_injective_iff_isUnit.mpr hT.isUnit)
        rw [mulVec_smul, hz, he]
      rw [l2_sq, weighted_sq hT.inv]
      change x ⬝ᵥ x - σ * (x ⬝ᵥ z) = 0
      rw [← smul_eq_mul, ← dotProduct_smul, ← he', sub_self]
  have ha : 0 ≤ weighted T⁻¹ x * Real.sqrt σ :=
    mul_nonneg (Real.sqrt_nonneg _) (Real.sqrt_nonneg _)
  have hb : 0 ≤ l2 x := norm_nonneg _
  have hp := Real.sqrt_pos.mpr hσ
  rw [le_div_iff₀ hp, lt_div_iff₀ hp, ← sq_le_sq₀ ha hb, ← sq_lt_sq₀ ha hb,
    mul_pow, Real.sq_sqrt hσ.le, mul_comm (weighted T⁻¹ x ^ 2)]
  refine ⟨sub_nonneg.mp hgap, ?_⟩
  rw [← sub_pos, lt_iff_le_and_ne, and_iff_right hgap, ne_comm, ne_eq, heq]

theorem triangle_nonneg (T S : Mat I) (σ : ℝ) (e : Vec I) :
    0 ≤ triangleBound T S σ e :=
  add_nonneg (norm_nonneg _) (div_nonneg (Real.sqrt_nonneg _) (Real.sqrt_nonneg _))

/-- Exact identity in Remark 3.6. -/
theorem comparison_gap (hσ : 0 < σ) (T S : Mat I) (e : Vec I) :
    let h := center T (S *ᵥ e)
    triangleBound T S σ e ^ 2 - delta T S σ e ^ 2 =
      2 * weighted T h * (l2 (e-h) / Real.sqrt σ - weighted T⁻¹ (e-h)) := by
  intro h
  have hn : 0 ≤ radicand T σ e h := by
    unfold radicand weighted
    positivity
  change (l2 (e-h) + weighted T h / Real.sqrt σ) ^ 2 -
    Real.sqrt (radicand T σ e h) ^ 2 = _
  rw [Real.sq_sqrt hn, add_sq, div_pow, Real.sq_sqrt hσ.le, radicand]
  ring

theorem delta_le_triangle (hT : T.PosDef) (hσ : 0 < σ)
    (hl : (T - σ • (1 : Mat I)).PosSemidef) (S : Mat I) (e : Vec I) :
    delta T S σ e ≤ triangleBound T S σ e := by
  apply (sq_le_sq₀ (show 0 ≤ delta T S σ e from Real.sqrt_nonneg _) (triangle_nonneg T S σ e)).mp
  rw [← sub_nonneg, comparison_gap hσ]
  exact mul_nonneg (mul_nonneg (by norm_num) (Real.sqrt_nonneg _))
    (sub_nonneg.mpr (inverse_comparison hT hσ hl _).1)

theorem strict_iff (hT : T.PosDef) (hσ : 0 < σ)
    (hl : (T - σ • (1 : Mat I)).PosSemidef) (S : Mat I) (e : Vec I) :
    let h := center T (S *ᵥ e)
    delta T S σ e < triangleBound T S σ e ↔
      h ≠ 0 ∧ T *ᵥ (e-h) ≠ σ • (e-h) := by
  intro h
  rw [← sq_lt_sq₀ (show 0 ≤ delta T S σ e from Real.sqrt_nonneg _) (triangle_nonneg T S σ e),
    ← sub_pos, comparison_gap hσ]
  by_cases hh : h = 0
  · change 0 < 2 * weighted T h * (l2 (e-h) / Real.sqrt σ - weighted T⁻¹ (e-h)) ↔ _
    simp [hh, weighted]
  have hp : 0 < weighted T h := Real.sqrt_pos.mpr (by simpa using hT.dotProduct_mulVec_pos hh)
  rw [mul_pos_iff_of_pos_left (mul_pos (by norm_num : (0:ℝ) < 2) hp),
    sub_pos, (inverse_comparison hT hσ hl _).2, and_iff_right hh]

theorem equality_iff (hT : T.PosDef) (hσ : 0 < σ)
    (hl : (T - σ • (1 : Mat I)).PosSemidef) (S : Mat I) (e : Vec I) :
    let h := center T (S *ᵥ e)
    delta T S σ e = triangleBound T S σ e ↔
      h = 0 ∨ T *ᵥ (e-h) = σ • (e-h) := by
  intro h
  have hh : delta T S σ e = triangleBound T S σ e ↔ ¬ delta T S σ e < triangleBound T S σ e :=
    ⟨fun he => not_lt_of_ge he.ge,
      fun hn => le_antisymm (delta_le_triangle hT hσ hl S e) (le_of_not_gt hn)⟩
  have hi : delta T S σ e < triangleBound T S σ e ↔ h ≠ 0 ∧ T *ᵥ (e-h) ≠ σ • (e-h) :=
    strict_iff hT hσ hl S e
  rw [hh, hi]
  simp only [ne_eq, not_and_or, not_not]

theorem uniform_eq (hT : T.PosDef) (hσ : 0 < σ)
    (hu : T = σ • (1 : Mat I)) (S : Mat I) (e : Vec I) :
    delta T S σ e = triangleBound T S σ e := by
  have hl : (T - σ • (1 : Mat I)).PosSemidef := by rw [hu, sub_self]; exact PosSemidef.zero
  apply (equality_iff hT hσ hl S e).mpr
  right
  rw [hu, smul_mulVec, one_mulVec]

theorem center_zero_iff (hT : T.PosDef) (g : Vec I) :
    center T g = 0 ↔ g = 0 := by
  constructor
  · intro hz
    have he := center_eq hT g
    rw [hz, mulVec_zero, eq_comm, smul_eq_zero] at he
    exact he.resolve_left (by norm_num)
  · intro hz
    simp [hz, center]

/-- An equivalent strictness test using the scattering source. -/
theorem strict_source_iff (hT : T.PosDef) (hσ : 0 < σ)
    (hl : (T - σ • (1 : Mat I)).PosSemidef) (S : Mat I) (e : Vec I) :
    let d := e - center T (S *ᵥ e)
    delta T S σ e < triangleBound T S σ e ↔
      S *ᵥ e ≠ 0 ∧ T *ᵥ d ≠ σ • d := by
  intro d
  exact (strict_iff hT hσ hl S e).trans (and_congr (not_congr (center_zero_iff hT _)) Iff.rfl)

end «MSRB-krylov».RTE

end
