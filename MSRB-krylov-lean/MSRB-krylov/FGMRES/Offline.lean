/-
(12)–(15), (25), (51)
Check inverse-action updates, affine assembly and reduction over evaluated samples.
-/
module

public import «MSRB-krylov».FGMRES.Accuracy

@[expose] public section

/-! # Offline inverse updates, affine assembly and sample-wise acceptance -/
namespace «MSRB-krylov».FGMRES
open Matrix
variable {V : Type*} [AddCommGroup V] [Module ℝ V]

/-- (12)–(13). The updated vector solves the new system.
The weights are the Arnoldi column entries, β the nonzero subdiagonal. -/
theorem inverse_update {m : ℕ} (A : V →ₗ[ℝ] V) (q η : Fin m → V)
    (hη : ∀ i, A (η i) = q i) (z : V) (h : Fin m → ℝ)
    (β : ℝ) (qNext : V) (hq : β • qNext = A z - ∑ i, h i • q i) (hb : β ≠ 0) :
    A (β⁻¹ • (z - ∑ i, h i • η i)) = qNext := by
  simp only [map_smul, map_sub, map_sum, hη, ← hq, inv_smul_smul₀ hb]

/-- (15), using a linear equivalence for the nonsingular operator. -/
theorem defect_representation (A : V ≃ₗ[ℝ] V) (z q : V) :
    z = A.symm q + A.symm (A z - q) := by
  rw [map_sub, LinearEquiv.symm_apply_apply, add_sub_cancel]

/-- Reduced affine operators, (14). -/
theorem affine_assembly {n p J : Type*} [Fintype n] [Fintype J]
    (W : Matrix n p ℝ) (A : J → Matrix n n ℝ) (θ : J → ℝ) :
    Wᵀ * (∑ j, θ j • A j) * W = ∑ j, θ j • (Wᵀ * A j * W) := by
  simp only [Matrix.mul_sum, Matrix.sum_mul, Matrix.mul_smul, Matrix.smul_mul]

/-- The maximum test in (25) and (51), given pointwise (19).
Set Δ to the defect norm for the direct test, or use any majorant. -/
theorem evaluated_reduction {I : Type*} [Fintype I] [Nonempty I]
    (fgPrev ffPrev fgNext defect Δ : I → ℝ) (τ : ℝ)
    (hactive : ∀ i, 0 < fgPrev i) (hmin : ∀ i, fgPrev i ≤ ffPrev i)
    (hstep : ∀ i, fgNext i ≤ ffPrev i * defect i)
    (hbound : ∀ i, defect i ≤ Δ i)
    (htest : Finset.univ.sup' Finset.univ_nonempty
      (fun i => ffPrev i / fgPrev i * Δ i) ≤ τ) :
    ∀ i, fgNext i / fgPrev i ≤ τ := by
  intro i
  have hi : ffPrev i / fgPrev i * Δ i ≤ τ :=
    (Finset.le_sup' (f := fun j => ffPrev j / fgPrev j * Δ j) (Finset.mem_univ i)).trans htest
  rw [div_mul_eq_mul_div] at hi
  exact (div_le_div_of_nonneg_right ((hstep i).trans
    (mul_le_mul_of_nonneg_left (hbound i) ((hactive i).le.trans (hmin i)))) (hactive i).le).trans hi

end «MSRB-krylov».FGMRES
