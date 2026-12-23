module

public import «MSRB-krylov».FCG.Core
public import Mathlib.LinearAlgebra.Matrix.PosDef

import PaperLib.NumericalAnalysis.ModelReduction.ReducedBasisProjection

/-! (52)–(53) — Derive energy orthogonality from the reduced equation and connect it to the
inverse formula. -/

public section

/-! # Matrix form of the algorithm
The bridge from (52) requires the reduced equation itself. Full column rank
is used only to obtain that equation from the explicit inverse in (53). -/

noncomputable section
open PaperLib.ReducedBasis
namespace «MSRB-krylov».FCG
open Matrix

variable {n p : Type*} [Fintype n] [DecidableEq n] [Fintype p]

/-- The matrix-induced bilinear form, with the ordinary real dot product. -/
@[expose] def energyForm (A : Matrix n n ℝ) : (n → ℝ) →ₗ[ℝ] (n → ℝ) →ₗ[ℝ] ℝ :=
  Matrix.toLinearMap₂' ℝ A

theorem energyForm_apply (A : Matrix n n ℝ) (x y : n → ℝ) :
    energyForm A x y = x ⬝ᵥ (A *ᵥ y) := Matrix.toLinearMap₂'_apply' A x y

theorem energyForm_isSPD {A : Matrix n n ℝ} (hA : A.PosDef) : IsSPD (energyForm A) := by
  constructor
  · intro x y
    have ht : Aᵀ = A := (conjTranspose_eq_transpose_of_trivial A).symm.trans hA.1.eq
    rw [energyForm_apply, energyForm_apply, dotProduct_mulVec, ← mulVec_transpose, ht,
      dotProduct_comm]
  · intro x hx
    rw [energyForm_apply]
    simpa only [star_trivial] using hA.dotProduct_mulVec_pos hx

/-- The implementation using dᵀr and the energy-inner-product step coincide. -/
theorem step_residual {A : Matrix n n ℝ} (hA : A.PosDef) (e d : n → ℝ) :
    stepSize (energyForm A) e d = (d ⬝ᵥ (A *ᵥ e)) / (d ⬝ᵥ (A *ᵥ d)) := by
  rw [stepSize, (energyForm_isSPD hA).1 e d, energyForm_apply, energyForm_apply]

/-- Test the reduced system against any reduced vector z. -/
theorem galerkin_test {A : Matrix n n ℝ} (hA : A.PosDef) (W : Matrix n p ℝ)
    (e : n → ℝ) (c : p → ℝ) (hred : (Wᵀ * A * W) *ᵥ c = Wᵀ *ᵥ (A *ᵥ e))
    (z : p → ℝ) : energyForm A (e - W *ᵥ c) (W *ᵥ z) = 0 := by
  -- PaperLib tests the residual with the opposite sign.
  have hr : PaperLib.ReducedBasis.IsGalerkinReducedSol A (A *ᵥ e) W c := by
    simpa only [isGalerkinReducedSol_def, galerkinMatrix_def, galerkinRhs_def] using hred
  have hz := PaperLib.ReducedBasis.isGalerkinReducedSol_iff_forall_dotProduct.mp hr z
  rw [(energyForm_isSPD hA).1, energyForm_apply, mulVec_sub, ← neg_sub (A *ᵥ (W *ᵥ c)),
    dotProduct_neg, hz, neg_zero]

/-- The pure ROM preconditioner in (53). -/
@[expose] def romPrecond [DecidableEq p] (A : Matrix n n ℝ) (W : Matrix n p ℝ) : Matrix n n ℝ :=
  W * (Wᵀ * A * W)⁻¹ * Wᵀ

omit [DecidableEq n] in
/-- A genuine basis makes the reduced Gram matrix positive definite. -/
theorem gram_posDef {A : Matrix n n ℝ} (hA : A.PosDef)
    (W : Matrix n p ℝ) (hW : Function.Injective W.mulVec) :
    (Wᵀ * A * W).PosDef := by
  simpa only [galerkinMatrix_def] using PaperLib.ReducedBasis.posDef_galerkinMatrix hA hW

omit [DecidableEq n] in
/-- The matrix inverse is used only after proving that its determinant is a unit. -/
theorem rom_reduced [DecidableEq p] {A : Matrix n n ℝ} (hA : A.PosDef)
    (W : Matrix n p ℝ) (hW : Function.Injective W.mulVec) (r : n → ℝ) :
    ∃ c : p → ℝ, romPrecond A W *ᵥ r = W *ᵥ c ∧
      (Wᵀ * A * W) *ᵥ c = Wᵀ *ᵥ r := by
  have hu : IsUnit (Wᵀ * A * W) := by
    simpa only [galerkinMatrix_def] using PaperLib.ReducedBasis.isUnit_galerkinMatrix hA hW
  have hunit := (Matrix.isUnit_iff_isUnit_det _).mp hu
  refine ⟨(Wᵀ * A * W)⁻¹ *ᵥ (Wᵀ *ᵥ r), ?_, ?_⟩
  · rw [romPrecond, ← mulVec_mulVec, ← mulVec_mulVec]
  · rw [mulVec_mulVec _ (Wᵀ * A * W), Matrix.mul_nonsing_inv _ hunit, one_mulVec]

/-- Relative Galerkin error for the reduced basis W, with score zero for a converged sample. -/
@[expose] def romError [DecidableEq p] (A : Matrix n n ℝ) (W : Matrix n p ℝ) (e : n → ℝ) :=
  if e = 0 then 0 else relativeError (energyForm A) e (romPrecond A W *ᵥ (A *ᵥ e))

/-- A converged sample contributes zero without forming a ratio or solving a system. -/
theorem romError_zero [DecidableEq p] (A : Matrix n n ℝ) (W : Matrix n p ℝ) :
    romError A W 0 = 0 := by
  simp [romError]

end «MSRB-krylov».FCG
