module

public import «MSRB-krylov».FCG.Cholesky
public import PaperLib.NumericalAnalysis.LinearAlgebra.BlockCholesky
public import PaperLib.NumericalAnalysis.ModelReduction.ReducedBasisProjection

/-! Corollary 4.4 with a factor constructed by PaperLib. The original result
still accepts any supplied factor over any finite reduced index type. -/
@[expose] public section
noncomputable section
open Matrix
open PaperLib.ReducedBasis
namespace «MSRB-krylov».FCG
variable {n : Type*} [Fintype n] [DecidableEq n] {p : ℕ}
  {A : Matrix n n ℝ} {W : Matrix n (Fin p) ℝ}

omit [DecidableEq n] in
/-- Full rank and SPD suffice to obtain the solution and its uniqueness. -/
theorem reduced_unique (ha : A.PosDef) (hw : Function.Injective W.mulVec) (r : n → ℝ) :
    ∃! c, (Wᵀ * A * W) *ᵥ c = Wᵀ *ᵥ r :=
  by simpa only [isGalerkinReducedSol_def, galerkinMatrix_def, galerkinRhs_def] using
    PaperLib.ReducedBasis.existsUnique_isGalerkinReducedSol ha r hw

/-- Produce an invertible lower factor and the indicator without requiring a
factorization certificate from the caller. -/
theorem canonical_evaluation (ha : A.PosDef) (hw : Function.Injective W.mulVec)
    {e : n → ℝ} (he : e ≠ 0) :
    ∃ L : Matrix (Fin p) (Fin p) ℝ, L.IsLowerTriangular ∧ IsUnit L ∧
      Wᵀ * A * W = L * Lᵀ ∧
      romError A W e ^ 2 =
        1 - sqNorm (L⁻¹ *ᵥ (Wᵀ *ᵥ (A *ᵥ e))) / ((A *ᵥ e) ⬝ᵥ e) := by
  have hg := gram_posDef ha W hw
  exact ⟨hg.choleskyFactor, hg.isLowerTriangular_choleskyFactor,
    hg.isUnit_choleskyFactor, hg.choleskyFactor_mul_transpose.symm,
    cholesky_evaluation ha hw hg.choleskyFactor_mul_transpose.symm he⟩

end «MSRB-krylov».FCG
