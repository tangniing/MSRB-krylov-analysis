module
public import «MSRB-krylov».FGMRES.Residuals
public import PaperLib.NumericalAnalysis.LinearAlgebra.Krylov.FlexibleGMRES

@[expose] public section
noncomputable section
open Matrix
namespace «MSRB-krylov».FGMRES.Arnoldi
variable {I : Type*} [Fintype I] {k : ℕ} {Q : ℕ → EuclideanSpace ℝ I}
variable {P : ℕ → EuclideanSpace ℝ I → EuclideanSpace ℝ I}
variable [DecidableEq I] {A : Matrix I I ℝ} {r : EuclideanSpace ℝ I}
variable (h : Run A P r Q k)
include h
/-- The initial residual in the coordinates used by PaperLib. -/
theorem initial_vector :
    r - A.toEuclideanLin 0 =
    ‖r‖ • (cols Q (k+1)).toEuclideanLin (EuclideanSpace.single 0 1) := by
  rw [map_zero, sub_zero]
  have e : (cols Q (k+1)).toEuclideanLin (EuclideanSpace.single 0 1) = Q 0 := by
    ext i
    change (∑ j : Fin (k+1), Q j.val i * (EuclideanSpace.single (0 : Fin (k+1)) (1 : ℝ)) j) = _
    simp [PiLp.single_apply]
  rw [e, h.start, smul_inv_smul₀ (norm_ne_zero_iff.mpr h.active)]

omit h in
theorem initial_coefficients (b : ℝ) :
    b • EuclideanSpace.single (0 : Fin (k+1)) (1 : ℝ) = WithLp.toLp 2 (rhs (k+1) b) := by
  ext i
  by_cases hi : i = 0
  · subst i; simp [rhs]
  · have hne : i.val ≠ 0 := fun he => hi (Fin.ext he)
    simp [rhs, hi, hne]

/-- The unmodified MSRB-krylov run gives the relation required by PaperLib.
No matrix representation of the variable preconditioner is assumed. -/
theorem paperlib_relation :
    A.IsFlexibleArnoldi (trial P Q k) (cols Q (k+1)) (H A P Q k (k+1)) := by
  apply Matrix.isFlexibleArnoldi_iff.mpr
  refine ⟨Matrix.isUnitaryCols_iff.mpr (gram_arnoldi h), ?_, decomposition h⟩
  rw [Matrix.isRectUpperHessenberg_def]
  intro i j hij
  simp [H, entry, show ¬ i.val ≤ j.val by omega, show i.val ≠ j.val + 1 by omega]

omit h
variable (hrun : Run A P r Q (k+1))
include hrun

/-- Algorithm 1 for a completed Arnoldi column. The original norm_eq also
covers a zero final remainder by working before normalization. -/
theorem paperlib_norm (y : Coeff (k+1)) :
    ‖full A P Q r y‖ = ‖small A P Q r y‖ := by
  have hn := (paperlib_relation hrun).norm_linearResidual_eq
    (initial_vector hrun) (WithLp.toLp 2 y)
  rw [Matrix.linearResidual_def, zero_add, initial_coefficients] at hn
  exact hn

/-- Use PaperLib's canonical minimum-norm least-squares coefficients.
The comparison applies to every trial vector even if the minimizer is nonunique. -/
theorem paperlib_minimal (y : Coeff (k+1)) :
    ‖full A P Q r (WithLp.ofLp (Matrix.fgmresCoeff (H A P Q (k+1) (k+2)) ‖r‖))‖ ≤
    ‖full A P Q r y‖ := by
  simpa only [Matrix.fgmresUpdate_def, zero_add, Matrix.linearResidual_def] using!
    (paperlib_relation hrun).norm_linearResidual_fgmresUpdate_le
      (initial_vector hrun) (WithLp.toLp 2 y)

end «MSRB-krylov».FGMRES.Arnoldi
