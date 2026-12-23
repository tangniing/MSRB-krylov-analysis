/-
Corollary 3.2, (23)
Derive positivity of both residual norms before applying the ratio test.
-/
module

public import «MSRB-krylov».FGMRES.OneStep

@[expose] public section

noncomputable section
/-! ## Corollary 3.2 — accuracy criterion (23)
The previous FGMRES residual is defined on Z alone. No assumption on the
FFOM residual is required. Both divisions use strict positivity proofs.
-/
namespace «MSRB-krylov».FGMRES
variable {k : ℕ} {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
variable (A : V →ₗ[ℝ] V) (Z Q : Coeff k →ₗ[ℝ] V) (z q r₀ : V)
variable (H : Matrix (Fin k) (Fin k) ℝ) (β τ : ℝ)

/-- Residual before appending z. -/
def prevResidual : V :=
  r₀ - (LinearMap.range (A.comp Z)).starProjection r₀

/-- The FFOM correction is admissible in the previous FGMRES trial space. -/
theorem prev_le_ffom :
    ‖prevResidual A Z r₀‖ ≤ ‖ffomResidual A Z r₀ H β‖ := by
  let S := LinearMap.range (A.comp Z)
  have htrial : A (Z (ffomCoeff H β)) ∈ S := ⟨ffomCoeff H β, rfl⟩

  unfold prevResidual ffomResidual
  rw [← dist_eq_norm, ← dist_eq_norm, S.dist_starProjection_eq_infDist]
  exact Metric.infDist_le_dist_of_mem htrial

/-- No prior convergence gives both strict inequalities needed in (23). -/
theorem denominators_pos (hactive : prevResidual A Z r₀ ≠ 0) :
    0 < ‖prevResidual A Z r₀‖ ∧ 0 < ‖ffomResidual A Z r₀ H β‖ := by
  have hp := norm_pos_iff.mpr hactive
  exact ⟨hp, hp.trans_le (prev_le_ffom A Z r₀ H β)⟩

/-- Algebra shared by the operator and matrix forms. -/
theorem ratio_of_bound {a b e c t : ℝ} (ha : 0 < a) (hb : 0 < b)
    (hstep : c ≤ b * e) (htest : e ≤ t * (a / b)) : c / a ≤ t := by
  apply (div_le_iff₀ ha).mpr
  apply hstep.trans
  rw [mul_comm b]
  apply (le_div_iff₀ hb).mp
  rwa [mul_div_assoc]

/-- Corollary 3.2. The implication holds for any τ, in particular for 0 < τ < 1. -/
theorem accuracy_criterion (lastRow : Coeff k →ₗ[ℝ] ℝ)
    (hq : ‖q‖ = 1) (hH : IsUnit H.det)
    (hinit : r₀ = Q (rhs k β) + (if k = 0 then β else 0) • q)
    (hArnoldi : ∀ y, A (Z y) = Q (H.mulVec y) + lastRow y • q)
    (hactive : prevResidual A Z r₀ ≠ 0)
    (htest : ‖A z - q‖ ≤ τ * (‖prevResidual A Z r₀‖ / ‖ffomResidual A Z r₀ H β‖)) :
    ‖fgResidual A Z z r₀‖ / ‖prevResidual A Z r₀‖ ≤ τ := by
  obtain ⟨ha,hb⟩ := denominators_pos A Z r₀ H β hactive
  exact ratio_of_bound ha hb
    (one_step_bound A Z Q z q r₀ H β lastRow hq hH hinit hArnoldi) htest

/-- Matrix statement of (23), using exactly the previous columns Z. -/
theorem accuracy_criterion_matrix {I : Type*} [Fintype I] [DecidableEq I]
    (A : Matrix I I ℝ) (Z Q : Matrix I (Fin k) ℝ)
    (z q r₀ : EuclideanSpace ℝ I) (d : Coeff k)
    (hq : ‖q‖ = 1) (hH : 0 < k → IsUnit H.det)
    (hinit : r₀ = basisMap Q (rhs k β) + (if k = 0 then β else 0) • q)
    (hArnoldi : A * Z = Q * H + Matrix.vecMulVec (WithLp.ofLp q) d)
    (hactive : prevResidual A.toEuclideanLin (basisMap Z) r₀ ≠ 0)
    (htest : ‖A.toEuclideanLin z - q‖ ≤ τ *
      (‖prevResidual A.toEuclideanLin (basisMap Z) r₀‖ /
       ‖ffomResidual A.toEuclideanLin (basisMap Z) r₀ H β‖)) :
    ‖fgResidual A.toEuclideanLin (basisMap Z) z r₀‖ /
      ‖prevResidual A.toEuclideanLin (basisMap Z) r₀‖ ≤ τ := by
  obtain ⟨ha,hb⟩ := denominators_pos A.toEuclideanLin (basisMap Z) r₀ H β hactive
  exact ratio_of_bound ha hb
    (one_step_bound_matrix H β A Z Q z q r₀ d hq hH hinit hArnoldi) htest

/-- At m = 1 both previous residuals equal r₀, so the test reduces to ‖ε₁‖ ≤ τ. -/
theorem first_step_criterion (hq : ‖q‖ = 1) (hinit : r₀ = β • q)
    (hactive : r₀ ≠ 0) (htest : ‖A z - q‖ ≤ τ) :
    ‖fgResidual A (0 : Coeff 0 →ₗ[ℝ] V) z r₀‖ / ‖r₀‖ ≤ τ := by
  have hp := norm_pos_iff.mpr hactive
  apply ratio_of_bound hp hp (first_step A z q r₀ β hq hinit)
  rwa [div_self hp.ne', mul_one]

end «MSRB-krylov».FGMRES

end
