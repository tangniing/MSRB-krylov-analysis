module

public import Mathlib.Analysis.InnerProductSpace.Projection.FiniteDimensional
public import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
public import Mathlib.Analysis.InnerProductSpace.PiL2

/-! Proposition 3.1, (19)–(22) — Construct a trial residual from the previous FFOM residual,
then use FGMRES minimality. -/

public section

/-!
# Proposition 3.1 — FFOM-based one-step bound (19)

Write k = m - 1, q = qₘ, z = zₘ, and r₀ = f - A u₀.
Q and Z are the previous k columns acting on coefficient vectors.
The previous Arnoldi relation is written in two row blocks, H and lastRow.
Only its action and the normalization of q are needed. No assumption of
linearity, constancy, or invertibility is imposed on the preconditioners.
-/

noncomputable section
namespace «MSRB-krylov».FGMRES

/-- Real coefficient vectors for k trial columns. -/
abbrev Coeff (k : ℕ) := Fin k → ℝ
variable {k : ℕ} {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
variable (A : V →ₗ[ℝ] V) (Z Q : Coeff k →ₗ[ℝ] V) (z q r₀ : V)
variable (H : Matrix (Fin k) (Fin k) ℝ) (β : ℝ)

/-- First k entries of β e₁. For k = 0 the vector is empty. -/
@[expose] def rhs (k : ℕ) (β : ℝ) : Coeff k := fun i => if i.val = 0 then β else 0

/-- FFOM coefficients, with the empty solve interpreted in dimension zero. -/
@[expose] def ffomCoeff (H : Matrix (Fin k) (Fin k) ℝ) (β : ℝ) : Coeff k :=
  H⁻¹.mulVec (rhs k β)

theorem ffom_solve (hH : IsUnit H.det) :
    H.mulVec (ffomCoeff H β) = rhs k β := by
  rw [ffomCoeff, Matrix.mulVec_mulVec, Matrix.mul_nonsing_inv H hH, Matrix.one_mulVec]

/-- Full residual at the projected FFOM solution. -/
@[expose] def ffomResidual : V := r₀ - A (Z (ffomCoeff H β))

/-- The extended trial basis [Z, z] acts on the coefficient pair (y,c). -/
def extendBasis : Coeff k × ℝ →ₗ[ℝ] V :=
  Z.coprod (LinearMap.toSpanSingleton ℝ V z)

/-- The FGMRES residual is the part orthogonal to range(A [Z,z]). -/
@[expose] def fgResidual : V :=
  r₀ - (LinearMap.range (A.comp (extendBasis Z z))).starProjection r₀

/-- This residual is attained by an actual trial update, even at rank loss. -/
theorem fgResidual_attained :
    ∃ y : Coeff k, ∃ c : ℝ, fgResidual A Z z r₀ = r₀ - A (Z y + c • z) := by
  let S := LinearMap.range (A.comp (extendBasis Z z))
  -- Membership in the range gives the coefficients directly.
  -- They need not be unique when the trial columns are dependent.
  obtain ⟨⟨y, c⟩, he⟩ := S.starProjection_apply_mem r₀

  exact ⟨y, c, congrArg (fun w => r₀ - w) he.symm⟩

/-- Minimum-residual property on u₀ + range [Z,z]. -/
theorem fg_minimal (y : Coeff k) (c : ℝ) :
    ‖fgResidual A Z z r₀‖ ≤ ‖r₀ - A (Z y + c • z)‖ := by
  let S := LinearMap.range (A.comp (extendBasis Z z))
  have htrial : A (Z y + c • z) ∈ S := ⟨(y, c), rfl⟩

  unfold fgResidual
  rw [← dist_eq_norm, ← dist_eq_norm, S.dist_starProjection_eq_infDist]
  exact Metric.infDist_le_dist_of_mem htrial

/-- Equation (20). The bottom row is hₘ,ₘ₋₁ eₘ₋₁ᵀ in Hessenberg form.
At k = 0 this row acts as zero, giving c₀ = β. -/
theorem ffom_collinear (lastRow : Coeff k →ₗ[ℝ] ℝ)
    (hH : IsUnit H.det)
    (hinit : r₀ = Q (rhs k β) + (if k = 0 then β else 0) • q)
    (hArnoldi : ∀ y, A (Z y) = Q (H.mulVec y) + lastRow y • q) :
    ffomResidual A Z r₀ H β =
      ((if k = 0 then β else 0) - lastRow (ffomCoeff H β)) • q := by
  rw [ffomResidual, hArnoldi, ffom_solve H β hH, hinit, sub_smul, add_sub_add_left_eq_sub]

/-- Equations (21)–(22) for any residual minimizer. -/
theorem bound_of_minimal {r : V} (hq : ‖q‖ = 1) (y : Coeff k) (c : ℝ)
    (hFF : r₀ - A (Z y) = c • q)
    (hmin : ∀ a : Coeff k, ∀ b : ℝ, ‖r‖ ≤ ‖r₀ - A (Z a + b • z)‖) :
    ‖r‖ ≤ ‖r₀ - A (Z y)‖ * ‖A z - q‖ := by
  have htrial : r₀ - A (Z y + c • z) = -(c • (A z - q)) := by
    rw [map_add, map_smul, ← sub_sub, hFF, smul_sub, neg_sub]
  apply (hmin y c).trans
  rw [htrial, norm_neg, hFF, norm_smul, norm_smul, hq, mul_one]

/-- Proposition 3.1, Eq. (19), for all m = k + 1. -/
theorem one_step_bound (lastRow : Coeff k →ₗ[ℝ] ℝ)
    (hq : ‖q‖ = 1) (hH : IsUnit H.det)
    (hinit : r₀ = Q (rhs k β) + (if k = 0 then β else 0) • q)
    (hArnoldi : ∀ y, A (Z y) = Q (H.mulVec y) + lastRow y • q) :
    ‖fgResidual A Z z r₀‖ ≤ ‖ffomResidual A Z r₀ H β‖ * ‖A z - q‖ :=
  bound_of_minimal A Z z q r₀ hq (ffomCoeff H β) _
    (ffom_collinear A Z Q q r₀ H β lastRow hH hinit hArnoldi) (fg_minimal A Z z r₀)

/-- First step with no reduced system or determinant hypothesis. -/
theorem first_step (hq : ‖q‖ = 1) (hinit : r₀ = β • q) :
    ‖fgResidual A (0 : Coeff 0 →ₗ[ℝ] V) z r₀‖ ≤ ‖r₀‖ * ‖A z - q‖ := by
  let B : Coeff 0 →ₗ[ℝ] V := 0
  have h : r₀ - A (B 0) = β • q := by simpa [B] using hinit
  simpa [B] using bound_of_minimal A B z q r₀ hq 0 β h (fg_minimal A B z r₀)

section Matrices
open Matrix
variable {I : Type*} [Fintype I] [DecidableEq I]

/-- Matrix of basis columns, with a Euclidean (ℓ²) output norm. -/
@[expose] def basisMap (B : Matrix I (Fin k) ℝ) : Coeff k →ₗ[ℝ] EuclideanSpace ℝ I :=
  (WithLp.linearEquiv 2 ℝ (I → ℝ)).symm.toLinearMap.comp B.mulVecLin

/-- Matrix form of Proposition 3.1. The final row dᵀ of the previous
rectangular Hessenberg matrix may be arbitrary. In the manuscript it is
hₘ,ₘ₋₁ eₘ₋₁ᵀ for m ≥ 2. The reduced determinant is needed only then. -/
theorem one_step_bound_matrix
    (A : Matrix I I ℝ) (Z Q : Matrix I (Fin k) ℝ)
    (z q r₀ : EuclideanSpace ℝ I) (d : Coeff k)
    (hq : ‖q‖ = 1) (hH : 0 < k → IsUnit H.det)
    (hinit : r₀ = basisMap Q (rhs k β) + (if k = 0 then β else 0) • q)
    (hArnoldi : A * Z = Q * H + vecMulVec (WithLp.ofLp q) d) :
    ‖fgResidual A.toEuclideanLin (basisMap Z) z r₀‖ ≤
      ‖ffomResidual A.toEuclideanLin (basisMap Z) r₀ H β‖ * ‖A.toEuclideanLin z - q‖ := by
  let row := dotProductBilin ℝ ℝ d
  have hdet : IsUnit H.det := by
    rcases Nat.eq_zero_or_pos k with hk | hk
    · subst k
      simp [Matrix.det_isEmpty]
    · exact hH hk
  apply one_step_bound A.toEuclideanLin (basisMap Z) (basisMap Q) z q r₀ H β row hq hdet hinit
  intro y
  change WithLp.toLp 2 (A *ᵥ (Z *ᵥ y)) =
    WithLp.toLp 2 (Q *ᵥ (H *ᵥ y)) + (d ⬝ᵥ y) • q
  rw [mulVec_mulVec, hArnoldi, add_mulVec, vecMulVec_mulVec, mulVec_mulVec,
    WithLp.toLp_add]
  congr 1
  ext i
  change (WithLp.ofLp q i) * (d ⬝ᵥ y) = (d ⬝ᵥ y) * (WithLp.ofLp q i)
  exact mul_comm _ _

end Matrices
end «MSRB-krylov».FGMRES

end
