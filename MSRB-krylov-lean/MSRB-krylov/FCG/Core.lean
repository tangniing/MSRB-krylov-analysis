module

public import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! (57), (61), (64) — Define the energy geometry, step length and squared projection ratio
shared by the abstract and matrix proofs. -/

public section

/-! Energy geometry used by the single-step FCG verification.
The bilinear form B determines all lengths. -/

noncomputable section
namespace «MSRB-krylov».FCG

variable {V : Type*} [AddCommGroup V] [Module ℝ V]

/-- A real symmetric positive definite bilinear form, e.g. B x y = xᵀ A y. -/
@[expose] def IsSPD (B : V →ₗ[ℝ] V →ₗ[ℝ] ℝ) : Prop :=
  (∀ x y, B x y = B y x) ∧ ∀ x, x ≠ 0 → 0 < B x x

variable (B : V →ₗ[ℝ] V →ₗ[ℝ] ℝ)

/-- Energy norm. Its use as a norm requires SPD, as in all theorems below. -/
@[expose] def energyNorm (x : V) : ℝ := Real.sqrt (B x x)

/-- The FCG step length with r = A e. -/
@[expose] def stepSize (e d : V) : ℝ := B e d / B d d

/-- Updated error, in exact arithmetic. -/
@[expose] def nextError (e d : V) : V := e - stepSize B e d • d

/-- Relative inverse-action error, (57). -/
@[expose] def relativeError (e w : V) : ℝ := energyNorm B (e - w) / energyNorm B e

/-- Projection formula for the squared cosine in (61), including m = 0. -/
@[expose] def projectionRatioSq (w d : V) : ℝ := B (w - d) (w - d) / B w w

/-- Squared energy error ratio, the left side of (64). -/
@[expose] def energyRatioSq (e d : V) : ℝ :=
  (energyNorm B (nextError B e d)) ^ 2 / (energyNorm B e) ^ 2

theorem nonneg (hb : IsSPD B) (x : V) : 0 ≤ B x x := by
  by_cases hx : x = 0
  · simp [hx]
  · exact (hb.2 x hx).le

theorem energyNorm_sq (hb : IsSPD B) (x : V) : energyNorm B x ^ 2 = B x x :=
  Real.sq_sqrt (nonneg B hb x)

theorem relativeError_sq (hb : IsSPD B) (e w : V) :
    relativeError B e w ^ 2 = B (e - w) (e - w) / B e e := by
  rw [relativeError, div_pow, energyNorm_sq B hb, energyNorm_sq B hb]

theorem energyRatioSq_eq (hb : IsSPD B) (e d : V) :
    energyRatioSq B e d = B (nextError B e d) (nextError B e d) / B e e := by
  rw [energyRatioSq, energyNorm_sq B hb, energyNorm_sq B hb]

end «MSRB-krylov».FCG
