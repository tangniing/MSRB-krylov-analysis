module

public import «MSRB-krylov».FCG.Identity
public import «MSRB-krylov».FCG.Window
public import «MSRB-krylov».FCG.Galerkin

/-! Theorem 4.2, (63)–(64) — Combine window orthogonality with Galerkin optimality. Start at
exact_identity for the paper formula. -/

public section

/-! # Theorem 4.2 (2), 35-page manuscript, equations (63) and (64)

No orthogonality condition is assumed in the matrix theorems below. Unless we
need the explicit error at m+1, we use 'nextError' to express that error. The
right hand side r is represented by A *ᵥ e throughout.
-/

noncomputable section
namespace «MSRB-krylov».FCG
open Matrix

variable {n p : Type*} [Fintype n] [DecidableEq n] [Fintype p]
variable {A : Matrix n n ℝ} (hA : A.PosDef)
variable (t m : ℕ) (e w d : ℕ → n → ℝ)
variable (hd : ∀ k ≤ m, d k = searchDir (energyForm A) t k (w k) d)
variable (he : ∀ k < m, e (k + 1) = nextError (energyForm A) (e k) (d k))
variable (hne : ∀ k < m, d k ≠ 0)
variable (hw : w m ≠ 0)

include hA hd he hne hw in
/-- Version starting from a solution of the Galerkin equations (52).
No basis independence hypothesis is needed for this version. -/
theorem one_step_reduced (W : Matrix n p ℝ) (c : p → ℝ)
    (hc : w m = W *ᵥ c)
    (hred : (Wᵀ * A * W) *ᵥ c = Wᵀ *ᵥ (A *ᵥ e m)) :
    OneStep (energyForm A) (e m) (w m) (d m) := by
  obtain ⟨h₁, h₂⟩ := window_orthogonal (energyForm A) (energyForm_isSPD hA) t m e w d hd he hne
  have hgal : energyForm A (e m - w m) (w m) = 0 := by
    rw [hc]
    exact galerkin_test hA W (e m) c hred c
  exact local_one_step (energyForm A) (energyForm_isSPD hA) (e m) (w m) (d m) hw hgal h₁ h₂

variable [DecidableEq p] (W : Matrix n p ℝ)
variable (hW : Function.Injective W.mulVec)
variable (hwrom : w m = romPrecond A W *ᵥ (A *ᵥ e m))

include hA hd he hne hw hW hwrom in
/-- Version starting from the explicit preconditioner (53).
All preceding corrections w k may be iteration-dependent. -/
theorem one_step_rom : OneStep (energyForm A) (e m) (w m) (d m) := by
  obtain ⟨c, hc, hred⟩ := rom_reduced hA W hW (A *ᵥ e m)
  exact one_step_reduced hA t m e w d hd he hne hw W c (hwrom.trans hc) hred

include hA hd he hne hw hW hwrom in
/-- The exact one-step identity (64). Here ε is the relative ROM error
and c is the squared cosine from (61). The time index is an argument. -/
theorem exact_identity
    (hupdate : e (m + 1) = nextError (energyForm A) (e m) (d m)) :
    let B := energyForm A
    let ε := relativeError B (e m) (w m)
    let c := projectionRatioSq B (w m) (d m)
    energyNorm B (e (m + 1)) ^ 2 / energyNorm B (e m) ^ 2 =
      (ε ^ 2 - c) / (1 - c) := by
  have hstep := one_step_rom hA t m e w d hd he hne hw W hW hwrom
  rw [hupdate]
  exact hstep.exact_ratio

include hA hd he hne hw hW hwrom in
/-- The full set of bounds and equality cases in Theorem 4.2 (2).
Here q denotes the squared contraction factor. -/
theorem one_step_bounds
    (hupdate : e (m + 1) = nextError (energyForm A) (e m) (d m)) :
    let B := energyForm A
    let ε := relativeError B (e m) (w m)
    let c := projectionRatioSq B (w m) (d m)
    let α := stepSize B (e m) (d m)
    let q := energyNorm B (e (m + 1)) ^ 2 / energyNorm B (e m) ^ 2
    d m ≠ 0 ∧ 0 ≤ c ∧ c ≤ ε ^ 2 ∧ ε ^ 2 < 1 ∧ 0 < 1 - c ∧
    α = 1 / (1 - c) ∧ 1 ≤ α ∧
    q = (ε ^ 2 - c) / (1 - c) ∧ q ≤ ε ^ 2 ∧
    (q = ε ^ 2 ↔ d m = w m) ∧ (c = 0 ↔ d m = w m) ∧ (α = 1 ↔ d m = w m) := by
  have H := one_step_rom hA t m e w d hd he hne hw W hW hwrom
  rw [hupdate]
  exact ⟨H.direction_ne, H.angle_nonneg, H.angle_le, H.rom_sq_lt, H.denom_pos,
    H.step, H.step_ge, H.exact_ratio, H.upper, H.eq_iff, H.angle_zero_iff, H.step_one_iff⟩

section Consequences
variable {V : Type*} [AddCommGroup V] [Module ℝ V]
variable {B : V →ₗ[ℝ] V →ₗ[ℝ] ℝ} {x u v : V}

/-- Strict improvement over the direct ROM update, exactly when a nonzero
projection has been removed. -/
theorem OneStep.strict_gain (H : OneStep B x u v) :
    energyRatioSq B x v < relativeError B x u ^ 2 ↔ 0 < projectionRatioSq B u v := by
  rw [lt_iff_le_and_ne, and_iff_right H.upper, H.eq_iff.ne,
    lt_iff_le_and_ne, and_iff_right H.angle_nonneg, ← H.angle_zero_iff.ne, ne_comm]

/-- The upper bound need not vanish for an exact FCG step. -/
theorem OneStep.zero_ratio_iff (H : OneStep B x u v) :
    energyRatioSq B x v = 0 ↔ projectionRatioSq B u v = relativeError B x u ^ 2 := by
  rw [H.exact_ratio, div_eq_iff H.denom_pos.ne', zero_mul, sub_eq_zero, eq_comm]

/-- At m = 0 there is no removed component, and the bound is attained. -/
theorem first_step (F : V →ₗ[ℝ] V →ₗ[ℝ] ℝ) (hF : IsSPD F) (t : ℕ)
    (x u : V) (dirs : ℕ → V) (hu : u ≠ 0) (hg : F (x - u) u = 0) :
    let v := searchDir F t 0 u dirs
    projectionRatioSq F u v = 0 ∧ stepSize F x v = 1 ∧
      energyRatioSq F x v = relativeError F x u ^ 2 := by
  have H := local_one_step F hF x u u hu hg (by simp) (by simp)
  rw [searchDir_zero]
  exact ⟨H.angle_zero_iff.mpr rfl, H.step_one_iff.mpr rfl, H.eq_iff.mpr rfl⟩

end Consequences
end «MSRB-krylov».FCG
