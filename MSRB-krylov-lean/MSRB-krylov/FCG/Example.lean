/-
Theorem 4.2
Check strict improvement on a three-dimensional trajectory with one retained direction.
-/
module

public import «MSRB-krylov».FCG.Theorem
public import Mathlib.Algebra.Order.Star.Real
public import Mathlib.Tactic.FinCases
public import Mathlib.Tactic.NormNum

@[expose] public section

/-! # An exact three-dimensional test of the nontrivial branch
A = I, t = 1. At m = 0 the correction is the projection onto the first axis.
At m = 1 the ROM space is spanned by (1,1,1). The removed projection is
nonzero and the resulting energy-error ratio is strictly positive.
-/

noncomputable section
namespace «MSRB-krylov».FCG.Example
open Matrix

abbrev Vec := Fin 3 → ℝ
def A : Matrix (Fin 3) (Fin 3) ℝ := 1
def W : Matrix (Fin 3) (Fin 1) ℝ := fun _ _ => 1

def err (k : ℕ) : Vec := if k = 0 then ![1,3,0] else ![0,3,0]
def cor (k : ℕ) : Vec := if k = 0 then ![1,0,0] else ![1,1,1]
def dir (k : ℕ) : Vec := if k = 0 then ![1,0,0] else ![0,1,1]

theorem concrete_step : OneStep (energyForm A) (err 1) (cor 1) (dir 1) := by
  have hA : A.PosDef := Matrix.PosDef.one
  have hd : ∀ k ≤ 1, dir k = searchDir (energyForm A) 1 k (cor k) dir := by
    intro k hk
    have h : k = 0 ∨ k = 1 := by omega
    rcases h with rfl | rfl
    · rw [searchDir_zero]
      rfl
    · have hwin : retainedIndices 1 1 = {0} := by decide
      rw [searchDir, hwin, Finset.sum_singleton]
      ext i
      fin_cases i <;>
        norm_num [energyForm_apply, A, cor, dir, dotProduct, Fin.sum_univ_succ]
  have he : ∀ k < 1, err (k + 1) = nextError (energyForm A) (err k) (dir k) := by
    intro k hk
    have h : k = 0 := by omega
    subst k
    ext i
    fin_cases i <;>
      norm_num [nextError, stepSize, energyForm_apply, A, err, dir, dotProduct, Fin.sum_univ_succ]
  have hne : ∀ k < 1, dir k ≠ 0 := by
    intro k hk hz
    have h : k = 0 := by omega
    subst k
    have han := congrFun hz 0
    norm_num [dir] at han
  have hw : cor 1 ≠ 0 := by
    intro hz
    have han := congrFun hz 0
    norm_num [cor] at han
  have hW : Function.Injective W.mulVec := by
    intro x y hxy
    have h := congrFun hxy 0
    ext i
    fin_cases i
    simpa [W, mulVec, dotProduct, Fin.sum_univ_succ] using h
  have hrom : cor 1 = romPrecond A W *ᵥ (A *ᵥ err 1) := by
    obtain ⟨c, hc, hred⟩ := rom_reduced hA W hW (A *ᵥ err 1)
    simp only [A, Matrix.mul_one, one_mulVec] at hred
    have hr := congrFun hred 0
    norm_num [W, A, err, mulVec, dotProduct, Matrix.mul_apply, Fin.sum_univ_succ] at hr
    have hc0 : c 0 = 1 := by linarith
    rw [hc]
    ext i
    fin_cases i <;> norm_num [W, cor, mulVec, dotProduct, Fin.sum_univ_succ, hc0]
  exact one_step_rom hA 1 1 err cor dir hd he hne hw W hW hrom

/-- All four numbers are real equalities, without floating-point evaluation. -/
theorem nontrivial :
    let B := energyForm A
    relativeError B (err 1) (cor 1) ^ 2 = 2 / 3 ∧
    projectionRatioSq B (cor 1) (dir 1) = 1 / 3 ∧
    stepSize B (err 1) (dir 1) = 3 / 2 ∧
    energyRatioSq B (err 1) (dir 1) = 1 / 2 := by
  have h := concrete_step
  have hs : relativeError (energyForm A) (err 1) (cor 1) ^ 2 = 2 / 3 := by
    rw [relativeError_sq _ (energyForm_isSPD (show A.PosDef from Matrix.PosDef.one))]
    norm_num [energyForm_apply, A, err, cor, dotProduct, Fin.sum_univ_succ]
  have hc : projectionRatioSq (energyForm A) (cor 1) (dir 1) = 1 / 3 := by
    norm_num [projectionRatioSq, energyForm_apply, A, cor, dir, dotProduct, Fin.sum_univ_succ]
  exact ⟨hs, hc, by rw [h.step, hc]; norm_num, by rw [h.exact_ratio, hs, hc]; norm_num⟩

end «MSRB-krylov».FCG.Example
