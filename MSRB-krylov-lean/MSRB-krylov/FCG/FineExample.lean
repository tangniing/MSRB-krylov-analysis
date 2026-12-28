module

public import «MSRB-krylov».FCG.TwoLevel
public import «MSRB-krylov».FCG.Example
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.NormNum

/-! (54)–(55) — Test two different comparisons on explicit vectors to distinguish correction quality
from the final energy error. -/

public section

/-! Two counterexamples at e=(3,3,0) using the same A=I and W=(1,1,1)ᵀ.
The diagonal matrices are the inverse fine actions. -/
noncomputable section
namespace «MSRB-krylov».FCG.FineExample
open Matrix «MSRB-krylov».FCG.Example «MSRB-krylov».FCG.TwoLevel

/-- Error to be corrected in the two-level comparison. -/
def x : Vec := ![3,3,0]
/-- Unit direction retained from the previous iteration. -/
def old : Vec := ![0,0,1]
/-- Direction table for a one-step memory window. -/
def history : ℕ → Vec := fun _ => old
/-- Energy pairing for the identity system. -/
def B := energyForm A
/-- Diagonal fine action that improves the raw correction. -/
def fine : Matrix (Fin 3) (Fin 3) ℝ := diagonal ![2/3,1/3,1]
/-- Oversized diagonal action used to test loss of accuracy. -/
def large : Matrix (Fin 3) (Fin 3) ℝ := diagonal ![3,3,3]
/-- Correction from the coarse space alone. -/
def pureROM : Vec := romPrecond A W *ᵥ x
/-- Multiplicative correction with fine action F followed by the coarse solve. -/
def candidate (F : Matrix (Fin 3) (Fin 3) ℝ) : Vec := twoLevel A W x (F *ᵥ x)
/-- Squared energy error after applying the correction directly. -/
def errorSq (y : Vec) := B (x-y) (x-y)
/-- Squared energy error after orthogonalization and an exact line search. -/
def afterSq (m : ℕ) (y : Vec) :=
  let d := searchDir B 1 m y history
  let z := nextError B x d
  B z z

theorem spd : A.PosDef ∧ fine.PosDef ∧ large.PosDef := by
  refine ⟨Matrix.PosDef.one, PosDef.diagonal ?_, PosDef.diagonal ?_⟩ <;>
    intro i <;> fin_cases i <;> norm_num

theorem basis_injective : Function.Injective W.mulVec := by
  intro a b h
  ext i
  fin_cases i
  simpa [W, mulVec, dotProduct, Fin.sum_univ_succ] using congrFun h 0

theorem project (z : Vec) :
    romPrecond A W *ᵥ z = fun _ => (z 0 + z 1 + z 2)/3 := by
  obtain ⟨c,hc,hr⟩ := rom_reduced spd.1 W basis_injective z
  simp only [A, Matrix.mul_one] at hr
  have h := congrFun hr 0
  norm_num [W, mulVec, dotProduct, Matrix.mul_apply, Fin.sum_univ_succ] at h
  rw [hc]
  ext i
  norm_num [W, mulVec, dotProduct, Fin.sum_univ_succ]
  linarith

theorem values :
    pureROM = ![2,2,2] ∧ candidate fine = ![3,2,1] ∧ candidate large = ![5,5,-4] := by
  simp only [pureROM, candidate, twoLevel, project]
  simp only [A, one_mulVec, fine, large, Pi.sub_apply, mulVec_diagonal, show x 2 =
    0 by rfl, mul_zero]
  refine ⟨?_, ?_, ?_⟩ <;> ext i <;> fin_cases i <;>
    norm_num [x, mulVec_diagonal]

theorem valid_history :
    searchDir B 1 0 old history = old ∧ nextError B ![3,3,1] old = x ∧ B x old = 0 := by
  rw [searchDir_zero]
  refine ⟨rfl, ?_, ?_⟩
  · ext i; fin_cases i <;> norm_num [nextError, stepSize, B, A, energyForm_apply, x, old,
      dotProduct, Fin.sum_univ_succ]
  · norm_num [B, A, energyForm_apply, x, old, dotProduct, Fin.sum_univ_succ]

theorem directions :
    searchDir B 1 1 pureROM history = ![2,2,0] ∧
    searchDir B 1 1 (candidate fine) history = ![3,2,0] := by
  have hw : retainedIndices 1 1 = {0} := by decide
  rw [values.1, values.2.1]
  constructor <;> ext i <;> fin_cases i <;>
    norm_num [searchDir, hw, B, A, energyForm_apply, history, old, dotProduct, Fin.sum_univ_succ]

/-- Better approximation, worse FCG(1) step. -/
theorem better_approximation :
    errorSq pureROM = 6 ∧ errorSq (candidate fine) = 2 ∧
    afterSq 1 pureROM = 0 ∧ afterSq 1 (candidate fine) = 9/13 := by
  unfold afterSq
  rw [directions.1, directions.2, values.1, values.2.1]
  norm_num [errorSq, nextError, stepSize, B, A, energyForm_apply, x, dotProduct, Fin.sum_univ_succ]

/-- Worse approximation, better first FCG step. -/
theorem worse_approximation :
    errorSq pureROM = 6 ∧ errorSq (candidate large) = 24 ∧
    afterSq 0 pureROM = 6 ∧ afterSq 0 (candidate large) = 48/11 := by
  rw [values.1, values.2.2]
  norm_num [afterSq, errorSq, nextError, stepSize, B, A, energyForm_apply, x, dotProduct,
    Fin.sum_univ_succ]

end «MSRB-krylov».FCG.FineExample
