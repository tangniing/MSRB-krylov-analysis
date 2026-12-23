module

public import «MSRB-krylov».RTE.Comparison
public import «MSRB-krylov».Selection.Rank
public import Mathlib.Algebra.Order.Star.Real
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.NormNum

/-! (24), (51) — Exhibit a common snapshot matrix for which two FGMRES indicators increase from
rank one to rank two. -/

public section

/-! A one-angle algebraic transport example under the hypotheses of
Theorem 3.5. L has skew streaming. No particular spatial mesh is claimed. -/
noncomputable section
open Matrix «MSRB-krylov».RTE
namespace «MSRB-krylov».Selection.Counterexample

/-- Spatial coordinates in the one-angle transport example. -/
abbrev E := Fin 3 → ℝ
/-- Directional operator with identity symmetric part and skew streaming. -/
def L : Mat (Fin 3) := !![1,0,0; 0,1,2/3; 0,-2/3,1]
/-- Scattering operator equal to half the identity. -/
def S : Mat (Fin 3) := (1/2 : ℝ) • (1 : Mat (Fin 3))
/-- Kinetic system matrix after subtracting scattering. -/
def K := L - S
/-- Unit input along the second coordinate. -/
def q : E := ![0,1,0]
/-- Exact kinetic correction for the input q. -/
def x : E := ![0,9/25,12/25]
/-- First POD mode of the example snapshot matrix. -/
def U : Matrix (Fin 3) (Fin 1) ℝ := !![1;0;0]
/-- First two POD modes, including the input direction. -/
def W : Matrix (Fin 3) (Fin 2) ℝ := !![1,0;0,1;0,0]
/-- Scalar-flux system matrix for the single direction. -/
def F := (1 : Mat (Fin 3)) - L⁻¹ * S

theorem coercive : Coercive 1 L := by
  intro y
  rw [one_mulVec]
  norm_num [L, dotProduct, mulVec, Fin.sum_univ_succ]
  exact le_of_eq (by ring)

theorem units : IsUnit L ∧ IsUnit K ∧ IsUnit F := by
  have hl := transport_isUnit (T := 1) PosDef.one coercive
  have hk : IsUnit K := by
    apply transport_isUnit (T := S) (by unfold S; exact PosDef.one.smul (by norm_num))
    intro y
    rw [K, sub_mulVec, dotProduct_sub, S, smul_mulVec, one_mulVec,
      dotProduct_smul, smul_eq_mul]
    have h := coercive y
    rw [one_mulVec] at h
    linarith
  have he : L * F = K := by
    rw [F, mul_sub, Matrix.mul_one, ← Matrix.mul_assoc,
      Matrix.mul_nonsing_inv L ((isUnit_iff_isUnit_det L).mp hl), Matrix.one_mul]
    rfl
  refine ⟨hl,hk,(isUnit_iff_isUnit_det _).mpr ?_⟩
  have hu := (isUnit_iff_isUnit_det K).mp hk
  rw [← he, det_mul] at hu
  exact isUnit_of_mul_isUnit_right hu

theorem nested : Set.range U.mulVec ⊆ Set.range W.mulVec := by
  rintro _ ⟨a,rfl⟩
  refine ⟨![a 0,0],?_⟩
  ext i; fin_cases i <;> norm_num [U,W,mulVec,dotProduct,Fin.sum_univ_succ]

theorem reduced :
    Uᵀ * K * U = (1/2 : ℝ) • (1 : Mat (Fin 1)) ∧
    Wᵀ * K * W = (1/2 : ℝ) • (1 : Mat (Fin 2)) := by
  constructor <;> ext i j <;> fin_cases i <;> fin_cases j <;>
    norm_num [U,W,K,L,S,Matrix.mul_apply,Fin.sum_univ_succ, Matrix.one_apply]

theorem corrections :
    K *ᵥ x = S *ᵥ q ∧
    U *ᵥ (0 : Fin 1 → ℝ) = 0 ∧
    (Uᵀ * K * U) *ᵥ (0 : Fin 1 → ℝ) = Uᵀ *ᵥ (S *ᵥ q) ∧
    W *ᵥ ![0,1] = q ∧ (Wᵀ * K * W) *ᵥ ![0,1] = Wᵀ *ᵥ (S *ᵥ q) := by
  rw [reduced.1,reduced.2]
  simp only [K, sub_mulVec, S, smul_mulVec, one_mulVec]
  refine ⟨?_,mulVec_zero _,?_,?_,?_⟩ <;> ext i <;> fin_cases i <;>
    norm_num [U,W,L,x,q,mulVec,dotProduct,Fin.sum_univ_succ]

theorem apply_L (z : E) : L *ᵥ (F *ᵥ z) = K *ᵥ z := by
  rw [mulVec_mulVec, F, mul_sub, Matrix.mul_one, ← Matrix.mul_assoc,
    Matrix.mul_nonsing_inv L ((isUnit_iff_isUnit_det L).mp units.1), Matrix.one_mul]
  rfl

theorem exact : F *ᵥ (q+x) = q := by
  apply mulVec_injective_iff_isUnit.mpr units.1
  rw [apply_L,mulVec_add,corrections.1,K,sub_mulVec,sub_add_cancel]

/-- Residual of the approximate inverse action obtained by adding z to q. -/
def defect (z : E) := F *ᵥ (q+z) - q

theorem defects : defect 0 = ![0,-9/26,-3/13] ∧ defect q = ![0,4/13,-6/13] := by
  constructor <;> apply mulVec_injective_iff_isUnit.mpr units.1 <;>
    rw [defect,mulVec_sub,apply_L] <;> ext i <;> fin_cases i <;>
    norm_num [K,L,S,q,mulVec,dotProduct,Fin.sum_univ_succ, Matrix.one_apply]

theorem defect_sq :
    l2 q ^ 2 = 1 ∧ l2 (defect 0)^2 = 9/52 ∧ l2 (defect q)^2 = 4/13 := by
  rw [defects.1,defects.2,l2_sq,l2_sq,l2_sq]
  norm_num [q,dotProduct,Fin.sum_univ_succ]

theorem delta_eq (z : E) : delta 1 S 1 z = l2 z := by
  rw [uniform_eq (T := 1) PosDef.one (by norm_num) (by simp), triangleBound]
  have hc : center 1 (S *ᵥ z) = (1/4 : ℝ) • z := by
    simp [center,S,smul_mulVec,smul_smul]; norm_num
  have hw (u : E) : weighted 1 u = l2 u := by
    rw [weighted,one_mulVec,← l2_sq,Real.sqrt_sq (show 0 ≤ l2 u from norm_nonneg _)]
  dsimp only
  rw [hc,hw,show z - (1/4:ℝ) • z = (3/4:ℝ) • z by
    conv_lhs => lhs; rw [← one_smul ℝ z]
    rw [← sub_smul]; norm_num]
  simp only [l2,WithLp.toLp_smul,norm_smul,Real.norm_eq_abs,Real.sqrt_one,div_one]
  norm_num; ring

theorem delta_sq : delta 1 S 1 (x-0)^2 = 9/25 ∧ delta 1 S 1 (x-q)^2 = 16/25 := by
  rw [delta_eq,delta_eq,l2_sq,l2_sq]
  norm_num [q,x,dotProduct,Fin.sum_univ_succ]

theorem both_increase : l2 (defect 0) < l2 (defect q) ∧
    delta 1 S 1 (x-0) < delta 1 S 1 (x-q) := by
  constructor
  · apply lt_of_pow_lt_pow_left₀ 2 (show 0 ≤ l2 (defect q) from norm_nonneg _)
    rw [defect_sq.2.1,defect_sq.2.2]; norm_num
  · apply lt_of_pow_lt_pow_left₀ 2 (show 0 ≤ delta 1 S 1 (x-q) from Real.sqrt_nonneg _)
    rw [delta_sq.1,delta_sq.2]; norm_num

/-- Normalized snapshots with a strictly ordered diagonal covariance.
The fourth column is the normalized exact correction for the tested sample. -/
def C : Matrix (Fin 3) (Fin 5) ℝ :=
  !![1,1,0,0,0;0,0,1,3/5,3/5;0,0,0,4/5,-4/5]

theorem normalized_columns (j : Fin 5) : (fun i => C i j) ⬝ᵥ (fun i => C i j) = 1 := by
  fin_cases j <;> norm_num [C,dotProduct,Fin.sum_univ_succ]

theorem included : x = (3/5 : ℝ) • (fun i => C i 3) := by
  have hc : (fun i => C i 3) = (![0,3/5,4/5] : E) := by ext i; fin_cases i <;> rfl
  rw [hc]; ext i; fin_cases i <;> norm_num [x]

theorem covariance :
    C * Cᵀ = diagonal ![2,43/25,32/25] := by
  ext i j; fin_cases i <;> fin_cases j <;>
    norm_num [C, Matrix.mul_apply, Fin.sum_univ_succ, diagonal_apply]

/-- Singular values from the diagonal snapshot covariance, extended by zeros. -/
def spectrum : ℕ → ℝ
  | 0 => Real.sqrt 2
  | 1 => Real.sqrt (43/25)
  | 2 => Real.sqrt (32/25)
  | _ => 0

theorem masses :
    mass spectrum 1 = 2 ∧ mass spectrum 2 = 93/25 ∧ mass spectrum 3 = 5 := by
  simp only [mass, Finset.sum_range_succ, spectrum, Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 43/25),
    Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 32/25), Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)]
  norm_num

theorem pick_at {a : ℝ} {k : ℕ} (hk : k+1 ≤ 3)
    (lo : mass spectrum k < (1-a^2)*mass spectrum 3)
    (hi : (1-a^2)*mass spectrum 3 ≤ mass spectrum (k+1)) :
    pick spectrum 3 a = k+1 := by
  apply le_antisymm (minimal _ _ ⟨hk,hi⟩)
  by_contra! h
  exact not_le.mpr lo ((selected spectrum 3 a).2.trans (mass_mono spectrum (by omega)))

theorem rank_path :
    candidate spectrum 3 (4/5) (7/10) 0 = 1 ∧
    candidate spectrum 3 (4/5) (7/10) 1 = 2 ∧
    candidate spectrum 3 (4/5) (7/10) 2 = 3 := by
  unfold candidate
  refine ⟨pick_at (k := 0) (by decide) ?_ ?_,pick_at (k := 1) (by decide) ?_ ?_,
    pick_at (k := 2) (by decide) ?_ ?_⟩ <;>
    norm_num [tol,masses.1,masses.2.1,masses.2.2,show mass spectrum 0 = 0 by simp [mass]]

theorem full_exact : l2 (defect x) = 0 ∧ delta 1 S 1 (x-x) = 0 := by
  rw [defect,exact,sub_self,delta_eq,sub_self]
  simp [l2]

end «MSRB-krylov».Selection.Counterexample
