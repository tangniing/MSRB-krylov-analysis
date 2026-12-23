module

public import «MSRB-krylov».FCG.Local
public import «MSRB-krylov».FCG.Theorem
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FinCases
import Mathlib.Algebra.Order.Star.Real

/-! Remark 4.3 — Match the residual-difference recurrence to one retained direction and transfer
the contraction results. -/

public section

/-! # Remark 4.3. FCG(1) and the residual-difference IPCG recurrence.

All arrays use zero-based indices. The coefficient beta k multiplies d k
when forming d (k+1), so it is β_{k+1} in the manuscript notation.
A prefix of length N contains N updates and directions through index N.
No division at the terminal index is required.
-/
noncomputable section
namespace «MSRB-krylov».FCG.IPCG
open Matrix
/-- Real vectors indexed by the unknowns of the SPD system. -/
abbrev Vec (n : Type*) := n → ℝ
variable {n : Type*} [Fintype n] [DecidableEq n]
variable {A : Matrix n n ℝ} {N : ℕ}

/-- e is the error, w the supplied preconditioned residual and d the search direction. -/
structure Trace (n : Type*) where
  /-- Error before each update. -/
  e : ℕ → Vec n
  /-- Preconditioned residual supplied at each iteration. -/
  w : ℕ → Vec n
  /-- Search direction used in the line search. -/
  d : ℕ → Vec n
  /-- Step length multiplying the current direction. -/
  α : ℕ → ℝ
  /-- Coefficient of the current direction in the next direction. -/
  β : ℕ → ℝ

variable (A : Matrix n n ℝ) (X : Trace n)

/-- Residual reconstructed from the error by applying A. -/
def residual (k : ℕ) : Vec n := A *ᵥ X.e k

/-- Squared energy norm of the current search direction. -/
def curvature (k : ℕ) : ℝ := X.d k ⬝ᵥ (A *ᵥ X.d k)

/-- Pairing of the preconditioned residual with the residual. -/
def work (k : ℕ) : ℝ := X.w k ⬝ᵥ residual A X k

/-- FCG step length using the search direction in the numerator. -/
def fcgAlpha (k : ℕ) : ℝ := (X.d k ⬝ᵥ residual A X k) / curvature A X k
/-- IPCG step length using the preconditioned residual in the numerator. -/
def ipcgAlpha (k : ℕ) : ℝ := work A X k / curvature A X k
/-- Signed projection coefficient for the single retained direction. -/
def fcgBeta (k : ℕ) : ℝ := -(X.w (k+1) ⬝ᵥ (A *ᵥ X.d k) / curvature A X k)
/-- IPCG coefficient computed from two consecutive residuals. -/
def ipcgBeta (k : ℕ) : ℝ :=
  (X.w (k+1) ⬝ᵥ (residual A X (k+1) - residual A X k)) / work A X k

/-- Both methods update the error and direction with their own coefficients. -/
structure Updates (N : ℕ) : Prop where
  start : X.d 0 = X.w 0
  error : ∀ k < N, X.e (k+1) = X.e k - X.α k • X.d k
  direction : ∀ k < N, X.d (k+1) = X.w (k+1) + X.β k • X.d k

/-- Trace satisfying the FCG(1) recurrences through N updates. -/
def FCGPrefix (N : ℕ) : Prop :=
  Updates X N ∧ ∀ k < N, X.α k = fcgAlpha A X k ∧ X.β k = fcgBeta A X k

/-- Trace satisfying the residual-difference IPCG recurrences through N updates. -/
def IPCGPrefix (N : ℕ) : Prop :=
  Updates X N ∧ ∀ k < N, X.α k = ipcgAlpha A X k ∧ X.β k = ipcgBeta A X k

/-- For a prefix including d N, each previous β denominator is required. -/
def Regular (N : ℕ) : Prop :=
  ∀ k < N, X.d k ≠ 0 ∧ work A X k ≠ 0

variable {A X}
omit [DecidableEq n] in
theorem residual_update (h : Updates X N) {k : ℕ} (hk : k < N) :
    residual A X (k+1) = residual A X k - X.α k • (A *ᵥ X.d k) := by
  rw [residual, h.error k hk, mulVec_sub, mulVec_smul, residual]

omit [Fintype n] [DecidableEq n] in
theorem iterate_update (h : Updates X N) (xStar : Vec n) {k : ℕ} (hk : k < N) :
    xStar - X.e (k+1) = xStar - X.e k + X.α k • X.d k := by
  rw [h.error k hk]
  abel

theorem curvature_pos (hA : A.PosDef) (h : Regular A X N) {k : ℕ} (hk : k < N) :
    0 < curvature A X k := by
  simpa only [curvature, energyForm_apply] using (energyForm_isSPD hA).2 _ (h k hk).1

omit [DecidableEq n] in
/-- Line search makes the updated residual orthogonal to the old direction. -/
theorem next_orthogonal (h : Updates X N) {k : ℕ} (hk : k < N)
    (hu : curvature A X k ≠ 0) (ha : X.α k = fcgAlpha A X k) :
    X.d k ⬝ᵥ residual A X (k+1) = 0 := by
  rw [residual_update h hk, dotProduct_sub, dotProduct_smul, smul_eq_mul, ha, fcgAlpha]
  change _ - _ * curvature A X k = 0
  rw [div_mul_cancel₀ _ hu, sub_self]

/-- Induction handles both choices of the step numerator. -/
theorem work_eq (hA : A.PosDef) (hr : Regular A X N) (h : Updates X N)
    (ha : ∀ k < N, X.α k = fcgAlpha A X k ∨ X.α k = ipcgAlpha A X k)
    (k : ℕ) (hk : k ≤ N) : X.d k ⬝ᵥ residual A X k = work A X k := by
  induction k with
  | zero => rw [h.start, work]
  | succ j ih =>
    have hj : j < N := hk
    have hstep : X.α j = fcgAlpha A X j := by
      rcases ha j hj with hf | hi
      · exact hf
      · rw [hi, ipcgAlpha, fcgAlpha, ih hj.le]
    rw [h.direction j hj, add_dotProduct, smul_dotProduct,
      next_orthogonal h hj (curvature_pos hA hr hj).ne' hstep, smul_zero, add_zero, work]

omit [DecidableEq n] in
/-- The key cancellation is legal exactly on steps where the denominator is nonzero. -/
theorem beta_eq (h : Updates X N) {k : ℕ} (hk : k < N)
    (hw : work A X k ≠ 0) (hc : curvature A X k ≠ 0) (ha : X.α k = ipcgAlpha A X k) :
    ipcgBeta A X k = fcgBeta A X k := by
  have hd : residual A X (k+1) - residual A X k = -(X.α k • (A *ᵥ X.d k)) := by
    rw [residual_update h hk]
    abel
  rw [ipcgBeta, hd, dotProduct_neg, dotProduct_smul, smul_eq_mul, ha, ipcgAlpha, fcgBeta]
  field_simp

/-- Remark 4.3. A finite trajectory satisfies either recurrence iff it satisfies
the other. Both coefficients and the direction initialization are included. -/
theorem equivalent (hA : A.PosDef) (hr : Regular A X N) :
    FCGPrefix A X N ↔ IPCGPrefix A X N := by
  constructor
  · rintro ⟨h,hf⟩
    have hw := work_eq hA hr h (fun k hk => Or.inl (hf k hk).1)
    refine ⟨h, fun k hk => ?_⟩
    have ha : X.α k = ipcgAlpha A X k := by
      rw [(hf k hk).1, fcgAlpha, ipcgAlpha, hw k hk.le]
    exact ⟨ha, (hf k hk).2.trans
      (beta_eq h hk (hr k hk).2 (curvature_pos hA hr hk).ne' ha).symm⟩
  · rintro ⟨h,hi⟩
    have hw := work_eq hA hr h (fun k hk => Or.inr (hi k hk).1)
    refine ⟨h, fun k hk => ?_⟩
    constructor
    · rw [(hi k hk).1, fcgAlpha, ipcgAlpha, hw k hk.le]
    · exact (hi k hk).2.trans (beta_eq h hk (hr k hk).2
        (curvature_pos hA hr hk).ne' (hi k hk).1)

/-- FCG(1) retains precisely the immediately preceding direction. -/
theorem search_one (A : Matrix n n ℝ) (X : Trace n) (k : ℕ) :
    searchDir (energyForm A) 1 (k+1) (X.w (k+1)) X.d =
      X.w (k+1) + fcgBeta A X k • X.d k := by
  have hs : retainedIndices 1 (k+1) = {k} := by
    ext i
    simp only [retainedIndices, Finset.mem_Ico, Finset.mem_singleton]
    omega
  rw [searchDir, hs, Finset.sum_singleton, energyForm_apply, energyForm_apply,
    fcgBeta, curvature, neg_smul, sub_eq_add_neg]

/-- Bridge to the exact recurrence used by the rest of this project. -/
theorem to_window (hA : A.PosDef) (hf : FCGPrefix A X N) :
    (∀ k ≤ N, X.d k = searchDir (energyForm A) 1 k (X.w k) X.d) ∧
    (∀ k < N, X.e (k+1) = nextError (energyForm A) (X.e k) (X.d k)) := by
  constructor
  · rintro (_|k) hk
    · rw [searchDir_zero, hf.1.start]
    · rw [search_one, hf.1.direction k hk, (hf.2 k hk).2]
  · intro k hk
    rw [hf.1.error k hk, (hf.2 k hk).1, nextError, step_residual hA]
    rfl

/-- Equality of independently specified trajectories. The implication hP
allows a nonlinear and iteration-dependent preconditioner. -/
theorem same_trajectory {Y : Trace n} (hA : A.PosDef) (hr : Regular A Y N)
    (hf : FCGPrefix A X N) (hi : IPCGPrefix A Y N)
    (he : X.e 0 = Y.e 0)
    (hP : ∀ k ≤ N, residual A X k = residual A Y k → X.w k = Y.w k) :
    ∀ k ≤ N, X.e k = Y.e k ∧ residual A X k = residual A Y k ∧
      X.w k = Y.w k ∧ X.d k = Y.d k ∧ (k < N → X.α k = Y.α k ∧ X.β k = Y.β k) := by
  have hy := (equivalent hA hr).mpr hi
  have same : ∀ k ≤ N, X.e k = Y.e k ∧ X.w k = Y.w k ∧ X.d k = Y.d k := by
    intro k hk
    induction k with
    | zero =>
      have hw := hP 0 hk (by rw [residual, residual, he])
      exact ⟨he,hw,by rw [hf.1.start, hy.1.start, hw]⟩
    | succ k ih =>
      have hj : k < N := hk
      obtain ⟨he',_,hd⟩ := ih hj.le
      have ha : X.α k = Y.α k := by
        rw [(hf.2 k hj).1, (hy.2 k hj).1]
        simp only [fcgAlpha, residual, curvature, he', hd]
      have hn : X.e (k+1) = Y.e (k+1) := by
        rw [hf.1.error k hj, hy.1.error k hj, he', hd, ha]
      have hw := hP (k+1) hk (by rw [residual, residual, hn])
      refine ⟨hn,hw,?_⟩
      rw [hf.1.direction k hj, hy.1.direction k hj, (hf.2 k hj).2, (hy.2 k hj).2]
      simp only [fcgBeta, curvature, hw, hd]
  intro k hk
  obtain ⟨hx,hw,hd⟩ := same k hk
  refine ⟨hx, by rw [residual, residual, hx], hw, hd, ?_⟩
  intro hj
  have hn := (same (k+1) hj).2.1
  rw [(hf.2 k hj).1, (hy.2 k hj).1, (hf.2 k hj).2, (hy.2 k hj).2]
  simp only [fcgAlpha, fcgBeta, residual, curvature, hx, hd, hn, and_self]

/-- Theorem 4.2(2) transfers to IPCG even when the current ROM operator
is rank deficient. Only its current correction must be nonzero. -/
theorem rom_one_step (hA : A.PosDef) (hr : Regular A X N) (hi : IPCGPrefix A X N)
    {p : Type*} [Fintype p] [DecidableEq p] (W : Matrix n p ℝ)
    (hW : Function.Injective W.mulVec)
    (hw : X.w N ≠ 0) (hrom : X.w N = romPrecond A W *ᵥ residual A X N) :
    OneStep (energyForm A) (X.e N) (X.w N) (X.d N) := by
  obtain ⟨hd,he⟩ := to_window hA ((equivalent hA hr).mpr hi)
  exact one_step_rom hA 1 N X.e X.w X.d hd he (fun k hk => (hr k hk).1) hw W hW hrom

theorem rom_work_pos (hA : A.PosDef) (hr : Regular A X N) (hi : IPCGPrefix A X N)
    {p : Type*} [Fintype p] [DecidableEq p] (W : Matrix n p ℝ)
    (hW : Function.Injective W.mulVec)
    (hw : X.w N ≠ 0) (hrom : X.w N = romPrecond A W *ᵥ residual A X N) :
    0 < work A X N := by
  have h := rom_one_step hA hr hi W hW hw hrom
  have hwk := work_eq hA hr hi.1 (fun k hk => Or.inr (hi.2 k hk).1) N le_rfl
  rw [← hwk, residual, ← energyForm_apply, (energyForm_isSPD hA).1, h.work]
  exact (energyForm_isSPD hA).2 _ hw

/-- Theorem 4.2(1) at the next IPCG step, without assuming current regularity. -/
theorem general_one_step (hA : A.PosDef) (hr : Regular A X N) (hi : IPCGPrefix A X N)
    (hne : residual A X N ≠ 0)
    (hε : relativeError (energyForm A) (X.e N) (X.w N) < 1) :
    let B := energyForm A
    let q := energyNorm B (X.e N - ipcgAlpha A X N • X.d N) / energyNorm B (X.e N)
    X.d N ≠ 0 ∧ q ≤ relativeError B (X.e N) (X.w N) ∧
      (q = relativeError B (X.e N) (X.w N) ↔ X.d N = X.w N ∧ ipcgAlpha A X N = 1) := by
  obtain ⟨hd,he⟩ := to_window hA ((equivalent hA hr).mpr hi)
  have he0 : X.e N ≠ 0 := by
    intro hz
    exact hne (by rw [residual, hz, mulVec_zero])
  have hwk := work_eq hA hr hi.1 (fun k hk => Or.inr (hi.2 k hk).1) N le_rfl
  have ha : ipcgAlpha A X N = stepSize (energyForm A) (X.e N) (X.d N) := by
    rw [ipcgAlpha, ← hwk, residual, curvature, step_residual hA]
  rw [ha]
  exact general_contraction _ (energyForm_isSPD hA) 1 N X.e X.w X.d hd he
    (fun k hk => (hr k hk).1) he0 hε

/-- The general accuracy condition also prevents a zero IPCG work denominator. -/
theorem work_pos_of_accuracy (hA : A.PosDef) (X : Trace n) (k : ℕ)
    (hn : residual A X k ≠ 0)
    (hε : relativeError (energyForm A) (X.e k) (X.w k) < 1) :
    0 < work A X k := by
  let B := energyForm A
  have hb : IsSPD B := energyForm_isSPD hA
  have he : X.e k ≠ 0 := by
    intro hz
    exact hn (by rw [residual, hz, mulVec_zero])
  have hp : 0 < energyNorm B (X.e k) := Real.sqrt_pos.mpr (hb.2 _ he)
  have hlt := (div_lt_iff₀ hp).mp hε
  rw [one_mul] at hlt
  have hs := (sq_lt_sq₀ (Real.sqrt_nonneg _) hp.le).mpr hlt
  change energyNorm B (X.e k - X.w k) ^ 2 < energyNorm B (X.e k) ^ 2 at hs
  rw [energyNorm_sq B hb, energyNorm_sq B hb] at hs
  simp only [map_sub, LinearMap.sub_apply, hb.1 (X.e k) (X.w k)] at hs
  rw [work, residual, ← energyForm_apply]
  change 0 < B (X.w k) (X.e k)
  linarith [nonneg B hb (X.w k)]

/-- IPCG's actual update uses the same step as the FCG(1) energy minimizer. -/
theorem alpha_eq_step (hA : A.PosDef) (hr : Regular A X N) (hi : IPCGPrefix A X N) :
    ipcgAlpha A X N = stepSize (energyForm A) (X.e N) (X.d N) := by
  have hw := work_eq hA hr hi.1 (fun k hk => Or.inr (hi.2 k hk).1) N le_rfl
  rw [ipcgAlpha, ← hw, residual, curvature, step_residual hA]

theorem exact_identity (hA : A.PosDef) (hr : Regular A X N) (hi : IPCGPrefix A X N)
    {p : Type*} [Fintype p] [DecidableEq p] (W : Matrix n p ℝ)
    (hW : Function.Injective W.mulVec)
    (hw : X.w N ≠ 0) (hrom : X.w N = romPrecond A W *ᵥ residual A X N) :
    let B := energyForm A
    let ε := relativeError B (X.e N) (X.w N)
    let c := projectionRatioSq B (X.w N) (X.d N)
    energyNorm B (X.e N - ipcgAlpha A X N • X.d N) ^ 2 / energyNorm B (X.e N) ^ 2 =
      (ε ^ 2 - c) / (1 - c) := by
  rw [alpha_eq_step hA hr hi]
  exact (rom_one_step hA hr hi W hW hw hrom).exact_ratio

/-- One regular update on the identity system, with a nonzero residual left over.
The same trace has step length two and direction coefficient minus one in both methods. -/
theorem regular_example :
    ∃ X : Trace (Fin 2), Regular 1 X 1 ∧ FCGPrefix 1 X 1 ∧ IPCGPrefix 1 X 1 ∧
      X.α 0 = 2 ∧ X.β 0 = -1 ∧ X.e 1 ≠ 0 := by
  let T : Trace (Fin 2) :=
    { e := fun k => if k = 0 then ![2,1] else ![0,1]
      w := fun k => if k = 0 then ![1,0] else ![1,1]
      d := fun k => if k = 0 then ![1,0] else ![0,1]
      α := fun _ => 2
      β := fun _ => -1 }
  have hr : Regular 1 T 1 := by
    intro k hk
    obtain rfl : k = 0 := by omega
    constructor
    · intro h
      simpa [T] using congrFun h 0
    · norm_num [work, residual, T, dotProduct, Fin.sum_univ_succ]
  have hf : FCGPrefix 1 T 1 := by
    refine ⟨⟨rfl, ?_, ?_⟩, ?_⟩ <;> intro k hk <;> obtain rfl : k = 0 := by omega
    · ext i
      fin_cases i <;> norm_num [T]
    · ext i
      fin_cases i <;> norm_num [T]
    · norm_num [T, fcgAlpha, fcgBeta, curvature, residual, dotProduct, Fin.sum_univ_succ]
  refine ⟨T, hr, hf, (equivalent PosDef.one hr).mp hf, rfl, rfl, ?_⟩
  intro h
  simpa [T] using congrFun h 1

end «MSRB-krylov».FCG.IPCG
