module

public import «MSRB-krylov».Selection.Rank

import PaperLib.NumericalAnalysis.ModelReduction.ReducedBasisProjection

/-! Algorithm 2 — Prove termination for geometric tightening and distinguish acceptance from
exhaustion and unavailable scores. -/

public section

/-! First stopping time of Algorithm 2. The score depends on the
candidate space, not on how often a tolerance yields that space. -/
noncomputable section
open PaperLib.ReducedBasis
namespace «MSRB-krylov».Selection
open scoped Classical
/-- Outcome of attempting to evaluate the indicator for a candidate rank. -/
inductive Test where
  | empty
  | missing
  | value (score : ℝ)

/-- Stopping reason or request to tighten the tolerance once more. -/
inductive Status where
  | empty
  | missing
  | certified
  | exhausted
  | tighten
  deriving DecidableEq

/-- Classify a candidate, distinguishing success from exhaustion of the basis. -/
def decideRank (r k : ℕ) (τ : ℝ) : Test → Status
  | .empty => .empty
  | .missing => .missing
  | .value z => if z ≤ τ then .certified else if k = r then .exhausted else .tighten

theorem certified_iff (r k : ℕ) (τ : ℝ) (t : Test) :
    decideRank r k τ t = .certified ↔ ∃ z, t = .value z ∧ z ≤ τ := by
  cases t <;> simp [decideRank]; split_ifs <;> simp_all

theorem exhausted_iff (r k : ℕ) (τ : ℝ) (t : Test) :
    decideRank r k τ t = .exhausted ↔ k = r ∧ ∃ z, t = .value z ∧ τ < z := by
  cases t <;> simp [decideRank]; split_ifs <;> simp_all [not_le]

theorem unavailable (r k : ℕ) (τ : ℝ) :
    decideRank r k τ .empty = .empty ∧ decideRank r k τ .missing = .missing :=
  ⟨rfl,rfl⟩

variable (σ : ℕ → ℝ) (N : ℕ) (ε α τ : ℝ) (test : ℕ → Test)
/-- Outcome at tightening step n for a fixed spectrum and score function. -/
@[expose] def state (n : ℕ) :=
  let k := candidate σ N ε α n
  decideRank (rank σ N) k τ (test k)

variable {ε α} (he : 0 ≤ ε) (ha : 0 < α) (hu : α < 1)
include he ha hu
theorem terminates : ∃ n, state σ N ε α τ test n ≠ .tighten := by
  obtain ⟨n,h⟩ := reaches σ N he ha.le hu
  refine ⟨n, ?_⟩
  simp only [state,h]
  cases test (rank σ N) <;> simp [decideRank]; split <;> simp

omit he ha hu in
/-- First tightening step at which the loop stops. -/
@[expose] def first (he : 0 ≤ ε) (ha : 0 < α) (hu : α < 1) :=
  Nat.find (terminates σ N τ test he ha hu)

local notation "j₀" => first σ N τ test he ha hu
theorem first_stop :
    state σ N ε α τ test j₀ ≠ .tighten ∧
    ∀ n < j₀, state σ N ε α τ test n = .tighten := by
  refine ⟨Nat.find_spec (terminates σ N τ test he ha hu),fun n hn => ?_⟩
  exact not_not.mp (Nat.find_min (terminates σ N τ test he ha hu) hn)

theorem first_rank :
    ∀ n < j₀, candidate σ N ε α n < candidate σ N ε α j₀ := by
  intro n hn
  have hs := first_stop σ N τ test he ha hu
  refine lt_of_le_of_ne (candidates_mono σ N he ha.le hu hn.le) ?_
  intro eq
  apply hs.1
  simpa only [state, eq] using hs.2 n hn

omit he ha hu in
theorem full_success (f : ℕ → ℝ) (hf : f (rank σ N) ≤ τ)
    {n : ℕ} (hs : state σ N ε α τ (fun k => .value (f k)) n ≠ .tighten) :
    f (candidate σ N ε α n) ≤ τ := by
  by_contra! h
  have hn : candidate σ N ε α n ≠ rank σ N := by
    intro eq
    rw [eq] at h
    exact (not_lt.mpr hf) h
  simp [state, decideRank, not_le.mpr h, hn] at hs

variable {I : Type*} [Fintype I]
/-- Largest sample score, or an explicit empty result for an empty set. -/
def maximum (f : I → ℝ) : Test :=
  if h : (Finset.univ : Finset I).Nonempty then .value (Finset.univ.sup' h f) else .empty

omit he ha hu in
theorem empty_set [IsEmpty I] (f : I → ℝ) : maximum f = .empty := by
  simp [maximum]

omit he ha hu in
theorem max_iff [Nonempty I] (r k : ℕ) (f : I → ℝ) :
    decideRank r k τ (maximum f) = .certified ↔ ∀ i, f i ≤ τ := by
  rw [certified_iff, maximum, dite_eq_left Finset.univ_nonempty]
  simp [Finset.sup'_le_iff]

omit he ha hu in
theorem reduction [Nonempty I] (r k : ℕ) (a b c d Δ : I → ℝ)
    (ha0 : ∀ i, 0 < a i) (hb : ∀ i, a i ≤ b i)
    (hc : ∀ i, c i ≤ b i * d i) (hd : ∀ i, d i ≤ Δ i)
    (hs : decideRank r k τ (maximum (fun i => b i / a i * Δ i)) = .certified) :
    ∀ i, c i / a i ≤ τ := by
  exact FGMRES.evaluated_reduction a b c d Δ τ ha0 hb hc hd
    (Finset.sup'_le _ _ fun i _ => (max_iff τ r k _).mp hs i)

omit he ha hu in
theorem zero_stop (hz : mass σ N = 0) :
    state σ N ε α τ test 0 ≠ .tighten := by
  simp only [state,candidate,rank,zero_rank σ N hz]
  cases test 0 <;> simp [decideRank]; split <;> simp

/-- Use this guard before evaluating (24). Validity includes the FFOM
solve, positive previous FG residual and a well-defined candidate. -/
def guarded (valid : I → Prop) (score : I → ℝ) : Test :=
  if ∀ i, valid i then maximum score else .missing

omit he ha hu in
theorem guarded_iff [Nonempty I] (r k : ℕ) (valid : I → Prop) (score : I → ℝ) :
    decideRank r k τ (guarded valid score) = .certified ↔
      (∀ i, valid i) ∧ ∀ i, score i ≤ τ := by
  unfold guarded
  split
  · rename_i h; simp [h,max_iff]
  · rename_i h; simp [h,decideRank]

omit he ha hu in
theorem missing_stops (r k : ℕ) (valid : I → Prop) (score : I → ℝ)
    (h : ∃ i, ¬ valid i) : decideRank r k τ (guarded valid score) = .missing := by
  rw [guarded,ite_eq_right (not_forall.mpr h)]
  rfl

omit he ha hu in
/-- Exact full-space recovery for a nonsymmetric Galerkin solve when
the projected operator is nonsingular. -/
theorem exact_correction {n p : Type*} [Fintype n] [Fintype p] [DecidableEq p]
    (A : Matrix n n ℝ) (W : Matrix n p ℝ) (x g : n → ℝ)
    (hx : x ∈ Set.range W.mulVec) (heq : A.mulVec x = g)
    (hu : IsUnit (W.transpose * A * W)) (c : p → ℝ)
    (hc : (W.transpose * A * W).mulVec c = W.transpose.mulVec g) :
    W.mulVec c = x := by
  -- This result needs only nonsingularity of the reduced system, even for nonsymmetric A.
  have hred : PaperLib.ReducedBasis.IsGalerkinReducedSol A g W c := by
    simpa only [isGalerkinReducedSol_def, galerkinMatrix_def, galerkinRhs_def] using hc
  exact (PaperLib.ReducedBasis.eq_snapshot_of_isGalerkinReducedSol
    heq (Q := W) hx (Matrix.mulVec_injective_iff_isUnit.mpr (by rwa [galerkinMatrix_def])) hred).1

end «MSRB-krylov».Selection
