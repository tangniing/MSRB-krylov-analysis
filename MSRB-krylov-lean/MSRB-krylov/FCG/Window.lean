module

public import «MSRB-krylov».FCG.Core

/-! Algorithms 3 and 4, (58)–(59) — Use a half-open history window to prove the orthogonality
invariants by induction. -/

public section

/-!
# Finite-memory FCG orthogonality

The retained indices are the half-open interval from `m - t` to `m`, with
truncated subtraction on naturals. The direction sum is the one in Algorithm 3.
The induction below proves the orthogonality in Lemma 4.1, equation (59).
Only indices strictly before `m` have to be free of breakdown.
-/

noncomputable section

namespace «MSRB-krylov».FCG

variable {V : Type*} [AddCommGroup V] [Module ℝ V]

/-- Retained indices, including all earlier steps when `t ≥ m`. -/
@[expose] def retainedIndices (t m : ℕ) : Finset ℕ := Finset.Ico (m - t) m

/-- Remove the energy projections along all retained directions. -/
@[expose] def searchDir (B : V →ₗ[ℝ] V →ₗ[ℝ] ℝ) (t m : ℕ) (w : V) (d : ℕ → V) : V :=
  w - ∑ k ∈ retainedIndices t m, (B w (d k) / B (d k) (d k)) • d k

@[simp] theorem searchDir_zero (B : V →ₗ[ℝ] V →ₗ[ℝ] ℝ) (t : ℕ) (w : V) (d : ℕ → V) :
    searchDir B t 0 w d = w := by
  simp [searchDir, retainedIndices]

theorem retainedIndices_succ {t m k : ℕ} (hk : k ∈ retainedIndices t (m + 1)) :
    k = m ∨ k ∈ retainedIndices t m := by
  simp only [retainedIndices, Finset.mem_Ico] at hk ⊢
  omega

/-- Orthogonality of the finite Gram–Schmidt update for a mutually
orthogonal, nonzero retained family. -/
theorem searchDir_orthogonal (B : V →ₗ[ℝ] V →ₗ[ℝ] ℝ) (hb : IsSPD B)
    (t m : ℕ) (w : V) (d : ℕ → V)
    (hpair : ∀ i ∈ retainedIndices t m, ∀ j ∈ retainedIndices t m, i ≠ j → B (d i) (d j) = 0)
    (hne : ∀ i ∈ retainedIndices t m, d i ≠ 0) :
    ∀ i ∈ retainedIndices t m, B (searchDir B t m w d) (d i) = 0 := by
  intro i hi
  rw [hb.1, searchDir, map_sub, map_sum, Finset.sum_eq_single_of_mem i hi]
  · rw [map_smul, smul_eq_mul, div_mul_cancel₀ _ (hb.2 _ (hne i hi)).ne',
      hb.1 (d i) w, sub_self]
  · intro j hj hji
    rw [map_smul, smul_eq_mul, hpair i hi j hj hji.symm, mul_zero]

/-- The current error is orthogonal to the retained directions, and those
directions are mutually orthogonal. This uses only previous FCG steps. -/
theorem retained_orthogonal (B : V →ₗ[ℝ] V →ₗ[ℝ] ℝ) (hb : IsSPD B)
    (t m : ℕ) (e w d : ℕ → V)
    (hd : ∀ k < m, d k = searchDir B t k (w k) d)
    (he : ∀ k < m, e (k + 1) = nextError B (e k) (d k))
    (hne : ∀ k < m, d k ≠ 0) :
    (∀ i ∈ retainedIndices t m, B (e m) (d i) = 0) ∧
    (∀ i ∈ retainedIndices t m, ∀ j ∈ retainedIndices t m, i ≠ j → B (d i) (d j) = 0) := by
  induction m with
  | zero => simp [retainedIndices]
  | succ m ih =>
    obtain ⟨herr, hpair⟩ := ih
      (fun k hk => hd k (Nat.lt_succ_of_lt hk))
      (fun k hk => he k (Nat.lt_succ_of_lt hk))
      (fun k hk => hne k (Nat.lt_succ_of_lt hk))
    have hdir : ∀ i ∈ retainedIndices t m, B (d m) (d i) = 0 := by
      rw [hd m (Nat.lt_succ_self m)]
      exact searchDir_orthogonal B hb t m (w m) d hpair
        (fun i hi => hne i (Nat.lt_succ_of_lt (Finset.mem_Ico.mp hi).2))
    constructor
    · intro i hi
      rw [he m (Nat.lt_succ_self m), hb.1, nextError, map_sub, map_smul,
        smul_eq_mul, hb.1 (d i) (e m), hb.1 (d i) (d m)]
      rcases retainedIndices_succ hi with rfl | hi'
      · rw [stepSize, div_mul_cancel₀ _ (hb.2 _ (hne _ (Nat.lt_succ_self _))).ne', sub_self]
      · rw [herr i hi', hdir i hi', mul_zero, sub_zero]
    · intro i hi j hj hij
      rcases retainedIndices_succ hi with rfl | hi' <;>
        rcases retainedIndices_succ hj with rfl | hj'
      · exact (hij rfl).elim
      · exact hdir j hj'
      · rw [hb.1]
        exact hdir i hi'
      · exact hpair i hi' j hj' hij

/-- Equation (59), applied to the direction computed at the current step. -/
theorem current_orthogonal (B : V →ₗ[ℝ] V →ₗ[ℝ] ℝ) (hb : IsSPD B)
    (t m : ℕ) (e w d : ℕ → V)
    (hd : ∀ k ≤ m, d k = searchDir B t k (w k) d)
    (he : ∀ k < m, e (k + 1) = nextError B (e k) (d k))
    (hne : ∀ k < m, d k ≠ 0) :
    (∀ i ∈ retainedIndices t m, B (e m) (d i) = 0) ∧
    (∀ i ∈ retainedIndices t m, B (d m) (d i) = 0) := by
  obtain ⟨herr, hpair⟩ := retained_orthogonal B hb t m e w d
    (fun k hk => hd k hk.le) he hne
  refine ⟨herr, ?_⟩
  rw [hd m le_rfl]
  exact searchDir_orthogonal B hb t m (w m) d hpair (fun i hi => hne i (Finset.mem_Ico.mp hi).2)

/-- The removed projection `w m - d m` is orthogonal to both `e m` and `d m`. -/
theorem window_orthogonal (B : V →ₗ[ℝ] V →ₗ[ℝ] ℝ) (hb : IsSPD B)
    (t m : ℕ) (e w d : ℕ → V)
    (hd : ∀ k ≤ m, d k = searchDir B t k (w k) d)
    (he : ∀ k < m, e (k + 1) = nextError B (e k) (d k))
    (hne : ∀ k < m, d k ≠ 0) :
    B (e m) (w m - d m) = 0 ∧ B (d m) (w m - d m) = 0 := by
  obtain ⟨herr, hdir⟩ := current_orthogonal B hb t m e w d hd he hne
  have proj (x : V) (hx : ∀ i ∈ retainedIndices t m, B x (d i) = 0) :
      B x (w m - d m) = 0 := by
    rw [hd m le_rfl, searchDir, sub_sub_cancel, map_sum]
    apply Finset.sum_eq_zero
    intro i hi
    rw [map_smul, smul_eq_mul, hx i hi, mul_zero]
  exact ⟨proj _ herr, proj _ hdir⟩

end «MSRB-krylov».FCG

end
