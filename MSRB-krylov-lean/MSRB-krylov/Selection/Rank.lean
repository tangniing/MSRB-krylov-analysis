module

public import «MSRB-krylov».FGMRES.Offline

/-! (7) — Prove minimality at a prescribed tolerance and eventual recovery of all positive
modes. -/

public section

/-! Equation (7). A spectrum is read only up to N. The effective rank
is the first prefix capturing all energy, including for zero spectra. -/
noncomputable section
namespace «MSRB-krylov».Selection
open scoped Classical
variable (σ : ℕ → ℝ) (N : ℕ)

/-- Squared singular values summed over the first k modes. -/
@[expose] def mass (k : ℕ) := ∑ i ∈ Finset.range k, σ i ^ 2

theorem mass_nonneg (k : ℕ) : 0 ≤ mass σ k :=
  Finset.sum_nonneg fun _ _ => sq_nonneg _

theorem mass_mono : Monotone (mass σ) := by
  intro i j hij
  exact Finset.sum_le_sum_of_subset_of_nonneg (Finset.range_mono hij) (fun _ _ _ => sq_nonneg _)

/-- Rank k captures the requested fraction of the total snapshot energy. -/
@[expose] def Fits (ε : ℝ) (k : ℕ) : Prop :=
  k ≤ N ∧ (1-ε^2)*mass σ N ≤ mass σ k

theorem exists_rank (ε : ℝ) : ∃ k, Fits σ N ε k := by
  refine ⟨N, le_rfl, ?_⟩
  nlinarith only [mul_nonneg (sq_nonneg ε) (mass_nonneg σ N)]

/-- Smallest admissible rank at tolerance ε. -/
@[expose] def pick (ε : ℝ) := Nat.find (exists_rank σ N ε)
/-- First prefix containing all of the snapshot energy. -/
@[expose] def rank := pick σ N 0

theorem selected (ε : ℝ) : Fits σ N ε (pick σ N ε) := Nat.find_spec _
theorem minimal {ε : ℝ} {k : ℕ} (hk : Fits σ N ε k) : pick σ N ε ≤ k :=
  Nat.find_min' _ hk

theorem fraction_iff (h : 0 < mass σ N) (ε : ℝ) (k : ℕ) :
    Fits σ N ε k ↔ k ≤ N ∧ 1-ε^2 ≤ mass σ k / mass σ N := by
  rw [Fits, le_div_iff₀ h]

theorem zero_rank (hz : mass σ N = 0) (ε : ℝ) : pick σ N ε = 0 := by
  apply Nat.eq_zero_of_le_zero
  exact minimal σ N ⟨Nat.zero_le _, by rw [hz,mul_zero]; exact mass_nonneg σ _⟩

theorem positive_rank (h : 0 < mass σ N) {ε : ℝ} (he : 0 ≤ ε) (hu : ε < 1) :
    0 < pick σ N ε := by
  by_contra! hn
  have hf := (selected σ N ε).2
  rw [Nat.eq_zero_of_le_zero hn, show mass σ 0 = 0 by simp [mass]] at hf
  exact (not_lt.mpr hf) (mul_pos (by nlinarith) h)

theorem tighter {a b : ℝ} (ha : 0 ≤ a) (hab : a ≤ b) : pick σ N b ≤ pick σ N a := by
  obtain ⟨hk,hf⟩ := selected σ N a
  exact minimal σ N ⟨hk, le_trans (mul_le_mul_of_nonneg_right
    (sub_le_sub_left (pow_le_pow_left₀ ha hab 2) 1) (mass_nonneg σ N)) hf⟩

theorem rank_le : rank σ N ≤ N := (selected σ N 0).1

theorem full_mass : mass σ (rank σ N) = mass σ N := by
  apply le_antisymm (mass_mono σ (rank_le σ N))
  simpa [rank] using (selected σ N 0).2

theorem gap {i : ℕ} (hi : i < rank σ N) : mass σ i < mass σ N := by
  by_contra! hn
  exact (not_le.mpr hi) (minimal σ N ⟨hi.le.trans (rank_le σ N), by simpa using hn⟩)

theorem trailing_zero {i : ℕ} (hi : rank σ N ≤ i) (hn : i < N) : σ i = 0 := by
  have h := mass_mono σ (show i+1 ≤ N from hn)
  have hl := mass_mono σ hi
  rw [full_mass] at hl
  rw [show mass σ (i+1) = mass σ i + σ i^2 by simp [mass, Finset.sum_range_succ]] at h
  nlinarith

theorem rank_of_support {r : ℕ} (hr : r ≤ N)
    (hz : ∀ i, r ≤ i → i < N → σ i = 0) (hp : ∀ i < r, σ i ≠ 0) :
    rank σ N = r := by
  apply le_antisymm
  · have eq : mass σ r = mass σ N := Finset.sum_subset (Finset.range_mono hr)
      (fun i hi hn => by
        simp only [Finset.mem_range] at hi hn
        simp [hz i (le_of_not_gt hn) hi])
    exact minimal σ N ⟨hr, by simp [eq]⟩
  · by_contra! h
    exact hp _ h (trailing_zero σ N le_rfl (lt_of_lt_of_le h hr))

/-- Geometrically tightened tolerance after n reductions. -/
@[expose] def tol (ε α : ℝ) (n : ℕ) := ε * α^n
/-- Rank selected by the energy criterion at tightening step n. -/
@[expose] def candidate (ε α : ℝ) (n : ℕ) := pick σ N (tol ε α n)
variable {ε α : ℝ}

theorem tol_step (n : ℕ) : tol ε α (n+1) = α * tol ε α n := by
  unfold tol; rw [pow_succ]; ring

theorem candidates_mono (he : 0 ≤ ε) (ha : 0 ≤ α) (hu : α < 1) :
    Monotone (candidate σ N ε α) := by
  intro i j hij
  exact tighter σ N (mul_nonneg he (pow_nonneg ha _))
    (mul_le_mul_of_nonneg_left (pow_le_pow_of_le_one ha hu.le hij) he)

theorem cap (he : 0 ≤ ε) (ha : 0 ≤ α) (n : ℕ) :
    candidate σ N ε α n ≤ rank σ N :=
  tighter σ N le_rfl (mul_nonneg he (pow_nonneg ha _))

theorem reaches (he : 0 ≤ ε) (ha : 0 ≤ α) (hu : α < 1) :
    ∃ n, candidate σ N ε α n = rank σ N := by
  by_cases hz : rank σ N = 0
  · exact ⟨0, le_antisymm (cap σ N he ha _) (by simp [hz])⟩
  let i := rank σ N - 1
  have hi : i < rank σ N := by unfold i; omega
  let δ := mass σ N - mass σ i
  have hd : 0 < δ := sub_pos.mpr (gap σ N hi)
  -- The discarded energy budget tends to zero, so it eventually falls below the gap.
  have hlim : Filter.Tendsto (fun n => tol ε α n ^ 2 * mass σ N)
      Filter.atTop (nhds 0) := by
    simpa [tol] using
      (((tendsto_pow_atTop_nhds_zero_of_lt_one ha hu).const_mul ε).pow 2).mul_const (mass σ N)
  obtain ⟨n, hsmall⟩ := (hlim.eventually (gt_mem_nhds hd)).exists
  refine ⟨n, le_antisymm (cap σ N he ha _) ?_⟩
  by_contra! h
  have hle : candidate σ N ε α n ≤ i := by unfold i; omega
  have hf := (selected σ N (tol ε α n)).2.trans (mass_mono σ hle)
  unfold δ at hsmall
  linarith

end «MSRB-krylov».Selection
