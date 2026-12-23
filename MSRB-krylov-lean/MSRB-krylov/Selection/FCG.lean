module

public import «MSRB-krylov».Selection.Loop
public import «MSRB-krylov».FCG.POD
public import «MSRB-krylov».FCG.Local

import PaperLib.NumericalAnalysis.ModelReduction.ReducedBasisProjection

/-! (71) — Use best approximation to compare nested spaces on the same set of samples. -/

public section

/-! Rank monotonicity holds at one fixed level and on one fixed sample set. -/
noncomputable section
open Matrix «MSRB-krylov».FCG
open PaperLib.ReducedBasis
namespace «MSRB-krylov».Selection
variable {n : Type*} [Fintype n] [DecidableEq n] {k l : ℕ}
  {A : Matrix n n ℝ} {W : Matrix n (Fin k) ℝ} {U : Matrix n (Fin l) ℝ}

theorem rom_mono (hA : A.PosDef) (hw : Function.Injective W.mulVec)
    (hu : Function.Injective U.mulVec) (hn : Set.range W.mulVec ⊆ Set.range U.mulVec)
    (e : n → ℝ) : romError A U e ≤ romError A W e := by
  obtain ⟨c,hc,_⟩ := rom_reduced hA W hw (A *ᵥ e)
  obtain ⟨z,hz⟩ := hn (show W *ᵥ c ∈ Set.range W.mulVec from ⟨c,rfl⟩)
  have h := POD.best hA hu e z
  rw [hz, ← hc] at h
  by_cases hz : e = 0
  · simp [hz, romError]
  rw [romError, romError, ite_eq_right hz, ite_eq_right hz]
  exact div_le_div_of_nonneg_right (Real.sqrt_le_sqrt h) (Real.sqrt_nonneg _)

theorem exact_space (hA : A.PosDef) (hw : Function.Injective W.mulVec)
    {e : n → ℝ} (hs : e ∈ Set.range W.mulVec) : romError A W e = 0 := by
  obtain ⟨c,hc,hr⟩ := rom_reduced hA W hw (A *ᵥ e)
  have hu : IsUnit (Wᵀ * A * W) := by
    simpa only [galerkinMatrix_def] using PaperLib.ReducedBasis.isUnit_galerkinMatrix hA hw
  have hx := exact_correction A W e (A *ᵥ e) hs rfl hu c hr
  by_cases hz : e = 0
  · simp [hz, romError]
  rw [romError, ite_eq_right hz, relativeError, hc, hx, sub_self]
  simp [energyNorm]

omit [Fintype n] [DecidableEq n] in
theorem undo_scaling {e : n → ℝ} {a : ℝ} (ha : a ≠ 0)
    (hs : a • e ∈ Set.range W.mulVec) : e ∈ Set.range W.mulVec := by
  obtain ⟨c,hc⟩ := hs
  exact ⟨a⁻¹ • c, by rw [mulVec_smul, hc, inv_smul_smul₀ ha]⟩

variable {I : Type*} [Fintype I] [Nonempty I]
variable (M : I → Matrix n n ℝ) (e : I → n → ℝ)
    (F : ∀ j : ℕ, Matrix n (Fin j) ℝ)

/-- Largest relative correction error over the fixed evaluation set at rank j. -/
def worst (j : ℕ) := Finset.univ.sup' Finset.univ_nonempty
  (fun i => romError (M i) (F j) (e i))

theorem worst_mono (hp : ∀ i, (M i).PosDef)
    (hw : Function.Injective (F k).mulVec) (hu : Function.Injective (F l).mulVec)
    (hn : Set.range (F k).mulVec ⊆ Set.range (F l).mulVec) :
    worst M e F l ≤ worst M e F k := by
  apply Finset.sup'_le
  intro i _
  exact (rom_mono (hp i) hw hu hn (e i)).trans
    (Finset.le_sup' (fun j => romError (M j) (F k) (e j)) (Finset.mem_univ i))

theorem worst_zero (hp : ∀ i, (M i).PosDef)
    (hw : Function.Injective (F k).mulVec)
    (hs : ∀ i, e i ∈ Set.range (F k).mulVec) : worst M e F k = 0 := by
  have h (i : I) := exact_space (hp i) hw (hs i)
  apply le_antisymm (Finset.sup'_le _ _ (fun i _ => (h i).le))
  obtain ⟨i⟩ := ‹Nonempty I›
  exact (h i).ge.trans (Finset.le_sup' (fun j => romError (M j) (F k) (e j)) (Finset.mem_univ i))

theorem fcg_success (σ : ℕ → ℝ) (N : ℕ) {ε α τ : ℝ}
    (he : 0 ≤ ε) (ha : 0 < α) (hu : α < 1) (ht : 0 ≤ τ)
    (hp : ∀ i, (M i).PosDef) (hw : Function.Injective (F (rank σ N)).mulVec)
    (hs : ∀ i, e i ∈ Set.range (F (rank σ N)).mulVec) :
    let test := fun j => Test.value (worst M e F j)
    let j := first σ N τ test he ha hu
    ∀ i, romError (M i) (F (candidate σ N ε α j)) (e i) ≤ τ := by
  intro test j i
  have h := full_success σ N τ (worst M e F)
    ((worst_zero M e F hp hw hs).trans_le ht) (first_stop σ N τ test he ha hu).1
  exact (Finset.le_sup' (fun a => romError (M a) (F (candidate σ N ε α j)) (e a))
    (Finset.mem_univ i)).trans h

/-- Equation (71) at the first accepted rank. Each reachable basis has independent
columns. The conclusion certifies the reduced solve and the ratio for active samples. -/
theorem selected_galerkin (σ : ℕ → ℝ) (N : ℕ) {ε α τ : ℝ}
    (he : 0 ≤ ε) (ha : 0 < α) (hu : α < 1) (ht : 0 ≤ τ)
    (hp : ∀ i, (M i).PosDef)
    (hw : ∀ k ≤ rank σ N, Function.Injective (F k).mulVec)
    (hs : ∀ i, e i ∈ Set.range (F (rank σ N)).mulVec) :
    let test := fun j => Test.value (worst M e F j)
    let j := first σ N τ test he ha hu
    let W := F (candidate σ N ε α j)
    ∀ i, e i ≠ 0 →
      IsUnit (Wᵀ * M i * W) ∧ 0 < energyNorm (energyForm (M i)) (e i) ∧
      relativeError (energyForm (M i)) (e i)
        (romPrecond (M i) W *ᵥ (M i *ᵥ e i)) ≤ τ := by
  intro test j W i hi
  have h := fcg_success M e F σ N he ha hu ht hp (hw _ le_rfl) hs i
  refine ⟨(gram_posDef (hp i) W (hw _ (cap σ N he ha.le j))).isUnit,
    Real.sqrt_pos.mpr ((energyForm_isSPD (hp i)).2 _ hi), ?_⟩
  simpa only [romError, ite_eq_right hi] using h

theorem accepted_step (hA : A.PosDef) (t m : ℕ) (x w d : ℕ → n → ℝ)
    (hd : ∀ j ≤ m, d j = searchDir (energyForm A) t j (w j) d)
    (hx : ∀ j < m, x (j+1) = nextError (energyForm A) (x j) (d j))
    (hn : ∀ j < m, d j ≠ 0) (he : x m ≠ 0)
    (hw : w m = romPrecond A W *ᵥ (A *ᵥ x m))
    {τ : ℝ} (ht : τ < 1) (hp : romError A W (x m) ≤ τ) :
    d m ≠ 0 ∧ energyNorm (energyForm A) (nextError (energyForm A) (x m) (d m)) /
      energyNorm (energyForm A) (x m) ≤ τ := by
  have hv : relativeError (energyForm A) (x m) (w m) ≤ τ := by
    rw [hw]
    simpa only [romError, ite_eq_right he] using hp
  have h := general_contraction _ (energyForm_isSPD hA) t m x w d hd hx hn he (hv.trans_lt ht)
  exact ⟨h.1, h.2.1.trans hv⟩

/- A zero SVD tail supplies the range premise, including zero columns. -/
omit [Nonempty I] in
theorem span_of_zero_tail {H : Matrix n n ℝ} (hH : H.PosDef)
    {J : Type*} [Fintype J] [DecidableEq J] {s : J → ℝ}
    (data : POD.TailData H W e s) (hz : ∀ j, s j = 0) (i : I) :
    e i ∈ Set.range W.mulVec := by
  by_cases he : e i = 0
  · exact ⟨0, by rw [he,mulVec_zero]⟩
  have h := data.split_col i
  simp [POD.tailVec,hz] at h
  rw [POD.normalized, ite_eq_right he] at h
  exact undo_scaling (inv_ne_zero (show energyNorm (energyForm H) (e i) ≠ 0 from
    (Real.sqrt_pos.mpr ((energyForm_isSPD hH).2 _ he)).ne')) ⟨data.c i,(sub_eq_zero.mp h).symm⟩

end «MSRB-krylov».Selection
