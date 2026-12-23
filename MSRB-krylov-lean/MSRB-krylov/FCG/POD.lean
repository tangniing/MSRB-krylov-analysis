module

public import «MSRB-krylov».FCG.Galerkin
public import Mathlib.Analysis.InnerProductSpace.PiL2

/-! Remark 4.5 — Pass from a weighted decomposition to a uniform bound on individual nonzero
training errors. -/

public section

noncomputable section
namespace «MSRB-krylov».FCG.POD
open Matrix
variable {n p ι κ : Type*} [Fintype n] [DecidableEq n] [Fintype p] [DecidableEq p]
  [Fintype ι] [Fintype κ] [DecidableEq κ]
variable {A H : Matrix n n ℝ} {W : Matrix n p ℝ}

/-- Quadratic form of A at x, equal to the squared energy norm for SPD matrices. -/
@[expose] def quad (A : Matrix n n ℝ) (x : n → ℝ) := energyForm A x x

/-- Snapshot divided by its H-norm, with the zero column left unchanged. -/
@[expose] def normalized (H : Matrix n n ℝ) (e : n → ℝ) :=
  if e = 0 then 0 else (energyNorm (energyForm H) e)⁻¹ • e

/-- A zero snapshot does not enter a normalization by its norm. -/
theorem normalized_zero (H : Matrix n n ℝ) : normalized H 0 = 0 := by
  simp [normalized]

/-- Galerkin best approximation, tested against any coefficients t. -/
theorem best (hA : A.PosDef) (hW : Function.Injective W.mulVec)
    (e : n → ℝ) (t : p → ℝ) :
    quad A (e - romPrecond A W *ᵥ (A *ᵥ e)) ≤ quad A (e - W *ᵥ t) := by
  obtain ⟨c, hw, hc⟩ := rom_reduced hA W hW (A *ᵥ e)
  let x := e - W *ᵥ c
  let y := W *ᵥ (c - t)
  have ho : energyForm A x y = 0 := galerkin_test hA W e c hc _
  have hy := nonneg (energyForm A) (energyForm_isSPD hA) y
  have hd : e - W *ᵥ t = x + y := by
    unfold x y
    rw [mulVec_sub]
    abel
  rw [hw, hd]
  change energyForm A x x ≤ energyForm A (x+y) (x+y)
  simp only [map_add, LinearMap.add_apply, (energyForm_isSPD hA).1 y x, ho, add_zero, zero_add]
  exact le_add_of_nonneg_right hy

theorem quad_nn (hH : H.PosDef) (x : n → ℝ) : 0 ≤ quad H x :=
  nonneg _ (energyForm_isSPD hH) _

theorem spectral_lower {a : ℝ} (ha : (A - a • H).PosSemidef) (x : n → ℝ) :
    a * quad H x ≤ quad A x := by
  have hx : 0 ≤ x ⬝ᵥ ((A - a • H) *ᵥ x) := by simpa using ha.dotProduct_mulVec_nonneg x
  rw [sub_mulVec, smul_mulVec, dotProduct_sub, dotProduct_smul, smul_eq_mul] at hx
  simpa only [quad, energyForm_apply] using sub_nonneg.mp hx

theorem spectral_upper {b : ℝ} (hb : (b • H - A).PosSemidef) (x : n → ℝ) :
    quad A x ≤ b * quad H x := by
  have hx : 0 ≤ x ⬝ᵥ ((b • H - A) *ᵥ x) := by simpa using hb.dotProduct_mulVec_nonneg x
  rw [sub_mulVec, smul_mulVec, dotProduct_sub, dotProduct_smul, smul_eq_mul] at hx
  simpa only [quad, energyForm_apply] using sub_nonneg.mp hx

/-- Undo the column normalization. -/
theorem rescale (hH : H.PosDef) {e : n → ℝ} (he : e ≠ 0) (x : n → ℝ) :
    quad H (e - energyNorm (energyForm H) e • x) =
      quad H e * quad H (normalized H e - x) := by
  let t := energyNorm (energyForm H) e
  have ht : 0 < t := Real.sqrt_pos.mpr ((energyForm_isSPD hH).2 e he)
  have hu : e - t • x = t • (normalized H e - x) := by
    rw [smul_sub, normalized, ite_eq_right he, smul_inv_smul₀ ht.ne']
  have hscale (v : n → ℝ) : quad H (t • v) = quad H e * quad H v := by
    unfold quad
    simp only [map_smul, LinearMap.smul_apply, smul_eq_mul]
    rw [
      ← mul_assoc, ← pow_two, show t ^ 2 = _ from energyNorm_sq _ (energyForm_isSPD hH) e]
  rw [hu, hscale]

/-- A sample-specific comparison for any approximation of the normalized column. -/
theorem sample_sq (hH : H.PosDef) (hA : A.PosDef) (hW : Function.Injective W.mulVec)
    {a b : ℝ} (ha : 0 < a) (hb : 0 < b) (hl : (A - a • H).PosSemidef)
    (hu : (b • H - A).PosSemidef) {e : n → ℝ} (he : e ≠ 0) (c : p → ℝ) :
    romError A W e ^ 2 ≤ b / a * quad H (normalized H e - W *ᵥ c) := by
  have hp : 0 < quad A e := (energyForm_isSPD hA).2 e he
  rw [romError, ite_eq_right he, relativeError_sq _ (energyForm_isSPD hA)]
  apply (div_le_iff₀ hp).mpr
  have ht := best hA hW e (energyNorm (energyForm H) e • c)
  rw [mulVec_smul] at ht
  apply ht.trans
  apply (spectral_upper hu _).trans
  rw [rescale hH he]
  let D := quad H (normalized H e - W *ᵥ c)
  calc
    b * (quad H e * D) = b / a * D * (a * quad H e) := by field_simp
    _ ≤ _ := mul_le_mul_of_nonneg_left (spectral_lower hl e)
      (mul_nonneg (div_nonneg hb.le ha.le) (quad_nn hH _))

/-- κ indexes only the discarded modes. -/
@[expose] def tailVec (u : κ → n → ℝ) (σ : κ → ℝ) (v : κ → ι → ℝ) (i : ι) :=
  ∑ q, (σ q * v q i) • u q

theorem parseval (u : κ → n → ℝ)
    (ho : ∀ q r, energyForm H (u q) (u r) = if q = r then 1 else 0)
    (d : κ → ℝ) :
    quad H (∑ q, d q • u q) = ∑ q, (d q) ^ 2 := by
  unfold quad
  rw [map_sum]
  apply Finset.sum_congr rfl
  intro q _
  simp [map_smul, map_sum, LinearMap.sum_apply, LinearMap.smul_apply, ho, pow_two]

theorem tail_identity (u : κ → n → ℝ) (σ : κ → ℝ) (v : κ → ι → ℝ)
    (ho : ∀ q r, energyForm H (u q) (u r) = if q = r then 1 else 0)
    (hv : ∀ q, ∑ i, (v q i)^2 = 1) :
    ∑ i, quad H (tailVec u σ v i) = ∑ q, (σ q)^2 := by
  simp only [tailVec, parseval u ho, mul_pow]
  rw [Finset.sum_comm]
  simp only [← Finset.mul_sum, hv, mul_one]

/-- The retained contribution W cᵢ and discarded weighted singular triplets.
No estimate on the tail is assumed. Columns are not scaled by 1/√N. -/
structure TailData (H : Matrix n n ℝ) (W : Matrix n p ℝ)
    (e : ι → n → ℝ) (σ : κ → ℝ) where
  /-- Coordinates of each retained contribution in the basis W. -/
  c : ι → p → ℝ
  /-- Discarded H-orthonormal left singular vectors. -/
  u : κ → n → ℝ
  /-- Right singular vectors indexed by discarded mode and training sample. -/
  v : κ → ι → ℝ
  left_orth : ∀ q r, energyForm H (u q) (u r) = if q = r then 1 else 0
  right_unit : ∀ q, ∑ i, (v q i)^2 = 1
  split_col : ∀ i, normalized H (e i) - W *ᵥ c i = tailVec u σ v i

variable {e : ι → n → ℝ} {σ : κ → ℝ}

omit [DecidableEq p] in
/-- Exact sum of squared H-errors of the truncated columns. -/
theorem tail_sum (D : TailData H W e σ) :
    ∑ i, quad H (normalized H (e i) - W *ᵥ D.c i) = ∑ q, (σ q)^2 := by
  simp only [D.split_col]
  exact tail_identity D.u σ D.v D.left_orth D.right_unit

/-- Sample-specific refinement retaining the right singular vector entries. -/
theorem local_bound (D : TailData H W e σ) (hH : H.PosDef) (hA : A.PosDef)
    (hW : Function.Injective W.mulVec) {a b : ℝ} (ha : 0 < a) (hb : 0 < b)
    (hl : (A - a • H).PosSemidef) (hu : (b • H - A).PosSemidef)
    (i : ι) (he : e i ≠ 0) :
    romError A W (e i) ^ 2 ≤ b / a * ∑ q, (σ q * D.v q i)^2 := by
  have h := sample_sq hH hA hW ha hb hl hu he (D.c i)
  rwa [D.split_col, tailVec, parseval D.u D.left_orth] at h

variable [Nonempty ι]

/-- Worst ratio of upper to lower spectral equivalence constants. -/
def gamma (a b : ι → ℝ) := Finset.univ.sup' Finset.univ_nonempty (fun i => b i / a i)

/-- Root mean square of the discarded energy per training sample. -/
def delta (ι : Type*) [Fintype ι] (σ : κ → ℝ) :=
  Real.sqrt ((∑ q, (σ q)^2) / (Fintype.card ι : ℝ))

theorem gamma_ge (a b : ι → ℝ) (i : ι) : b i / a i ≤ gamma a b :=
  Finset.le_sup' (f := fun j => b j / a j) (Finset.mem_univ i)

omit [DecidableEq κ] in
theorem delta_sq (ι : Type*) [Fintype ι] [Nonempty ι] (σ : κ → ℝ) :
    (Fintype.card ι : ℝ) * delta ι σ ^ 2 = ∑ q, (σ q)^2 := by
  have hN : 0 < (Fintype.card ι : ℝ) := by exact_mod_cast Fintype.card_pos
  unfold delta
  rw [Real.sq_sqrt (div_nonneg (Finset.sum_nonneg fun _ _ => sq_nonneg _) hN.le),
    mul_div_cancel₀ _ hN.ne']

/-- Remark 4.5. Evaluated for any nonzero active sample, using the exact max. -/
theorem pod_tail_bound (D : TailData H W e σ) (hH : H.PosDef)
    (hW : Function.Injective W.mulVec) (M : ι → Matrix n n ℝ)
    (hA : ∀ i, (M i).PosDef) (a b : ι → ℝ)
    (ha : ∀ i, 0 < a i) (hb : ∀ i, 0 < b i)
    (hl : ∀ i, (M i - a i • H).PosSemidef) (hu : ∀ i, (b i • H - M i).PosSemidef)
    (i : ι) (he : e i ≠ 0) :
    romError (M i) W (e i) ≤ Real.sqrt ((Fintype.card ι : ℝ) * gamma a b) * delta ι σ := by
  have hr := gamma_ge a b i
  have hg := (div_pos (hb i) (ha i)).trans_le hr
  have ht : quad H (normalized H (e i) - W *ᵥ D.c i) ≤ ∑ q, (σ q)^2 := by
    rw [← tail_sum D]
    exact Finset.single_le_sum (f := fun j => quad H (normalized H (e j) - W *ᵥ D.c j))
      (fun j _ => quad_nn hH _) (Finset.mem_univ i)
  have hm := sample_sq hH (hA i) hW (ha i) (hb i) (hl i) (hu i) he (D.c i)
  have hs := hm.trans (mul_le_mul hr ht (quad_nn hH _) hg.le)
  have hpos : 0 ≤ Real.sqrt ((Fintype.card ι : ℝ) * gamma a b) * delta ι σ :=
    mul_nonneg (Real.sqrt_nonneg _) (Real.sqrt_nonneg _)
  apply (sq_le_sq₀ (show 0 ≤ romError (M i) W (e i) by
    rw [romError, ite_eq_right he]
    exact div_nonneg (Real.sqrt_nonneg _) (Real.sqrt_nonneg _)) hpos).mp
  rw [mul_pow, Real.sq_sqrt (by positivity), mul_comm _ (gamma a b), mul_assoc, delta_sq]
  exact hs

/-- The sufficient accuracy test holds simultaneously for all nonzero samples. -/
theorem accuracy_test (D : TailData H W e σ) (hH : H.PosDef)
    (hW : Function.Injective W.mulVec) (M : ι → Matrix n n ℝ)
    (hA : ∀ i, (M i).PosDef) (a b : ι → ℝ)
    (ha : ∀ i, 0 < a i) (hb : ∀ i, 0 < b i)
    (hl : ∀ i, (M i - a i • H).PosSemidef) (hu : ∀ i, (b i • H - M i).PosSemidef)
    (τ : ℝ) (htest : delta ι σ ≤ τ / Real.sqrt ((Fintype.card ι : ℝ) * gamma a b)) :
    ∀ i, e i ≠ 0 → romError (M i) W (e i) ≤ τ := by
  intro i he
  have hg := (div_pos (hb i) (ha i)).trans_le (gamma_ge a b i)
  have hN : 0 < (Fintype.card ι : ℝ) := by exact_mod_cast Fintype.card_pos
  have hp := Real.sqrt_pos.mpr (mul_pos hN hg)
  apply (pod_tail_bound D hH hW M hA a b ha hb hl hu i he).trans
  rw [mul_comm]
  exact (le_div_iff₀ hp).mp htest

end «MSRB-krylov».FCG.POD
end
