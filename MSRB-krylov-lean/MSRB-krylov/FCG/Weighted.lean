module
public import «MSRB-krylov».FCG.POD
public import PaperLib.NumericalAnalysis.ModelReduction.WeightedPod
public import TauCeti.Analysis.Matrix.Sqrt

/-! Split an orthonormal factorization at any retained rank. The split uses
the original right singular vectors, including when the tail is empty. -/
public section
noncomputable section
open Matrix
namespace «MSRB-krylov».FCG.POD
variable {d N l s : ℕ} {H : Matrix (Fin d) (Fin d) ℝ}

/-- Keep the first l columns of a weighted mode matrix. -/
def headModes (U : Matrix (Fin d) (Fin (l+s)) ℝ) : Matrix (Fin d) (Fin l) ℝ :=
  U.submatrix id (Fin.castAdd s)

theorem column_energy (U : Matrix (Fin d) (Fin (l+s)) ℝ)
    (hu : Uᵀ * H * U = 1) (i j : Fin (l+s)) :
    energyForm H (fun k => U k i) (fun k => U k j) = if i = j then 1 else 0 := by
  rw [energyForm_apply]
  have h := congrArg (fun M : Matrix (Fin (l+s)) (Fin (l+s)) ℝ => M i j) hu
  rw [Matrix.mul_assoc] at h
  simpa only [Matrix.mul_apply, transpose_apply, Matrix.one_apply, mulVec, dotProduct] using h

theorem head_gram (U : Matrix (Fin d) (Fin (l+s)) ℝ) (hu : Uᵀ * H * U = 1) :
    (headModes U)ᵀ * H * headModes U = 1 := by
  ext i j
  have he := column_energy U hu (Fin.castAdd s i) (Fin.castAdd s j)
  rw [Matrix.mul_assoc]
  simpa [headModes, energyForm_apply, Matrix.mul_apply, Matrix.one_apply, dotProduct,
    mulVec] using he

/-- Extract retained coefficients and discarded modes from a snapshot factorization. -/
def fromFactors (e : Fin N → Fin d → ℝ) (U : Matrix (Fin d) (Fin (l+s)) ℝ)
    (V : Matrix (Fin N) (Fin (l+s)) ℝ) (σ : Fin (l+s) → ℝ)
    (hu : Uᵀ * H * U = 1) (hv : ∀ j, ∑ i, (V i j)^2 = 1)
    (hx : ∀ i a, normalized H (e i) a = ∑ j, U a j * σ j * V i j) :
    TailData H (headModes U) e (σ ∘ Fin.natAdd l : Fin s → ℝ) where
  c i j := σ (Fin.castAdd s j) * V i (Fin.castAdd s j)
  u j a := U a (Fin.natAdd l j)
  v j i := V i (Fin.natAdd l j)
  left_orth j k := by simpa using column_energy U hu (Fin.natAdd l j) (Fin.natAdd l k)
  right_unit j := hv _
  split_col i := by
    ext a
    rw [Pi.sub_apply, hx, Fin.sum_univ_add]
    simp only [headModes, submatrix_apply, id_eq, mulVec, dotProduct, tailVec, Finset.sum_apply,
      Pi.smul_apply, smul_eq_mul, Function.comp_apply, mul_assoc, add_sub_cancel_left]
    apply Finset.sum_congr rfl
    intro j _
    ring

open scoped MatrixOrder

/-- Normalization is exactly the one used in Remark 4.5. -/
def snapshot (H : Matrix (Fin d) (Fin d) ℝ) (e : Fin N → Fin d → ℝ) :
    Matrix (Fin d) (Fin N) ℝ :=
  Matrix.of fun a i => normalized H (e i) a

/-- Turn PaperLib's weighted thin SVD into the data of the original bound.
The first l columns are retained. The other s columns give the tail. -/
theorem weighted_data (hH : H.PosDef) (e : Fin N → Fin d → ℝ)
    (D : Matrix.CompactSVD d N (l+s))
    (hD : D.IsCompactSVD (CFC.sqrt H * snapshot H e)) :
    let W := headModes (hH.invSqrt * D.U)
    Function.Injective W.mulVec ∧ Nonempty (TailData H W e (D.s ∘ Fin.natAdd l : Fin s → ℝ)) := by
  have hU := (Matrix.weightedSnapshotPod_of_compactSVD hH hD).1
  have hg := (Matrix.isQOrthonormal_def _ _).mp hU
  have hw := (Matrix.isQOrthonormal_def _ _).mpr (head_gram _ hg)
  refine ⟨hw.mulVec_injective, ⟨fromFactors e _ D.V D.s hg ?_ ?_⟩⟩
  · intro j
    simpa [dotProduct, pow_two] using hD.dotProduct_col_V j j
  · intro i a
    have hx : snapshot H e = (hH.invSqrt * D.U) * diagonal D.s * D.Vᵀ := by
      calc
        _ = hH.invSqrt * (CFC.sqrt H * snapshot H e) := by
          rw [← Matrix.mul_assoc, hH.invSqrt_mul_sqrt, Matrix.one_mul]
        _ = _ := by rw [((Matrix.CompactSVD.isCompactSVD_def _ _).mp hD).2.2.2,
          Matrix.CompactSVD.eval_def]; simp only [Matrix.mul_assoc]
    have hx' := congrArg (fun X : Matrix (Fin d) (Fin N) ℝ => X a i) hx
    change normalized H (e i) a = _ at hx'
    rw [Matrix.mul_apply] at hx'
    simpa only [mul_diagonal, transpose_apply] using hx'

/-- A canonical ordered SVD supplies the factorization input for every split.
The proof works for zero singular values and for an empty discarded block. -/
theorem canonical_data (hH : H.PosDef) (e : Fin N → Fin d → ℝ) (hr : min d N = l+s) :
    let D := (Matrix.canonicalThinSVD (CFC.sqrt H * snapshot H e)).castRank hr
    let W := headModes (hH.invSqrt * D.U)
    Function.Injective W.mulVec ∧ Nonempty (TailData H W e (D.s ∘ Fin.natAdd l : Fin s → ℝ)) :=
  weighted_data hH e _ (((Matrix.CompactSVD.isOrderedThinSVD_def _ _).mp
    (Matrix.isOrderedThinSVD_canonicalThinSVD _)).1.castRank hr)

/-- The sample bound for an ordered thin SVD without an externally supplied
TailData witness or a separate basis-rank hypothesis. -/
theorem canonical_pod_bound [Nonempty (Fin N)] (hH : H.PosDef) (e : Fin N → Fin d → ℝ)
    (hr : min d N = l+s) (M : Fin N → Matrix (Fin d) (Fin d) ℝ)
    (hA : ∀ i, (M i).PosDef) (a b : Fin N → ℝ)
    (ha : ∀ i, 0 < a i) (hb : ∀ i, 0 < b i)
    (hl : ∀ i, (M i - a i • H).PosSemidef) (hu : ∀ i, (b i • H - M i).PosSemidef)
    (i : Fin N) (he : e i ≠ 0) :
    let D := (Matrix.canonicalThinSVD (CFC.sqrt H * snapshot H e)).castRank hr
    let W := headModes (hH.invSqrt * D.U)
    romError (M i) W (e i) ≤ Real.sqrt ((N : ℝ) * gamma a b) *
      delta (Fin N) (D.s ∘ Fin.natAdd l : Fin s → ℝ) := by
  obtain ⟨hw, ⟨data⟩⟩ := canonical_data hH e hr
  simpa only [Fintype.card_fin] using pod_tail_bound data hH hw M hA a b ha hb hl hu i he

end «MSRB-krylov».FCG.POD
