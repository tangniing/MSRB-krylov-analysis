module

public import «MSRB-krylov».FGMRES.Arnoldi
import Mathlib.Tactic.Ring

import PaperLib.NumericalAnalysis.LinearAlgebra.Sparsity.Frobenius

/-! Algorithm 1, (18)–(23) — Use the unnormalized remainder to prove the norm identities and
handle current-step breakdown. -/

public section

/-! Algorithm 1, lines 13–20. Here m = k+1. Only the first k
normalizations after initialization are needed. The last work vector can vanish. -/
noncomputable section
open Matrix
namespace «MSRB-krylov».FGMRES.Arnoldi
variable {I : Type*} [Fintype I] {k : ℕ} {Q : ℕ → EuclideanSpace ℝ I}

omit [Fintype I] in
theorem synth (y : Coeff k) :
    basisMap (cols Q k) y = ∑ i : Fin k, y i • Q i.val := by
  ext a
  let p := PiLp.projₗ (𝕜 := ℝ) 2 (fun _ : I => ℝ) a
  change (∑ i : Fin k, Q i.val a * y i) = p (∑ i : Fin k, y i • Q i.val)
  rw [map_sum]
  exact Finset.sum_congr rfl fun i _ => mul_comm _ _

variable {P : ℕ → EuclideanSpace ℝ I → EuclideanSpace ℝ I}
omit [Fintype I] in
theorem append_trial (y : Coeff (k+1)) :
    basisMap (trial P Q (k+1)) y =
    basisMap (trial P Q k) (fun i => y i.castSucc) + y (Fin.last k) • P k (Q k) := by
  unfold trial
  rw [synth, synth, Fin.sum_univ_castSucc]
  rfl

variable [DecidableEq I] {A : Matrix I I ℝ} {r : EuclideanSpace ℝ I}
local notation "Z" => trial P Q (k+1)
local notation "B" => H A P Q (k+1) (k+1)
local notation "T" => H A P Q (k+1) (k+2)
local notation "w" => work A P Q k

/-- Physical residual of a trial vector after appending the current column. -/
@[expose] def full (A : Matrix I I ℝ) (P : ℕ → EuclideanSpace ℝ I → EuclideanSpace ℝ I)
    (Q : ℕ → EuclideanSpace ℝ I) (r : EuclideanSpace ℝ I) (y : Coeff (k+1)) :=
  r - A.toEuclideanLin (basisMap (trial P Q (k+1)) y)

/-- Residual in the rectangular Hessenberg least-squares problem. -/
@[expose] def small (A : Matrix I I ℝ) (P : ℕ → EuclideanSpace ℝ I → EuclideanSpace ℝ I)
    (Q : ℕ → EuclideanSpace ℝ I) (r : EuclideanSpace ℝ I) (y : Coeff (k+1)) :
    EuclideanSpace ℝ (Fin (k+2)) :=
  WithLp.toLp 2 (rhs (k+2) ‖r‖ - (H A P Q (k+1) (k+2)).mulVec y)

theorem bottom (y : Coeff (k+1)) :
    small A P Q r y (Fin.last (k+1)) = -(‖w‖ * y (Fin.last k)) := by
  change (if k+1 = 0 then ‖r‖ else 0) - (∑ j, T (Fin.last (k+1)) j * y j) = _
  rw [Fin.sum_univ_castSucc]
  simp [H, entry, work, show ∀ i : Fin k, ¬ k+1 ≤ i.val by omega,
    show ∀ i : Fin k, k ≠ i.val by omega]

variable (h : Run A P r Q k)
include h

theorem unnormalized (a : I) (j : Fin (k+1)) :
    (A * Z) a j = (cols Q (k+1) * B) a j +
      (if j = Fin.last k then w a else 0) := by
  conv_rhs => lhs; rw [Matrix.mul_apply]
  change image A P Q j.val a = (∑ i : Fin (k+1), Q i.val a *
    entry Q (image A P Q j.val) i.val j.val) + _
  rw [Fin.sum_univ_eq_sum_range (fun i => Q i a * entry Q (image A P Q j.val) i j.val)]
  split
  · subst j
    refine (expansion Q _ (k+1) a).trans (congrArg₂ (· + ·) ?_ rfl)
    exact Finset.sum_congr rfl fun i hi => by
      simp only [Finset.mem_range] at hi
      simp [entry, show i ≤ k by omega]
  · rename_i hn
    rw [add_zero]
    exact column h j.val (by have : j.val ≠ k := fun e => hn (Fin.ext e); omega) a

theorem residual_split (y : Coeff (k+1)) :
    full A P Q r y = basisMap (cols Q (k+1)) (rhs (k+1) ‖r‖ - (B).mulVec y) -
      y (Fin.last k) • w := by
  have hi : basisMap (cols Q (k+1)) (rhs (k+1) ‖r‖) = r := by
    have hr : ‖r‖ • Q 0 = r := by rw [h.start, smul_inv_smul₀ (norm_ne_zero_iff.mpr h.active)]
    rw [synth, Fin.sum_univ_succ]
    simpa [rhs] using hr
  rw [map_sub, hi, full, ← sub_add_eq_sub_sub]
  congr 1
  ext a
  change (A *ᵥ (Z *ᵥ y)) a = (cols Q (k+1) *ᵥ (B *ᵥ y)) a + y (Fin.last k) * w a
  rw [mulVec_mulVec, mulVec_mulVec]
  simp only [mulVec, dotProduct, unnormalized h, add_mul, Finset.sum_add_distrib, ite_mul,
    zero_mul, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
  rw [mul_comm (y (Fin.last k))]

theorem perp (i : Fin (k+1)) : inner ℝ (Q i.val) w = 0 :=
  orthogonal Q _ (k+1) (fun j hj => unit h j (by omega))
    (fun j hj => pair h j (by omega)) i.val i.isLt

theorem galerkin_iff (y : Coeff (k+1)) :
    (∀ i : Fin (k+1), inner ℝ (Q i.val) (full A P Q r y) = 0) ↔
      B *ᵥ y = rhs (k+1) ‖r‖ := by
  rw [residual_split h, synth]
  have he (i : Fin (k+1)) := (orthonormal h).inner_right_sum
    (rhs (k+1) ‖r‖ - B *ᵥ y) (Finset.mem_univ i)
  simp only [inner_sub_right, real_inner_smul_right, perp h, mul_zero, sub_zero, he]
  simp only [Pi.sub_apply, sub_eq_zero]
  exact ⟨fun hh => (funext hh).symm, fun hh i => congrFun hh.symm i⟩

/-- The rectangular matrix of generated Arnoldi vectors has orthonormal columns. -/
theorem gram_arnoldi :
    (cols Q (k+1))ᴴ * cols Q (k+1) = 1 := by
  ext i j
  have hij : inner ℝ (Q j.val) (Q i.val) = if j = i then 1 else 0 :=
    (orthonormal_iff_ite.mp (orthonormal h)) j i
  simpa only [Matrix.mul_apply, conjTranspose_apply, cols, of_apply, star_trivial,
    PiLp.inner_apply, RCLike.inner_apply, conj_trivial, Matrix.one_apply, eq_comm] using hij

theorem norm_eq (y : Coeff (k+1)) : ‖full A P Q r y‖ = ‖small A P Q r y‖ := by
  let t := rhs (k+1) ‖r‖ - B *ᵥ y
  have ht (i : Fin (k+1)) : small A P Q r y i.castSucc = t i := rfl
  have ho : inner ℝ (basisMap (cols Q (k+1)) t) w = 0 := by
    rw [synth, sum_inner]
    simp only [real_inner_smul_left, perp h, mul_zero, Finset.sum_const_zero]
  have hs : ‖basisMap (cols Q (k+1)) t‖ ^ 2 = ∑ i, (t i)^2 := by
    -- PaperLib supplies the isometry. The final remainder may be zero.
    have hu : (cols Q (k+1)).IsUnitaryCols := Matrix.isUnitaryCols_iff.mpr (gram_arnoldi h)
    change ‖(cols Q (k+1)).toEuclideanLin (WithLp.toLp 2 t)‖ ^ 2 = _
    rw [hu.norm_toEuclideanLin, EuclideanSpace.norm_sq_eq]
    simp only [Real.norm_eq_abs, sq_abs]
  apply (sq_eq_sq₀ (norm_nonneg _) (norm_nonneg _)).mp
  rw [residual_split h, norm_sub_sq_real, hs, real_inner_smul_right, ho, norm_smul,
    EuclideanSpace.norm_sq_eq (small A P Q r y)]
  conv_rhs => rw [Fin.sum_univ_castSucc, bottom]
  simp only [ht, Real.norm_eq_abs, sq_abs, neg_sq, mul_pow]
  ring

theorem ffom_vector (y : Coeff (k+1)) (hy : B *ᵥ y = rhs (k+1) ‖r‖) :
    full A P Q r y = (-y (Fin.last k)) • w := by
  rw [residual_split h, hy, sub_self, map_zero, zero_sub, neg_smul]

theorem ffom_scalar (y : Coeff (k+1)) (hy : B *ᵥ y = rhs (k+1) ‖r‖) :
    ‖full A P Q r y‖ = |‖w‖ * y (Fin.last k)| := by
  rw [ffom_vector h y hy, norm_smul, norm_neg, Real.norm_eq_abs, abs_mul,
    abs_of_nonneg (norm_nonneg _), mul_comm]

theorem ffom_formula (hB : IsUnit (B).det) :
    ‖ffomResidual A.toEuclideanLin (basisMap Z) r B ‖r‖‖ =
      |‖w‖ * ffomCoeff B ‖r‖ (Fin.last k)| :=
  ffom_scalar h _ (ffom_solve B ‖r‖ hB)

local notation "fg" => fgResidual A.toEuclideanLin (basisMap (trial P Q k)) (P k (Q k)) r

omit h in
theorem full_minimum : IsLeast (Set.range (fun y : Coeff (k+1) => ‖full A P Q r y‖)) ‖fg‖ := by
  constructor
  · obtain ⟨y,c,e⟩ := fgResidual_attained A.toEuclideanLin (basisMap (trial P Q k)) (P k (Q k)) r
    let z : Coeff (k+1) := Fin.snoc (α := fun _ => ℝ) y c
    refine ⟨z, ?_⟩
    change ‖full A P Q r z‖ = ‖fg‖
    rw [full, append_trial, e]
    simp [z]
  · rintro _ ⟨y,rfl⟩
    change ‖fg‖ ≤ ‖full A P Q r y‖
    rw [full, append_trial]
    exact fg_minimal _ _ _ _ _ _

/-- Equivalence of the two argmin sets, including rank-deficient problems. -/
theorem argmin_iff (y : Coeff (k+1)) :
    (∀ z : Coeff (k+1), ‖small A P Q r y‖ ≤ ‖small A P Q r z‖) ↔
    (∀ z : Coeff (k+1), ‖full A P Q r y‖ ≤ ‖full A P Q r z‖) := by
  simp only [norm_eq h]

theorem least_squares : IsLeast (Set.range (fun y : Coeff (k+1) => ‖small A P Q r y‖)) ‖fg‖ := by
  simp only [← norm_eq h]
  exact full_minimum

theorem computed_norm (y : Coeff (k+1))
    (hy : ∀ z : Coeff (k+1), ‖small A P Q r y‖ ≤ ‖small A P Q r z‖) :
    ‖fg‖ = ‖small A P Q r y‖ := by
  apply le_antisymm ((least_squares h).2 ⟨y,rfl⟩)
  obtain ⟨z,hz⟩ := (least_squares h).1
  exact (hy z).trans_eq hz

theorem returned_norm (f u₀ : EuclideanSpace ℝ I) (hr : r = f - A.toEuclideanLin u₀)
    (y : Coeff (k+1)) :
    ‖f - A.toEuclideanLin (u₀ + basisMap Z y)‖ = ‖small A P Q r y‖ := by
  rw [← norm_eq h, full, hr, map_add, sub_add_eq_sub_sub]

theorem happy_breakdown (hw : w = 0) (hB : IsUnit (B).det) : fg = 0 := by
  have he := ffom_vector h _ (ffom_solve B ‖r‖ hB)
  rw [hw, smul_zero] at he
  have hm : ‖fg‖ ≤ ‖full A P Q r (ffomCoeff B ‖r‖)‖ := full_minimum.2 ⟨_, rfl⟩
  rw [he, norm_zero] at hm
  exact norm_le_zero_iff.mp hm

theorem ffom_direction (hw : w ≠ 0) (y : Coeff (k+1)) (hy : B *ᵥ y = rhs (k+1) ‖r‖) :
    full A P Q r y = -(‖w‖ * y (Fin.last k)) • (‖w‖⁻¹ • w) := by
  rw [ffom_vector h y hy, mul_comm, ← neg_mul, mul_smul, smul_inv_smul₀ (norm_ne_zero_iff.mpr hw)]

/-- At breakdown the precise convergence criterion is consistency, not a determinant test. -/
theorem breakdown_iff (hw : w = 0) :
    fg = 0 ↔ ∃ y : Coeff (k+1), B *ᵥ y = rhs (k+1) ‖r‖ := by
  constructor
  · intro he
    obtain ⟨y,hy⟩ := (full_minimum (A := A) (P := P) (Q := Q) (k := k) (r := r)).1
    change ‖full A P Q r y‖ = ‖fg‖ at hy
    rw [he, norm_zero, norm_eq_zero] at hy
    exact ⟨y, (galerkin_iff h y).mp (fun i => by rw [hy, inner_zero_right])⟩
  · rintro ⟨y,hy⟩
    have hm : ‖fg‖ ≤ ‖full A P Q r y‖ := full_minimum.2 ⟨_, rfl⟩
    rw [ffom_vector h y hy, hw, smul_zero, norm_zero] at hm
    exact norm_le_zero_iff.mp hm

/-- Proposition 3.1 directly for the small residual reported on line 14. -/
theorem reported_bound (hH : 0 < k → IsUnit (H A P Q k k).det)
    (y : Coeff (k+1)) (hy : ∀ z : Coeff (k+1), ‖small A P Q r y‖ ≤ ‖small A P Q r z‖) :
    ‖small A P Q r y‖ ≤
      ‖ffomResidual A.toEuclideanLin (basisMap (trial P Q k)) r (H A P Q k k) ‖r‖‖ *
        ‖image A P Q k - Q k‖ := by
  rw [← computed_norm h y hy]
  exact bound h hH

omit h in
/-- Step k+2, with both residual norms evaluated solely via reduced data. -/
theorem scalar_bound (hp : Run A P r Q (k+1)) (hB : IsUnit (B).det)
    (y : Coeff (k+2)) (hy : ∀ z : Coeff (k+2), ‖small A P Q r y‖ ≤ ‖small A P Q r z‖) :
    ‖small A P Q r y‖ ≤ |‖w‖ * ffomCoeff B ‖r‖ (Fin.last k)| *
      ‖image A P Q (k+1) - Q (k+1)‖ := by
  have pre : Run A P r Q k := ⟨hp.active, hp.start,
    fun i hi => hp.regular i (by omega), fun i hi => hp.next i (by omega)⟩
  rw [← ffom_formula pre hB]
  exact reported_bound hp (fun _ => hB) y hy

end «MSRB-krylov».FGMRES.Arnoldi
