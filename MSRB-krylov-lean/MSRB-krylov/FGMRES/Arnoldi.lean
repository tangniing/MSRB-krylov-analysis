module

public import «MSRB-krylov».FGMRES.Accuracy

/-! Algorithm 1, (17) — Generate the orthonormal family and matrix decomposition from successive
projections. -/

public section

/-! Algorithm 1, flexible Arnoldi by sequential modified Gram–Schmidt.
Indices start at zero. No linearity is required of the preconditioner. -/
noncomputable section
namespace «MSRB-krylov».FGMRES.Arnoldi
variable {I : Type*} [Fintype I]
variable (Q : ℕ → EuclideanSpace ℝ I) (v : EuclideanSpace ℝ I)

/-- Work vector after n sequential modified Gram–Schmidt subtractions. -/
@[expose] def rem (Q : ℕ → EuclideanSpace ℝ I) (v : EuclideanSpace ℝ I) : ℕ → EuclideanSpace ℝ I
  | 0 => v
  | i+1 => let w := rem Q v i
           w - inner ℝ (Q i) w • Q i

/-- Projection coefficient computed before subtraction i. -/
@[expose] def coeff (i : ℕ) := inner ℝ (Q i) (rem Q v i)

/-- Hessenberg entry in column j, including the norm on the subdiagonal. -/
@[expose] def entry (i j : ℕ) : ℝ :=
  if i ≤ j then coeff Q v i else if i = j+1 then ‖rem Q v (j+1)‖ else 0

theorem expansion (n : ℕ) (a : I) :
    v a = (∑ i ∈ Finset.range n, Q i a * coeff Q v i) + rem Q v n a := by
  induction n with
  | zero => simp [rem]
  | succ n ih =>
    rw [Finset.sum_range_succ, rem]
    change v a = _ + (rem Q v n a - coeff Q v n * Q n a)
    rw [mul_comm (coeff Q v n), add_assoc, add_sub_cancel]; exact ih

theorem orthogonal (n : ℕ) (hu : ∀ i < n, ‖Q i‖ = 1)
    (ho : ∀ j < n, ∀ i < j, inner ℝ (Q i) (Q j) = 0) :
    ∀ i < n, inner ℝ (Q i) (rem Q v n) = 0 := by
  induction n with
  | zero => simp
  | succ n ih =>
    intro i hi
    rw [rem]
    simp only [inner_sub_right, real_inner_smul_right]
    rcases Nat.eq_or_lt_of_le (Nat.le_of_lt_succ hi) with rfl|hlt
    · simp [hu i (by omega)]
    · rw [ho n (by omega) i hlt, ih (fun j h => hu j (by omega))
        (fun j h => ho j (by omega)) i hlt, mul_zero, sub_zero]

variable {Q v} {k : ℕ} [DecidableEq I] {A : Matrix I I ℝ} {r : EuclideanSpace ℝ I}
  {P : ℕ → EuclideanSpace ℝ I → EuclideanSpace ℝ I}
/-- Apply the iteration-dependent preconditioner and then the system matrix. -/
@[expose] def image (A : Matrix I I ℝ) (P : ℕ → EuclideanSpace ℝ I → EuclideanSpace ℝ I)
    (Q : ℕ → EuclideanSpace ℝ I) (j : ℕ) :=
  A.toEuclideanLin (P j (Q j))

/-- Arnoldi prefix with a nonzero initial residual and k valid normalizations. -/
structure Run (A : Matrix I I ℝ) (P : ℕ → EuclideanSpace ℝ I → EuclideanSpace ℝ I)
    (r : EuclideanSpace ℝ I) (Q : ℕ → EuclideanSpace ℝ I) (k : ℕ) : Prop where
  active : r ≠ 0
  start : Q 0 = ‖r‖⁻¹ • r
  regular : ∀ j < k, rem Q (image A P Q j) (j+1) ≠ 0
  next : ∀ j < k, Q (j+1) = ‖rem Q (image A P Q j) (j+1)‖⁻¹ • rem Q (image A P Q j) (j+1)

variable (h : Run A P r Q k)
include h

theorem unit (i : ℕ) (hi : i ≤ k) : ‖Q i‖ = 1 := by
  cases i with
  | zero => rw [h.start]; simpa using norm_smul_inv_norm (𝕜 := ℝ) h.active
  | succ i =>
    rw [h.next i hi]
    simpa using norm_smul_inv_norm (𝕜 := ℝ) (h.regular i hi)

theorem pair (j : ℕ) (hj : j ≤ k) : ∀ i < j, inner ℝ (Q i) (Q j) = 0 := by
  induction j using Nat.strong_induction_on with
  | ind j ih =>
    cases j with
    | zero => simp
    | succ j =>
      intro i hi
      rw [h.next j hj, real_inner_smul_right, orthogonal Q _ (j+1)
        (fun l hl => unit h l (by omega)) (fun l hl => ih l hl (by omega)) i hi, mul_zero]

theorem orthonormal : Orthonormal ℝ (fun i : Fin (k+1) => Q i.val) := by
  refine ⟨fun i => unit h i.val (by omega), ?_⟩
  intro i j hij
  rcases lt_or_gt_of_ne hij with hl|hl
  · exact pair h j.val (by omega) i.val hl
  · rw [real_inner_comm]
    exact pair h i.val (by omega) j.val hl

theorem column (j : ℕ) (hj : j < k) (a : I) :
    image A P Q j a = ∑ i ∈ Finset.range (k+1), Q i a * entry Q (image A P Q j) i j := by
  let w := rem Q (image A P Q j) (j+1)
  have hw : ‖w‖ • Q (j+1) = w := by
    rw [h.next j hj]
    exact smul_inv_smul₀ (norm_ne_zero_iff.mpr (h.regular j hj)) w
  have he : Q (j+1) a * ‖w‖ = w a := by
    rw [mul_comm]; exact congrArg (fun u : EuclideanSpace ℝ I => u a) hw
  rw [← Finset.sum_subset (Finset.range_mono (show j+2 ≤ k+1 by omega))
    (fun i _ hn => by simp only [Finset.mem_range] at hn; simp [entry, show ¬ i ≤ j by omega,
      show i ≠ j+1 by omega]), Finset.sum_range_succ]
  refine (expansion Q _ (j+1) a).trans (congrArg₂ (· + ·) ?_ ?_)
  · exact Finset.sum_congr rfl fun i hi => by
      simp only [Finset.mem_range] at hi
      simp [entry, show i ≤ j by omega]
  · simpa [entry, w] using he.symm

/-- First k Arnoldi vectors as columns in the original coordinate system. -/
@[expose] def cols (Q : ℕ → EuclideanSpace ℝ I) (k : ℕ) : Matrix I (Fin k) ℝ :=
  Matrix.of fun a j => Q j.val a

/-- Matrix of the first k preconditioned search vectors. -/
@[expose] def trial (P : ℕ → EuclideanSpace ℝ I → EuclideanSpace ℝ I)
    (Q : ℕ → EuclideanSpace ℝ I) (k : ℕ) := cols (fun j => P j (Q j)) k

/-- First n rows and k columns of the flexible Hessenberg matrix. -/
@[expose] def H (A : Matrix I I ℝ) (P : ℕ → EuclideanSpace ℝ I → EuclideanSpace ℝ I)
    (Q : ℕ → EuclideanSpace ℝ I) (k : ℕ) (n : ℕ) : Matrix (Fin n) (Fin k) ℝ :=
  Matrix.of fun i j => entry Q (image A P Q j.val) i.val j.val

/-- Row k of the rectangular Hessenberg matrix with k columns. -/
@[expose] def last (A : Matrix I I ℝ) (P : ℕ → EuclideanSpace ℝ I → EuclideanSpace ℝ I)
    (Q : ℕ → EuclideanSpace ℝ I) (k : ℕ) : Coeff k :=
  fun j => entry Q (image A P Q j.val) k j.val

theorem subdiag (j : Fin k) :
    0 < H A P Q k (k+1) j.succ j := by
  simp [H, entry, norm_pos_iff, h.regular j.val j.isLt]

theorem decomposition : A * trial P Q k = cols Q (k+1) * H A P Q k (k+1) := by
  ext a j
  rw [Matrix.mul_apply, Matrix.mul_apply]
  exact (column h j.val j.isLt a).trans
    (Fin.sum_univ_eq_sum_range (fun i => Q i a * entry Q (image A P Q j.val) i j.val) (k+1)).symm

theorem split : A * trial P Q k =
    cols Q k * H A P Q k k + Matrix.vecMulVec (WithLp.ofLp (Q k)) (last A P Q k) := by
  rw [decomposition h]
  ext a j
  rw [Matrix.mul_apply, Fin.sum_univ_castSucc]
  rfl

theorem initial :
    r = basisMap (cols Q k) (rhs k ‖r‖) + (if k = 0 then ‖r‖ else 0) • Q k := by
  have hr : ‖r‖ • Q 0 = r := by rw [h.start, smul_inv_smul₀ (norm_ne_zero_iff.mpr h.active)]
  ext a
  change r a = (∑ i : Fin k, Q i.val a * rhs k ‖r‖ i) + (if k = 0 then ‖r‖ else 0) * Q k a
  have he : ‖r‖ * Q 0 a = r a := congrArg (fun u : EuclideanSpace ℝ I => u a) hr
  cases k with
  | zero => simp [he]
  | succ n => simp [rhs, mul_comm, ← show Q 0 a * ‖r‖ = r a by rwa [mul_comm]]

theorem bound (hH : 0 < k → IsUnit (H A P Q k k).det) :
    ‖fgResidual A.toEuclideanLin (basisMap (trial P Q k)) (P k (Q k)) r‖ ≤
    ‖ffomResidual A.toEuclideanLin (basisMap (trial P Q k)) r (H A P Q k k) ‖r‖‖ *
    ‖image A P Q k - Q k‖ :=
  one_step_bound_matrix _ _ A _ _ _ _ _ _ (unit h k le_rfl) hH (initial h) (split h)

theorem criterion (τ : ℝ) (hH : 0 < k → IsUnit (H A P Q k k).det)
    (ha : prevResidual A.toEuclideanLin (basisMap (trial P Q k)) r ≠ 0)
    (ht : ‖image A P Q k - Q k‖ ≤ τ *
      (‖prevResidual A.toEuclideanLin (basisMap (trial P Q k)) r‖ /
       ‖ffomResidual A.toEuclideanLin (basisMap (trial P Q k)) r (H A P Q k k) ‖r‖‖)) :
    ‖fgResidual A.toEuclideanLin (basisMap (trial P Q k)) (P k (Q k)) r‖ /
      ‖prevResidual A.toEuclideanLin (basisMap (trial P Q k)) r‖ ≤ τ :=
  accuracy_criterion_matrix _ _ τ A _ _ _ _ _ _ (unit h k le_rfl) hH (initial h) (split h) ha ht

omit h
omit [DecidableEq I] in
theorem rem_congr {U : ℕ → EuclideanSpace ℝ I} (n : ℕ) (he : ∀ i < n, Q i = U i) :
    rem Q v n = rem U v n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    simp only [rem]
    simp only [he n (by omega), ih (fun i hi => he i (by omega))]

/-- Remainder before the normalization that would produce vector j + 1. -/
@[expose] def work (A : Matrix I I ℝ) (P : ℕ → EuclideanSpace ℝ I → EuclideanSpace ℝ I)
    (Q : ℕ → EuclideanSpace ℝ I) (j : ℕ) := rem Q (image A P Q j) (j+1)

/-- Extend the table one column at a time. Entries above index k are unused. -/
@[expose] def generate (A : Matrix I I ℝ) (P : ℕ → EuclideanSpace ℝ I → EuclideanSpace ℝ I)
    (r : EuclideanSpace ℝ I) : ℕ → ℕ → EuclideanSpace ℝ I
  | 0 => fun _ => ‖r‖⁻¹ • r
  | k+1 => let U := generate A P r k
           let w := work A P U k
           fun i => if i = k+1 then ‖w‖⁻¹ • w else U i

theorem stable (i : ℕ) (hi : i ≤ k) :
    generate A P r (k+1) i = generate A P r k i := by
  simp [generate, show i ≠ k+1 by omega]

theorem work_stable (j : ℕ) (hj : j ≤ k) :
    work A P (generate A P r (k+1)) j = work A P (generate A P r k) j := by
  unfold work image
  rw [stable j hj]
  exact rem_congr _ fun i hi => stable i (by omega)

theorem generated (hr : r ≠ 0)
    (hn : ∀ j < k, work A P (generate A P r j) j ≠ 0) :
    Run A P r (generate A P r k) k := by
  induction k with
  | zero => exact ⟨hr, rfl, by simp, by simp⟩
  | succ k ih =>
    have hu := ih (fun j hj => hn j (by omega))
    refine ⟨hr, (stable 0 (Nat.zero_le k)).trans hu.start, ?_, ?_⟩
    · intro j hj
      change work A P (generate A P r (k+1)) j ≠ 0
      rw [work_stable j (Nat.le_of_lt_succ hj)]
      rcases Nat.eq_or_lt_of_le (Nat.le_of_lt_succ hj) with rfl|hl
      · exact hn j hj
      · exact hu.regular j hl
    · intro j hj
      change _ = ‖work A P (generate A P r (k+1)) j‖⁻¹ • work A P (generate A P r (k+1)) j
      rw [work_stable j (Nat.le_of_lt_succ hj)]
      rcases Nat.eq_or_lt_of_le (Nat.le_of_lt_succ hj) with rfl|hl
      · simp only [generate, ite_true]
      · rw [stable (j+1) hl]
        exact hu.next j hl

theorem generated_decomposition (hr : r ≠ 0)
    (hn : ∀ j < k, work A P (generate A P r j) j ≠ 0) :
    let U := generate A P r k
    Orthonormal ℝ (fun i : Fin (k+1) => U i.val) ∧
    A * trial P U k = cols U (k+1) * H A P U k (k+1) :=
  ⟨orthonormal (generated hr hn), decomposition (generated hr hn)⟩

end «MSRB-krylov».FGMRES.Arnoldi
