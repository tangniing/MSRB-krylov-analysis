module

public import «MSRB-krylov».RTE.SweepFree
public import Mathlib.Algebra.Order.Star.Real

/-! Remark 3.7 — Sum local face balances, cancel shared fluxes and convert the volume estimate
to Euclidean coordinates. -/

public section

/-! Remark 3.7. A port pairs opposite faces in one coordinate direction.
For each direction, wrap each Cartesian line into a permutation and set
the incoming value at the first cell to zero. b is projected face area. -/
noncomputable section
open Matrix
namespace «MSRB-krylov».RTE.Cell
variable {I D : Type*} [Fintype I] [Fintype D]
variable (V σ x g : Vec I) (b u v : I → D → ℝ)

/-- Cell-volume energy bound comparing total interaction with source work. -/
@[expose] def Energy : Prop := (∑ i, V i * σ i * x i ^ 2) ≤ ∑ i, V i * x i * g i

/-- Nonnegative face weights with matched interior traces and zero inflow. -/
@[expose] def Links : Prop := (∀ i d, 0 ≤ b i d) ∧
  ∀ d, ∃ p : Equiv.Perm I, ∀ i, u i d = 0 ∨ (u i d = v (p i) d ∧ b i d = b (p i) d)

/-- Weighted outgoing minus incoming squared flux in cell i. -/
@[expose] def leakage (i : I) := ∑ d, b i d * (v i d ^ 2 - u i d ^ 2)

theorem telescope (hl : Links b u v) : 0 ≤ ∑ i, leakage b u v i := by
  unfold leakage
  rw [Finset.sum_comm]
  apply Finset.sum_nonneg
  intro d _
  obtain ⟨p,hp⟩ := hl.2 d
  simp_rw [mul_sub]
  rw [Finset.sum_sub_distrib, sub_nonneg, ← Equiv.sum_comp p (fun i => b i d * v i d ^ 2)]
  refine Finset.sum_le_sum fun i _ => ?_
  rcases hp i with h|⟨he,hb⟩
  · simp only [h, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, mul_zero]
    exact mul_nonneg (hl.1 _ _) (sq_nonneg _)
  · rw [he, hb]

theorem assemble (hl : Links b u v)
    (hc : ∀ i, leakage b u v i ≤ 2 * (V i * x i * g i - V i * σ i * x i ^ 2)) :
    Energy V σ x g := by
  have h := (telescope b u v hl).trans (Finset.sum_le_sum (fun i _ => hc i))
  rw [← Finset.mul_sum, Finset.sum_sub_distrib] at h
  unfold Energy
  linarith

theorem diamond_identity (a lo hi : ℝ) :
    2 * ((1-a)*lo + a*hi) * (hi-lo) =
    hi^2 - lo^2 + (2*a-1)*(hi-lo)^2 := by ring

theorem wdd (hl : Links b u v) (a : I → D → ℝ)
    (ha : ∀ i d, 1/2 ≤ a i d)
    (hclose : ∀ i d, x i = (1-a i d) * u i d + a i d * v i d)
    (hbal : ∀ i, ∑ d, b i d * (v i d - u i d) = V i * (g i - σ i * x i)) :
    Energy V σ x g := by
  apply assemble V σ x g b u v hl
  intro i
  calc
    leakage b u v i ≤ ∑ d, 2 * x i * (b i d * (v i d - u i d)) := by
      refine Finset.sum_le_sum fun d _ => ?_
      rw [mul_left_comm (2 * x i), hclose i d, diamond_identity]
      exact mul_le_mul_of_nonneg_left (le_add_of_nonneg_right
        (mul_nonneg (by linarith [ha i d]) (sq_nonneg _))) (hl.1 i d)
    _ = _ := by rw [← Finset.mul_sum, hbal]; ring

theorem dd (hl : Links b u v)
    (hclose : ∀ i d, x i = (u i d + v i d)/2)
    (hbal : ∀ i, ∑ d, b i d * (v i d - u i d) = V i * (g i - σ i * x i)) :
    Energy V σ x g :=
  wdd V σ x g b u v hl (fun _ _ => 1/2) (fun _ _ => le_rfl)
    (fun i d => by rw [hclose i d]; ring) hbal

variable [DecidableEq I]
/-- Quadratic form of sym(V L) ≥ V Σ for a given linear transport operator. -/
theorem matrix_energy (L : Mat I) (he : ∀ z, Energy V σ z (L *ᵥ z)) :
    Coercive (diagonal (fun i => V i * σ i)) (diagonal V * L) := by
  intro z
  rw [← mulVec_mulVec]
  simpa only [dotProduct, mulVec_diagonal, pow_two, mul_assoc, mul_left_comm, mul_comm]
    using (show (∑ i, V i * σ i * z i ^ 2) ≤ ∑ i, V i * z i * (L *ᵥ z) i from he z)

/-- Multiply each coordinate by the square root of its cell volume. -/
def scale (z : Vec I) : Vec I := fun i => Real.sqrt (V i) * z i

omit [DecidableEq I] [Fintype I] in
theorem scale_sub (y : Vec I) : scale V (x-y) = scale V x - scale V y := by
  ext i; simp [scale, mul_sub]

omit [DecidableEq I] in
theorem scale_dot (hv : ∀ i, 0 < V i) :
    scale V x ⬝ᵥ scale V g = ∑ i, V i * x i * g i := by
  apply Finset.sum_congr rfl
  intro i _
  simp only [scale]
  rw [mul_mul_mul_comm, ← pow_two, Real.sq_sqrt (hv i).le, mul_assoc]

theorem scaled_energy (hv : ∀ i, 0 < V i) (he : Energy V σ x g) :
    scale V x ⬝ᵥ (diagonal σ *ᵥ scale V x) ≤ scale V x ⬝ᵥ scale V g := by
  rw [scale_dot V x g hv]
  refine le_trans (le_of_eq ?_) he
  apply Finset.sum_congr rfl
  intro i _
  rw [mulVec_diagonal]
  simp only [scale]
  conv_rhs => rw [← Real.sq_sqrt (hv i).le]
  ring

variable {J : Type*} [Fintype J] (ω : J → ℝ) (ψ : J → Vec I)
omit [DecidableEq I] [Fintype I] in
theorem scale_average :
    scale V (average ω ψ) = average ω (fun j => scale V (ψ j)) := by
  ext i
  simp [scale, average, Finset.sum_apply, Finset.mul_sum, mul_left_comm]

theorem enclosure (hv : ∀ i, 0 < V i) (hs : ∀ i, 0 < σ i)
    (he : Energy V σ x g) :
    let h := center (diagonal σ) (scale V g)
    weighted (diagonal σ) (scale V x - h) ≤ weighted (diagonal σ) h := by
  intro h
  apply Real.sqrt_le_sqrt
  have ht := PosDef.diagonal hs
  have hc : diagonal σ *ᵥ h = (1/2 : ℝ) • scale V g := center_eq ht _
  rw [quad_sub ht, hc, dotProduct_smul, smul_eq_mul]
  linarith [scaled_energy V σ x g hv he]

/-- Weighted version of (44) for responses to g. No inverse response
matrix is required. For the paper take g = Σₛ e. -/
theorem sweep_free (hv : ∀ i, 0 < V i) {s : ℝ} (hs : 0 < s)
    (hl : ∀ i, s ≤ σ i) (hw : ∀ j, 0 ≤ ω j) (hn : ∑ j, ω j = 1)
    (he : ∀ j, Energy V σ (ψ j) g) (e : Vec I) :
    l2 (scale V (e - average ω ψ)) ≤ Real.sqrt
      (radicand (diagonal σ) s (scale V e) (center (diagonal σ) (scale V g))) := by
  have hp := fun i => hs.trans_le (hl i)
  have ht := PosDef.diagonal hp
  have low (z : Vec I) : s * (z ⬝ᵥ z) ≤ z ⬝ᵥ (diagonal σ *ᵥ z) := by
    rw [dotProduct, Finset.mul_sum]
    apply Finset.sum_le_sum
    intro i _
    rw [mulVec_diagonal, mul_left_comm (z i)]
    exact mul_le_mul_of_nonneg_right (hl i) (mul_self_nonneg _)
  rw [scale_sub, scale_average]
  apply Real.le_sqrt_of_sq_le
  exact distance_sq ht hs low _ _ _ (average_bound ht hw hn _ _
    (fun j => enclosure V σ (ψ j) g hv hp (he j)))

omit [DecidableEq I] in
theorem streaming_nonneg (he : Energy V σ x g) :
    0 ≤ ∑ i, V i * x i * (g i - σ i * x i) := by
  have h (i : I) : V i * x i * (g i - σ i * x i) =
      V i * x i * g i - V i * σ i * x i ^ 2 := by ring
  simp_rw [h, Finset.sum_sub_distrib]
  exact sub_nonneg.mpr he

omit [DecidableEq I] in
theorem coercivity {s : ℝ} (hv : ∀ i, 0 < V i) (hl : ∀ i, s ≤ σ i)
    (he : Energy V σ x g) :
    s * (∑ i, V i * x i ^ 2) ≤ ∑ i, V i * x i * g i := by
  refine le_trans ?_ he
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i _
  rw [← mul_assoc, mul_comm s]
  exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (hl i) (hv i).le) (sq_nonneg _)

omit [DecidableEq I] in
theorem zero_streaming (h : ∀ i, g i = σ i * x i) : Energy V σ x g := by
  unfold Energy
  exact le_of_eq (Finset.sum_congr rfl fun i _ => by rw [h]; ring)

omit [DecidableEq I] in
theorem norm_conversion {a : ℝ} (ha : 0 < a) (hv : ∀ i, a ≤ V i) :
    l2 x ≤ l2 (scale V x) / Real.sqrt a := by
  apply (le_div_iff₀ (Real.sqrt_pos.mpr ha)).mpr
  apply le_of_sq_le_sq _ (show 0 ≤ l2 (scale V x) from norm_nonneg _)
  rw [mul_pow, Real.sq_sqrt ha.le, l2_sq, l2_sq, scale_dot V x x
    (fun i => ha.trans_le (hv i)), dotProduct, Finset.sum_mul]
  apply Finset.sum_le_sum
  intro i _
  rw [mul_comm _ a, ← mul_assoc]
  simpa only [mul_assoc] using mul_le_mul_of_nonneg_right (hv i) (mul_self_nonneg (x i))

theorem euclidean_sweep_free {a s : ℝ} (ha : 0 < a) (hv : ∀ i, a ≤ V i)
    (hs : 0 < s) (hl : ∀ i, s ≤ σ i) (hw : ∀ j, 0 ≤ ω j) (hn : ∑ j, ω j = 1)
    (he : ∀ j, Energy V σ (ψ j) g) (e : Vec I) :
    l2 (e - average ω ψ) ≤ Real.sqrt
      (radicand (diagonal σ) s (scale V e) (center (diagonal σ) (scale V g))) / Real.sqrt a :=
  (norm_conversion V _ ha hv).trans (div_le_div_of_nonneg_right
    (sweep_free V σ g ω ψ (fun i => ha.trans_le (hv i)) hs hl hw hn he e) (Real.sqrt_nonneg _))

end «MSRB-krylov».RTE.Cell
