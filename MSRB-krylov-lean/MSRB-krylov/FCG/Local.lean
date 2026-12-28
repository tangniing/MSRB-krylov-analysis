module

public import «MSRB-krylov».FCG.Window
public import «MSRB-krylov».FCG.Galerkin

/-! Lemma 4.1 and (62) — Prove local optimality and contraction for a general preconditioner
under the relative error hypothesis. -/

public section

/-! # Lemma 4.1 and Theorem 4.2(1)
The local space includes the current direction. No Galerkin equation is required.
-/
noncomputable section
namespace «MSRB-krylov».FCG
variable {V : Type*} [AddCommGroup V] [Module ℝ V]

/-- Span of the retained directions together with the current search direction. -/
def localSpace (t m : ℕ) (d : ℕ → V) : Submodule ℝ V :=
  Submodule.span ℝ (d '' {k | k = m ∨ k ∈ retainedIndices t m})

theorem direction_mem (t m : ℕ) (d : ℕ → V) :
    d m ∈ localSpace t m d :=
  Submodule.subset_span ⟨m, Or.inl rfl, rfl⟩

theorem correction_mem (B : V →ₗ[ℝ] V →ₗ[ℝ] ℝ) (t m : ℕ) (d : ℕ → V)
    (x : V) (hd : d m = searchDir B t m x d) : x ∈ localSpace t m d := by
  have h := direction_mem t m d
  have hs : (∑ k ∈ retainedIndices t m, (B x (d k) / B (d k) (d k)) • d k) ∈
      localSpace t m d := by
    apply Submodule.sum_mem
    intro k hk
    exact Submodule.smul_mem _ _ (Submodule.subset_span ⟨k, Or.inr hk, rfl⟩)
  rw [show x = d m + ∑ k ∈ retainedIndices t m, (B x (d k) / B (d k) (d k)) • d k
    from (eq_sub_iff_add_eq.mp hd).symm]
  exact Submodule.add_mem _ h hs

variable (B : V →ₗ[ℝ] V →ₗ[ℝ] ℝ) (hb : IsSPD B)
variable (t m : ℕ) (e w d : ℕ → V)
variable (hd : ∀ k ≤ m, d k = searchDir B t k (w k) d)
variable (he : ∀ k < m, e (k + 1) = nextError B (e k) (d k))
variable (hne : ∀ k < m, d k ≠ 0)

include hb hd he hne in
theorem updated_orthogonal (hm : d m ≠ 0) :
    ∀ z ∈ localSpace t m d, B (nextError B (e m) (d m)) z = 0 := by
  obtain ⟨herr, hdir⟩ := current_orthogonal B hb t m e w d hd he hne
  suffices h : localSpace t m d ≤ LinearMap.ker (B (nextError B (e m) (d m))) from
    fun _ hz => h hz
  apply Submodule.span_le.mpr
  rintro _ ⟨k, hk, rfl⟩
  change B (nextError B (e m) (d m)) (d k) = 0
  rw [nextError, map_sub, LinearMap.sub_apply, map_smul,
    LinearMap.smul_apply, smul_eq_mul]
  rcases hk with rfl | hk
  · rw [stepSize, div_mul_cancel₀ _ (hb.2 _ hm).ne', sub_self]
  · rw [herr k hk, hdir k hk, mul_zero, sub_zero]

include hb hd he hne in
/-- The minimum is attained at αₘ dₘ, the unique minimizing correction. -/
theorem local_best (hm : d m ≠ 0) (z : V) (hz : z ∈ localSpace t m d) :
    energyNorm B (nextError B (e m) (d m)) ≤ energyNorm B (e m - z) ∧
    (energyNorm B (nextError B (e m) (d m)) = energyNorm B (e m - z) ↔
      stepSize B (e m) (d m) • d m = z) := by
  let u := stepSize B (e m) (d m) • d m
  let x := nextError B (e m) (d m)
  have hu : u ∈ localSpace t m d := Submodule.smul_mem _ _ (direction_mem t m d)
  have ho : B x (u-z) = 0 :=
    updated_orthogonal B hb t m e w d hd he hne hm _ (Submodule.sub_mem _ hu hz)
  have id : e m - z = x + (u-z) := by
    change e m - z = e m - u + (u-z)
    abel
  have hs : B (e m - z) (e m - z) = B x x + B (u-z) (u-z) := by
    rw [id]
    simp only [map_add, LinearMap.add_apply, hb.1 (u-z) x, ho, add_zero, zero_add]
  constructor
  · apply Real.sqrt_le_sqrt
    rw [hs]
    exact le_add_of_nonneg_right (nonneg B hb _)
  · constructor
    · intro h
      have heq := congrArg (fun a : ℝ => a ^ 2) h
      change energyNorm B x ^ 2 = energyNorm B (e m - z) ^ 2 at heq
      rw [energyNorm_sq B hb, energyNorm_sq B hb, hs] at heq
      change u = z
      by_contra hne'
      linarith [hb.2 _ (sub_ne_zero.mpr hne')]
    · intro h
      rw [nextError, h]

include hb hd he hne in
theorem local_minimum (hm : d m ≠ 0) :
    IsLeast ((fun z => energyNorm B (e m - z)) '' (localSpace t m d : Set V))
      (energyNorm B (nextError B (e m) (d m))) := by
  refine ⟨⟨_, Submodule.smul_mem _ (stepSize B (e m) (d m)) (direction_mem t m d), rfl⟩, ?_⟩
  rintro _ ⟨z, hz, rfl⟩
  exact (local_best B hb t m e w d hd he hne hm z hz).1

include hb hd he hne in
/-- Theorem 4.2(1), with the actual unsquared contraction ratio. -/
theorem general_contraction (he0 : e m ≠ 0) (hε : relativeError B (e m) (w m) < 1) :
    let q := energyNorm B (nextError B (e m) (d m)) / energyNorm B (e m)
    d m ≠ 0 ∧ q ≤ relativeError B (e m) (w m) ∧
      (q = relativeError B (e m) (w m) ↔ d m = w m ∧ stepSize B (e m) (d m) = 1) := by
  intro q
  have hp : 0 < energyNorm B (e m) := Real.sqrt_pos.mpr (hb.2 _ he0)
  obtain ⟨hproj, horth⟩ := window_orthogonal B hb t m e w d hd he hne
  have hm : d m ≠ 0 := by
    intro hz
    rw [hz, sub_zero] at hproj
    have hlt := (div_lt_iff₀ hp).mp hε
    rw [one_mul] at hlt
    have hle : energyNorm B (e m) ≤ energyNorm B (e m - w m) := by
      apply Real.sqrt_le_sqrt
      simp only [map_sub, LinearMap.sub_apply, hb.1 (w m) (e m), hproj]
      linarith [nonneg B hb (w m)]
    exact (not_lt_of_ge hle) hlt
  obtain ⟨hmin, heq⟩ := local_best B hb t m e w d hd he hne hm (w m)
    (correction_mem B t m d (w m) (hd m le_rfl))
  refine ⟨hm, div_le_div_of_nonneg_right hmin hp.le, ?_⟩
  unfold q relativeError
  rw [div_left_inj₀ hp.ne', heq]
  constructor
  · intro hu
    have hα : stepSize B (e m) (d m) = 1 := by
      rw [← hu, map_sub, map_smul, smul_eq_mul] at horth
      apply mul_right_cancel₀ (hb.2 _ hm).ne'
      rw [one_mul]
      exact sub_eq_zero.mp horth
    rw [hα, one_smul] at hu
    exact ⟨hu, hα⟩
  · rintro ⟨h, hα⟩
    rw [hα, one_smul, h]

end «MSRB-krylov».FCG

namespace «MSRB-krylov».FCG
open Matrix
/-- Paper hypotheses for Theorem 4.2(1), with rₘ = A eₘ. -/
theorem general_contraction_matrix {n : Type*} [Fintype n] [DecidableEq n]
    {A : Matrix n n ℝ} (hA : A.PosDef) (t m : ℕ) (e w d : ℕ → n → ℝ)
    (hd : ∀ k ≤ m, d k = searchDir (energyForm A) t k (w k) d)
    (he : ∀ k < m, e (k + 1) = nextError (energyForm A) (e k) (d k))
    (hne : ∀ k < m, d k ≠ 0) (hr : A *ᵥ e m ≠ 0)
    (hε : relativeError (energyForm A) (e m) (w m) < 1)
    (hupdate : e (m+1) = nextError (energyForm A) (e m) (d m)) :
    let B := energyForm A
    let q := energyNorm B (e (m+1)) / energyNorm B (e m)
    d m ≠ 0 ∧ q ≤ relativeError B (e m) (w m) ∧
      (q = relativeError B (e m) (w m) ↔ d m = w m ∧ stepSize B (e m) (d m) = 1) := by
  have he0 : e m ≠ 0 := by
    intro hz
    exact hr (by rw [hz, mulVec_zero])
  rw [hupdate]
  exact general_contraction _ (energyForm_isSPD hA) t m e w d hd he hne he0 hε

end «MSRB-krylov».FCG
