module

public import «MSRB-krylov».FCG.Theorem

/-! (54)–(55) — Expand the energy difference for a fine solve followed by a reduced solve. Compare
optimized steps separately. -/

public section

/-! Equations (54)–(55). Compare both candidates at exactly the same error,
basis and (for an FCG comparison) retained history. -/
noncomputable section
open Matrix
namespace «MSRB-krylov».FCG.TwoLevel
variable {V : Type*} [AddCommGroup V] [Module ℝ V]
variable (B : V →ₗ[ℝ] V →ₗ[ℝ] ℝ) (hb : IsSPD B) (e w v : V)
include hb

theorem gain (a : ℝ) :
    energyNorm B (e-w)^2 - energyNorm B (e-(w+a • v))^2 =
      2*a*B (e-w) v - a^2*B v v := by
  rw [sub_add_eq_sub_sub, energyNorm_sq B hb, energyNorm_sq B hb, expand_energy B hb]
  ring

theorem improves_iff :
    energyNorm B (e-(w+v)) < energyNorm B (e-w) ↔ B v v < 2*B (e-w) v := by
  have h := gain B hb e w v 1
  rw [one_smul, one_pow, one_mul, mul_one] at h
  rw [← sq_lt_sq₀ (show 0 ≤ energyNorm B (e-(w+v)) from Real.sqrt_nonneg _)
    (show 0 ≤ energyNorm B (e-w) from Real.sqrt_nonneg _)]
  constructor <;> intro <;> linarith

theorem tie_iff :
    energyNorm B (e-(w+v)) = energyNorm B (e-w) ↔ B v v = 2*B (e-w) v := by
  have h := gain B hb e w v 1
  rw [one_smul, one_pow, one_mul, mul_one] at h
  rw [← sq_eq_sq₀ (show 0 ≤ energyNorm B (e-(w+v)) from Real.sqrt_nonneg _)
    (show 0 ≤ energyNorm B (e-w) from Real.sqrt_nonneg _)]
  constructor <;> intro <;> linarith

theorem relative_iff (he : e ≠ 0) :
    relativeError B e (w+v) < relativeError B e w ↔ B v v < 2*B (e-w) v := by
  rw [relativeError, relativeError, div_lt_div_iff_of_pos_right
    (show 0 < energyNorm B e from Real.sqrt_pos.mpr (hb.2 e he)), improves_iff B hb]

theorem damping_iff (hv : v ≠ 0) {a : ℝ} (ha : 0 < a) :
    energyNorm B (e-(w+a • v)) < energyNorm B (e-w) ↔
      a < 2 * B (e-w) v / B v v := by
  rw [improves_iff B hb, map_smul, map_smul, LinearMap.smul_apply, map_smul,
    smul_eq_mul, smul_eq_mul, smul_eq_mul, lt_div_iff₀ (hb.2 _ hv)]
  rw [show 2 * (a * B (e-w) v) = a * (2 * B (e-w) v) by ring]
  exact mul_lt_mul_iff_right₀ ha

theorem optimal_gap (hv : v ≠ 0) (a : ℝ) :
    energyNorm B (e-(w+a • v))^2 -
      energyNorm B (e-(w+stepSize B (e-w) v • v))^2 =
        B v v * (a-stepSize B (e-w) v)^2 := by
  have h := gain B hb e w v a
  have h' := gain B hb e w v (stepSize B (e-w) v)
  have eq : stepSize B (e-w) v * B v v = B (e-w) v :=
    div_mul_cancel₀ _ (hb.2 v hv).ne'
  rw [← eq] at h h'
  linarith only [h,h']

theorem step_energy (d : V) (hd : d ≠ 0) :
    energyNorm B (nextError B e d)^2 = B e e - (B e d)^2 / B d d := by
  have hp := (hb.2 _ hd).ne'
  rw [energyNorm_sq B hb, nextError, expand_energy B hb, stepSize]
  field_simp
  ring

theorem fcg_iff (d f : V) (hd : d ≠ 0) (hf : f ≠ 0) :
    energyNorm B (nextError B e f) < energyNorm B (nextError B e d) ↔
    (B e d)^2 / B d d < (B e f)^2 / B f f := by
  rw [← sq_lt_sq₀ (show 0 ≤ energyNorm B (nextError B e f) from Real.sqrt_nonneg _)
    (show 0 ≤ energyNorm B (nextError B e d) from Real.sqrt_nonneg _),
    step_energy B hb e f hf, step_energy B hb e d hd, sub_lt_sub_iff_left]

theorem window_iff (t m : ℕ) (history : ℕ → V)
    (hd : searchDir B t m w history ≠ 0)
    (hf : searchDir B t m (w+v) history ≠ 0) :
    let d := searchDir B t m w history
    let f := searchDir B t m (w+v) history
    energyNorm B (nextError B e f) < energyNorm B (nextError B e d) ↔
      (B e d)^2 / B d d < (B e f)^2 / B f f :=
  fcg_iff B hb e _ _ hd hf
omit hb

variable {n p : Type*} [Fintype n] [DecidableEq n] [Fintype p] [DecidableEq p]
variable {A : Matrix n n ℝ} (W : Matrix n p ℝ) (r s : n → ℝ)

/-- Component of the fine correction outside the Galerkin space. -/
@[expose] def finePart (A : Matrix n n ℝ) (W : Matrix n p ℝ) (s : n → ℝ) :=
  s - romPrecond A W *ᵥ (A *ᵥ s)

/-- Correction obtained by a fine solve and a coarse residual correction. -/
@[expose] def twoLevel (A : Matrix n n ℝ) (W : Matrix n p ℝ) (r s : n → ℝ) :=
  s + romPrecond A W *ᵥ (r - A *ᵥ s)

omit [DecidableEq n] in
theorem multiplicative :
    twoLevel A W r s = romPrecond A W *ᵥ r + finePart A W s := by
  rw [twoLevel, finePart, mulVec_sub, ← add_sub_assoc, add_comm s, add_sub_assoc]

theorem complement :
    finePart A W s = (1 - romPrecond A W * A) *ᵥ s := by
  rw [finePart, sub_mulVec, one_mulVec, mulVec_mulVec]

variable (hA : A.PosDef) (hW : Function.Injective W.mulVec)
include hA hW

theorem fine_orthogonal (z : p → ℝ) :
    energyForm A (finePart A W s) (W *ᵥ z) = 0 := by
  obtain ⟨c,hc,hr⟩ := rom_reduced hA W hW (A *ᵥ s)
  rw [finePart, hc]
  exact galerkin_test hA W s c hr z

theorem coarse_orthogonal :
    energyForm A (romPrecond A W *ᵥ r) (finePart A W s) = 0 := by
  obtain ⟨c,hc,_⟩ := rom_reduced hA W hW r
  rw [hc, (energyForm_isSPD hA).1]
  exact fine_orthogonal W s hA hW c

theorem residual_work (x : n → ℝ) (hr : r = A *ᵥ x) :
    energyForm A (x - romPrecond A W *ᵥ r) (finePart A W s) =
      r ⬝ᵥ finePart A W s := by
  rw [map_sub, LinearMap.sub_apply, coarse_orthogonal W r s hA hW, sub_zero,
    (energyForm_isSPD hA).1, energyForm_apply, hr, dotProduct_comm]

theorem fine_work (x : n → ℝ) (hr : r = A *ᵥ x) :
    r ⬝ᵥ finePart A W s = (r - A *ᵥ (romPrecond A W *ᵥ r)) ⬝ᵥ s := by
  obtain ⟨c,hc,hred⟩ := rom_reduced hA W hW r
  obtain ⟨z,hz,_⟩ := rom_reduced hA W hW (A *ᵥ s)
  have ho := galerkin_test hA W x c (by rw [← hr]; exact hred) z
  rw [← residual_work W r s hA hW x hr, finePart, hz, hc, map_sub, ho, sub_zero,
    (energyForm_isSPD hA).1, energyForm_apply, mulVec_sub, ← hr, dotProduct_comm]

theorem approximation_iff (x : n → ℝ) (hr : r = A *ᵥ x) :
    energyNorm (energyForm A) (x - twoLevel A W r s) <
      energyNorm (energyForm A) (x - romPrecond A W *ᵥ r) ↔
    energyForm A (finePart A W s) (finePart A W s) < 2 * (r ⬝ᵥ finePart A W s) := by
  rw [multiplicative, improves_iff _ (energyForm_isSPD hA), residual_work W r s hA hW x hr]

theorem computable_gain (x : n → ℝ) (hr : r = A *ᵥ x) :
    energyNorm (energyForm A) (x - romPrecond A W *ᵥ r)^2 -
      energyNorm (energyForm A) (x - twoLevel A W r s)^2 =
    2 * ((r - A *ᵥ (romPrecond A W *ᵥ r)) ⬝ᵥ s) -
      energyNorm (energyForm A) (finePart A W s)^2 := by
  have hg := gain _ (energyForm_isSPD hA) x (romPrecond A W *ᵥ r) (finePart A W s) 1
  rw [one_smul, one_pow, one_mul, mul_one, residual_work W r s hA hW x hr,
    fine_work W r s hA hW x hr] at hg
  rw [multiplicative, energyNorm_sq _ (energyForm_isSPD hA) (finePart A W s)]
  exact hg

end «MSRB-krylov».FCG.TwoLevel
