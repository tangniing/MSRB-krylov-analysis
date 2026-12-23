/-
(63)–(70)
Separate the energy algebra from the induction over the history of search directions.
-/
module

public import «MSRB-krylov».FCG.Core

@[expose] public section

/-!
# Pure Galerkin FCG: one exact step

Here B is the A-inner product. The local theorem isolates the only three
orthogonalities used in the proof. The matrix and window modules derive them
from the Galerkin equations and the FCG recurrence, respectively.
-/

noncomputable section
namespace «MSRB-krylov».FCG

variable {V : Type*} [AddCommGroup V] [Module ℝ V]
variable (B : V →ₗ[ℝ] V →ₗ[ℝ] ℝ)

/-- All parts of the Galerkin one-step result. In particular the nonzero
    denominators are conclusions, not extra hypotheses on the current step. -/
structure OneStep (e w d : V) : Prop where
  error_ne : e ≠ 0
  direction_ne : d ≠ 0
  work : B e d = B w w
  rom : relativeError B e w = Real.sqrt (1 - B w w / B e e)
  rom_lt : relativeError B e w < 1
  angle : projectionRatioSq B w d = 1 - B d d / B w w
  angle_nonneg : 0 ≤ projectionRatioSq B w d
  angle_le : projectionRatioSq B w d ≤ relativeError B e w ^ 2
  rom_sq_lt : relativeError B e w ^ 2 < 1
  denom_pos : 0 < 1 - projectionRatioSq B w d
  step : stepSize B e d = 1 / (1 - projectionRatioSq B w d)
  step_ge : 1 ≤ stepSize B e d
  exact_ratio : energyRatioSq B e d =
    (relativeError B e w ^ 2 - projectionRatioSq B w d) / (1 - projectionRatioSq B w d)
  upper : energyRatioSq B e d ≤ relativeError B e w ^ 2
  eq_iff : energyRatioSq B e d = relativeError B e w ^ 2 ↔ d = w
  angle_zero_iff : projectionRatioSq B w d = 0 ↔ d = w
  step_one_iff : stepSize B e d = 1 ↔ d = w

/-- Expand the square without identifying the energy norm with a default norm. -/
theorem expand_energy (hb : IsSPD B) (x y : V) (a : ℝ) :
    B (x - a • y) (x - a • y) = B x x - 2 * a * B x y + a ^ 2 * B y y := by
  simp only [map_sub, LinearMap.sub_apply, map_smul, LinearMap.smul_apply, smul_eq_mul]
  rw [hb.1 y x]
  ring

/-- Scalar form of the energy cancellation. It avoids dividing by s or c,
    both of which can vanish at a perfectly valid step. -/
theorem cancel_energy {E W D : ℝ} (he : 0 < E) (hw : 0 < W) (hd : 0 < D) :
    ((E - W ^ 2 / D) / E) * (1 - (1 - D / W)) =
      (1 - W / E) - (1 - D / W) := by
  field_simp
  ring

/-- The geometry common to full and truncated FCG. No assumption on the
    angle, the step length, or nonbreakdown at this step is made. -/
theorem local_one_step (hb : IsSPD B) (e w d : V) (hw : w ≠ 0)
    (hgal : B (e - w) w = 0) (heproj : B e (w - d) = 0)
    (hdproj : B d (w - d) = 0) : OneStep B e w d := by
  have W := hb.2 w hw
  have hew : B e w = B w w := by
    rw [map_sub, LinearMap.sub_apply] at hgal
    exact sub_eq_zero.mp hgal
  have hed : B e d = B w w := by
    rw [map_sub] at heproj
    exact (sub_eq_zero.mp heproj).symm.trans hew
  have he : e ≠ 0 := by
    intro h
    apply W.ne'
    simpa [h] using hew.symm
  have hd : d ≠ 0 := by
    intro h
    apply W.ne'
    simpa [h] using hed.symm
  have E := hb.2 e he
  have D := hb.2 d hd
  have hwd : B w d = B d d := by
    rw [map_sub] at hdproj
    exact (hb.1 w d).trans (sub_eq_zero.mp hdproj)
  -- Galerkin orthogonality (67) and the projection equality (60).
  have hs : relativeError B e w ^ 2 = 1 - B w w / B e e := by
    have h := expand_energy B hb e w 1
    rw [one_smul, hew] at h
    rw [relativeError_sq B hb, h]
    field_simp
    ring
  have hc : projectionRatioSq B w d = 1 - B d d / B w w := by
    have h := expand_energy B hb w d 1
    rw [one_smul, hwd] at h
    rw [projectionRatioSq, h]
    field_simp
    ring
  have hslt : relativeError B e w ^ 2 < 1 := hs ▸ by linarith [div_pos W E]
  have hs0 : 0 ≤ relativeError B e w := div_nonneg (Real.sqrt_nonneg _) (Real.sqrt_nonneg _)
  have hroot : relativeError B e w = Real.sqrt (1 - B w w / B e e) := by
    rw [← hs, Real.sqrt_sq hs0]
  have hlt : relativeError B e w < 1 := by nlinarith
  have hc0 : 0 ≤ projectionRatioSq B w d := div_nonneg (nonneg B hb _) W.le
  have hcomp : 1 - projectionRatioSq B w d = B d d / B w w := by rw [hc, sub_sub_cancel]
  have hpos : 0 < 1 - projectionRatioSq B w d := hcomp.symm ▸ div_pos D W
  -- Exact line search (69). In particular no division by zero is used.
  have ha : stepSize B e d = 1 / (1 - projectionRatioSq B w d) := by
    rw [stepSize, hed, hcomp, one_div, inv_div]
  have hage : 1 ≤ stepSize B e d := by
    rw [ha, le_div_iff₀ hpos]
    linarith
  have hnext : B (nextError B e d) (nextError B e d) = B e e - B w w ^ 2 / B d d := by
    rw [nextError, expand_energy B hb, stepSize, hed]
    field_simp
    ring
  -- The cancellation is established before deriving the bounds.
  have hcross : energyRatioSq B e d * (1 - projectionRatioSq B w d) = relativeError B e w ^ 2 - projectionRatioSq B w d := by
    rw [energyRatioSq_eq B hb, hnext, hs, hc]
    exact cancel_energy E W D
  have hexact := (eq_div_iff hpos.ne').mpr hcross
  have hr : 0 ≤ energyRatioSq B e d := by
    rw [energyRatioSq_eq B hb]
    exact div_nonneg (nonneg B hb _) E.le
  have hcs : projectionRatioSq B w d ≤ relativeError B e w ^ 2 :=
    sub_nonneg.mp (hcross ▸ mul_nonneg hr hpos.le)
  have hbound : energyRatioSq B e d ≤ relativeError B e w ^ 2 := by
    rw [hexact, div_le_iff₀ hpos]
    nlinarith [mul_nonneg hc0 (sub_nonneg.mpr hslt.le)]
  have hciff : projectionRatioSq B w d = 0 ↔ d = w := by
    constructor
    · intro hz
      by_contra hne
      have hgap := hb.2 (w - d) (sub_ne_zero.mpr (Ne.symm hne))
      exact (div_pos hgap W).ne' hz
    · rintro rfl
      simp [projectionRatioSq]
  have heq : energyRatioSq B e d = relativeError B e w ^ 2 ↔ d = w := by
    rw [← hciff]
    constructor
    · intro h
      rw [h] at hcross
      have hp : projectionRatioSq B w d * (1 - relativeError B e w ^ 2) = 0 := by linarith
      exact (mul_eq_zero.mp hp).resolve_right (sub_pos.mpr hslt).ne'
    · intro h
      rw [hexact, h, sub_zero, sub_zero, div_one]
  have haiff : stepSize B e d = 1 ↔ d = w := by
    rw [← hciff, ha, div_eq_iff hpos.ne']
    constructor <;> intro h <;> linarith
  exact ⟨he, hd, hed, hroot, hlt, hc, hc0, hcs, hslt, hpos, ha, hage, hexact,
    hbound, heq, hciff, haiff⟩

end «MSRB-krylov».FCG
