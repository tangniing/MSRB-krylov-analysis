module

public import Mathlib.Analysis.Calculus.Deriv.Pow
public import «MSRB-krylov».RTE.CellVolume
public import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Tactic.LinearCombination

/-! Remark 3.7 — Integrate along rays subject to the stated geometric and exact averaging
hypotheses. -/

public section

/-! Step characteristics with piecewise constant cell data and flat incoming
traces. Time along a ray is measured in units of streaming distance. -/
noncomputable section
open MeasureTheory
namespace «MSRB-krylov».RTE.Cell

/-- Solution along a characteristic with incoming value a and constant source q. -/
def ray (s q a t : ℝ) := q / s + (a - q / s) * Real.exp (-(s*t))

theorem ray_ode {s : ℝ} (hs : 0 < s) (q a t : ℝ) :
    HasDerivAt (ray s q a) (q - s * ray s q a t) t := by
  have hd := (((((hasDerivAt_id' t).const_mul s).neg).exp).const_mul
    (a - q/s)).const_add (q/s)
  unfold ray
  convert hd using 1
  have eq : s * (q/s) = q := mul_div_cancel₀ q hs.ne'
  linear_combination -eq

/-- Integral of the angular flux along a chord of length L. -/
def path (s q a L : ℝ) := ∫ t in (0:ℝ)..L, ray s q a t

/-- Test the transport ODE by twice the ray solution. Bound each
square by its tangent at the cell mean x or outgoing face mean v. -/
theorem ray_estimate {s L : ℝ} (hs : 0 < s) (hL : 0 ≤ L) (q a x v : ℝ) :
    2*v*ray s q a L - v^2 - a^2 ≤
    (2*q-4*s*x)*path s q a L + (2*s*x^2)*L := by
  let f := ray s q a
  have hc : Continuous f := continuous_iff_continuousAt.mpr
    (fun t => (ray_ode hs q a t).continuousAt)
  have hf := hc.intervalIntegrable (μ := volume) 0 L
  have hd (t : ℝ) : HasDerivAt (fun y => f y ^ 2) (2*f t*(q-s*f t)) t := by
    simpa [f] using! (ray_ode hs q a t).pow 2
  have hi : IntervalIntegrable (fun t => 2*f t*(q-s*f t)) volume 0 L :=
    ((continuous_const.mul hc).mul (continuous_const.sub
      (continuous_const.mul hc))).intervalIntegrable _ _
  have hm := intervalIntegral.integral_mono_on hL hi
    ((hf.const_mul (2*q-4*s*x)).add (intervalIntegrable_const (c := 2*s*x^2)))
    (fun t _ => by
      change 2*f t*(q-s*f t) ≤ (2*q-4*s*x)*f t + 2*s*x^2
      nlinarith only [mul_nonneg hs.le (sq_nonneg (f t - x))])
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun t _ => hd t) hi,
    intervalIntegral.integral_add (hf.const_mul _) intervalIntegrable_const,
    intervalIntegral.integral_const_mul, intervalIntegral.integral_const,
    sub_zero, smul_eq_mul] at hm
  have hz : f 0 = a := by simp [f, ray]
  rw [hz] at hm
  change 2*v*f L - v^2 - a^2 ≤ (2*q-4*s*x)*(∫ t in (0:ℝ)..L, f t) + (2*s*x^2)*L
  nlinarith only [hm, sq_nonneg (f L - v)]

variable {R : Type*} [MeasurableSpace R]
/-- Projected area measure on one outgoing face. The ray at r is
traced back to its entry point. No nonzero-area division is used. -/
theorem face_estimate (μ : Measure R) [IsFiniteMeasure μ]
    (a L : R → ℝ) (s q x v : ℝ) (hs : 0 < s) (hL : ∀ r, 0 ≤ L r)
    (hi : Integrable (fun r => a r ^ 2) μ)
    (ho : Integrable (fun r => ray s q (a r) (L r)) μ)
    (hp : Integrable (fun r => path s q (a r) (L r)) μ)
    (ht : Integrable L μ)
    (hv : (∫ r, ray s q (a r) (L r) ∂μ) = μ.real Set.univ * v) :
    μ.real Set.univ * v^2 - (∫ r, a r ^ 2 ∂μ) ≤
      (2*q-4*s*x)*(∫ r, path s q (a r) (L r) ∂μ) + (2*s*x^2)*(∫ r, L r ∂μ) := by
  have h := integral_mono (((ho.const_mul (2*v)).sub (integrable_const (v^2))).sub hi)
    ((hp.const_mul (2*q-4*s*x)).add (ht.const_mul (2*s*x^2)))
    (fun r => ray_estimate hs (hL r) q (a r) x v)
  rw [integral_sub' ((ho.const_mul _).sub (integrable_const _)) hi,
    integral_sub' (ho.const_mul _) (integrable_const _),
    integral_add' (hp.const_mul _) (ht.const_mul _), integral_const_mul,
    integral_const_mul, integral_const_mul, integral_const, smul_eq_mul, hv] at h
  linarith only [h]

variable {D : Type*} [Fintype D]
/-- Pure geometry: the chord map sends projected exit-face area to
projected entry-face area. Integrating chord length gives cell volume. -/
structure Chords (R D : Type*) [MeasurableSpace R] [Fintype D] (V : ℝ) (b : D → ℝ) where
  /-- Projected area measure on the outgoing face. -/
  μ : D → Measure R
  finite : ∀ d, IsFiniteMeasure (μ d)
  /-- Incoming face reached by tracing an outgoing ray backwards. -/
  entry : D → R → D
  /-- Streaming distance from entry to exit along each chord. -/
  len : D → R → ℝ
  nonneg : ∀ d r, 0 ≤ len d r
  integrable : ∀ d, Integrable (len d) (μ d)
  area : ∀ d, (μ d).real Set.univ = b d
  transfer : ∀ z : D → ℝ, (∑ d, ∫ r, z (entry d r) ∂(μ d)) = ∑ d, b d * z d
  volume : (∑ d, ∫ r, len d r ∂(μ d)) = V

variable {V s q x : ℝ} {b u v : D → ℝ}
/-- Flux at the end of a chord with the prescribed incoming trace. -/
def exitValue (c : Chords R D V b) (s q : ℝ) (u : D → ℝ) (d : D) (r : R) :=
  ray s q (u (c.entry d r)) (c.len d r)
/-- Integrated flux along the chord ending at the selected face point. -/
def chordIntegral (c : Chords R D V b) (s q : ℝ) (u : D → ℝ) (d : D) (r : R) :=
  path s q (u (c.entry d r)) (c.len d r)

/-- Integrability and exact face and cell averages of the characteristic solution. -/
structure ExactAverages (c : Chords R D V b) (s q x : ℝ) (u v : D → ℝ) : Prop where
  incoming : ∀ d, Integrable (fun r => u (c.entry d r) ^ 2) (c.μ d)
  outgoing : ∀ d, Integrable (exitValue c s q u d) (c.μ d)
  inside : ∀ d, Integrable (chordIntegral c s q u d) (c.μ d)
  face : ∀ d, (∫ r, exitValue c s q u d r ∂(c.μ d)) = b d * v d
  cell : (∑ d, ∫ r, chordIntegral c s q u d r ∂(c.μ d)) = V * x

theorem cell_estimate (c : Chords R D V b) (hs : 0 < s)
    (ha : ExactAverages c s q x u v) :
    (∑ d, b d * (v d ^ 2 - u d ^ 2)) ≤ 2 * (V*x*q - V*s*x^2) := by
  have he (d : D) : b d * v d^2 - (∫ r, u (c.entry d r)^2 ∂(c.μ d)) ≤
      (2*q-4*s*x)*(∫ r, chordIntegral c s q u d r ∂(c.μ d)) +
      (2*s*x^2)*(∫ r, c.len d r ∂(c.μ d)) := by
    let := c.finite d
    have h := face_estimate (c.μ d) (fun r => u (c.entry d r)) (c.len d)
      s q x (v d) hs (c.nonneg d) (ha.incoming d) (ha.outgoing d) (ha.inside d)
      (c.integrable d) (by rw [c.area]; exact ha.face d)
    rw [c.area] at h
    exact h
  have h := Finset.sum_le_sum (s := Finset.univ) (fun d _ => he d)
  rw [Finset.sum_sub_distrib, c.transfer (fun d => u d ^ 2), Finset.sum_add_distrib,
    ← Finset.mul_sum, ← Finset.mul_sum, ha.cell, c.volume] at h
  simp_rw [mul_sub, Finset.sum_sub_distrib]
  linarith only [h]

theorem step_characteristics {I : Type*} [Fintype I]
    (vol σ y g : Vec I) (area incoming outgoing : I → D → ℝ)
    (hl : Links area incoming outgoing) (hs : ∀ i, 0 < σ i)
    (c : ∀ i, Chords R D (vol i) (area i))
    (ha : ∀ i, ExactAverages (c i) (σ i) (g i) (y i) (incoming i) (outgoing i)) :
    Energy vol σ y g :=
  assemble vol σ y g area incoming outgoing hl (fun i => cell_estimate (c i) (hs i) (ha i))

/-- Unit slab with unit source and absorption and vacuum inflow. The exit trace and
cell mean are both positive, so the exact averaging hypotheses have a nonzero model. -/
theorem slab_example :
    ∃ (c : Chords Unit Unit 1 (fun _ => 1)) (x v : ℝ),
      ExactAverages c 1 1 x (fun _ => 0) (fun _ => v) ∧
      0 < x ∧ 0 < v ∧ Energy (fun _ : Unit => 1) (fun _ => 1) (fun _ => x) (fun _ => 1) := by
  let c : Chords Unit Unit 1 (fun _ => 1) :=
    { μ := fun _ => Measure.dirac ()
      finite := fun _ => inferInstance
      entry := fun _ _ => ()
      len := fun _ _ => 1
      nonneg := by simp
      integrable := fun _ => integrable_const _
      area := by simp [measureReal_def]
      transfer := by simp
      volume := by simp }
  let x := path 1 1 0 1
  let v := ray 1 1 0 1
  have ha : ExactAverages c 1 1 x (fun _ => 0) (fun _ => v) := by
    constructor
    · exact fun _ => integrable_const (μ := Measure.dirac ()) ((0 : ℝ) ^ 2)
    · exact fun _ => integrable_const (μ := Measure.dirac ()) v
    · exact fun _ => integrable_const (μ := Measure.dirac ()) x
    · simp [c, exitValue, v]
    · simp [c, chordIntegral, x]
  have hv : 0 < v := by simp [v, ray, sub_eq_add_neg]
  have hb := cell_estimate c (by norm_num : (0 : ℝ) < 1) ha
  simp only [Fintype.sum_unique, one_mul, ne_eq, OfNat.ofNat_ne_zero,
    not_false_eq_true, zero_pow, sub_zero, mul_one] at hb
  have hx : 0 < x := by nlinarith [sq_pos_of_pos hv, sq_nonneg x]
  have hl : Links (fun _ : Unit => fun _ : Unit => 1) (fun _ _ => 0) (fun _ _ => v) :=
    ⟨fun _ _ => zero_le_one, fun _ => ⟨Equiv.refl _, fun _ => Or.inl rfl⟩⟩
  exact ⟨c, x, v, ha, hx, hv, step_characteristics _ _ _ _ _ _ _ hl
    (fun _ => zero_lt_one) (fun _ => c) (fun _ => ha)⟩

end «MSRB-krylov».RTE.Cell
