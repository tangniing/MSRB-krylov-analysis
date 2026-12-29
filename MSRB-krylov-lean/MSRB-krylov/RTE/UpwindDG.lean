module

public import «MSRB-krylov».RTE.SweepFree
public import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.Algebra.Order.Star.Real
import Mathlib.Analysis.Matrix.PosDef
import Mathlib.LinearAlgebra.Matrix.Gershgorin
import Mathlib.Tactic.NormNum

/-! (35), (44) — Upwind DG with general mass matrices and certified spectral bounds. -/

public section

/-! Upwind DG weak form, (35). Each face node occurs once. Its signed speed
includes the surface weight. Set the exterior trace vector to zero on the
physical boundary (homogeneous inflow), with arbitrary exterior cell label.
The only differentiation hypothesis is the cell Green formula on basis pairs. -/
noncomputable section
open Matrix
namespace «MSRB-krylov».RTE.DG
variable {I C F V : Type*} [Fintype I] [Fintype C] [DecidableEq C] [Fintype F] [Fintype V]

/-- Cell incidences and trace functionals at oriented face quadrature points. -/
structure Mesh (I C F : Type*) where
  /-- Cell on the first side of an oriented face. -/
  left : F → C
  /-- Cell on the second side of an oriented face. -/
  right : F → C
  /-- Coefficients of the trace functional on the first side. -/
  u : F → Vec I
  /-- Coefficients of the trace functional on the second side. -/
  v : F → Vec I

variable (m : Mesh I C F) (b : F → ℝ) (G : C → Mat I)

/-- Rank-one matrix representing the square of a trace. -/
def outer (u : Vec I) := vecMulVec u u

/-- G is the strong derivative integrated against a test function.
Both terms are retained even if a cell is incident on both sides. -/
def Green : Prop := ∀ c, G c + (G c)ᵀ =
  ∑ f, ((if m.left f = c then b f else 0) • outer (m.u f) -
        (if m.right f = c then b f else 0) • outer (m.v f))

/-- Trace selected by the sign of the normal streaming speed. -/
def up (f : F) := if 0 ≤ b f then m.u f else m.v f

/-- Discrete upwind face flux minus the transposed volume derivative. -/
def streaming : Mat I :=
  (∑ f, b f • vecMulVec (m.u f - m.v f) (up m b f)) - (∑ c, G c)ᵀ

omit [Fintype I] in
theorem green_sum (hg : Green m b G) :
    (∑ c, G c) + (∑ c, G c)ᵀ =
    ∑ f, (b f • outer (m.u f) - b f • outer (m.v f)) := by
  rw [transpose_sum, ← Finset.sum_add_distrib]
  unfold Green at hg
  simp_rw [hg]
  rw [Finset.sum_comm]
  simp [Finset.sum_sub_distrib, ite_smul]

theorem rank_one (u v x : Vec I) : x ⬝ᵥ (vecMulVec u v *ᵥ x) = (u ⬝ᵥ x) * (v ⬝ᵥ x) := by
  rw [vecMulVec_mulVec, dotProduct_smul, dotProduct_comm x]
  rfl

theorem transpose_form (M : Mat I) (x : Vec I) :
    x ⬝ᵥ (Mᵀ *ᵥ x) = x ⬝ᵥ (M *ᵥ x) := by
  rw [mulVec_transpose, dotProduct_comm, ← dotProduct_mulVec]

theorem volume (hg : Green m b G) (x : Vec I) :
    2 * (x ⬝ᵥ ((∑ c, G c)ᵀ *ᵥ x)) =
    ∑ f, (b f * (m.u f ⬝ᵥ x)^2 - b f * (m.v f ⬝ᵥ x)^2) := by
  have e := congrArg (fun M : Mat I => x ⬝ᵥ (M *ᵥ x)) (green_sum m b G hg)
  simpa only [add_mulVec, dotProduct_add, transpose_form, sum_mulVec, dotProduct_sum,
    sub_mulVec, dotProduct_sub, smul_mulVec, dotProduct_smul, smul_eq_mul, outer,
    rank_one, pow_two, two_mul] using e

omit [Fintype C] [DecidableEq C] [Fintype F] in
theorem face (f : F) (x : Vec I) :
    2 * (b f * (((m.u f - m.v f) ⬝ᵥ x) * (up m b f ⬝ᵥ x))) -
    (b f * (m.u f ⬝ᵥ x)^2 - b f * (m.v f ⬝ᵥ x)^2) =
    |b f| * ((m.u f - m.v f) ⬝ᵥ x)^2 := by
  rw [sub_dotProduct, up]
  split
  · rename_i h; rw [abs_of_nonneg h]; ring
  · rename_i h; rw [abs_of_neg (lt_of_not_ge h)]; ring

theorem energy (hg : Green m b G) (x : Vec I) :
    2 * (x ⬝ᵥ (streaming m b G *ᵥ x)) =
    ∑ f, |b f| * ((m.u f - m.v f) ⬝ᵥ x)^2 := by
  rw [streaming, sub_mulVec, dotProduct_sub, mul_sub, volume m b G hg,
    sum_mulVec, dotProduct_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro f _
  rw [smul_mulVec, dotProduct_smul, smul_eq_mul, rank_one, face]

/-- Symmetric part of a real spatial matrix. -/
def symmPart (M : Mat I) := (1/2 : ℝ) • (M + Mᵀ)

omit [Fintype I] in
theorem hermitian (M : Mat I) : (symmPart M).IsHermitian := by
  unfold IsHermitian; ext i j; simp [symmPart, add_comm, mul_add]

theorem streaming_psd (hg : Green m b G) : (symmPart (streaming m b G)).PosSemidef := by
  refine posSemidef_iff_dotProduct_mulVec.mpr ⟨hermitian _, fun x => ?_⟩
  simp only [star_trivial, symmPart, sym_form]
  have hp := energy m b G hg x
  have hn : 0 ≤ 2 * (x ⬝ᵥ (streaming m b G *ᵥ x)) := hp.symm ▸
    (show 0 ≤ ∑ f, |b f| * ((m.u f - m.v f) ⬝ᵥ x)^2 from
      Finset.sum_nonneg fun f _ => mul_nonneg (abs_nonneg _) (sq_nonneg _))
  linarith

variable (φ : V → Vec I) (w σ : V → ℝ) {s : ℝ}
/-- Quadrature mass matrix assembled from basis values and weights. -/
def mass : Mat I := ∑ p, w p • outer (φ p)
/-- Mass matrix weighted by the total cross section. -/
def total : Mat I := mass φ (fun p => w p * σ p)

omit [Fintype I] in
theorem mass_transpose : (mass φ w)ᵀ = mass φ w := by
  simp [mass, transpose_sum, outer, transpose_vecMulVec]

theorem mass_form (x : Vec I) :
    x ⬝ᵥ (mass φ w *ᵥ x) = ∑ p, w p * (φ p ⬝ᵥ x)^2 := by
  simp only [mass, sum_mulVec, dotProduct_sum, smul_mulVec, dotProduct_smul,
    smul_eq_mul, outer, rank_one, pow_two]

theorem mass_lower (hw : ∀ p, 0 ≤ w p) (hs : ∀ p, s ≤ σ p) (x : Vec I) :
    s * (x ⬝ᵥ (mass φ w *ᵥ x)) ≤ x ⬝ᵥ (total φ w σ *ᵥ x) := by
  rw [total, mass_form, mass_form, Finset.mul_sum]
  apply Finset.sum_le_sum
  intro p _
  rw [← mul_assoc, mul_comm s]
  exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (hs p) (hw p)) (sq_nonneg _)

omit [Fintype I] in
theorem mass_hermitian : (mass φ w).IsHermitian := by
  unfold IsHermitian
  ext i j
  simpa using congrArg (fun M : Mat I => M i j) (mass_transpose φ w)

omit [Fintype I] in
theorem total_hermitian : (total φ w σ).IsHermitian := mass_hermitian φ _

omit [Fintype I] in
/-- A constant cross section scales the mass matrix, as needed in Remark 3.6. -/
theorem total_const (a : ℝ) : total φ w (fun _ => a) = a • mass φ w := by
  unfold total mass
  rw [Finset.smul_sum]
  exact Finset.sum_congr rfl fun p _ => by rw [smul_smul, mul_comm]

/-- Quadrature gives Σₜ ⪰ a M for every pointwise lower bound a, without normalizing M. -/
theorem total_order (hw : ∀ p, 0 ≤ w p) (hs : ∀ p, s ≤ σ p) :
    (total φ w σ - s • mass φ w).PosSemidef := by
  have hm := (mass_hermitian φ w).smul (show IsSelfAdjoint s from star_trivial s)
  refine posSemidef_iff_dotProduct_mulVec.mpr ⟨(total_hermitian φ w σ).sub hm, fun x => ?_⟩
  simpa [sub_mulVec, dotProduct_sub, smul_mulVec, dotProduct_smul] using
    sub_nonneg.mpr (mass_lower φ w σ hw hs x)

/-- The strict part of the weighted DG inequality for a positive definite mass matrix. -/
theorem reaction_general (hw : ∀ p, 0 ≤ w p) (hs : ∀ p, s ≤ σ p)
    (h0 : 0 < s) (hm : (mass φ w).PosDef) :
    (total φ w σ).PosDef ∧ (total φ w σ - s • mass φ w).PosSemidef ∧
    (s • mass φ w).PosDef := by
  have hl := total_order φ w σ hw hs
  have hp := hm.smul h0
  exact ⟨by simpa only [add_sub_cancel] using hp.add_posSemidef hl, hl, hp⟩

variable [DecidableEq I]

/-- Propagate a certified mass lower bound through the weighted mass inequality. -/
theorem total_of_mass_bound (hw : ∀ p, 0 ≤ w p) (hs : ∀ p, s ≤ σ p)
    (h0 : 0 ≤ s) {r : ℝ} (hm : (mass φ w - r • (1 : Mat I)).PosSemidef) :
    (total φ w σ - (s * r) • (1 : Mat I)).PosSemidef := by
  have h := (total_order φ w σ hw hs).add (hm.smul h0)
  rwa [smul_sub, smul_smul, sub_add_sub_cancel] at h

/-- The original orthonormal case of the weighted DG inequality. -/
theorem reaction (hw : ∀ p, 0 ≤ w p) (hs : ∀ p, s ≤ σ p)
    (h0 : 0 < s) (hm : mass φ w = 1) :
    (total φ w σ).PosDef ∧ (total φ w σ - s • (1 : Mat I)).PosSemidef := by
  obtain ⟨ht, hl, _⟩ := reaction_general φ w σ hw hs h0 (hm.symm ▸ PosDef.one)
  exact ⟨ht, hm ▸ hl⟩

omit [DecidableEq I] in
theorem balance (hg : Green m b G) :
    symmPart (streaming m b G + total φ w σ) = symmPart (streaming m b G) + total φ w σ ∧
    (symmPart (streaming m b G + total φ w σ) - total φ w σ).PosSemidef := by
  have ht : (total φ w σ)ᵀ = total φ w σ := mass_transpose φ _
  have he : symmPart (streaming m b G + total φ w σ) =
    symmPart (streaming m b G) + total φ w σ := by
    rw [symmPart, symmPart, transpose_add, ht]
    ext i j
    simp only [Matrix.smul_apply, Matrix.add_apply, smul_eq_mul]
    ring
  exact ⟨he, by rw [he, add_sub_cancel_right]; exact streaming_psd m b G hg⟩

/-- Equation (35) with any positive lower bound on the assembled collision matrix. -/
theorem coercivity_of_lower (hg : Green m b G) (h0 : 0 < s)
    (hl : (total φ w σ - s • (1 : Mat I)).PosSemidef) :
    (symmPart (streaming m b G)).PosSemidef ∧
    (symmPart (streaming m b G + total φ w σ) - total φ w σ).PosSemidef ∧
    (total φ w σ - s • (1 : Mat I)).PosSemidef ∧ (total φ w σ).PosDef ∧
    (s • (1 : Mat I)).PosDef := by
  have hp : (s • (1 : Mat I)).PosDef := PosDef.one.smul h0
  exact ⟨streaming_psd m b G hg, (balance m b G φ w σ hg).2, hl,
    by simpa only [add_sub_cancel] using hp.add_posSemidef hl, hp⟩

/-- The orthonormal special case of (35). -/
theorem coercivity (hg : Green m b G) (hw : ∀ p, 0 ≤ w p) (hs : ∀ p, s ≤ σ p)
    (h0 : 0 < s) (hm : mass φ w = 1) :
    (symmPart (streaming m b G)).PosSemidef ∧
    (symmPart (streaming m b G + total φ w σ) - total φ w σ).PosSemidef ∧
    (total φ w σ - s • (1 : Mat I)).PosSemidef ∧ (total φ w σ).PosDef ∧
    (s • (1 : Mat I)).PosDef :=
  coercivity_of_lower m b G φ w σ hg h0 (reaction φ w σ hw hs h0 hm).2

variable {J K : Type*} [Fintype J] [Fintype K] [DecidableEq K]
/-- Directional operator combining upwind streaming and total interaction. -/
def transport (B : J → F → ℝ) (D : J → C → Mat I) (j : J) :=
  streaming m (B j) (D j) + total φ w σ

/-- Theorem 3.5 with the original orthonormal basis assumption. -/
theorem sweep_free (B : J → F → ℝ) (D : J → C → Mat I)
    (hg : ∀ j, Green m (B j) (D j)) (hw : ∀ p, 0 ≤ w p) (hs : ∀ p, s ≤ σ p)
    (h0 : 0 < s) (hm : mass φ w = 1) {ω : J → ℝ}
    (hwω : ∀ j, 0 ≤ ω j) (hsω : ∑ j, ω j = 1)
    (S : Mat I) (hA : IsUnit (fluxMatrix (transport m φ w σ B D) ω S))
    {R : Mat K} (hR : IsUnit R) (W : J → Matrix I K ℝ) (q : Vec I) :
    let A := fluxMatrix (transport m φ w σ B D) ω S
    let η := A⁻¹ *ᵥ q
    let u := romAction ω R W S q
    l2 (A *ᵥ u - q) ≤ delta (total φ w σ) S s (η-u) := by
  obtain ⟨ht,hl⟩ := reaction φ w σ hw hs h0 hm
  exact sweep_free_bound_matrix (L := transport m φ w σ B D) ht
    (fun j => (balance m (B j) (D j) φ w σ (hg j)).2) h0 hl hwω hsω S hA hR W q

section Spectral
variable [Nonempty I] {A : Mat I}

/-- Smallest eigenvalue of a real symmetric matrix on a nonempty space. -/
def minEigenvalue (hA : A.IsHermitian) : ℝ :=
  Finset.univ.inf' Finset.univ_nonempty hA.eigenvalues

/-- A scalar lower bound on the spectrum is exactly the matrix inequality in (35). -/
theorem le_minEigenvalue_iff (hA : A.IsHermitian) :
    s ≤ minEigenvalue hA ↔ (A - s • (1 : Mat I)).PosSemidef := by
  have hb := hA.sub (isHermitian_one.smul (show IsSelfAdjoint s from star_trivial s))
  have shift (r : ℝ) : r ∈ spectrum ℝ (A - s • (1 : Mat I)) ↔ r + s ∈ spectrum ℝ A := by
    rw [spectrum.mem_iff, spectrum.mem_iff, map_add, Algebra.algebraMap_eq_smul_one s,
      sub_sub_eq_add_sub]
  rw [minEigenvalue, Finset.le_inf'_iff, hb.posSemidef_iff_eigenvalues_nonneg]
  constructor
  · intro h i
    have hi := (shift _).mp (hb.eigenvalues_mem_spectrum_real i)
    rw [hA.spectrum_real_eq_range_eigenvalues] at hi
    obtain ⟨j, hj⟩ := hi
    have hj' := h j (Finset.mem_univ j)
    rw [hj] at hj'
    exact nonneg_of_le_add_left hj'
  · intro h i _
    have hi : hA.eigenvalues i - s ∈ spectrum ℝ (A - s • (1 : Mat I)) := by
      rw [shift, sub_add_cancel]
      exact hA.eigenvalues_mem_spectrum_real i
    rw [hb.spectrum_real_eq_range_eigenvalues] at hi
    obtain ⟨j, hj⟩ := hi
    exact sub_nonneg.mp (hj ▸ (show 0 ≤ hb.eigenvalues j from h j))

/-- Leftmost endpoint of the Gershgorin intervals, computed by row sums. -/
def gershgorin (A : Mat I) : ℝ :=
  Finset.univ.inf' Finset.univ_nonempty fun i =>
    A i i - ∑ j ∈ Finset.univ.erase i, |A i j|

/-- The full-row expression used by both training and online bound evaluation. -/
theorem gershgorin_row_sum (A : Mat I) :
    gershgorin A = Finset.univ.inf' Finset.univ_nonempty
      (fun i => A i i - (∑ j, |A i j|) + |A i i|) := by
  unfold gershgorin
  congr 1
  funext i
  rw [← Finset.sum_erase_add _ (fun j => |A i j|) (Finset.mem_univ i)]
  ring

/-- The row estimate is a lower bound even when it is not positive. -/
theorem gershgorin_le_min (hA : A.IsHermitian) :
    gershgorin A ≤ minEigenvalue hA := by
  apply (Finset.le_inf'_iff _ _).mpr
  intro i _
  have hi : Module.End.HasEigenvalue A.mulVecLin (hA.eigenvalues i) := by
    rw [Module.End.hasEigenvalue_iff_mem_spectrum, spectrum_mulVecLin]
    exact hA.eigenvalues_mem_spectrum_real i
  obtain ⟨k, hk⟩ := eigenvalue_mem_ball hi
  rw [Metric.mem_closedBall, Real.dist_eq, abs_sub_comm] at hk
  simp only [Real.norm_eq_abs] at hk
  unfold gershgorin
  refine (Finset.inf'_le _ (Finset.mem_univ k)).trans ?_
  exact sub_le_comm.mp ((le_abs_self _).trans hk)

/-- On a diagonal matrix the row estimate is exactly the smallest diagonal entry. -/
theorem gershgorin_diagonal (d : I → ℝ) :
    gershgorin (diagonal d) = Finset.univ.inf' Finset.univ_nonempty d := by
  unfold gershgorin
  congr 1
  funext i
  have hz : ∑ j ∈ Finset.univ.erase i, |diagonal d i j| = 0 := by
    exact Finset.sum_eq_zero fun j hj => by
      rw [diagonal_apply_ne d (Finset.ne_of_mem_erase hj).symm, abs_zero]
  rw [diagonal_apply_eq, hz, sub_zero]

/-- For diagonal matrices the endpoint is attained, including the case M = I. -/
theorem minEigenvalue_diagonal (hd : A.IsHermitian) (d : I → ℝ) (he : A = diagonal d) :
    minEigenvalue hd = Finset.univ.inf' Finset.univ_nonempty d := by
  subst A
  refine le_antisymm ((Finset.le_inf'_iff _ _).mpr ?_) ?_
  · intro i _
    have hl := (le_minEigenvalue_iff hd).mp (le_refl (minEigenvalue hd))
    simpa using lower_of_psd hl (Pi.single i 1)
  · rw [← gershgorin_diagonal]
    exact gershgorin_le_min hd

/-- With an orthonormal basis the mass-based choice reduces to the physical minimum. -/
theorem orthonormal_bound (hm : mass φ w = 1) (a : ℝ) :
    a * minEigenvalue (mass_hermitian φ w) = a := by
  rw [minEigenvalue_diagonal _ (fun _ : I => 1) hm, Finset.inf'_const, mul_one]

/-- The weighted mass inequality gives the choice σ_min λ_min(M) in (35). -/
theorem mass_min_bound (hw : ∀ p, 0 ≤ w p) (hs : ∀ p, s ≤ σ p)
    (h0 : 0 < s) (hm : (mass φ w).PosDef) :
    0 < s * minEigenvalue hm.isHermitian ∧
    s * minEigenvalue hm.isHermitian ≤ minEigenvalue (total_hermitian φ w σ) := by
  constructor
  · exact mul_pos h0 ((Finset.lt_inf'_iff _).mpr fun i _ => hm.eigenvalues_pos i)
  · exact (le_minEigenvalue_iff _).mpr (total_of_mass_bound φ w σ hw hs h0.le
      ((le_minEigenvalue_iff hm.isHermitian).mp le_rfl))

/-- Both estimates in the lattice implementation bound the same eigenvalue.
Only their maximum needs to pass the positivity check. -/
theorem combined_bound (hw : ∀ p, 0 ≤ w p) (hs : ∀ p, s ≤ σ p) (h0 : 0 ≤ s) :
    max (gershgorin (total φ w σ)) (s * gershgorin (mass φ w)) ≤
    minEigenvalue (total_hermitian φ w σ) := by
  have hm := mass_hermitian φ w
  exact max_le (gershgorin_le_min _) ((le_minEigenvalue_iff _).mpr
    (total_of_mass_bound φ w σ hw hs h0 ((le_minEigenvalue_iff hm).mp (gershgorin_le_min hm))))

/-- Equation (35) for any positive s bounded by the smallest eigenvalue of Σₜ. -/
theorem coercivity_general (hg : Green m b G) (h0 : 0 < s)
    (hs : s ≤ minEigenvalue (total_hermitian φ w σ)) :
    (symmPart (streaming m b G + total φ w σ) - total φ w σ).PosSemidef ∧
    (total φ w σ - s • (1 : Mat I)).PosSemidef ∧ (total φ w σ).PosDef ∧
    (s • (1 : Mat I)).PosDef :=
  (coercivity_of_lower m b G φ w σ hg h0 ((le_minEigenvalue_iff _).mp hs)).2

/-- Bound (44) with the same choice of s as in (35), in Euclidean coefficient norms. -/
theorem sweep_free_general (B : J → F → ℝ) (D : J → C → Mat I)
    (hg : ∀ j, Green m (B j) (D j)) (h0 : 0 < s)
    (hl : s ≤ minEigenvalue (total_hermitian φ w σ)) {ω : J → ℝ}
    (hwω : ∀ j, 0 ≤ ω j) (hsω : ∑ j, ω j = 1)
    (S : Mat I) (hA : IsUnit (fluxMatrix (transport m φ w σ B D) ω S))
    {R : Mat K} (hR : IsUnit R) (W : J → Matrix I K ℝ) (q : Vec I) :
    let A := fluxMatrix (transport m φ w σ B D) ω S
    let η := A⁻¹ *ᵥ q
    let u := romAction ω R W S q
    l2 (A *ᵥ u - q) ≤ delta (total φ w σ) S s (η-u) := by
  have ht := (total_hermitian φ w σ).posDef_iff_eigenvalues_pos.mpr
    fun i => h0.trans_le (hl.trans (Finset.inf'_le _ (Finset.mem_univ i)))
  exact sweep_free_bound_matrix (L := transport m φ w σ B D) ht
    (fun j => (coercivity_general m (B j) (D j) φ w σ (hg j) h0 hl).1)
    h0 ((le_minEigenvalue_iff _).mp hl) hwω hsω S hA hR W q

end Spectral

/-- A constant basis on a unit cell with two opposite boundary normals.
The volume derivative vanishes and the outflow contributes a unit streaming matrix. -/
theorem unit_cell :
    ∃ (m : Mesh Unit Unit Bool) (b : Bool → ℝ) (φ : Unit → Vec Unit),
      Green m b (fun _ => 0) ∧ mass φ (fun _ => 1) = 1 ∧
      streaming m b (fun _ => 0) = 1 ∧
      (total φ (fun _ => 1) (fun _ => 2)).PosDef := by
  let φ : Unit → Vec Unit := fun _ _ => 1
  let m : Mesh Unit Unit Bool :=
    ⟨fun _ => (), fun _ => (), fun _ _ => 1, fun _ _ => 0⟩
  let speed : Bool → ℝ := fun f => if f then 1 else -1
  have hg : Green m speed (fun _ => 0) := by
    intro c
    ext i j
    simp [m, speed, outer]
  have hm : mass φ (fun _ => 1) = 1 := by
    ext i j
    simp [mass, φ, outer, vecMulVec]
  refine ⟨m, speed, φ, hg, hm, ?_, ?_⟩
  · ext i j
    norm_num [streaming, m, speed, up, vecMulVec]
  · exact (reaction φ (fun _ => 1) (fun _ => 2) (fun _ => zero_le_one)
      (fun _ => le_rfl) (by norm_num) hm).1

/-- The four unnormalized Q₁ modes on a unit square, with two Gauss nodes in each
direction and unit cross section. The row estimate is sharp and the physical
minimum 1 is too large for a Euclidean lower bound in these coordinates. -/
theorem unnormalized_q1 :
    let z := Real.sqrt (1 / 3)
    let f := fun p i : Bool => if i then (if p then z else -z) else 1
    let φ := fun p i : Bool × Bool => f p.1 i.1 * f p.2 i.2
    let w := fun _ : Bool × Bool => (1 / 4 : ℝ)
    let d := fun i : Bool => if i then (1 / 3 : ℝ) else 1
    mass φ w = diagonal (fun i => d i.1 * d i.2) ∧
    (mass φ w).PosDef ∧ gershgorin (mass φ w) = 1 / 9 ∧
    minEigenvalue (mass_hermitian φ w) = 1 / 9 ∧
    ¬(mass φ w - 1).PosSemidef := by
  intro z f φ w d
  have hz : z ^ 2 = 1 / 3 := Real.sq_sqrt (by norm_num)
  have h1 (i j : Bool) : ∑ p, f p i * f p j = if i = j then 2 * d i else 0 := by
    cases i <;> cases j <;> norm_num [f, d, Fintype.sum_bool, ← pow_two, hz]
  let a := fun i : Bool × Bool => d i.1 * d i.2
  have hm : mass φ w = diagonal a := by
    ext ⟨i, j⟩ ⟨k, l⟩
    rw [mass, Matrix.sum_apply, Fintype.sum_prod_type]
    calc
      _ = (1 / 4) * ((∑ p, f p i * f p k) * (∑ q, f q j * f q l)) := by
        rw [Finset.sum_mul_sum, Finset.mul_sum]
        refine Finset.sum_congr rfl fun p _ => ?_
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun q _ => ?_
        simp only [Matrix.smul_apply, smul_eq_mul, w, outer, vecMulVec, of_apply, φ]
        ring
      _ = _ := by
        rw [h1, h1, diagonal_apply]
        simp only [Prod.mk.injEq, a]
        by_cases h : i = k <;> by_cases g : j = l <;> simp [h, g]
        ring
  have hmin : Finset.univ.inf' Finset.univ_nonempty a = 1 / 9 := by
    apply le_antisymm
    · exact Finset.inf'_le_of_le _ (Finset.mem_univ (true, true)) (by norm_num [a, d])
    · apply (Finset.le_inf'_iff _ _).mpr
      rintro ⟨i, j⟩ _
      cases i <;> cases j <;> norm_num [a, d]
  have hp : (diagonal a).PosDef := by
    apply PosDef.diagonal
    rintro ⟨i, j⟩
    cases i <;> cases j <;> norm_num [a, d]
  have he : minEigenvalue (mass_hermitian φ w) = 1 / 9 := by
    rw [minEigenvalue_diagonal _ a hm, hmin]
  refine ⟨hm, hm.symm ▸ hp, by rw [hm, gershgorin_diagonal, hmin], he, ?_⟩
  intro h
  have bad := (le_minEigenvalue_iff (mass_hermitian φ w) (s := 1)).mpr (by simpa using h)
  rw [he] at bad
  norm_num at bad

end «MSRB-krylov».RTE.DG
