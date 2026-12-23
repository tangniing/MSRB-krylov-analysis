module

public import «MSRB-krylov».RTE.SweepFree
import Mathlib.Tactic.NormNum

/-! (35), (44) — Derive discrete coercivity from the element identity and matched face
contributions. -/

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

variable [DecidableEq I]
theorem reaction (hw : ∀ p, 0 ≤ w p) (hs : ∀ p, s ≤ σ p)
    (h0 : 0 < s) (hm : mass φ w = 1) :
    (total φ w σ).PosDef ∧ (total φ w σ - s • (1 : Mat I)).PosSemidef := by
  have ht : (total φ w σ)ᵀ = total φ w σ := mass_transpose φ _
  have hh : (total φ w σ).IsHermitian := by
    unfold IsHermitian
    ext i j
    simpa using congrArg (fun M : Mat I => M i j) ht
  have lower (x : Vec I) : s * (x ⬝ᵥ x) ≤ x ⬝ᵥ (total φ w σ *ᵥ x) := by
    simpa [hm] using mass_lower φ w σ hw hs x
  constructor
  · refine posDef_iff_dotProduct_mulVec.mpr ⟨hh, fun ⦃x⦄ hx => ?_⟩
    have hp : 0 < x ⬝ᵥ x := by
      have ha : 0 ≤ x ⬝ᵥ x := by rw [← l2_sq]; exact sq_nonneg _
      exact lt_of_le_of_ne ha (Ne.symm (mt dotProduct_self_eq_zero.mp hx))
    simpa using (mul_pos h0 hp).trans_le (lower x)
  · refine posSemidef_iff_dotProduct_mulVec.mpr ⟨?_, fun x => ?_⟩
    · unfold IsHermitian
      rw [conjTranspose_sub, hh.eq]
      simp
    · simpa [sub_mulVec, dotProduct_sub, smul_mulVec, dotProduct_smul, sub_nonneg] using
        (sub_nonneg.mpr (lower x))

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

theorem coercivity (hg : Green m b G) (hw : ∀ p, 0 ≤ w p) (hs : ∀ p, s ≤ σ p)
    (h0 : 0 < s) (hm : mass φ w = 1) :
    (symmPart (streaming m b G)).PosSemidef ∧
    (symmPart (streaming m b G + total φ w σ) - total φ w σ).PosSemidef ∧
    (total φ w σ - s • (1 : Mat I)).PosSemidef ∧ (total φ w σ).PosDef ∧
    (s • (1 : Mat I)).PosDef := by
  obtain ⟨ht,hl⟩ := reaction φ w σ hw hs h0 hm
  refine ⟨streaming_psd m b G hg, (balance m b G φ w σ hg).2, hl, ht,
    posDef_iff_dotProduct_mulVec.mpr ⟨?_, ?_⟩⟩
  · unfold IsHermitian; simp
  · intro x hx
    have ha : 0 ≤ x ⬝ᵥ x := by rw [← l2_sq]; exact sq_nonneg _
    have hp := lt_of_le_of_ne ha (Ne.symm (mt dotProduct_self_eq_zero.mp hx))
    simpa [smul_mulVec, dotProduct_smul] using mul_pos h0 hp

variable {J K : Type*} [Fintype J] [Fintype K] [DecidableEq K]
/-- Directional operator combining upwind streaming and total interaction. -/
def transport (B : J → F → ℝ) (D : J → C → Mat I) (j : J) :=
  streaming m (B j) (D j) + total φ w σ

/-- Theorem 3.5 from local Green identities, without a matrix coercivity premise. -/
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

end «MSRB-krylov».RTE.DG
