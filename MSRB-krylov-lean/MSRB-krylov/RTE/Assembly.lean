module

public import «MSRB-krylov».RTE.SweepFree

/-! Equations (27)–(33) and Theorem 3.5 for the assembled kinetic operator. -/

public section
open Matrix
namespace «MSRB-krylov».RTE

variable {I J K : Type*} [Fintype I] [DecidableEq I] [Fintype J]
  [Fintype K] [DecidableEq K] {L : J → Mat I} {ω : J → ℝ} {S : Mat I}

/-- The weighted average after (29), for an exact scalar-flux solve. -/
theorem snapshot_average {η q : Vec I} (h : fluxMatrix L ω S *ᵥ η = q) :
    average ω (solutions L (S *ᵥ η)) = η - q := by
  rw [flux_apply, flux] at h
  rw [← h, sub_sub_cancel]

/-- The signed vector equality (33), before passing to the norm in (34). -/
theorem signed_defect {η q : Vec I} (h : fluxMatrix L ω S *ᵥ η = q) (u : Vec I) :
    fluxMatrix L ω S *ᵥ u - q = -(fluxMatrix L ω S *ᵥ (η - u)) := by
  rw [mulVec_sub, h, neg_sub]

/-- Apply the kinetic block row from (27) to W, then project with W transpose. -/
noncomputable def reduced (L : J → Mat I) (ω : J → ℝ) (S : Mat I)
    (W : J → Matrix I K ℝ) : Mat K :=
  ∑ j, (W j)ᵀ * (L j * W j - S * (∑ k, ω k • W k))

/-- Specialize (31) and (44) to this block assembly, using the paper's assumptions. -/
theorem assembled_bound {T : Mat I} {σ : ℝ} (hT : T.PosDef)
    (hc : ∀ j, ((1/2 : ℝ) • (L j + (L j)ᵀ) - T).PosSemidef)
    (hσ : 0 < σ) (hl : (T - σ • (1 : Mat I)).PosSemidef)
    (hw : ∀ j, 0 ≤ ω j) (hs : ∑ j, ω j = 1)
    (hA : IsUnit (fluxMatrix L ω S)) (W : J → Matrix I K ℝ)
    (hG : IsUnit (reduced L ω S W)) (q : Vec I) :
    let G := reduced L ω S W
    let A := fluxMatrix L ω S
    let η := A⁻¹ *ᵥ q
    let u := romAction ω G W S q
    G *ᵥ coeff G W S q = (∑ j, W j)ᵀ *ᵥ (S *ᵥ q) ∧
    l2 (A *ᵥ u - q) ≤ delta T S σ (η-u) :=
  ⟨coeff_solve hG W S q, sweep_free_bound_matrix hT hc hσ hl hw hs S hA hG W q⟩

end «MSRB-krylov».RTE
