module

public import «MSRB-krylov».FGMRES.Arnoldi

/-! A shear preconditioner on the identity system gives a genuine second Arnoldi vector. -/

public section
namespace «MSRB-krylov».FGMRES.Arnoldi

/-- Starting at the first coordinate, the shear adds one unit in the second.
The first remainder has norm one and the one-by-one FFOM system is invertible. -/
theorem shear_run :
    let x := EuclideanSpace.single (0 : Fin 2) (1 : ℝ)
    let y := EuclideanSpace.single (1 : Fin 2) (1 : ℝ)
    let P := fun (_ : ℕ) (v : EuclideanSpace ℝ (Fin 2)) => v + v 0 • y
    let Q := generate 1 P x 1
    Run 1 P x Q 1 ∧ Q 1 = y ∧ IsUnit (H 1 P Q 1 1).det := by
  intro x y P Q
  have hx : ‖x‖ = 1 := by simp [x]
  have hy : ‖y‖ = 1 := by simp [y]
  have start : generate 1 P x 0 0 = x := by simp [generate, hx]
  have img : image 1 P (generate 1 P x 0) 0 = x + y := by
    simp [image, start, P, x]
  have proj : inner ℝ x (x + y) = 1 := by
    simp [inner_add_right, x, y, EuclideanSpace.inner_single_left]
  have w : work 1 P (generate 1 P x 0) 0 = y := by
    simp [work, img, rem, start, proj]
  have run : Run 1 P x Q 1 := by
    apply generated (norm_ne_zero_iff.mp (by rw [hx]; exact one_ne_zero))
    intro j hj
    obtain rfl : j = 0 := by omega
    rw [w]
    exact norm_ne_zero_iff.mp (by rw [hy]; exact one_ne_zero)
  refine ⟨run, ?_, ?_⟩
  · rw [run.next 0 (by decide)]
    change ‖work 1 P Q 0‖⁻¹ • work 1 P Q 0 = y
    rw [work_stable (k := 0) 0 le_rfl, w, hy, inv_one, one_smul]
  · have q0 : Q 0 = x := by rw [run.start, hx, inv_one, one_smul]
    have h0 : image 1 P Q 0 = x + y := by simp [image, q0, P, x]
    simp [H, entry, coeff, rem, h0, q0, proj]

end «MSRB-krylov».FGMRES.Arnoldi
