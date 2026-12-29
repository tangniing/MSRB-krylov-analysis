module

import «MSRB-krylov»

-- Keep the first 298 requests in baseline order for Statements.lean.

#eval IO.println "\n======= FCG | Energy error and contraction (Section 4) ======="

#eval IO.println "\n--- FCG/Cholesky.lean | Corollary 4.4 | Cholesky evaluation and updates (73)-(77) ---"
#print axioms «MSRB-krylov».FCG.sqNorm_eq
#print axioms «MSRB-krylov».FCG.sqNorm_pos_iff
#print axioms «MSRB-krylov».FCG.denominator_pos
#print axioms «MSRB-krylov».FCG.factor_unit
#print axioms «MSRB-krylov».FCG.inv_solve
#print axioms «MSRB-krylov».FCG.forward_energy
#print axioms «MSRB-krylov».FCG.correction_energy
#print axioms «MSRB-krylov».FCG.galerkin_pythagoras
#print axioms «MSRB-krylov».FCG.cholesky_evaluation
#print axioms «MSRB-krylov».FCG.append_rhs
#print axioms «MSRB-krylov».FCG.append_gram
#print axioms «MSRB-krylov».FCG.extend_factor
#print axioms «MSRB-krylov».FCG.new_block_unit
#print axioms «MSRB-krylov».FCG.block_forward
#print axioms «MSRB-krylov».FCG.sqNorm_append
#print axioms «MSRB-krylov».FCG.schur_posDef
#print axioms «MSRB-krylov».FCG.incremental_update
#print axioms «MSRB-krylov».FCG.incremental_gain
#print axioms «MSRB-krylov».FCG.captured_le_total

#eval IO.println "\n--- FCG/Core.lean | Energy norms and projection ratios (57), (61), (64) ---"
#print axioms «MSRB-krylov».FCG.nonneg
#print axioms «MSRB-krylov».FCG.energyNorm_sq
#print axioms «MSRB-krylov».FCG.relativeError_sq
#print axioms «MSRB-krylov».FCG.energyRatioSq_eq

#eval IO.println "\n--- FCG/Example.lean | Theorem 4.2 | Three-dimensional example ---"
#print axioms «MSRB-krylov».FCG.Example.concrete_step
#print axioms «MSRB-krylov».FCG.Example.nontrivial

#eval IO.println "\n--- FCG/FineExample.lean | Fine correction examples (54)-(55) ---"
#print axioms «MSRB-krylov».FCG.FineExample.spd
#print axioms «MSRB-krylov».FCG.FineExample.basis_injective
#print axioms «MSRB-krylov».FCG.FineExample.project
#print axioms «MSRB-krylov».FCG.FineExample.values
#print axioms «MSRB-krylov».FCG.FineExample.valid_history
#print axioms «MSRB-krylov».FCG.FineExample.directions
#print axioms «MSRB-krylov».FCG.FineExample.better_approximation
#print axioms «MSRB-krylov».FCG.FineExample.worse_approximation

#eval IO.println "\n--- FCG/Galerkin.lean | Reduced Galerkin equations (52)-(53) ---"
#print axioms «MSRB-krylov».FCG.energyForm_apply
#print axioms «MSRB-krylov».FCG.energyForm_isSPD
#print axioms «MSRB-krylov».FCG.step_residual
#print axioms «MSRB-krylov».FCG.galerkin_test
#print axioms «MSRB-krylov».FCG.gram_posDef
#print axioms «MSRB-krylov».FCG.rom_reduced

#eval IO.println "\n--- FCG/IPCG.lean | Remark 4.3 | IPCG and FCG(1) equivalence ---"
#print axioms «MSRB-krylov».FCG.IPCG.residual_update
#print axioms «MSRB-krylov».FCG.IPCG.iterate_update
#print axioms «MSRB-krylov».FCG.IPCG.curvature_pos
#print axioms «MSRB-krylov».FCG.IPCG.next_orthogonal
#print axioms «MSRB-krylov».FCG.IPCG.work_eq
#print axioms «MSRB-krylov».FCG.IPCG.beta_eq
#print axioms «MSRB-krylov».FCG.IPCG.equivalent
#print axioms «MSRB-krylov».FCG.IPCG.search_one
#print axioms «MSRB-krylov».FCG.IPCG.to_window
#print axioms «MSRB-krylov».FCG.IPCG.same_trajectory
#print axioms «MSRB-krylov».FCG.IPCG.rom_one_step
#print axioms «MSRB-krylov».FCG.IPCG.rom_work_pos
#print axioms «MSRB-krylov».FCG.IPCG.general_one_step
#print axioms «MSRB-krylov».FCG.IPCG.work_pos_of_accuracy
#print axioms «MSRB-krylov».FCG.IPCG.alpha_eq_step
#print axioms «MSRB-krylov».FCG.IPCG.exact_identity

#eval IO.println "\n--- FCG/Identity.lean | Theorem 4.2 | Energy identities (64)-(71) ---"
#print axioms «MSRB-krylov».FCG.expand_energy
#print axioms «MSRB-krylov».FCG.cancel_energy
#print axioms «MSRB-krylov».FCG.local_one_step

#eval IO.println "\n--- FCG/Local.lean | Lemma 4.1 and Theorem 4.2 (1) | Local optimality and contraction ---"
#print axioms «MSRB-krylov».FCG.direction_mem
#print axioms «MSRB-krylov».FCG.correction_mem
#print axioms «MSRB-krylov».FCG.updated_orthogonal
#print axioms «MSRB-krylov».FCG.local_best
#print axioms «MSRB-krylov».FCG.local_minimum
#print axioms «MSRB-krylov».FCG.general_contraction
#print axioms «MSRB-krylov».FCG.general_contraction_matrix

#eval IO.println "\n--- FCG/POD.lean | Remark 4.5 | Weighted POD tail bound ---"
#print axioms «MSRB-krylov».FCG.POD.best
#print axioms «MSRB-krylov».FCG.POD.quad_nn
#print axioms «MSRB-krylov».FCG.POD.spectral_lower
#print axioms «MSRB-krylov».FCG.POD.spectral_upper
#print axioms «MSRB-krylov».FCG.POD.rescale
#print axioms «MSRB-krylov».FCG.POD.sample_sq
#print axioms «MSRB-krylov».FCG.POD.parseval
#print axioms «MSRB-krylov».FCG.POD.tail_identity
#print axioms «MSRB-krylov».FCG.POD.tail_sum
#print axioms «MSRB-krylov».FCG.POD.local_bound
#print axioms «MSRB-krylov».FCG.POD.gamma_ge
#print axioms «MSRB-krylov».FCG.POD.delta_sq
#print axioms «MSRB-krylov».FCG.POD.pod_tail_bound
#print axioms «MSRB-krylov».FCG.POD.accuracy_test

#eval IO.println "\n--- FCG/Theorem.lean | Theorem 4.2 (2) | Exact contraction (63)-(64) ---"
#print axioms «MSRB-krylov».FCG.one_step_reduced
#print axioms «MSRB-krylov».FCG.one_step_rom
#print axioms «MSRB-krylov».FCG.exact_identity
#print axioms «MSRB-krylov».FCG.one_step_bounds
#print axioms «MSRB-krylov».FCG.OneStep.strict_gain
#print axioms «MSRB-krylov».FCG.OneStep.zero_ratio_iff
#print axioms «MSRB-krylov».FCG.first_step

#eval IO.println "\n--- FCG/TwoLevel.lean | Two-level correction and energy gain (54)-(55) ---"
#print axioms «MSRB-krylov».FCG.TwoLevel.gain
#print axioms «MSRB-krylov».FCG.TwoLevel.improves_iff
#print axioms «MSRB-krylov».FCG.TwoLevel.tie_iff
#print axioms «MSRB-krylov».FCG.TwoLevel.relative_iff
#print axioms «MSRB-krylov».FCG.TwoLevel.damping_iff
#print axioms «MSRB-krylov».FCG.TwoLevel.optimal_gap
#print axioms «MSRB-krylov».FCG.TwoLevel.step_energy
#print axioms «MSRB-krylov».FCG.TwoLevel.fcg_iff
#print axioms «MSRB-krylov».FCG.TwoLevel.window_iff
#print axioms «MSRB-krylov».FCG.TwoLevel.multiplicative
#print axioms «MSRB-krylov».FCG.TwoLevel.complement
#print axioms «MSRB-krylov».FCG.TwoLevel.fine_orthogonal
#print axioms «MSRB-krylov».FCG.TwoLevel.coarse_orthogonal
#print axioms «MSRB-krylov».FCG.TwoLevel.residual_work
#print axioms «MSRB-krylov».FCG.TwoLevel.fine_work
#print axioms «MSRB-krylov».FCG.TwoLevel.approximation_iff
#print axioms «MSRB-krylov».FCG.TwoLevel.computable_gain

#eval IO.println "\n--- FCG/Window.lean | Lemma 4.1 | Retained directions in Algorithms 3 and 4 ---"
#print axioms «MSRB-krylov».FCG.searchDir_zero
#print axioms «MSRB-krylov».FCG.retainedIndices_succ
#print axioms «MSRB-krylov».FCG.searchDir_orthogonal
#print axioms «MSRB-krylov».FCG.retained_orthogonal
#print axioms «MSRB-krylov».FCG.current_orthogonal
#print axioms «MSRB-krylov».FCG.window_orthogonal

#eval IO.println "\n======= FGMRES | Residual bounds and accuracy (Sections 2 and 3) ======="

#eval IO.println "\n--- FGMRES/Accuracy.lean | Corollary 3.2 | Accuracy criterion (23) ---"
#print axioms «MSRB-krylov».FGMRES.prev_le_ffom
#print axioms «MSRB-krylov».FGMRES.denominators_pos
#print axioms «MSRB-krylov».FGMRES.ratio_of_bound
#print axioms «MSRB-krylov».FGMRES.accuracy_criterion
#print axioms «MSRB-krylov».FGMRES.accuracy_criterion_matrix
#print axioms «MSRB-krylov».FGMRES.first_step_criterion

#eval IO.println "\n--- FGMRES/Arnoldi.lean | Algorithm 1 | Flexible Arnoldi decomposition (17) ---"
#print axioms «MSRB-krylov».FGMRES.Arnoldi.expansion
#print axioms «MSRB-krylov».FGMRES.Arnoldi.orthogonal
#print axioms «MSRB-krylov».FGMRES.Arnoldi.unit
#print axioms «MSRB-krylov».FGMRES.Arnoldi.pair
#print axioms «MSRB-krylov».FGMRES.Arnoldi.orthonormal
#print axioms «MSRB-krylov».FGMRES.Arnoldi.column
#print axioms «MSRB-krylov».FGMRES.Arnoldi.subdiag
#print axioms «MSRB-krylov».FGMRES.Arnoldi.decomposition
#print axioms «MSRB-krylov».FGMRES.Arnoldi.split
#print axioms «MSRB-krylov».FGMRES.Arnoldi.initial
#print axioms «MSRB-krylov».FGMRES.Arnoldi.bound
#print axioms «MSRB-krylov».FGMRES.Arnoldi.criterion
#print axioms «MSRB-krylov».FGMRES.Arnoldi.rem_congr
#print axioms «MSRB-krylov».FGMRES.Arnoldi.stable
#print axioms «MSRB-krylov».FGMRES.Arnoldi.work_stable
#print axioms «MSRB-krylov».FGMRES.Arnoldi.generated
#print axioms «MSRB-krylov».FGMRES.Arnoldi.generated_decomposition

#eval IO.println "\n--- FGMRES/Offline.lean | Remark 3.3 | Offline updates and sample certification ---"
#print axioms «MSRB-krylov».FGMRES.inverse_update
#print axioms «MSRB-krylov».FGMRES.defect_representation
#print axioms «MSRB-krylov».FGMRES.affine_assembly
#print axioms «MSRB-krylov».FGMRES.evaluated_reduction

#eval IO.println "\n--- FGMRES/OneStep.lean | Proposition 3.1 | One-step residual bound (19)-(22) ---"
#print axioms «MSRB-krylov».FGMRES.ffom_solve
#print axioms «MSRB-krylov».FGMRES.fgResidual_attained
#print axioms «MSRB-krylov».FGMRES.fg_minimal
#print axioms «MSRB-krylov».FGMRES.ffom_collinear
#print axioms «MSRB-krylov».FGMRES.bound_of_minimal
#print axioms «MSRB-krylov».FGMRES.one_step_bound
#print axioms «MSRB-krylov».FGMRES.first_step
#print axioms «MSRB-krylov».FGMRES.one_step_bound_matrix

#eval IO.println "\n--- FGMRES/Residuals.lean | Algorithm 1 | FGMRES and FFOM residuals (18)-(23) ---"
#print axioms «MSRB-krylov».FGMRES.Arnoldi.synth
#print axioms «MSRB-krylov».FGMRES.Arnoldi.append_trial
#print axioms «MSRB-krylov».FGMRES.Arnoldi.bottom
#print axioms «MSRB-krylov».FGMRES.Arnoldi.unnormalized
#print axioms «MSRB-krylov».FGMRES.Arnoldi.residual_split
#print axioms «MSRB-krylov».FGMRES.Arnoldi.perp
#print axioms «MSRB-krylov».FGMRES.Arnoldi.galerkin_iff
#print axioms «MSRB-krylov».FGMRES.Arnoldi.norm_eq
#print axioms «MSRB-krylov».FGMRES.Arnoldi.ffom_vector
#print axioms «MSRB-krylov».FGMRES.Arnoldi.ffom_scalar
#print axioms «MSRB-krylov».FGMRES.Arnoldi.ffom_formula
#print axioms «MSRB-krylov».FGMRES.Arnoldi.full_minimum
#print axioms «MSRB-krylov».FGMRES.Arnoldi.argmin_iff
#print axioms «MSRB-krylov».FGMRES.Arnoldi.least_squares
#print axioms «MSRB-krylov».FGMRES.Arnoldi.computed_norm
#print axioms «MSRB-krylov».FGMRES.Arnoldi.returned_norm
#print axioms «MSRB-krylov».FGMRES.Arnoldi.happy_breakdown
#print axioms «MSRB-krylov».FGMRES.Arnoldi.ffom_direction
#print axioms «MSRB-krylov».FGMRES.Arnoldi.breakdown_iff
#print axioms «MSRB-krylov».FGMRES.Arnoldi.reported_bound
#print axioms «MSRB-krylov».FGMRES.Arnoldi.scalar_bound

#eval IO.println "\n======= RTE | Sweep-free transport estimates (Section 3.3) ======="

#eval IO.println "\n--- RTE/CellVolume.lean | Remark 3.7 | Diamond and weighted diamond difference ---"
#print axioms «MSRB-krylov».RTE.Cell.telescope
#print axioms «MSRB-krylov».RTE.Cell.assemble
#print axioms «MSRB-krylov».RTE.Cell.diamond_identity
#print axioms «MSRB-krylov».RTE.Cell.wdd
#print axioms «MSRB-krylov».RTE.Cell.dd
#print axioms «MSRB-krylov».RTE.Cell.matrix_energy
#print axioms «MSRB-krylov».RTE.Cell.scale_sub
#print axioms «MSRB-krylov».RTE.Cell.scale_dot
#print axioms «MSRB-krylov».RTE.Cell.scaled_energy
#print axioms «MSRB-krylov».RTE.Cell.scale_average
#print axioms «MSRB-krylov».RTE.Cell.enclosure
#print axioms «MSRB-krylov».RTE.Cell.sweep_free
#print axioms «MSRB-krylov».RTE.Cell.streaming_nonneg
#print axioms «MSRB-krylov».RTE.Cell.coercivity
#print axioms «MSRB-krylov».RTE.Cell.zero_streaming
#print axioms «MSRB-krylov».RTE.Cell.norm_conversion
#print axioms «MSRB-krylov».RTE.Cell.euclidean_sweep_free

#eval IO.println "\n--- RTE/Characteristics.lean | Remark 3.7 | Step characteristics ---"
#print axioms «MSRB-krylov».RTE.Cell.ray_ode
#print axioms «MSRB-krylov».RTE.Cell.ray_estimate
#print axioms «MSRB-krylov».RTE.Cell.face_estimate
#print axioms «MSRB-krylov».RTE.Cell.cell_estimate
#print axioms «MSRB-krylov».RTE.Cell.step_characteristics

#eval IO.println "\n--- RTE/Comparison.lean | Remark 3.6 | Comparison with the triangle bound ---"
#print axioms «MSRB-krylov».RTE.inverse_gap
#print axioms «MSRB-krylov».RTE.inverse_comparison
#print axioms «MSRB-krylov».RTE.triangle_nonneg
#print axioms «MSRB-krylov».RTE.comparison_gap
#print axioms «MSRB-krylov».RTE.delta_le_triangle
#print axioms «MSRB-krylov».RTE.strict_iff
#print axioms «MSRB-krylov».RTE.equality_iff
#print axioms «MSRB-krylov».RTE.uniform_eq
#print axioms «MSRB-krylov».RTE.center_zero_iff
#print axioms «MSRB-krylov».RTE.strict_source_iff

#eval IO.println "\n--- RTE/SweepFree.lean | Lemma 3.4 and Theorem 3.5 | Enclosure and defect bound ---"
#print axioms «MSRB-krylov».RTE.sym_form
#print axioms «MSRB-krylov».RTE.l2_sq
#print axioms «MSRB-krylov».RTE.quad_nonneg
#print axioms «MSRB-krylov».RTE.weighted_sq
#print axioms «MSRB-krylov».RTE.symmetry
#print axioms «MSRB-krylov».RTE.quad_sub
#print axioms «MSRB-krylov».RTE.transport_isUnit
#print axioms «MSRB-krylov».RTE.solve
#print axioms «MSRB-krylov».RTE.center_eq
#print axioms «MSRB-krylov».RTE.directional
#print axioms «MSRB-krylov».RTE.average_bound
#print axioms «MSRB-krylov».RTE.weighted_enclosure
#print axioms «MSRB-krylov».RTE.dual_cauchy
#print axioms «MSRB-krylov».RTE.euclidean_bound
#print axioms «MSRB-krylov».RTE.distance_sq
#print axioms «MSRB-krylov».RTE.flux_sub
#print axioms «MSRB-krylov».RTE.defect_eq
#print axioms «MSRB-krylov».RTE.sweep_free_bound
#print axioms «MSRB-krylov».RTE.two_solves
#print axioms «MSRB-krylov».RTE.delta_zero
#print axioms «MSRB-krylov».RTE.flux_apply
#print axioms «MSRB-krylov».RTE.coeff_solve
#print axioms «MSRB-krylov».RTE.sweep_free_rom
#print axioms «MSRB-krylov».RTE.coercive_of_psd
#print axioms «MSRB-krylov».RTE.lower_of_psd
#print axioms «MSRB-krylov».RTE.weighted_enclosure_matrix
#print axioms «MSRB-krylov».RTE.sweep_free_bound_matrix

#eval IO.println "\n--- RTE/UpwindDG.lean | Upwind DG coercivity (35) and defect bound (44) ---"
#print axioms «MSRB-krylov».RTE.DG.green_sum
#print axioms «MSRB-krylov».RTE.DG.rank_one
#print axioms «MSRB-krylov».RTE.DG.transpose_form
#print axioms «MSRB-krylov».RTE.DG.volume
#print axioms «MSRB-krylov».RTE.DG.face
#print axioms «MSRB-krylov».RTE.DG.energy
#print axioms «MSRB-krylov».RTE.DG.hermitian
#print axioms «MSRB-krylov».RTE.DG.streaming_psd
#print axioms «MSRB-krylov».RTE.DG.mass_transpose
#print axioms «MSRB-krylov».RTE.DG.mass_form
#print axioms «MSRB-krylov».RTE.DG.mass_lower
#print axioms «MSRB-krylov».RTE.DG.reaction
#print axioms «MSRB-krylov».RTE.DG.balance
#print axioms «MSRB-krylov».RTE.DG.coercivity
#print axioms «MSRB-krylov».RTE.DG.sweep_free

#eval IO.println "\n======= Rank selection | POD tolerances and stopping rules ======="

#eval IO.println "\n--- Selection/FCG.lean | FCG indicator and nested spaces (72) ---"
#print axioms «MSRB-krylov».Selection.rom_mono
#print axioms «MSRB-krylov».Selection.exact_space
#print axioms «MSRB-krylov».Selection.undo_scaling
#print axioms «MSRB-krylov».Selection.worst_mono
#print axioms «MSRB-krylov».Selection.worst_zero
#print axioms «MSRB-krylov».Selection.fcg_success
#print axioms «MSRB-krylov».Selection.accepted_step
#print axioms «MSRB-krylov».Selection.span_of_zero_tail

#eval IO.println "\n--- Selection/Loop.lean | Algorithm 2 | Acceptance and termination ---"
#print axioms «MSRB-krylov».Selection.certified_iff
#print axioms «MSRB-krylov».Selection.exhausted_iff
#print axioms «MSRB-krylov».Selection.unavailable
#print axioms «MSRB-krylov».Selection.terminates
#print axioms «MSRB-krylov».Selection.first_stop
#print axioms «MSRB-krylov».Selection.first_rank
#print axioms «MSRB-krylov».Selection.full_success
#print axioms «MSRB-krylov».Selection.empty_set
#print axioms «MSRB-krylov».Selection.max_iff
#print axioms «MSRB-krylov».Selection.reduction
#print axioms «MSRB-krylov».Selection.zero_stop
#print axioms «MSRB-krylov».Selection.guarded_iff
#print axioms «MSRB-krylov».Selection.missing_stops
#print axioms «MSRB-krylov».Selection.exact_correction

#eval IO.println "\n--- Selection/Nonmonotone.lean | Counterexample | FGMRES indicators (24), (51) ---"
#print axioms «MSRB-krylov».Selection.Counterexample.coercive
#print axioms «MSRB-krylov».Selection.Counterexample.units
#print axioms «MSRB-krylov».Selection.Counterexample.nested
#print axioms «MSRB-krylov».Selection.Counterexample.reduced
#print axioms «MSRB-krylov».Selection.Counterexample.corrections
#print axioms «MSRB-krylov».Selection.Counterexample.apply_L
#print axioms «MSRB-krylov».Selection.Counterexample.exact
#print axioms «MSRB-krylov».Selection.Counterexample.defects
#print axioms «MSRB-krylov».Selection.Counterexample.defect_sq
#print axioms «MSRB-krylov».Selection.Counterexample.delta_eq
#print axioms «MSRB-krylov».Selection.Counterexample.delta_sq
#print axioms «MSRB-krylov».Selection.Counterexample.both_increase
#print axioms «MSRB-krylov».Selection.Counterexample.normalized_columns
#print axioms «MSRB-krylov».Selection.Counterexample.included
#print axioms «MSRB-krylov».Selection.Counterexample.covariance
#print axioms «MSRB-krylov».Selection.Counterexample.masses
#print axioms «MSRB-krylov».Selection.Counterexample.pick_at
#print axioms «MSRB-krylov».Selection.Counterexample.rank_path
#print axioms «MSRB-krylov».Selection.Counterexample.full_exact

#eval IO.println "\n--- Selection/Rank.lean | POD rank and tolerance (7) ---"
#print axioms «MSRB-krylov».Selection.mass_nonneg
#print axioms «MSRB-krylov».Selection.mass_mono
#print axioms «MSRB-krylov».Selection.exists_rank
#print axioms «MSRB-krylov».Selection.selected
#print axioms «MSRB-krylov».Selection.minimal
#print axioms «MSRB-krylov».Selection.fraction_iff
#print axioms «MSRB-krylov».Selection.zero_rank
#print axioms «MSRB-krylov».Selection.positive_rank
#print axioms «MSRB-krylov».Selection.tighter
#print axioms «MSRB-krylov».Selection.rank_le
#print axioms «MSRB-krylov».Selection.full_mass
#print axioms «MSRB-krylov».Selection.gap
#print axioms «MSRB-krylov».Selection.trailing_zero
#print axioms «MSRB-krylov».Selection.rank_of_support
#print axioms «MSRB-krylov».Selection.tol_step
#print axioms «MSRB-krylov».Selection.candidates_mono
#print axioms «MSRB-krylov».Selection.cap
#print axioms «MSRB-krylov».Selection.reaches

#eval IO.println "\n======= PaperLib | Additional results for FCG and FGMRES ======="

#eval IO.println "\n--- FCG/Canonical.lean | Corollary 4.4 | Reduced solve and Cholesky factor ---"
#print axioms «MSRB-krylov».FCG.reduced_unique
#print axioms «MSRB-krylov».FCG.canonical_evaluation

#eval IO.println "\n--- FCG/Weighted.lean | Remark 4.5 | Weighted POD from a thin SVD ---"
#print axioms «MSRB-krylov».FCG.POD.column_energy
#print axioms «MSRB-krylov».FCG.POD.head_gram
#print axioms «MSRB-krylov».FCG.POD.weighted_data
#print axioms «MSRB-krylov».FCG.POD.canonical_data
#print axioms «MSRB-krylov».FCG.POD.canonical_pod_bound

#eval IO.println "\n--- FGMRES/PaperLib.lean | Algorithm 1 | Flexible Arnoldi and least squares ---"
#print axioms «MSRB-krylov».FGMRES.Arnoldi.initial_vector
#print axioms «MSRB-krylov».FGMRES.Arnoldi.initial_coefficients
#print axioms «MSRB-krylov».FGMRES.Arnoldi.paperlib_relation
#print axioms «MSRB-krylov».FGMRES.Arnoldi.paperlib_norm
#print axioms «MSRB-krylov».FGMRES.Arnoldi.paperlib_minimal

#eval IO.println "\n--- FGMRES/Residuals.lean | Algorithm 1 | Arnoldi Gram matrix ---"
#print axioms «MSRB-krylov».FGMRES.Arnoldi.gram_arnoldi

#eval IO.println "\n--- Assembly, selection and concrete examples ---"

#eval IO.println "\n--- FCG/Galerkin.lean ---"
#print axioms «MSRB-krylov».FCG.romError_zero

#eval IO.println "\n--- FCG/IPCG.lean ---"
#print axioms «MSRB-krylov».FCG.IPCG.regular_example

#eval IO.println "\n--- FCG/POD.lean ---"
#print axioms «MSRB-krylov».FCG.POD.normalized_zero

#eval IO.println "\n--- FGMRES/Example.lean ---"
#print axioms «MSRB-krylov».FGMRES.Arnoldi.shear_run

#eval IO.println "\n--- RTE/Assembly.lean ---"
#print axioms «MSRB-krylov».RTE.snapshot_average
#print axioms «MSRB-krylov».RTE.signed_defect
#print axioms «MSRB-krylov».RTE.assembled_bound

#eval IO.println "\n--- RTE/Characteristics.lean ---"
#print axioms «MSRB-krylov».RTE.Cell.slab_example

#eval IO.println "\n--- RTE/UpwindDG.lean ---"
#print axioms «MSRB-krylov».RTE.DG.unit_cell

#eval IO.println "\n--- Selection/FCG.lean ---"
#print axioms «MSRB-krylov».Selection.selected_galerkin

#eval IO.println "\n--- RTE/UpwindDG.lean | General spatial bases (35), (44) ---"
#print axioms «MSRB-krylov».RTE.DG.mass_hermitian
#print axioms «MSRB-krylov».RTE.DG.total_hermitian
#print axioms «MSRB-krylov».RTE.DG.total_const
#print axioms «MSRB-krylov».RTE.DG.total_order
#print axioms «MSRB-krylov».RTE.DG.reaction_general
#print axioms «MSRB-krylov».RTE.DG.total_of_mass_bound
#print axioms «MSRB-krylov».RTE.DG.coercivity_of_lower
#print axioms «MSRB-krylov».RTE.DG.le_minEigenvalue_iff
#print axioms «MSRB-krylov».RTE.DG.gershgorin_row_sum
#print axioms «MSRB-krylov».RTE.DG.gershgorin_le_min
#print axioms «MSRB-krylov».RTE.DG.gershgorin_diagonal
#print axioms «MSRB-krylov».RTE.DG.minEigenvalue_diagonal
#print axioms «MSRB-krylov».RTE.DG.orthonormal_bound
#print axioms «MSRB-krylov».RTE.DG.mass_min_bound
#print axioms «MSRB-krylov».RTE.DG.combined_bound
#print axioms «MSRB-krylov».RTE.DG.coercivity_general
#print axioms «MSRB-krylov».RTE.DG.sweep_free_general
#print axioms «MSRB-krylov».RTE.DG.unnormalized_q1
