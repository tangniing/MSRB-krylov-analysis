# Theorem index

References follow the [35-page manuscript](formalization.yaml) dated December 26, 2026. This index lists all 339 explicit theorem declarations in the 31 proof modules, in source order. Use the fully qualified name with Lean’s `#check` command. GitHub links include line numbers.

## MSRB-krylov/FCG/Canonical.lean

Corollary 4.4 — Existence and uniqueness of the reduced solve and a canonical Cholesky factor.

- [`«MSRB-krylov».FCG.reduced_unique`](MSRB-krylov/FCG/Canonical.lean#L19)
- [`«MSRB-krylov».FCG.canonical_evaluation`](MSRB-krylov/FCG/Canonical.lean#L26)

## MSRB-krylov/FCG/Cholesky.lean

Corollary 4.4, (73)–(77) — Convert the correction energy to a squared forward-solve norm. The second part extends the factor while keeping the old basis columns fixed.

- [`«MSRB-krylov».FCG.sqNorm_eq`](MSRB-krylov/FCG/Cholesky.lean#L22)
- [`«MSRB-krylov».FCG.sqNorm_pos_iff`](MSRB-krylov/FCG/Cholesky.lean#L27)
- [`«MSRB-krylov».FCG.denominator_pos`](MSRB-krylov/FCG/Cholesky.lean#L31)
- [`«MSRB-krylov».FCG.factor_unit`](MSRB-krylov/FCG/Cholesky.lean#L36)
- [`«MSRB-krylov».FCG.inv_solve`](MSRB-krylov/FCG/Cholesky.lean#L41)
- [`«MSRB-krylov».FCG.forward_energy`](MSRB-krylov/FCG/Cholesky.lean#L45)
- [`«MSRB-krylov».FCG.correction_energy`](MSRB-krylov/FCG/Cholesky.lean#L56)
- [`«MSRB-krylov».FCG.galerkin_pythagoras`](MSRB-krylov/FCG/Cholesky.lean#L72)
- [`«MSRB-krylov».FCG.cholesky_evaluation`](MSRB-krylov/FCG/Cholesky.lean#L90)
- [`«MSRB-krylov».FCG.append_rhs`](MSRB-krylov/FCG/Cholesky.lean#L111)
- [`«MSRB-krylov».FCG.append_gram`](MSRB-krylov/FCG/Cholesky.lean#L117)
- [`«MSRB-krylov».FCG.extend_factor`](MSRB-krylov/FCG/Cholesky.lean#L125)
- [`«MSRB-krylov».FCG.new_block_unit`](MSRB-krylov/FCG/Cholesky.lean#L136)
- [`«MSRB-krylov».FCG.block_forward`](MSRB-krylov/FCG/Cholesky.lean#L145)
- [`«MSRB-krylov».FCG.sqNorm_append`](MSRB-krylov/FCG/Cholesky.lean#L154)
- [`«MSRB-krylov».FCG.schur_posDef`](MSRB-krylov/FCG/Cholesky.lean#L162)
- [`«MSRB-krylov».FCG.incremental_update`](MSRB-krylov/FCG/Cholesky.lean#L198)
- [`«MSRB-krylov».FCG.incremental_gain`](MSRB-krylov/FCG/Cholesky.lean#L223)
- [`«MSRB-krylov».FCG.captured_le_total`](MSRB-krylov/FCG/Cholesky.lean#L251)

## MSRB-krylov/FCG/Core.lean

(57), (61), (64) — Define the energy geometry, step length and squared projection ratio shared by the abstract and matrix proofs.

- [`«MSRB-krylov».FCG.nonneg`](MSRB-krylov/FCG/Core.lean#L47)
- [`«MSRB-krylov».FCG.energyNorm_sq`](MSRB-krylov/FCG/Core.lean#L52)
- [`«MSRB-krylov».FCG.relativeError_sq`](MSRB-krylov/FCG/Core.lean#L55)
- [`«MSRB-krylov».FCG.energyRatioSq_eq`](MSRB-krylov/FCG/Core.lean#L59)

## MSRB-krylov/FCG/Example.lean

Theorem 4.2 — Check strict improvement on a three-dimensional trajectory with one retained direction.

- [`«MSRB-krylov».FCG.Example.concrete_step`](MSRB-krylov/FCG/Example.lean#L37)
- [`«MSRB-krylov».FCG.Example.nontrivial`](MSRB-krylov/FCG/Example.lean#L85)

## MSRB-krylov/FCG/FineExample.lean

(54)–(55) — Test two different comparisons on explicit vectors to distinguish correction quality from the final energy error.

- [`«MSRB-krylov».FCG.FineExample.spd`](MSRB-krylov/FCG/FineExample.lean#L43)
- [`«MSRB-krylov».FCG.FineExample.basis_injective`](MSRB-krylov/FCG/FineExample.lean#L47)
- [`«MSRB-krylov».FCG.FineExample.project`](MSRB-krylov/FCG/FineExample.lean#L53)
- [`«MSRB-krylov».FCG.FineExample.values`](MSRB-krylov/FCG/FineExample.lean#L64)
- [`«MSRB-krylov».FCG.FineExample.valid_history`](MSRB-krylov/FCG/FineExample.lean#L72)
- [`«MSRB-krylov».FCG.FineExample.directions`](MSRB-krylov/FCG/FineExample.lean#L80)
- [`«MSRB-krylov».FCG.FineExample.better_approximation`](MSRB-krylov/FCG/FineExample.lean#L89)
- [`«MSRB-krylov».FCG.FineExample.worse_approximation`](MSRB-krylov/FCG/FineExample.lean#L97)

## MSRB-krylov/FCG/Galerkin.lean

(52)–(53) — Derive energy orthogonality from the reduced equation and connect it to the inverse formula.

- [`«MSRB-krylov».FCG.energyForm_apply`](MSRB-krylov/FCG/Galerkin.lean#L28)
- [`«MSRB-krylov».FCG.energyForm_isSPD`](MSRB-krylov/FCG/Galerkin.lean#L31)
- [`«MSRB-krylov».FCG.step_residual`](MSRB-krylov/FCG/Galerkin.lean#L42)
- [`«MSRB-krylov».FCG.galerkin_test`](MSRB-krylov/FCG/Galerkin.lean#L47)
- [`«MSRB-krylov».FCG.gram_posDef`](MSRB-krylov/FCG/Galerkin.lean#L63)
- [`«MSRB-krylov».FCG.rom_reduced`](MSRB-krylov/FCG/Galerkin.lean#L70)
- [`«MSRB-krylov».FCG.romError_zero`](MSRB-krylov/FCG/Galerkin.lean#L86)

## MSRB-krylov/FCG/IPCG.lean

Remark 4.3 — Match the residual-difference recurrence to one retained direction and transfer the contraction results.

- [`«MSRB-krylov».FCG.IPCG.residual_update`](MSRB-krylov/FCG/IPCG.lean#L83)
- [`«MSRB-krylov».FCG.IPCG.iterate_update`](MSRB-krylov/FCG/IPCG.lean#L88)
- [`«MSRB-krylov».FCG.IPCG.curvature_pos`](MSRB-krylov/FCG/IPCG.lean#L93)
- [`«MSRB-krylov».FCG.IPCG.next_orthogonal`](MSRB-krylov/FCG/IPCG.lean#L99)
- [`«MSRB-krylov».FCG.IPCG.work_eq`](MSRB-krylov/FCG/IPCG.lean#L107)
- [`«MSRB-krylov».FCG.IPCG.beta_eq`](MSRB-krylov/FCG/IPCG.lean#L123)
- [`«MSRB-krylov».FCG.IPCG.equivalent`](MSRB-krylov/FCG/IPCG.lean#L134)
- [`«MSRB-krylov».FCG.IPCG.search_one`](MSRB-krylov/FCG/IPCG.lean#L153)
- [`«MSRB-krylov».FCG.IPCG.to_window`](MSRB-krylov/FCG/IPCG.lean#L164)
- [`«MSRB-krylov».FCG.IPCG.same_trajectory`](MSRB-krylov/FCG/IPCG.lean#L177)
- [`«MSRB-krylov».FCG.IPCG.rom_one_step`](MSRB-krylov/FCG/IPCG.lean#L212)
- [`«MSRB-krylov».FCG.IPCG.rom_work_pos`](MSRB-krylov/FCG/IPCG.lean#L220)
- [`«MSRB-krylov».FCG.IPCG.general_one_step`](MSRB-krylov/FCG/IPCG.lean#L231)
- [`«MSRB-krylov».FCG.IPCG.work_pos_of_accuracy`](MSRB-krylov/FCG/IPCG.lean#L250)
- [`«MSRB-krylov».FCG.IPCG.alpha_eq_step`](MSRB-krylov/FCG/IPCG.lean#L271)
- [`«MSRB-krylov».FCG.IPCG.exact_identity`](MSRB-krylov/FCG/IPCG.lean#L276)
- [`«MSRB-krylov».FCG.IPCG.regular_example`](MSRB-krylov/FCG/IPCG.lean#L290)

## MSRB-krylov/FCG/Identity.lean

(64)–(71) — Separate the energy algebra from the induction over the history of search directions.

- [`«MSRB-krylov».FCG.expand_energy`](MSRB-krylov/FCG/Identity.lean#L47)
- [`«MSRB-krylov».FCG.cancel_energy`](MSRB-krylov/FCG/Identity.lean#L55)
- [`«MSRB-krylov».FCG.local_one_step`](MSRB-krylov/FCG/Identity.lean#L63)

## MSRB-krylov/FCG/Local.lean

Lemma 4.1 and (62) — Prove local optimality and contraction for a general preconditioner under the relative error hypothesis.

- [`«MSRB-krylov».FCG.direction_mem`](MSRB-krylov/FCG/Local.lean#L22)
- [`«MSRB-krylov».FCG.correction_mem`](MSRB-krylov/FCG/Local.lean#L26)
- [`«MSRB-krylov».FCG.updated_orthogonal`](MSRB-krylov/FCG/Local.lean#L45)
- [`«MSRB-krylov».FCG.local_best`](MSRB-krylov/FCG/Local.lean#L61)
- [`«MSRB-krylov».FCG.local_minimum`](MSRB-krylov/FCG/Local.lean#L92)
- [`«MSRB-krylov».FCG.general_contraction`](MSRB-krylov/FCG/Local.lean#L101)
- [`«MSRB-krylov».FCG.general_contraction_matrix`](MSRB-krylov/FCG/Local.lean#L140)

## MSRB-krylov/FCG/POD.lean

Remark 4.5 — Pass from a weighted decomposition to a uniform bound on individual nonzero training errors.

- [`«MSRB-krylov».FCG.POD.normalized_zero`](MSRB-krylov/FCG/POD.lean#L26)
- [`«MSRB-krylov».FCG.POD.best`](MSRB-krylov/FCG/POD.lean#L30)
- [`«MSRB-krylov».FCG.POD.quad_nn`](MSRB-krylov/FCG/POD.lean#L47)
- [`«MSRB-krylov».FCG.POD.spectral_lower`](MSRB-krylov/FCG/POD.lean#L50)
- [`«MSRB-krylov».FCG.POD.spectral_upper`](MSRB-krylov/FCG/POD.lean#L56)
- [`«MSRB-krylov».FCG.POD.rescale`](MSRB-krylov/FCG/POD.lean#L63)
- [`«MSRB-krylov».FCG.POD.sample_sq`](MSRB-krylov/FCG/POD.lean#L78)
- [`«MSRB-krylov».FCG.POD.parseval`](MSRB-krylov/FCG/POD.lean#L100)
- [`«MSRB-krylov».FCG.POD.tail_identity`](MSRB-krylov/FCG/POD.lean#L110)
- [`«MSRB-krylov».FCG.POD.tail_sum`](MSRB-krylov/FCG/POD.lean#L136)
- [`«MSRB-krylov».FCG.POD.local_bound`](MSRB-krylov/FCG/POD.lean#L142)
- [`«MSRB-krylov».FCG.POD.gamma_ge`](MSRB-krylov/FCG/POD.lean#L159)
- [`«MSRB-krylov».FCG.POD.delta_sq`](MSRB-krylov/FCG/POD.lean#L163)
- [`«MSRB-krylov».FCG.POD.pod_tail_bound`](MSRB-krylov/FCG/POD.lean#L171)
- [`«MSRB-krylov».FCG.POD.accuracy_test`](MSRB-krylov/FCG/POD.lean#L195)

## MSRB-krylov/FCG/Theorem.lean

Theorem 4.2, (63)–(64) — Combine window orthogonality with Galerkin optimality. Start at exact_identity for the paper formula.

- [`«MSRB-krylov».FCG.one_step_reduced`](MSRB-krylov/FCG/Theorem.lean#L34)
- [`«MSRB-krylov».FCG.one_step_rom`](MSRB-krylov/FCG/Theorem.lean#L51)
- [`«MSRB-krylov».FCG.exact_identity`](MSRB-krylov/FCG/Theorem.lean#L58)
- [`«MSRB-krylov».FCG.one_step_bounds`](MSRB-krylov/FCG/Theorem.lean#L72)
- [`«MSRB-krylov».FCG.OneStep.strict_gain`](MSRB-krylov/FCG/Theorem.lean#L94)
- [`«MSRB-krylov».FCG.OneStep.zero_ratio_iff`](MSRB-krylov/FCG/Theorem.lean#L100)
- [`«MSRB-krylov».FCG.first_step`](MSRB-krylov/FCG/Theorem.lean#L105)

## MSRB-krylov/FCG/TwoLevel.lean

(54)–(55) — Expand the energy difference for a fine solve followed by a reduced solve. Compare optimized steps separately.

- [`«MSRB-krylov».FCG.TwoLevel.gain`](MSRB-krylov/FCG/TwoLevel.lean#L19)
- [`«MSRB-krylov».FCG.TwoLevel.improves_iff`](MSRB-krylov/FCG/TwoLevel.lean#L25)
- [`«MSRB-krylov».FCG.TwoLevel.tie_iff`](MSRB-krylov/FCG/TwoLevel.lean#L33)
- [`«MSRB-krylov».FCG.TwoLevel.relative_iff`](MSRB-krylov/FCG/TwoLevel.lean#L41)
- [`«MSRB-krylov».FCG.TwoLevel.damping_iff`](MSRB-krylov/FCG/TwoLevel.lean#L46)
- [`«MSRB-krylov».FCG.TwoLevel.optimal_gap`](MSRB-krylov/FCG/TwoLevel.lean#L54)
- [`«MSRB-krylov».FCG.TwoLevel.step_energy`](MSRB-krylov/FCG/TwoLevel.lean#L65)
- [`«MSRB-krylov».FCG.TwoLevel.fcg_iff`](MSRB-krylov/FCG/TwoLevel.lean#L72)
- [`«MSRB-krylov».FCG.TwoLevel.window_iff`](MSRB-krylov/FCG/TwoLevel.lean#L79)
- [`«MSRB-krylov».FCG.TwoLevel.multiplicative`](MSRB-krylov/FCG/TwoLevel.lean#L101)
- [`«MSRB-krylov».FCG.TwoLevel.complement`](MSRB-krylov/FCG/TwoLevel.lean#L105)
- [`«MSRB-krylov».FCG.TwoLevel.fine_orthogonal`](MSRB-krylov/FCG/TwoLevel.lean#L112)
- [`«MSRB-krylov».FCG.TwoLevel.coarse_orthogonal`](MSRB-krylov/FCG/TwoLevel.lean#L118)
- [`«MSRB-krylov».FCG.TwoLevel.residual_work`](MSRB-krylov/FCG/TwoLevel.lean#L124)
- [`«MSRB-krylov».FCG.TwoLevel.fine_work`](MSRB-krylov/FCG/TwoLevel.lean#L130)
- [`«MSRB-krylov».FCG.TwoLevel.approximation_iff`](MSRB-krylov/FCG/TwoLevel.lean#L138)
- [`«MSRB-krylov».FCG.TwoLevel.computable_gain`](MSRB-krylov/FCG/TwoLevel.lean#L144)

## MSRB-krylov/FCG/Weighted.lean

Remark 4.5 — Construct the weighted POD tail from an ordered thin SVD.

- [`«MSRB-krylov».FCG.POD.column_energy`](MSRB-krylov/FCG/Weighted.lean#L18)
- [`«MSRB-krylov».FCG.POD.head_gram`](MSRB-krylov/FCG/Weighted.lean#L26)
- [`«MSRB-krylov».FCG.POD.weighted_data`](MSRB-krylov/FCG/Weighted.lean#L63)
- [`«MSRB-krylov».FCG.POD.canonical_data`](MSRB-krylov/FCG/Weighted.lean#L88)
- [`«MSRB-krylov».FCG.POD.canonical_pod_bound`](MSRB-krylov/FCG/Weighted.lean#L97)

## MSRB-krylov/FCG/Window.lean

Algorithms 3 and 4, (58)–(59) — Use a half-open history window to prove the orthogonality invariants by induction.

- [`«MSRB-krylov».FCG.searchDir_zero`](MSRB-krylov/FCG/Window.lean#L32)
- [`«MSRB-krylov».FCG.retainedIndices_succ`](MSRB-krylov/FCG/Window.lean#L36)
- [`«MSRB-krylov».FCG.searchDir_orthogonal`](MSRB-krylov/FCG/Window.lean#L43)
- [`«MSRB-krylov».FCG.retained_orthogonal`](MSRB-krylov/FCG/Window.lean#L57)
- [`«MSRB-krylov».FCG.current_orthogonal`](MSRB-krylov/FCG/Window.lean#L92)
- [`«MSRB-krylov».FCG.window_orthogonal`](MSRB-krylov/FCG/Window.lean#L106)

## MSRB-krylov/FGMRES/Accuracy.lean

Corollary 3.2, (23) — Derive positivity of both residual norms before applying the ratio test.

- [`«MSRB-krylov».FGMRES.prev_le_ffom`](MSRB-krylov/FGMRES/Accuracy.lean#L25)
- [`«MSRB-krylov».FGMRES.denominators_pos`](MSRB-krylov/FGMRES/Accuracy.lean#L35)
- [`«MSRB-krylov».FGMRES.ratio_of_bound`](MSRB-krylov/FGMRES/Accuracy.lean#L41)
- [`«MSRB-krylov».FGMRES.accuracy_criterion`](MSRB-krylov/FGMRES/Accuracy.lean#L50)
- [`«MSRB-krylov».FGMRES.accuracy_criterion_matrix`](MSRB-krylov/FGMRES/Accuracy.lean#L62)
- [`«MSRB-krylov».FGMRES.first_step_criterion`](MSRB-krylov/FGMRES/Accuracy.lean#L79)

## MSRB-krylov/FGMRES/Arnoldi.lean

Algorithm 1, (17) — Generate the orthonormal family and matrix decomposition from successive projections.

- [`«MSRB-krylov».FGMRES.Arnoldi.expansion`](MSRB-krylov/FGMRES/Arnoldi.lean#L30)
- [`«MSRB-krylov».FGMRES.Arnoldi.orthogonal`](MSRB-krylov/FGMRES/Arnoldi.lean#L39)
- [`«MSRB-krylov».FGMRES.Arnoldi.unit`](MSRB-krylov/FGMRES/Arnoldi.lean#L71)
- [`«MSRB-krylov».FGMRES.Arnoldi.pair`](MSRB-krylov/FGMRES/Arnoldi.lean#L78)
- [`«MSRB-krylov».FGMRES.Arnoldi.orthonormal`](MSRB-krylov/FGMRES/Arnoldi.lean#L88)
- [`«MSRB-krylov».FGMRES.Arnoldi.column`](MSRB-krylov/FGMRES/Arnoldi.lean#L96)
- [`«MSRB-krylov».FGMRES.Arnoldi.subdiag`](MSRB-krylov/FGMRES/Arnoldi.lean#L131)
- [`«MSRB-krylov».FGMRES.Arnoldi.decomposition`](MSRB-krylov/FGMRES/Arnoldi.lean#L135)
- [`«MSRB-krylov».FGMRES.Arnoldi.split`](MSRB-krylov/FGMRES/Arnoldi.lean#L141)
- [`«MSRB-krylov».FGMRES.Arnoldi.initial`](MSRB-krylov/FGMRES/Arnoldi.lean#L148)
- [`«MSRB-krylov».FGMRES.Arnoldi.bound`](MSRB-krylov/FGMRES/Arnoldi.lean#L158)
- [`«MSRB-krylov».FGMRES.Arnoldi.criterion`](MSRB-krylov/FGMRES/Arnoldi.lean#L164)
- [`«MSRB-krylov».FGMRES.Arnoldi.rem_congr`](MSRB-krylov/FGMRES/Arnoldi.lean#L175)
- [`«MSRB-krylov».FGMRES.Arnoldi.stable`](MSRB-krylov/FGMRES/Arnoldi.lean#L195)
- [`«MSRB-krylov».FGMRES.Arnoldi.work_stable`](MSRB-krylov/FGMRES/Arnoldi.lean#L199)
- [`«MSRB-krylov».FGMRES.Arnoldi.generated`](MSRB-krylov/FGMRES/Arnoldi.lean#L205)
- [`«MSRB-krylov».FGMRES.Arnoldi.generated_decomposition`](MSRB-krylov/FGMRES/Arnoldi.lean#L227)

## MSRB-krylov/FGMRES/Example.lean

Algorithm 1 — A two-dimensional one-step Arnoldi run with a nonzero remainder.

- [`«MSRB-krylov».FGMRES.Arnoldi.shear_run`](MSRB-krylov/FGMRES/Example.lean#L12)

## MSRB-krylov/FGMRES/Offline.lean

(12)–(15), (25), (51) — Check inverse-action updates, affine assembly and reduction over evaluated samples.

- [`«MSRB-krylov».FGMRES.inverse_update`](MSRB-krylov/FGMRES/Offline.lean#L17)
- [`«MSRB-krylov».FGMRES.defect_representation`](MSRB-krylov/FGMRES/Offline.lean#L24)
- [`«MSRB-krylov».FGMRES.affine_assembly`](MSRB-krylov/FGMRES/Offline.lean#L29)
- [`«MSRB-krylov».FGMRES.evaluated_reduction`](MSRB-krylov/FGMRES/Offline.lean#L36)

## MSRB-krylov/FGMRES/OneStep.lean

Proposition 3.1, (19)–(22) — Construct a trial residual from the previous FFOM residual, then use FGMRES minimality.

- [`«MSRB-krylov».FGMRES.ffom_solve`](MSRB-krylov/FGMRES/OneStep.lean#L38)
- [`«MSRB-krylov».FGMRES.fgResidual_attained`](MSRB-krylov/FGMRES/OneStep.lean#L54)
- [`«MSRB-krylov».FGMRES.fg_minimal`](MSRB-krylov/FGMRES/OneStep.lean#L64)
- [`«MSRB-krylov».FGMRES.ffom_collinear`](MSRB-krylov/FGMRES/OneStep.lean#L75)
- [`«MSRB-krylov».FGMRES.bound_of_minimal`](MSRB-krylov/FGMRES/OneStep.lean#L84)
- [`«MSRB-krylov».FGMRES.one_step_bound`](MSRB-krylov/FGMRES/OneStep.lean#L94)
- [`«MSRB-krylov».FGMRES.first_step`](MSRB-krylov/FGMRES/OneStep.lean#L103)
- [`«MSRB-krylov».FGMRES.one_step_bound_matrix`](MSRB-krylov/FGMRES/OneStep.lean#L120)

## MSRB-krylov/FGMRES/PaperLib.lean

Algorithm 1 — Relate completed Arnoldi runs to PaperLib and specialize its FGMRES residual results.

- [`«MSRB-krylov».FGMRES.Arnoldi.initial_vector`](MSRB-krylov/FGMRES/PaperLib.lean#L15)
- [`«MSRB-krylov».FGMRES.Arnoldi.initial_coefficients`](MSRB-krylov/FGMRES/PaperLib.lean#L26)
- [`«MSRB-krylov».FGMRES.Arnoldi.paperlib_relation`](MSRB-krylov/FGMRES/PaperLib.lean#L36)
- [`«MSRB-krylov».FGMRES.Arnoldi.paperlib_norm`](MSRB-krylov/FGMRES/PaperLib.lean#L50)
- [`«MSRB-krylov».FGMRES.Arnoldi.paperlib_minimal`](MSRB-krylov/FGMRES/PaperLib.lean#L59)

## MSRB-krylov/FGMRES/Residuals.lean

Algorithm 1, (18)–(23) — Use the unnormalized remainder to prove the norm identities and handle current-step breakdown.

- [`«MSRB-krylov».FGMRES.Arnoldi.synth`](MSRB-krylov/FGMRES/Residuals.lean#L21)
- [`«MSRB-krylov».FGMRES.Arnoldi.append_trial`](MSRB-krylov/FGMRES/Residuals.lean#L31)
- [`«MSRB-krylov».FGMRES.Arnoldi.bottom`](MSRB-krylov/FGMRES/Residuals.lean#L55)
- [`«MSRB-krylov».FGMRES.Arnoldi.unnormalized`](MSRB-krylov/FGMRES/Residuals.lean#L65)
- [`«MSRB-krylov».FGMRES.Arnoldi.residual_split`](MSRB-krylov/FGMRES/Residuals.lean#L82)
- [`«MSRB-krylov».FGMRES.Arnoldi.perp`](MSRB-krylov/FGMRES/Residuals.lean#L98)
- [`«MSRB-krylov».FGMRES.Arnoldi.galerkin_iff`](MSRB-krylov/FGMRES/Residuals.lean#L102)
- [`«MSRB-krylov».FGMRES.Arnoldi.gram_arnoldi`](MSRB-krylov/FGMRES/Residuals.lean#L113)
- [`«MSRB-krylov».FGMRES.Arnoldi.norm_eq`](MSRB-krylov/FGMRES/Residuals.lean#L121)
- [`«MSRB-krylov».FGMRES.Arnoldi.ffom_vector`](MSRB-krylov/FGMRES/Residuals.lean#L140)
- [`«MSRB-krylov».FGMRES.Arnoldi.ffom_scalar`](MSRB-krylov/FGMRES/Residuals.lean#L144)
- [`«MSRB-krylov».FGMRES.Arnoldi.ffom_formula`](MSRB-krylov/FGMRES/Residuals.lean#L149)
- [`«MSRB-krylov».FGMRES.Arnoldi.full_minimum`](MSRB-krylov/FGMRES/Residuals.lean#L157)
- [`«MSRB-krylov».FGMRES.Arnoldi.argmin_iff`](MSRB-krylov/FGMRES/Residuals.lean#L171)
- [`«MSRB-krylov».FGMRES.Arnoldi.least_squares`](MSRB-krylov/FGMRES/Residuals.lean#L176)
- [`«MSRB-krylov».FGMRES.Arnoldi.computed_norm`](MSRB-krylov/FGMRES/Residuals.lean#L180)
- [`«MSRB-krylov».FGMRES.Arnoldi.returned_norm`](MSRB-krylov/FGMRES/Residuals.lean#L187)
- [`«MSRB-krylov».FGMRES.Arnoldi.happy_breakdown`](MSRB-krylov/FGMRES/Residuals.lean#L192)
- [`«MSRB-krylov».FGMRES.Arnoldi.ffom_direction`](MSRB-krylov/FGMRES/Residuals.lean#L199)
- [`«MSRB-krylov».FGMRES.Arnoldi.breakdown_iff`](MSRB-krylov/FGMRES/Residuals.lean#L204)
- [`«MSRB-krylov».FGMRES.Arnoldi.reported_bound`](MSRB-krylov/FGMRES/Residuals.lean#L218)
- [`«MSRB-krylov».FGMRES.Arnoldi.scalar_bound`](MSRB-krylov/FGMRES/Residuals.lean#L228)

## MSRB-krylov/RTE/Assembly.lean

Equations (29), (31), (33) and (44) — Angular average, signed defect and projected block operator.

- [`«MSRB-krylov».RTE.snapshot_average`](MSRB-krylov/RTE/Assembly.lean#L15)
- [`«MSRB-krylov».RTE.signed_defect`](MSRB-krylov/RTE/Assembly.lean#L21)
- [`«MSRB-krylov».RTE.assembled_bound`](MSRB-krylov/RTE/Assembly.lean#L31)

## MSRB-krylov/RTE/CellVolume.lean

Remark 3.7 — Sum local face balances, cancel shared fluxes and convert the volume estimate to Euclidean coordinates.

- [`«MSRB-krylov».RTE.Cell.telescope`](MSRB-krylov/RTE/CellVolume.lean#L30)
- [`«MSRB-krylov».RTE.Cell.assemble`](MSRB-krylov/RTE/CellVolume.lean#L44)
- [`«MSRB-krylov».RTE.Cell.diamond_identity`](MSRB-krylov/RTE/CellVolume.lean#L52)
- [`«MSRB-krylov».RTE.Cell.wdd`](MSRB-krylov/RTE/CellVolume.lean#L56)
- [`«MSRB-krylov».RTE.Cell.dd`](MSRB-krylov/RTE/CellVolume.lean#L71)
- [`«MSRB-krylov».RTE.Cell.matrix_energy`](MSRB-krylov/RTE/CellVolume.lean#L80)
- [`«MSRB-krylov».RTE.Cell.scale_sub`](MSRB-krylov/RTE/CellVolume.lean#L91)
- [`«MSRB-krylov».RTE.Cell.scale_dot`](MSRB-krylov/RTE/CellVolume.lean#L95)
- [`«MSRB-krylov».RTE.Cell.scaled_energy`](MSRB-krylov/RTE/CellVolume.lean#L102)
- [`«MSRB-krylov».RTE.Cell.scale_average`](MSRB-krylov/RTE/CellVolume.lean#L115)
- [`«MSRB-krylov».RTE.Cell.enclosure`](MSRB-krylov/RTE/CellVolume.lean#L120)
- [`«MSRB-krylov».RTE.Cell.sweep_free`](MSRB-krylov/RTE/CellVolume.lean#L133)
- [`«MSRB-krylov».RTE.Cell.streaming_nonneg`](MSRB-krylov/RTE/CellVolume.lean#L152)
- [`«MSRB-krylov».RTE.Cell.coercivity`](MSRB-krylov/RTE/CellVolume.lean#L160)
- [`«MSRB-krylov».RTE.Cell.zero_streaming`](MSRB-krylov/RTE/CellVolume.lean#L171)
- [`«MSRB-krylov».RTE.Cell.norm_conversion`](MSRB-krylov/RTE/CellVolume.lean#L176)
- [`«MSRB-krylov».RTE.Cell.euclidean_sweep_free`](MSRB-krylov/RTE/CellVolume.lean#L187)

## MSRB-krylov/RTE/Characteristics.lean

Remark 3.7 — Integrate along rays subject to the stated geometric and exact averaging hypotheses.

- [`«MSRB-krylov».RTE.Cell.ray_ode`](MSRB-krylov/RTE/Characteristics.lean#L23)
- [`«MSRB-krylov».RTE.Cell.ray_estimate`](MSRB-krylov/RTE/Characteristics.lean#L37)
- [`«MSRB-krylov».RTE.Cell.face_estimate`](MSRB-krylov/RTE/Characteristics.lean#L66)
- [`«MSRB-krylov».RTE.Cell.cell_estimate`](MSRB-krylov/RTE/Characteristics.lean#L117)
- [`«MSRB-krylov».RTE.Cell.step_characteristics`](MSRB-krylov/RTE/Characteristics.lean#L135)
- [`«MSRB-krylov».RTE.Cell.slab_example`](MSRB-krylov/RTE/Characteristics.lean#L145)

## MSRB-krylov/RTE/Comparison.lean

Remark 3.6 — Characterize equality and strict gain over the triangle bound.

- [`«MSRB-krylov».RTE.inverse_gap`](MSRB-krylov/RTE/Comparison.lean#L23)
- [`«MSRB-krylov».RTE.inverse_comparison`](MSRB-krylov/RTE/Comparison.lean#L35)
- [`«MSRB-krylov».RTE.triangle_nonneg`](MSRB-krylov/RTE/Comparison.lean#L71)
- [`«MSRB-krylov».RTE.comparison_gap`](MSRB-krylov/RTE/Comparison.lean#L76)
- [`«MSRB-krylov».RTE.delta_le_triangle`](MSRB-krylov/RTE/Comparison.lean#L89)
- [`«MSRB-krylov».RTE.strict_iff`](MSRB-krylov/RTE/Comparison.lean#L97)
- [`«MSRB-krylov».RTE.equality_iff`](MSRB-krylov/RTE/Comparison.lean#L112)
- [`«MSRB-krylov».RTE.uniform_eq`](MSRB-krylov/RTE/Comparison.lean#L126)
- [`«MSRB-krylov».RTE.center_zero_iff`](MSRB-krylov/RTE/Comparison.lean#L134)
- [`«MSRB-krylov».RTE.strict_source_iff`](MSRB-krylov/RTE/Comparison.lean#L145)

## MSRB-krylov/RTE/SweepFree.lean

Lemma 3.4 and Theorem 3.5 — Enclose the angular average and bound the defect through spatial solves with the total cross-section matrix.

- [`«MSRB-krylov».RTE.sym_form`](MSRB-krylov/RTE/SweepFree.lean#L43)
- [`«MSRB-krylov».RTE.l2_sq`](MSRB-krylov/RTE/SweepFree.lean#L50)
- [`«MSRB-krylov».RTE.quad_nonneg`](MSRB-krylov/RTE/SweepFree.lean#L55)
- [`«MSRB-krylov».RTE.weighted_sq`](MSRB-krylov/RTE/SweepFree.lean#L59)
- [`«MSRB-krylov».RTE.symmetry`](MSRB-krylov/RTE/SweepFree.lean#L63)
- [`«MSRB-krylov».RTE.quad_sub`](MSRB-krylov/RTE/SweepFree.lean#L69)
- [`«MSRB-krylov».RTE.transport_isUnit`](MSRB-krylov/RTE/SweepFree.lean#L74)
- [`«MSRB-krylov».RTE.solve`](MSRB-krylov/RTE/SweepFree.lean#L82)
- [`«MSRB-krylov».RTE.center_eq`](MSRB-krylov/RTE/SweepFree.lean#L85)
- [`«MSRB-krylov».RTE.directional`](MSRB-krylov/RTE/SweepFree.lean#L90)
- [`«MSRB-krylov».RTE.average_bound`](MSRB-krylov/RTE/SweepFree.lean#L100)
- [`«MSRB-krylov».RTE.weighted_enclosure`](MSRB-krylov/RTE/SweepFree.lean#L127)
- [`«MSRB-krylov».RTE.dual_cauchy`](MSRB-krylov/RTE/SweepFree.lean#L136)
- [`«MSRB-krylov».RTE.euclidean_bound`](MSRB-krylov/RTE/SweepFree.lean#L156)
- [`«MSRB-krylov».RTE.distance_sq`](MSRB-krylov/RTE/SweepFree.lean#L170)
- [`«MSRB-krylov».RTE.flux_sub`](MSRB-krylov/RTE/SweepFree.lean#L194)
- [`«MSRB-krylov».RTE.defect_eq`](MSRB-krylov/RTE/SweepFree.lean#L200)
- [`«MSRB-krylov».RTE.sweep_free_bound`](MSRB-krylov/RTE/SweepFree.lean#L206)
- [`«MSRB-krylov».RTE.two_solves`](MSRB-krylov/RTE/SweepFree.lean#L217)
- [`«MSRB-krylov».RTE.delta_zero`](MSRB-krylov/RTE/SweepFree.lean#L227)
- [`«MSRB-krylov».RTE.flux_apply`](MSRB-krylov/RTE/SweepFree.lean#L234)
- [`«MSRB-krylov».RTE.coeff_solve`](MSRB-krylov/RTE/SweepFree.lean#L247)
- [`«MSRB-krylov».RTE.sweep_free_rom`](MSRB-krylov/RTE/SweepFree.lean#L257)
- [`«MSRB-krylov».RTE.coercive_of_psd`](MSRB-krylov/RTE/SweepFree.lean#L276)
- [`«MSRB-krylov».RTE.lower_of_psd`](MSRB-krylov/RTE/SweepFree.lean#L284)
- [`«MSRB-krylov».RTE.weighted_enclosure_matrix`](MSRB-krylov/RTE/SweepFree.lean#L291)
- [`«MSRB-krylov».RTE.sweep_free_bound_matrix`](MSRB-krylov/RTE/SweepFree.lean#L299)

## MSRB-krylov/RTE/UpwindDG.lean

(35), (44) — Upwind DG with general mass matrices and certified spectral bounds.

- [`«MSRB-krylov».RTE.DG.green_sum`](MSRB-krylov/RTE/UpwindDG.lean#L53)
- [`«MSRB-krylov».RTE.DG.rank_one`](MSRB-krylov/RTE/UpwindDG.lean#L62)
- [`«MSRB-krylov».RTE.DG.transpose_form`](MSRB-krylov/RTE/UpwindDG.lean#L66)
- [`«MSRB-krylov».RTE.DG.volume`](MSRB-krylov/RTE/UpwindDG.lean#L70)
- [`«MSRB-krylov».RTE.DG.face`](MSRB-krylov/RTE/UpwindDG.lean#L79)
- [`«MSRB-krylov».RTE.DG.energy`](MSRB-krylov/RTE/UpwindDG.lean#L88)
- [`«MSRB-krylov».RTE.DG.hermitian`](MSRB-krylov/RTE/UpwindDG.lean#L101)
- [`«MSRB-krylov».RTE.DG.streaming_psd`](MSRB-krylov/RTE/UpwindDG.lean#L104)
- [`«MSRB-krylov».RTE.DG.mass_transpose`](MSRB-krylov/RTE/UpwindDG.lean#L120)
- [`«MSRB-krylov».RTE.DG.mass_form`](MSRB-krylov/RTE/UpwindDG.lean#L123)
- [`«MSRB-krylov».RTE.DG.mass_lower`](MSRB-krylov/RTE/UpwindDG.lean#L128)
- [`«MSRB-krylov».RTE.DG.mass_hermitian`](MSRB-krylov/RTE/UpwindDG.lean#L137)
- [`«MSRB-krylov».RTE.DG.total_hermitian`](MSRB-krylov/RTE/UpwindDG.lean#L143)
- [`«MSRB-krylov».RTE.DG.total_const`](MSRB-krylov/RTE/UpwindDG.lean#L147)
- [`«MSRB-krylov».RTE.DG.total_order`](MSRB-krylov/RTE/UpwindDG.lean#L153)
- [`«MSRB-krylov».RTE.DG.reaction_general`](MSRB-krylov/RTE/UpwindDG.lean#L161)
- [`«MSRB-krylov».RTE.DG.total_of_mass_bound`](MSRB-krylov/RTE/UpwindDG.lean#L172)
- [`«MSRB-krylov».RTE.DG.reaction`](MSRB-krylov/RTE/UpwindDG.lean#L179)
- [`«MSRB-krylov».RTE.DG.balance`](MSRB-krylov/RTE/UpwindDG.lean#L186)
- [`«MSRB-krylov».RTE.DG.coercivity_of_lower`](MSRB-krylov/RTE/UpwindDG.lean#L199)
- [`«MSRB-krylov».RTE.DG.coercivity`](MSRB-krylov/RTE/UpwindDG.lean#L210)
- [`«MSRB-krylov».RTE.DG.sweep_free`](MSRB-krylov/RTE/UpwindDG.lean#L224)
- [`«MSRB-krylov».RTE.DG.le_minEigenvalue_iff`](MSRB-krylov/RTE/UpwindDG.lean#L246)
- [`«MSRB-krylov».RTE.DG.gershgorin_row_sum`](MSRB-krylov/RTE/UpwindDG.lean#L275)
- [`«MSRB-krylov».RTE.DG.gershgorin_le_min`](MSRB-krylov/RTE/UpwindDG.lean#L285)
- [`«MSRB-krylov».RTE.DG.gershgorin_diagonal`](MSRB-krylov/RTE/UpwindDG.lean#L300)
- [`«MSRB-krylov».RTE.DG.minEigenvalue_diagonal`](MSRB-krylov/RTE/UpwindDG.lean#L311)
- [`«MSRB-krylov».RTE.DG.orthonormal_bound`](MSRB-krylov/RTE/UpwindDG.lean#L322)
- [`«MSRB-krylov».RTE.DG.mass_min_bound`](MSRB-krylov/RTE/UpwindDG.lean#L327)
- [`«MSRB-krylov».RTE.DG.combined_bound`](MSRB-krylov/RTE/UpwindDG.lean#L338)
- [`«MSRB-krylov».RTE.DG.coercivity_general`](MSRB-krylov/RTE/UpwindDG.lean#L346)
- [`«MSRB-krylov».RTE.DG.sweep_free_general`](MSRB-krylov/RTE/UpwindDG.lean#L354)
- [`«MSRB-krylov».RTE.DG.unit_cell`](MSRB-krylov/RTE/UpwindDG.lean#L374)
- [`«MSRB-krylov».RTE.DG.unnormalized_q1`](MSRB-krylov/RTE/UpwindDG.lean#L399)

## MSRB-krylov/Selection/FCG.lean

(72) — Use best approximation to compare nested spaces on the same set of samples.

- [`«MSRB-krylov».Selection.rom_mono`](MSRB-krylov/Selection/FCG.lean#L21)
- [`«MSRB-krylov».Selection.exact_space`](MSRB-krylov/Selection/FCG.lean#L33)
- [`«MSRB-krylov».Selection.undo_scaling`](MSRB-krylov/Selection/FCG.lean#L45)
- [`«MSRB-krylov».Selection.worst_mono`](MSRB-krylov/Selection/FCG.lean#L58)
- [`«MSRB-krylov».Selection.worst_zero`](MSRB-krylov/Selection/FCG.lean#L67)
- [`«MSRB-krylov».Selection.fcg_success`](MSRB-krylov/Selection/FCG.lean#L75)
- [`«MSRB-krylov».Selection.selected_galerkin`](MSRB-krylov/Selection/FCG.lean#L90)
- [`«MSRB-krylov».Selection.accepted_step`](MSRB-krylov/Selection/FCG.lean#L108)
- [`«MSRB-krylov».Selection.span_of_zero_tail`](MSRB-krylov/Selection/FCG.lean#L124)

## MSRB-krylov/Selection/Loop.lean

Algorithm 2 — Prove termination for geometric tightening and distinguish acceptance from exhaustion and unavailable scores.

- [`«MSRB-krylov».Selection.certified_iff`](MSRB-krylov/Selection/Loop.lean#L39)
- [`«MSRB-krylov».Selection.exhausted_iff`](MSRB-krylov/Selection/Loop.lean#L43)
- [`«MSRB-krylov».Selection.unavailable`](MSRB-krylov/Selection/Loop.lean#L47)
- [`«MSRB-krylov».Selection.terminates`](MSRB-krylov/Selection/Loop.lean#L59)
- [`«MSRB-krylov».Selection.first_stop`](MSRB-krylov/Selection/Loop.lean#L71)
- [`«MSRB-krylov».Selection.first_rank`](MSRB-krylov/Selection/Loop.lean#L77)
- [`«MSRB-krylov».Selection.full_success`](MSRB-krylov/Selection/Loop.lean#L87)
- [`«MSRB-krylov».Selection.empty_set`](MSRB-krylov/Selection/Loop.lean#L103)
- [`«MSRB-krylov».Selection.max_iff`](MSRB-krylov/Selection/Loop.lean#L107)
- [`«MSRB-krylov».Selection.reduction`](MSRB-krylov/Selection/Loop.lean#L113)
- [`«MSRB-krylov».Selection.zero_stop`](MSRB-krylov/Selection/Loop.lean#L122)
- [`«MSRB-krylov».Selection.guarded_iff`](MSRB-krylov/Selection/Loop.lean#L133)
- [`«MSRB-krylov».Selection.missing_stops`](MSRB-krylov/Selection/Loop.lean#L142)
- [`«MSRB-krylov».Selection.exact_correction`](MSRB-krylov/Selection/Loop.lean#L150)

## MSRB-krylov/Selection/Nonmonotone.lean

(24), (51) — Exhibit a common snapshot matrix for which two FGMRES indicators increase from rank one to rank two.

- [`«MSRB-krylov».Selection.Counterexample.coercive`](MSRB-krylov/Selection/Nonmonotone.lean#L39)
- [`«MSRB-krylov».Selection.Counterexample.units`](MSRB-krylov/Selection/Nonmonotone.lean#L45)
- [`«MSRB-krylov».Selection.Counterexample.nested`](MSRB-krylov/Selection/Nonmonotone.lean#L64)
- [`«MSRB-krylov».Selection.Counterexample.reduced`](MSRB-krylov/Selection/Nonmonotone.lean#L69)
- [`«MSRB-krylov».Selection.Counterexample.corrections`](MSRB-krylov/Selection/Nonmonotone.lean#L75)
- [`«MSRB-krylov».Selection.Counterexample.apply_L`](MSRB-krylov/Selection/Nonmonotone.lean#L85)
- [`«MSRB-krylov».Selection.Counterexample.exact`](MSRB-krylov/Selection/Nonmonotone.lean#L90)
- [`«MSRB-krylov».Selection.Counterexample.defects`](MSRB-krylov/Selection/Nonmonotone.lean#L97)
- [`«MSRB-krylov».Selection.Counterexample.defect_sq`](MSRB-krylov/Selection/Nonmonotone.lean#L102)
- [`«MSRB-krylov».Selection.Counterexample.delta_eq`](MSRB-krylov/Selection/Nonmonotone.lean#L107)
- [`«MSRB-krylov».Selection.Counterexample.delta_sq`](MSRB-krylov/Selection/Nonmonotone.lean#L120)
- [`«MSRB-krylov».Selection.Counterexample.both_increase`](MSRB-krylov/Selection/Nonmonotone.lean#L124)
- [`«MSRB-krylov».Selection.Counterexample.normalized_columns`](MSRB-krylov/Selection/Nonmonotone.lean#L137)
- [`«MSRB-krylov».Selection.Counterexample.included`](MSRB-krylov/Selection/Nonmonotone.lean#L140)
- [`«MSRB-krylov».Selection.Counterexample.covariance`](MSRB-krylov/Selection/Nonmonotone.lean#L144)
- [`«MSRB-krylov».Selection.Counterexample.masses`](MSRB-krylov/Selection/Nonmonotone.lean#L156)
- [`«MSRB-krylov».Selection.Counterexample.pick_at`](MSRB-krylov/Selection/Nonmonotone.lean#L162)
- [`«MSRB-krylov».Selection.Counterexample.rank_path`](MSRB-krylov/Selection/Nonmonotone.lean#L170)
- [`«MSRB-krylov».Selection.Counterexample.full_exact`](MSRB-krylov/Selection/Nonmonotone.lean#L179)

## MSRB-krylov/Selection/Rank.lean

(7) — Prove minimality at a prescribed tolerance and eventual recovery of all positive modes.

- [`«MSRB-krylov».Selection.mass_nonneg`](MSRB-krylov/Selection/Rank.lean#L20)
- [`«MSRB-krylov».Selection.mass_mono`](MSRB-krylov/Selection/Rank.lean#L23)
- [`«MSRB-krylov».Selection.exists_rank`](MSRB-krylov/Selection/Rank.lean#L31)
- [`«MSRB-krylov».Selection.selected`](MSRB-krylov/Selection/Rank.lean#L40)
- [`«MSRB-krylov».Selection.minimal`](MSRB-krylov/Selection/Rank.lean#L41)
- [`«MSRB-krylov».Selection.fraction_iff`](MSRB-krylov/Selection/Rank.lean#L44)
- [`«MSRB-krylov».Selection.zero_rank`](MSRB-krylov/Selection/Rank.lean#L48)
- [`«MSRB-krylov».Selection.positive_rank`](MSRB-krylov/Selection/Rank.lean#L52)
- [`«MSRB-krylov».Selection.tighter`](MSRB-krylov/Selection/Rank.lean#L59)
- [`«MSRB-krylov».Selection.rank_le`](MSRB-krylov/Selection/Rank.lean#L64)
- [`«MSRB-krylov».Selection.full_mass`](MSRB-krylov/Selection/Rank.lean#L66)
- [`«MSRB-krylov».Selection.gap`](MSRB-krylov/Selection/Rank.lean#L70)
- [`«MSRB-krylov».Selection.trailing_zero`](MSRB-krylov/Selection/Rank.lean#L74)
- [`«MSRB-krylov».Selection.rank_of_support`](MSRB-krylov/Selection/Rank.lean#L81)
- [`«MSRB-krylov».Selection.tol_step`](MSRB-krylov/Selection/Rank.lean#L99)
- [`«MSRB-krylov».Selection.candidates_mono`](MSRB-krylov/Selection/Rank.lean#L102)
- [`«MSRB-krylov».Selection.cap`](MSRB-krylov/Selection/Rank.lean#L108)
- [`«MSRB-krylov».Selection.reaches`](MSRB-krylov/Selection/Rank.lean#L112)
