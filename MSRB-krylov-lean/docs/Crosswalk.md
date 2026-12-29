# Manuscript crosswalk

Page and equation numbers follow the [35-page manuscript](../formalization.yaml) by Ning Tang and Zhichao Peng, compiled on December 26, 2026. Select a theorem name to open its Lean source. The [illustrated guide](../What-Lean-Proves-MSRB-krylov.pdf) lists source paths relative to `MSRB-krylov/`.

## Offline construction and FGMRES

Sections 2.1–3.2   /   pp. 4–9

### Offline algebra

Eqs. (12)–(15)   ·   pp. 5–6

Given the previous inverse actions and a nonzero normalization factor, the update solves the next system. Separate lemmas distribute affine projection and rewrite the defect. These identities explain reuse of earlier solves.

[`«MSRB-krylov».FGMRES.inverse_update`](../MSRB-krylov/FGMRES/Offline.lean#L17) · [`«MSRB-krylov».FGMRES.affine_assembly`](../MSRB-krylov/FGMRES/Offline.lean#L29) · [`«MSRB-krylov».FGMRES.defect_representation`](../MSRB-krylov/FGMRES/Offline.lean#L24)

### Flexible Arnoldi

Algorithm 1   ·   Eq. (17)   ·   pp. 6–7

Starting from a nonzero residual, sequential projections preserve earlier orthogonality. Normalizing nonzero remainders gives an orthonormal family and the matrix identity AZ = QH with the extended Hessenberg matrix. [`«MSRB-krylov».FGMRES.Arnoldi.shear_run`](../MSRB-krylov/FGMRES/Example.lean#L12) realizes a nonzero first remainder and an invertible projected system in two dimensions.

[`«MSRB-krylov».FGMRES.Arnoldi.generated_decomposition`](../MSRB-krylov/FGMRES/Arnoldi.lean#L227) · [`«MSRB-krylov».FGMRES.Arnoldi.orthonormal`](../MSRB-krylov/FGMRES/Arnoldi.lean#L88)

### Two residuals, one basis

Algorithm 1, lines 13–16   ·   Eq. (18)   ·   p. 7

Splitting off the unnormalized remainder proves equality of the physical and small least-squares norms. The FFOM norm is the subdiagonal magnitude times the last coefficient magnitude when the projected solve exists. A zero remainder alone does not certify convergence.

[`«MSRB-krylov».FGMRES.Arnoldi.argmin_iff`](../MSRB-krylov/FGMRES/Residuals.lean#L171) · [`«MSRB-krylov».FGMRES.Arnoldi.ffom_formula`](../MSRB-krylov/FGMRES/Residuals.lean#L149) · [`«MSRB-krylov».FGMRES.Arnoldi.breakdown_iff`](../MSRB-krylov/FGMRES/Residuals.lean#L204)

### One-step residual bound

Proposition 3.1   ·   Eqs. (19)–(22)   ·   p. 8

A trial update cancels the previous FFOM residual up to the current inverse-action defect. FGMRES minimality bounds the new norm by the previous FFOM norm times the defect norm. The first step uses the initial residual.

[`«MSRB-krylov».FGMRES.one_step_bound_matrix`](../MSRB-krylov/FGMRES/OneStep.lean#L120) · [`«MSRB-krylov».FGMRES.Arnoldi.bound`](../MSRB-krylov/FGMRES/Arnoldi.lean#L158)

### Accuracy and certification

Corollary 3.2 and Remark 3.3   ·   Eqs. (23)–(25)   ·   pp. 8–9

Before convergence the FGMRES norm is positive and no larger than the FFOM norm. For step m > 1 the argument needs the previous projected solve. Taking the maximum certifies each evaluated trajectory under its pointwise hypotheses.

[`«MSRB-krylov».FGMRES.denominators_pos`](../MSRB-krylov/FGMRES/Accuracy.lean#L35) · [`«MSRB-krylov».FGMRES.accuracy_criterion_matrix`](../MSRB-krylov/FGMRES/Accuracy.lean#L62) · [`«MSRB-krylov».FGMRES.evaluated_reduction`](../MSRB-krylov/FGMRES/Offline.lean#L36)

## Transport and the sweep-free bound

Section 3.3   /   pp. 9–14

### Density defect

Eqs. (28)–(34)   ·   pp. 10–11

The discrete density action and reduced coefficients give a defect in terms of the scalar-flux correction error. The matrix result assumes the required density and reduced solves are nonsingular. The transport PDE and snapshot generation enter through discrete data. [`«MSRB-krylov».RTE.snapshot_average`](../MSRB-krylov/RTE/Assembly.lean#L15) recovers the angular mean after (29). [`«MSRB-krylov».RTE.signed_defect`](../MSRB-krylov/RTE/Assembly.lean#L21) retains the minus sign in (33) before the norm is taken.

[`«MSRB-krylov».RTE.defect_eq`](../MSRB-krylov/RTE/SweepFree.lean#L200) · [`«MSRB-krylov».RTE.coeff_solve`](../MSRB-krylov/RTE/SweepFree.lean#L247) · [`«MSRB-krylov».RTE.sweep_free_rom`](../MSRB-krylov/RTE/SweepFree.lean#L257)

### Upwind DG coercivity

Eq. (35)   ·   p. 12

The 35-page manuscript and illustrated guide present the orthonormal case. The revised argument below keeps the coefficient norm used by FGMRES and allows any positive definite spatial mass matrix $M_h$. The discrete Green identity, shared face data and homogeneous inflow give $\operatorname{sym}(D_j)\succeq 0$ in [`energy`](../MSRB-krylov/RTE/UpwindDG.lean#L88) and [`streaming_psd`](../MSRB-krylov/RTE/UpwindDG.lean#L104). With nonnegative quadrature weights and a positive pointwise lower bound, [`reaction_general`](../MSRB-krylov/RTE/UpwindDG.lean#L161) gives $\Sigma_t\succeq\sigma_{t,\min}M_h\succ0$.

For a nonempty spatial index set, [`le_minEigenvalue_iff`](../MSRB-krylov/RTE/UpwindDG.lean#L246) proves that $s_\mu\le\lambda_{\min}(\Sigma_t)$ is equivalent to $\Sigma_t-s_\mu I\succeq0$. Given any such $s_\mu>0$, [`coercivity_general`](../MSRB-krylov/RTE/UpwindDG.lean#L346) yields (35) and [`sweep_free_general`](../MSRB-krylov/RTE/UpwindDG.lean#L354) yields (44). The matrix order form [`coercivity_of_lower`](../MSRB-krylov/RTE/UpwindDG.lean#L199) also works without an explicit eigenvalue minimum.

| Choice of lower bound | Lean proof |
|---|---|
| $\sigma_{t,\min}\lambda_{\min}(M_h)$, strictly positive for positive definite mass | [`mass_min_bound`](../MSRB-krylov/RTE/UpwindDG.lean#L327) |
| $\sigma_{t,\min}$ when $M_h=I$ | [`orthonormal_bound`](../MSRB-krylov/RTE/UpwindDG.lean#L322), [`coercivity`](../MSRB-krylov/RTE/UpwindDG.lean#L210), [`sweep_free`](../MSRB-krylov/RTE/UpwindDG.lean#L224) |
| Pin-cell with unnormalized modes, $g(\Sigma_t)$ | [`gershgorin_row_sum`](../MSRB-krylov/RTE/UpwindDG.lean#L275), [`gershgorin_le_min`](../MSRB-krylov/RTE/UpwindDG.lean#L285) |
| Lattice with unnormalized modes, $\max\{g(\Sigma_t),\sigma_{t,\min}g(M_h)\}$ | [`combined_bound`](../MSRB-krylov/RTE/UpwindDG.lean#L338) |

Here $g(A)=\min_i(A_{ii}-\sum_{j\ne i}|A_{ij}|)$. The row estimate follows from Mathlib's Gershgorin theorem. Both row-based choices require the **selected** bound to be positive. The proofs apply to exact matrices and leave floating-point rounding and assembly checks to the implementation.

The [`unnormalized_q1`](../MSRB-krylov/RTE/UpwindDG.lean#L399) example assembles the mass matrix on the unit square by two-point Gauss quadrature in each coordinate. For the four Legendre modes the diagonal entries are $1,1/3,1/3,1/9$. With unit total cross section, $g(\Sigma_t)=\lambda_{\min}(\Sigma_t)=1/9$, and Lean proves that $\Sigma_t-I$ fails to be positive semidefinite. The [`unit_cell`](../MSRB-krylov/RTE/UpwindDG.lean#L374) example checks the discrete Green identity for a constant mode.

### Directional enclosure

Lemma 3.4   ·   Eqs. (36)–(42)   ·   p. 12

The symmetric part of each directional operator dominates the positive total cross-section matrix T. This implies invertibility. Completing the square encloses each solution, and nonnegative normalized angular weights preserve the enclosure.

[`«MSRB-krylov».RTE.transport_isUnit`](../MSRB-krylov/RTE/SweepFree.lean#L74) · [`«MSRB-krylov».RTE.weighted_enclosure_matrix`](../MSRB-krylov/RTE/SweepFree.lean#L291)

### Defect and cost

Theorem 3.5   ·   Eqs. (43)–(51)   ·   p. 13

Weighted Cauchy–Schwarz controls the cross term. Once the inverse action is available, two spatial solves with T suffice for the bound. The theorem establishes the formula. Runtime and the cost of obtaining that action are outside the proof. [`«MSRB-krylov».RTE.assembled_bound`](../MSRB-krylov/RTE/Assembly.lean#L31) applies (31) and (44) to the matrix obtained by summing the projected directional block rows in [`«MSRB-krylov».RTE.reduced`](../MSRB-krylov/RTE/Assembly.lean#L26).

[`«MSRB-krylov».RTE.sweep_free_bound_matrix`](../MSRB-krylov/RTE/SweepFree.lean#L299) · [`«MSRB-krylov».RTE.two_solves`](../MSRB-krylov/RTE/SweepFree.lean#L217) · [`«MSRB-krylov».FGMRES.evaluated_reduction`](../MSRB-krylov/FGMRES/Offline.lean#L36)

### When is the new bound sharper?

Remark 3.6   ·   p. 14

Let d be the scalar-flux error minus the enclosure center h. The new bound is strictly smaller precisely when h is nonzero and T d differs from the lower bound times d. Equality is guaranteed when $T=s_\mu I$, as shown by [`uniform_eq`](../MSRB-krylov/RTE/Comparison.lean#L126). For a constant physical cross section, [`total_const`](../MSRB-krylov/RTE/UpwindDG.lean#L147) gives $T=\sigma_t M_h$. The equality condition therefore depends on both the basis and the chosen bound.

[`«MSRB-krylov».RTE.delta_le_triangle`](../MSRB-krylov/RTE/Comparison.lean#L89) · [`«MSRB-krylov».RTE.strict_iff`](../MSRB-krylov/RTE/Comparison.lean#L97) · [`«MSRB-krylov».RTE.equality_iff`](../MSRB-krylov/RTE/Comparison.lean#L112)

## Discrete models and FCG corrections

Remark 3.7 and Sections 4.1–4.2   /   pp. 14–19

### Diamond and weighted diamond difference

Remark 3.7   ·   p. 14

Cell balance and outgoing weights between one half and one give a local energy inequality. Matching interior faces cancel under homogeneous inflow. The response estimate uses cell volumes. Conversion to an unscaled Euclidean norm divides the bound by the square root of the smallest volume.

[`«MSRB-krylov».RTE.Cell.dd`](../MSRB-krylov/RTE/CellVolume.lean#L71) · [`«MSRB-krylov».RTE.Cell.wdd`](../MSRB-krylov/RTE/CellVolume.lean#L56) · [`«MSRB-krylov».RTE.Cell.euclidean_sweep_free`](../MSRB-krylov/RTE/CellVolume.lean#L187)

### Step characteristics

Remark 3.7   ·   p. 14

The proof integrates a constant-coefficient ray equation with constant incoming data per face. It assumes the chord geometry, transfer relations, integrability and exact cell and outgoing averages. Other face reconstructions require separate justification. [`«MSRB-krylov».RTE.Cell.slab_example`](../MSRB-krylov/RTE/Characteristics.lean#L145) gives a unit chord with vacuum inflow, positive outflow and a positive cell average.

[`«MSRB-krylov».RTE.Cell.ray_ode`](../MSRB-krylov/RTE/Characteristics.lean#L23) · [`«MSRB-krylov».RTE.Cell.ray_estimate`](../MSRB-krylov/RTE/Characteristics.lean#L37) · [`«MSRB-krylov».RTE.Cell.step_characteristics`](../MSRB-krylov/RTE/Characteristics.lean#L135)

### Pure Galerkin and fine correction

Eqs. (52)–(55)   ·   p. 15

For a fixed iterate and basis, split the fine-first multiplicative update into w and its added component v. Equation (54) defines v. Equation (55) gives the squared error gain as twice the residual work on v minus its squared energy norm. Positivity characterizes improvement. A separate test compares the optimized steps for a fixed history.

[`«MSRB-krylov».FCG.rom_reduced`](../MSRB-krylov/FCG/Galerkin.lean#L70) · [`«MSRB-krylov».FCG.TwoLevel.approximation_iff`](../MSRB-krylov/FCG/TwoLevel.lean#L138) · [`«MSRB-krylov».FCG.TwoLevel.window_iff`](../MSRB-krylov/FCG/TwoLevel.lean#L79)

### Error snapshots

Eq. (56)   ·   p. 15   ·   Algorithm 3, line 4 (p. 16)

Equation (56) normalizes each nonzero error by its Euclidean norm and leaves zero columns unchanged. In [`«MSRB-krylov».FCG.POD.normalized`](../MSRB-krylov/FCG/POD.lean#L22), choosing the identity for H gives this normalization. [`«MSRB-krylov».FCG.POD.normalized_zero`](../MSRB-krylov/FCG/POD.lean#L26) covers a zero input for any H. The [weighted POD estimate](#weighted-pod-tail) in Remark 4.5 uses a fixed SPD weight.

### Retained directions

Lemma 4.1   ·   Eqs. (58)–(60)   ·   p. 17

Induction over the truncated window establishes orthogonality and local minimization. Prior steps require nonzero directions. The update uses a nonzero current direction. Algorithm 3 (p. 16) uses the recurrence for training. Algorithm 4 (Appendix A, p. 33) gives the FCG iteration.

[`«MSRB-krylov».FCG.current_orthogonal`](../MSRB-krylov/FCG/Window.lean#L92) · [`«MSRB-krylov».FCG.updated_orthogonal`](../MSRB-krylov/FCG/Local.lean#L45) · [`«MSRB-krylov».FCG.local_minimum`](../MSRB-krylov/FCG/Local.lean#L92)

### IPCG equivalence

Remark 4.3   ·   p. 19

On a finite prefix with common starting data, matching preconditioned residuals and nonzero denominators, the residual-difference IPCG coefficient equals the FCG(1) projection coefficient. Equality of iterates follows step by step for this recurrence. [`«MSRB-krylov».FCG.IPCG.regular_example`](../MSRB-krylov/FCG/IPCG.lean#L290) realizes both recurrences with a nonzero error after the first step.

[`«MSRB-krylov».FCG.IPCG.beta_eq`](../MSRB-krylov/FCG/IPCG.lean#L123) · [`«MSRB-krylov».FCG.IPCG.equivalent`](../MSRB-krylov/FCG/IPCG.lean#L134) · [`«MSRB-krylov».FCG.IPCG.same_trajectory`](../MSRB-krylov/FCG/IPCG.lean#L177)

## Energy contraction and evaluation

Theorem 4.2 through Remark 4.5   /   pp. 17–21

### General preconditioning

Theorem 4.2, part 1   ·   Eqs. (57), (62), (65)–(67)   ·   pp. 16–18

For an SPD system and nonzero current error, relative correction error below one ensures a nonzero direction. The next energy-error ratio is bounded by that relative error. This part applies after a switch when the same hypotheses hold.

[`«MSRB-krylov».FCG.general_contraction_matrix`](../MSRB-krylov/FCG/Local.lean#L140) · [`«MSRB-krylov».FCG.IPCG.general_one_step`](../MSRB-krylov/FCG/IPCG.lean#L231)

### Exact identity for a pure Galerkin step

Theorem 4.2, part 2   ·   Eqs. (61), (63)–(64), (68)–(71)   ·   pp. 17–18

Let E be the relative ROM error and c the squared projection cosine. For a nonzero Galerkin correction, the squared contraction in (64) equals (E² − c)/(1 − c), with 0 ≤ c ≤ E² < 1. Equality with E² occurs exactly when orthogonalization leaves the correction unchanged.

[`«MSRB-krylov».FCG.one_step_rom`](../MSRB-krylov/FCG/Theorem.lean#L51) · [`«MSRB-krylov».FCG.exact_identity`](../MSRB-krylov/FCG/Theorem.lean#L58) · [`«MSRB-krylov».FCG.one_step_bounds`](../MSRB-krylov/FCG/Theorem.lean#L72) · [`«MSRB-krylov».FCG.IPCG.exact_identity`](../MSRB-krylov/FCG/IPCG.lean#L276)

### Forward solve

Corollary 4.4   ·   Eqs. (72)–(75)   ·   pp. 19–20

For a full-column-rank basis and a supplied Cholesky factorization, the squared correction energy equals the squared Euclidean norm of the forward solution. The denominator is positive because the current error is nonzero and the system is SPD.

[`«MSRB-krylov».FCG.denominator_pos`](../MSRB-krylov/FCG/Cholesky.lean#L31) · [`«MSRB-krylov».FCG.cholesky_evaluation`](../MSRB-krylov/FCG/Cholesky.lean#L90)

### Appending modes

Eqs. (76)–(77)   ·   p. 20

Appending columns without changing the old ones preserves the leading blocks. Schur complement positivity and the block forward solve give the incremental update. Strict decrease occurs exactly when the new forward right-hand side after elimination is nonzero.

[`«MSRB-krylov».FCG.append_gram`](../MSRB-krylov/FCG/Cholesky.lean#L117) · [`«MSRB-krylov».FCG.schur_posDef`](../MSRB-krylov/FCG/Cholesky.lean#L162) · [`«MSRB-krylov».FCG.incremental_update`](../MSRB-krylov/FCG/Cholesky.lean#L198) · [`«MSRB-krylov».FCG.incremental_gain`](../MSRB-krylov/FCG/Cholesky.lean#L223)

### Weighted POD tail

Remark 4.5   ·   pp. 20–21

For H-normalized columns, exact weighted decomposition identities and spectral equivalence, the root-mean-square tail is multiplied by √(N Γ) to bound each nonzero training error. N counts active columns and Γ is the worst spectral ratio. The SVD algorithm itself is outside the proof. [`«MSRB-krylov».FCG.POD.normalized_zero`](../MSRB-krylov/FCG/POD.lean#L26) states the convention for a zero input column.

[`«MSRB-krylov».FCG.POD.tail_sum`](../MSRB-krylov/FCG/POD.lean#L136) · [`«MSRB-krylov».FCG.POD.pod_tail_bound`](../MSRB-krylov/FCG/POD.lean#L171) · [`«MSRB-krylov».FCG.POD.accuracy_test`](../MSRB-krylov/FCG/POD.lean#L195)

## Rank selection and exact examples

Algorithm 2   /   Sections 2.1, 3.2 and 4.3

### Minimum rank for a given tolerance

Eq. (7)   ·   p. 5

Given the singular values, the chosen prefix is the smallest satisfying the energy threshold. A zero spectrum gives rank zero. Geometric tightening eventually retains all positive modes. A search may repeat or skip ranks.

[`«MSRB-krylov».Selection.minimal`](../MSRB-krylov/Selection/Rank.lean#L41) · [`«MSRB-krylov».Selection.zero_rank`](../MSRB-krylov/Selection/Rank.lean#L48) · [`«MSRB-krylov».Selection.tighter`](../MSRB-krylov/Selection/Rank.lean#L59) · [`«MSRB-krylov».Selection.reaches`](../MSRB-krylov/Selection/Rank.lean#L112)

### Stopping and acceptance

Algorithm 2   ·   p. 9

The single-level model separates certification, exhaustion, empty samples and unavailable tests. Return at exhaustion does not imply success. The first passing tolerance can skip the smallest rank that meets the Krylov target.

[`«MSRB-krylov».Selection.terminates`](../MSRB-krylov/Selection/Loop.lean#L59) · [`«MSRB-krylov».Selection.first_stop`](../MSRB-krylov/Selection/Loop.lean#L71) · [`«MSRB-krylov».Selection.guarded_iff`](../MSRB-krylov/Selection/Loop.lean#L133) · [`«MSRB-krylov».Selection.reduction`](../MSRB-krylov/Selection/Loop.lean#L113)

### Two FGMRES tests can increase

Eqs. (24) and (51)   ·   pp. 8 and 13   ·   algebraic counterexample

For one fixed snapshot matrix, ranks 1, 2 and 3 give squared defects 9/52, 4/13 and 0. The sweep-free bounds are 3/5, 4/5 and 0. Both grow at rank 2. This example uses matrix assumptions and makes no claim about any particular DG mesh.

[`«MSRB-krylov».Selection.Counterexample.both_increase`](../MSRB-krylov/Selection/Nonmonotone.lean#L124) · [`«MSRB-krylov».Selection.Counterexample.rank_path`](../MSRB-krylov/Selection/Nonmonotone.lean#L170)

### FCG has a monotone indicator

Eq. (72)   ·   p. 19

For nested spaces and fixed evaluated errors, best approximation makes the maximum indicator nonincreasing. Exact inclusion gives zero for nonzero training errors. Converged samples contribute zero by [`«MSRB-krylov».FCG.romError_zero`](../MSRB-krylov/FCG/Galerkin.lean#L86). With independent columns at every candidate rank and inclusion at full active rank, [`«MSRB-krylov».Selection.selected_galerkin`](../MSRB-krylov/Selection/FCG.lean#L90) certifies invertibility and the relative error bound for nonzero samples. Page 20 discusses round-off between (75) and (76). This comparison holds at a fixed iteration. Table 8 (pp. 29–30) studies the effect of changing the number of ROM levels.

[`«MSRB-krylov».Selection.worst_mono`](../MSRB-krylov/Selection/FCG.lean#L58) · [`«MSRB-krylov».Selection.fcg_success`](../MSRB-krylov/Selection/FCG.lean#L75) · [`«MSRB-krylov».Selection.accepted_step`](../MSRB-krylov/Selection/FCG.lean#L108)

### Correction quality versus step quality

Eqs. (54)–(55) and (64)   ·   pp. 15 and 18   ·   exact examples

In the three-dimensional identity example, E² = 2/3 and c = 1/3 give a squared contraction of 1/2. A different example lowers the squared correction error from 6 to 2 while raising the squared error after the FCG step from 0 to 9/13. These comparisons answer different questions.

[`«MSRB-krylov».FCG.Example.nontrivial`](../MSRB-krylov/FCG/Example.lean#L85) · [`«MSRB-krylov».FCG.FineExample.better_approximation`](../MSRB-krylov/FCG/FineExample.lean#L89) · [`«MSRB-krylov».FCG.FineExample.worse_approximation`](../MSRB-krylov/FCG/FineExample.lean#L97)

## Where PaperLib enters the proofs

Lean 4.37.1   /   PaperLib bad0998200   /   298 baseline declarations and 41 additions

### Galerkin projection

Eqs. (8), (52)–(53)   ·   pp. 5 and 15   ·   ReducedBasisProjection

PaperLib proves positivity and invertibility of the reduced matrix, the residual test and uniqueness. The MSRB-krylov proof reverses the residual sign and uses symmetry to obtain energy orthogonality. Snapshot recovery only needs an invertible reduced system.

[`«MSRB-krylov».FCG.gram_posDef`](../MSRB-krylov/FCG/Galerkin.lean#L63) · [`«MSRB-krylov».FCG.galerkin_test`](../MSRB-krylov/FCG/Galerkin.lean#L47) · [`«MSRB-krylov».FCG.reduced_unique`](../MSRB-krylov/FCG/Canonical.lean#L19) · [`«MSRB-krylov».Selection.exact_correction`](../MSRB-krylov/Selection/Loop.lean#L150)

### Arnoldi and least squares

Algorithm 1   ·   p. 7   ·   Frobenius and FlexibleGMRES

For a completed run, the trial columns and Hessenberg matrix satisfy PaperLib’s flexible Arnoldi relation. Its residual identity and minimizing coefficients apply in correction coordinates. The general proof uses column isometry before the final normalization, so a zero remainder is allowed.

[`«MSRB-krylov».FGMRES.Arnoldi.paperlib_relation`](../MSRB-krylov/FGMRES/PaperLib.lean#L36) · [`«MSRB-krylov».FGMRES.Arnoldi.paperlib_norm`](../MSRB-krylov/FGMRES/PaperLib.lean#L50) · [`«MSRB-krylov».FGMRES.Arnoldi.paperlib_minimal`](../MSRB-krylov/FGMRES/PaperLib.lean#L59)

### Cholesky evaluation

Corollary 4.4   ·   pp. 19–20   ·   BlockCholesky

For a basis indexed by Fin p, PaperLib constructs an invertible lower triangular factor. The original evaluation theorem accepts any valid factor. The local block proof still shows how to reuse the old forward solution when adding columns.

[`«MSRB-krylov».FCG.canonical_evaluation`](../MSRB-krylov/FCG/Canonical.lean#L26) · [`«MSRB-krylov».FCG.cholesky_evaluation`](../MSRB-krylov/FCG/Cholesky.lean#L90)

### Weighted snapshots

Remark 4.5   ·   pp. 20–21   ·   WeightedPod and CompactSVD

Apply an ordered thin SVD to the weighted, normalized snapshot matrix. Split the modes into retained and discarded columns. Weighted orthogonality supplies full column rank. The MSRB-krylov tail estimate then gives the same samplewise factor √(N Γ).

[`«MSRB-krylov».FCG.POD.weighted_data`](../MSRB-krylov/FCG/Weighted.lean#L63) · [`«MSRB-krylov».FCG.POD.canonical_data`](../MSRB-krylov/FCG/Weighted.lean#L88) · [`«MSRB-krylov».FCG.POD.canonical_pod_bound`](../MSRB-krylov/FCG/Weighted.lean#L97)

### Preserving the original scope

Regression checks   ·   README.md and docs/verification.txt

The [signature check](../README.md#checking-the-original-statements) compares 296 types directly. It restores the former finite-index assumption for the two generalized Arnoldi identities during comparison. Axiom checks cover every listed theorem. These checks concern exact arithmetic and do not certify a floating-point SVD or Cholesky implementation.

[`«MSRB-krylov».FCG.exact_identity`](../MSRB-krylov/FCG/Theorem.lean#L58) · [`«MSRB-krylov».FGMRES.Arnoldi.norm_eq`](../MSRB-krylov/FGMRES/Residuals.lean#L121) · [`«MSRB-krylov».FCG.POD.pod_tail_bound`](../MSRB-krylov/FCG/POD.lean#L171)
