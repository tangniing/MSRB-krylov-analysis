# Manuscript crosswalk

The references follow the 29-page manuscript by Ning Tang and Zhichao Peng. Click a theorem name to open its source. The PDF uses names relative to MSRB-krylov.

## Offline construction and FGMRES

Sections 2.1–3.2   /   pp. 3–7

### Offline algebra

Eqs. (12)–(15)   ·   pp. 4–5

Given the previous inverse actions and a nonzero normalization factor, the update solves the next system. Separate lemmas distribute affine projection and rewrite the defect. These identities explain reuse of earlier solves.

[`«MSRB-krylov».FGMRES.inverse_update`](../MSRB-krylov/FGMRES/Offline.lean#L18) · [`«MSRB-krylov».FGMRES.affine_assembly`](../MSRB-krylov/FGMRES/Offline.lean#L30) · [`«MSRB-krylov».FGMRES.defect_representation`](../MSRB-krylov/FGMRES/Offline.lean#L25)

### Flexible Arnoldi

Algorithm 1   ·   Eq. (17)   ·   pp. 5–6

Starting from a nonzero residual, sequential projections preserve earlier orthogonality. Normalizing nonzero remainders gives an orthonormal family and the matrix identity AZ = QH with the extended Hessenberg matrix.

[`«MSRB-krylov».FGMRES.Arnoldi.generated_decomposition`](../MSRB-krylov/FGMRES/Arnoldi.lean#L217) · [`«MSRB-krylov».FGMRES.Arnoldi.orthonormal`](../MSRB-krylov/FGMRES/Arnoldi.lean#L83)

### Two residuals, one basis

Algorithm 1, line 14   ·   Eq. (18)

Splitting off the unnormalized remainder proves equality of the physical and small least-squares norms. The FFOM norm is the subdiagonal magnitude times the last coefficient magnitude when the projected solve exists. A zero remainder alone does not certify convergence.

[`«MSRB-krylov».FGMRES.Arnoldi.argmin_iff`](../MSRB-krylov/FGMRES/Residuals.lean#L170) · [`«MSRB-krylov».FGMRES.Arnoldi.ffom_formula`](../MSRB-krylov/FGMRES/Residuals.lean#L148) · [`«MSRB-krylov».FGMRES.Arnoldi.breakdown_iff`](../MSRB-krylov/FGMRES/Residuals.lean#L203)

### One-step residual bound

Proposition 3.1   ·   Eqs. (19)–(22)

A trial update cancels the previous FFOM residual up to the current inverse-action defect. FGMRES minimality bounds the new norm by the previous FFOM norm times the defect norm. The first step uses the initial residual.

[`«MSRB-krylov».FGMRES.one_step_bound_matrix`](../MSRB-krylov/FGMRES/OneStep.lean#L120) · [`«MSRB-krylov».FGMRES.Arnoldi.bound`](../MSRB-krylov/FGMRES/Arnoldi.lean#L149)

### Accuracy and certification

Corollary 3.2 and Remark 3.3   ·   Eqs. (23)–(25)

Before convergence the FGMRES norm is positive and no larger than the FFOM norm. For step m > 1 the argument needs the previous projected solve. Taking the maximum certifies each evaluated trajectory under its pointwise hypotheses.

[`«MSRB-krylov».FGMRES.denominators_pos`](../MSRB-krylov/FGMRES/Accuracy.lean#L36) · [`«MSRB-krylov».FGMRES.accuracy_criterion_matrix`](../MSRB-krylov/FGMRES/Accuracy.lean#L63) · [`«MSRB-krylov».FGMRES.evaluated_reduction`](../MSRB-krylov/FGMRES/Offline.lean#L37)

## Transport and the sweep-free bound

Section 3.3   /   pp. 8–11

### Density defect

Eqs. (28)–(34)   ·   pp. 8–9

The discrete density action and reduced coefficients give a defect in terms of the scalar-flux correction error. The matrix result assumes the required density and reduced solves are nonsingular. The transport PDE and snapshot generation enter through discrete data.

[`«MSRB-krylov».RTE.defect_eq`](../MSRB-krylov/RTE/SweepFree.lean#L194) · [`«MSRB-krylov».RTE.coeff_solve`](../MSRB-krylov/RTE/SweepFree.lean#L241) · [`«MSRB-krylov».RTE.sweep_free_rom`](../MSRB-krylov/RTE/SweepFree.lean#L250)

### Upwind DG coercivity

Eq. (35)   ·   p. 9

The discrete Green identity, shared face data and homogeneous inflow yield the streaming energy inequality. Nonnegative quadrature, identity mass and a positive total cross-section lower bound give coercivity. Mesh assembly is an input.

[`«MSRB-krylov».RTE.DG.energy`](../MSRB-krylov/RTE/UpwindDG.lean#L78) · [`«MSRB-krylov».RTE.DG.coercivity`](../MSRB-krylov/RTE/UpwindDG.lean#L159) · [`«MSRB-krylov».RTE.DG.sweep_free`](../MSRB-krylov/RTE/UpwindDG.lean#L178)

### Directional enclosure

Lemma 3.4   ·   Eqs. (36)–(42)

The symmetric part of each directional operator dominates the positive total cross-section matrix T. This implies invertibility. Completing the square encloses each solution, and nonnegative normalized angular weights preserve the enclosure.

[`«MSRB-krylov».RTE.transport_isUnit`](../MSRB-krylov/RTE/SweepFree.lean#L69) · [`«MSRB-krylov».RTE.weighted_enclosure_matrix`](../MSRB-krylov/RTE/SweepFree.lean#L283)

### Defect and cost

Theorem 3.5   ·   Eqs. (43)–(51)

Weighted Cauchy–Schwarz controls the cross term. Once the inverse action is available, two spatial solves with T suffice for the bound. The theorem establishes the formula. Runtime and the cost of obtaining that action are outside the proof.

[`«MSRB-krylov».RTE.sweep_free_bound_matrix`](../MSRB-krylov/RTE/SweepFree.lean#L291) · [`«MSRB-krylov».RTE.two_solves`](../MSRB-krylov/RTE/SweepFree.lean#L211) · [`«MSRB-krylov».FGMRES.evaluated_reduction`](../MSRB-krylov/FGMRES/Offline.lean#L37)

### When is the new bound sharper?

Remark 3.6   ·   p. 11

Let d be the scalar-flux error minus the enclosure center h. The new bound is strictly smaller precisely when h is nonzero and T d differs from the lower bound times d. Uniform T equal to that lower bound times the identity yields equality.

[`«MSRB-krylov».RTE.delta_le_triangle`](../MSRB-krylov/RTE/Comparison.lean#L90) · [`«MSRB-krylov».RTE.strict_iff`](../MSRB-krylov/RTE/Comparison.lean#L98) · [`«MSRB-krylov».RTE.equality_iff`](../MSRB-krylov/RTE/Comparison.lean#L113)

## Discrete models and FCG corrections

Remarks 3.7 and 4.3   /   Sections 4.1–4.2

### Diamond and weighted diamond difference

Remark 3.7   ·   p. 11

Cell balance and outgoing weights between one half and one give a local energy inequality. Matching interior faces cancel under homogeneous inflow. The response estimate uses cell volumes. Conversion to an unscaled Euclidean norm divides the bound by the square root of the smallest volume.

[`«MSRB-krylov».RTE.Cell.dd`](../MSRB-krylov/RTE/CellVolume.lean#L70) · [`«MSRB-krylov».RTE.Cell.wdd`](../MSRB-krylov/RTE/CellVolume.lean#L55) · [`«MSRB-krylov».RTE.Cell.euclidean_sweep_free`](../MSRB-krylov/RTE/CellVolume.lean#L185)

### Step characteristics

Remark 3.7   ·   p. 11

The proof integrates a constant-coefficient ray equation with constant incoming data per face. It assumes the chord geometry, transfer relations, integrability and exact cell and outgoing averages. Other face reconstructions require separate justification.

[`«MSRB-krylov».RTE.Cell.ray_ode`](../MSRB-krylov/RTE/Characteristics.lean#L24) · [`«MSRB-krylov».RTE.Cell.ray_estimate`](../MSRB-krylov/RTE/Characteristics.lean#L37) · [`«MSRB-krylov».RTE.Cell.step_characteristics`](../MSRB-krylov/RTE/Characteristics.lean#L129)

### Pure Galerkin and fine correction

Eqs. (52)–(54)   ·   p. 12

For a fixed iterate and basis, split the fine-first multiplicative update into w and its added component v. The squared error gain is twice the residual work on v minus its squared energy norm. Positivity characterizes improvement. A separate test compares the optimized steps for a fixed history.

[`«MSRB-krylov».FCG.rom_reduced`](../MSRB-krylov/FCG/Galerkin.lean#L70) · [`«MSRB-krylov».FCG.TwoLevel.approximation_iff`](../MSRB-krylov/FCG/TwoLevel.lean#L138) · [`«MSRB-krylov».FCG.TwoLevel.window_iff`](../MSRB-krylov/FCG/TwoLevel.lean#L81)

### Retained directions

Lemma 4.1   ·   Eqs. (57)–(59)   ·   Algorithms 3 and 4

Induction over the truncated window establishes orthogonality and local minimization. Prior steps require nonzero directions. The update uses a nonzero current direction. Appendix A gives the recurrence on p. 27.

[`«MSRB-krylov».FCG.current_orthogonal`](../MSRB-krylov/FCG/Window.lean#L92) · [`«MSRB-krylov».FCG.updated_orthogonal`](../MSRB-krylov/FCG/Local.lean#L45) · [`«MSRB-krylov».FCG.local_minimum`](../MSRB-krylov/FCG/Local.lean#L92)

### IPCG equivalence

Remark 4.3   ·   p. 15

On a finite prefix with common starting data, matching preconditioned residuals and nonzero denominators, the residual-difference IPCG coefficient equals the FCG(1) projection coefficient. Equality of iterates follows step by step for this recurrence.

[`«MSRB-krylov».FCG.IPCG.beta_eq`](../MSRB-krylov/FCG/IPCG.lean#L106) · [`«MSRB-krylov».FCG.IPCG.equivalent`](../MSRB-krylov/FCG/IPCG.lean#L117) · [`«MSRB-krylov».FCG.IPCG.same_trajectory`](../MSRB-krylov/FCG/IPCG.lean#L160)

## Energy contraction and evaluation

Theorem 4.2 through Remark 4.5   /   pp. 14–17

### General preconditioning

Theorem 4.2, part 1   ·   Eq. (61)

For an SPD system and nonzero current error, relative correction error below one ensures a nonzero direction. The next energy-error ratio is bounded by that relative error. This part applies after a switch when the same hypotheses hold.

[`«MSRB-krylov».FCG.general_contraction_matrix`](../MSRB-krylov/FCG/Local.lean#L140) · [`«MSRB-krylov».FCG.IPCG.general_one_step`](../MSRB-krylov/FCG/IPCG.lean#L214)

### Exact identity for a pure Galerkin step

Theorem 4.2, part 2   ·   Eqs. (60), (62)–(70)

Let E be the relative ROM error and c the squared projection cosine. For a nonzero Galerkin correction, the squared contraction equals (E² − c)/(1 − c), with 0 ≤ c ≤ E² < 1. Equality with E² occurs exactly when orthogonalization leaves the correction unchanged.

[`«MSRB-krylov».FCG.one_step_rom`](../MSRB-krylov/FCG/Theorem.lean#L52) · [`«MSRB-krylov».FCG.exact_identity`](../MSRB-krylov/FCG/Theorem.lean#L59) · [`«MSRB-krylov».FCG.one_step_bounds`](../MSRB-krylov/FCG/Theorem.lean#L73) · [`«MSRB-krylov».FCG.IPCG.exact_identity`](../MSRB-krylov/FCG/IPCG.lean#L259)

### Forward solve

Corollary 4.4   ·   Eqs. (71)–(74)

For a full-column-rank basis and a supplied Cholesky factorization, the squared correction energy equals the squared Euclidean norm of the forward solution. The denominator is positive because the current error is nonzero and the system is SPD.

[`«MSRB-krylov».FCG.denominator_pos`](../MSRB-krylov/FCG/Cholesky.lean#L32) · [`«MSRB-krylov».FCG.cholesky_evaluation`](../MSRB-krylov/FCG/Cholesky.lean#L91)

### Appending modes

Eqs. (75)–(76)   ·   p. 16

Appending columns without changing the old ones preserves the leading blocks. Schur complement positivity and the block forward solve give the incremental update. Strict decrease occurs exactly when the new forward right-hand side after elimination is nonzero.

[`«MSRB-krylov».FCG.append_gram`](../MSRB-krylov/FCG/Cholesky.lean#L116) · [`«MSRB-krylov».FCG.schur_posDef`](../MSRB-krylov/FCG/Cholesky.lean#L160) · [`«MSRB-krylov».FCG.incremental_update`](../MSRB-krylov/FCG/Cholesky.lean#L195) · [`«MSRB-krylov».FCG.incremental_gain`](../MSRB-krylov/FCG/Cholesky.lean#L220)

### Weighted POD tail

Remark 4.5   ·   pp. 16–17

For H-normalized columns, exact weighted decomposition identities and spectral equivalence, the root-mean-square tail is multiplied by √(N Γ) to bound each nonzero training error. N counts active columns and Γ is the worst spectral ratio. The SVD algorithm itself is outside the proof.

[`«MSRB-krylov».FCG.POD.tail_sum`](../MSRB-krylov/FCG/POD.lean#L128) · [`«MSRB-krylov».FCG.POD.pod_tail_bound`](../MSRB-krylov/FCG/POD.lean#L160) · [`«MSRB-krylov».FCG.POD.accuracy_test`](../MSRB-krylov/FCG/POD.lean#L183)

## Rank selection and exact examples

Algorithm 2   /   Sections 2.1, 3.2 and 4.3

### Minimum rank for a given tolerance

Eq. (7)   ·   p. 4

Given the singular values, the chosen prefix is the smallest satisfying the energy threshold. A zero spectrum gives rank zero. Geometric tightening eventually retains all positive modes. A search may repeat or skip ranks.

[`«MSRB-krylov».Selection.minimal`](../MSRB-krylov/Selection/Rank.lean#L39) · [`«MSRB-krylov».Selection.zero_rank`](../MSRB-krylov/Selection/Rank.lean#L46) · [`«MSRB-krylov».Selection.tighter`](../MSRB-krylov/Selection/Rank.lean#L57) · [`«MSRB-krylov».Selection.reaches`](../MSRB-krylov/Selection/Rank.lean#L108)

### Stopping and acceptance

Algorithm 2   ·   p. 7

The single-level model separates certification, exhaustion, empty samples and unavailable tests. Return at exhaustion does not imply success. The first passing tolerance can skip the smallest rank that meets the Krylov target.

[`«MSRB-krylov».Selection.terminates`](../MSRB-krylov/Selection/Loop.lean#L57) · [`«MSRB-krylov».Selection.first_stop`](../MSRB-krylov/Selection/Loop.lean#L68) · [`«MSRB-krylov».Selection.guarded_iff`](../MSRB-krylov/Selection/Loop.lean#L129) · [`«MSRB-krylov».Selection.reduction`](../MSRB-krylov/Selection/Loop.lean#L109)

### Two FGMRES tests can increase

Eqs. (24) and (51)   ·   algebraic counterexample

For one fixed snapshot matrix, ranks 1, 2 and 3 give squared defects 9/52, 4/13 and 0. The sweep-free bounds are 3/5, 4/5 and 0. Both grow at rank 2. This example uses matrix assumptions and makes no claim about any particular DG mesh.

[`«MSRB-krylov».Selection.Counterexample.both_increase`](../MSRB-krylov/Selection/Nonmonotone.lean#L116) · [`«MSRB-krylov».Selection.Counterexample.rank_path`](../MSRB-krylov/Selection/Nonmonotone.lean#L161)

### FCG has a monotone indicator

Eq. (71)   ·   p. 16

For nested spaces and fixed evaluated errors, best approximation makes the maximum indicator nonincreasing. Exact inclusion gives zero for nonzero training errors. Remark 5.1 on p. 24 discusses round-off, which is outside this real-arithmetic model.

[`«MSRB-krylov».Selection.worst_mono`](../MSRB-krylov/Selection/FCG.lean#L55) · [`«MSRB-krylov».Selection.fcg_success`](../MSRB-krylov/Selection/FCG.lean#L72) · [`«MSRB-krylov».Selection.accepted_step`](../MSRB-krylov/Selection/FCG.lean#L85)

### Correction quality versus step quality

Eqs. (54) and (63)   ·   exact examples

In the three-dimensional identity example, E² = 2/3 and c = 1/3 give a squared contraction of 1/2. A different example lowers the squared correction error from 6 to 2 while raising the squared error after the FCG step from 0 to 9/13. These comparisons answer different questions.

[`«MSRB-krylov».FCG.Example.nontrivial`](../MSRB-krylov/FCG/Example.lean#L80) · [`«MSRB-krylov».FCG.FineExample.better_approximation`](../MSRB-krylov/FCG/FineExample.lean#L78) · [`«MSRB-krylov».FCG.FineExample.worse_approximation`](../MSRB-krylov/FCG/FineExample.lean#L86)

## Where PaperLib enters the proofs

Lean 4.37.1   /   PaperLib bad0998200   /   298 original declarations and 13 additions

### Galerkin projection

Section 2 and Lemma 4.1   ·   ReducedBasisProjection

PaperLib proves positivity and invertibility of the reduced matrix, the residual test and uniqueness. The MSRB-krylov proof reverses the residual sign and uses symmetry to obtain energy orthogonality. Snapshot recovery only needs an invertible reduced system.

[`«MSRB-krylov».FCG.gram_posDef`](../MSRB-krylov/FCG/Galerkin.lean#L63) · [`«MSRB-krylov».FCG.galerkin_test`](../MSRB-krylov/FCG/Galerkin.lean#L47) · [`«MSRB-krylov».FCG.reduced_unique`](../MSRB-krylov/FCG/Canonical.lean#L19) · [`«MSRB-krylov».Selection.exact_correction`](../MSRB-krylov/Selection/Loop.lean#L146)

### Arnoldi and least squares

Algorithm 1   ·   Frobenius and FlexibleGMRES

For a completed run, the trial columns and Hessenberg matrix satisfy PaperLib’s flexible Arnoldi relation. Its residual identity and minimizing coefficients apply in correction coordinates. The general proof uses column isometry before the final normalization, so a zero remainder is allowed.

[`«MSRB-krylov».FGMRES.Arnoldi.paperlib_relation`](../MSRB-krylov/FGMRES/PaperLib.lean#L36) · [`«MSRB-krylov».FGMRES.Arnoldi.paperlib_norm`](../MSRB-krylov/FGMRES/PaperLib.lean#L50) · [`«MSRB-krylov».FGMRES.Arnoldi.paperlib_minimal`](../MSRB-krylov/FGMRES/PaperLib.lean#L59)

### Cholesky evaluation

Corollary 4.4   ·   BlockCholesky

For a basis indexed by Fin p, PaperLib constructs an invertible lower triangular factor. The original evaluation theorem accepts any valid factor. The local block proof still shows how to reuse the old forward solution when adding columns.

[`«MSRB-krylov».FCG.canonical_evaluation`](../MSRB-krylov/FCG/Canonical.lean#L26) · [`«MSRB-krylov».FCG.cholesky_evaluation`](../MSRB-krylov/FCG/Cholesky.lean#L91)

### Weighted snapshots

Remark 4.5   ·   WeightedPod and CompactSVD

Apply an ordered thin SVD to the weighted, normalized snapshot matrix. Split the modes into retained and discarded columns. Weighted orthogonality supplies full column rank. The MSRB-krylov tail estimate then gives the same samplewise factor √(N Γ).

[`«MSRB-krylov».FCG.POD.weighted_data`](../MSRB-krylov/FCG/Weighted.lean#L60) · [`«MSRB-krylov».FCG.POD.canonical_data`](../MSRB-krylov/FCG/Weighted.lean#L84) · [`«MSRB-krylov».FCG.POD.canonical_pod_bound`](../MSRB-krylov/FCG/Weighted.lean#L92)

### Preserving the original scope

Regression checks   ·   README.md and docs/verification.txt

The original theorem headers were retained. We compared the elaborated types on Lean 4.37.1 before and after integration. Axiom checks cover every listed theorem. These checks concern exact arithmetic and do not certify a floating-point SVD or Cholesky implementation.

[`«MSRB-krylov».FCG.exact_identity`](../MSRB-krylov/FCG/Theorem.lean#L59) · [`«MSRB-krylov».FGMRES.Arnoldi.norm_eq`](../MSRB-krylov/FGMRES/Residuals.lean#L120) · [`«MSRB-krylov».FCG.POD.pod_tail_bound`](../MSRB-krylov/FCG/POD.lean#L160)
