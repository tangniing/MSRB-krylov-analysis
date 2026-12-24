# Isotropic diffusion · Tables 6–8 and Figure 5

Compare adaptive and fixed MSRB-FCG on the isotropic diffusion problem in Section 5.2.1. For sample 18, the sensitivity study also records the orthogonalization angle and energy error reduction at the third update.

[FCG guide](../README.md) · [Paper tables and figures](../README.md#paper-records) · [Local data paths](../README.md#data-and-results)

**Snapshot generation and workflow**

Start a fresh MATLAB session in this folder. Generate snapshots only if compatible inputs are missing. The default output paths are relative to this example folder.

```matlab
generate_snapshot_isotropic    % Only if snapshots are missing
run_msrb_fcg_comparison        % Tables 6 and 7
run_ad_msrb_fcg_sensitivity    % Table 8 and angle data
```

## Run the stages separately

```matlab
offline_msrb_fcg      % Train the adaptive model
clc; clear
online_msrb_fcg       % Load matching standalone bases
```

Both scripts read [setup_isotropic_fcg.m](setup_isotropic_fcg.m). For external snapshots, set `poi_workflow_config.snapshot_dir` to the directory containing `snapshot_model.mat` and the matching solutions before training. Reapply any nondefault model settings after `clear`. If training used a custom `output_dir`, set `poi_workflow_config.basis_dir` to that directory before testing. Use `run_msrb_fcg_comparison` for the shared comparison of both ROMs with CG and GMG-FCG.

**Settings**

- Use 11 points on each parameter axis over `[2, 3]`. Match the 80 × 80 × 80 mesh in the generator and both workflows.
- In `adaptive_workflow_config`, set `run_mode = 'both'` and `memory = 2`. Use adaptive targets `[1e-4 1e-3]` and fixed POD tolerances `[1e-3 1e-3]`.
- Keep all [six settings for Table 8](#table-8-settings) in `sensi_config.settings`. One run produces all six rows and the angle data.

**Checks**

```matlab
addpath('tests')
test_permanent_gmg_fallback
test_active_operator_workflow
test_isotropic_affine_model
test_paired_workflow
test_ad_msrb_fcg_sensitivity
```

## Paper experiments

| Experiment | Script | Settings and local inputs |
| --- | --- | --- |
| Training snapshots | [`generate_snapshot_isotropic.m`](generate_snapshot_isotropic.m) | Generate the training set once for each mesh and parameter grid. |
| Table 6, offline selection | [`run_msrb_fcg_comparison.m`](run_msrb_fcg_comparison.m) | `run_mode = 'both'`, `tau_rel = 1e-4`, `tau_rel_growth = 10`. |
| Table 7, paired comparison | [`run_msrb_fcg_comparison.m`](run_msrb_fcg_comparison.m) | `memory = 2` and `pod_tolerances = [1e-3 1e-3]`. |
| Table 7, optional fixed-only check | [`run_msrb_fcg_fixed.m`](run_msrb_fcg_fixed.m) | Runs the fixed model independently. Use the paired comparison above for the published timing. |
| Table 8, sensitivity | [`run_ad_msrb_fcg_sensitivity.m`](run_ad_msrb_fcg_sensitivity.m) | Keep all six rows of `sensi_config.settings`. |
| Table 8, angle analysis | [`export_orthogonalization_angles.m`](solvers/export_orthogonalization_angles.m) | The sensitivity script calls this function. |
| Figure 5, left | [`plotting/plot_figure_05_solution.m`](plotting/plot_figure_05_solution.m) | Use `test_index = 18` and the saved fields from the paired run. |
| Figure 5, right | [`plot_figure_05_residual_bounds.m`](plot_figure_05_residual_bounds.m) | Use `sample_index = 18` and `result_source = 'compare'`. |

**Figure 5 field data.** Keep `adaptive_workflow_config.save_solution_fields = true` when running the paired comparison. The solution plotter selects the newest complete paired adaptive field set.

## Table 8 settings

Each row of `sensi_config.settings` gives the number of levels, FCG memory, first target and growth factor, in that order.

| Row | MATLAB settings | Targets by level |
| --- | --- | --- |
| 1 | `[2 1 1e-2 1]` | `[1e-2 1e-2]` |
| 2 | `[3 1 1e-2 1]` | `[1e-2 1e-2 1e-2]` |
| 3 | `[2 1 1e-3 100]` | `[1e-3 1e-1]` |
| 4 | `[2 1 1e-1 1e-2]` | `[1e-1 1e-3]` |
| 5 | `[3 1 1e-1 1]` | `[1e-1 1e-1 1e-1]` |
| 6 | `[3 3 1e-1 1]` | `[1e-1 1e-1 1e-1]` |

<details>
<summary>Detailed workflow, output files and diagnostics</summary>

## Comparison settings

The comparison and the two standalone stages share [setup_isotropic_fcg.m](setup_isotropic_fcg.m). Running `offline_msrb_fcg` alone trains one adaptive ROM. Running `online_msrb_fcg` alone reads its saved bases. Use `poi_workflow_config` to override stage settings in the workspace.

Choose the comparison mode in `run_msrb_fcg_comparison.m`. The default is one timed solve per method and parameter with no warmup. The following optional settings enable warmup and three timed repeats.

```matlab
adaptive_workflow_config.run_mode = 'both'; % 'adaptive', 'fixed', or 'both'
adaptive_workflow_config.pod_tolerances = [1e-3 1e-3]; % Fixed policy only.
adaptive_workflow_config.online_timing_repeats = 3; % Both mode only.
adaptive_workflow_config.online_warmup = true;     % Both mode only.
```

`adaptive` uses the existing adaptive rank-selection workflow. `fixed` uses the prescribed POD tolerance vector and standard SVD; its length determines the number of ROM levels. `both` trains the two policies separately from the same snapshots, then runs ROM-adaptive, ROM-fixed, GMG-FCG and CG together. In `both` mode the fixed vector must contain one tolerance per `total_aware_level`. The standalone `run_msrb_fcg_fixed.m` remains available for compatibility.

For every test parameter in `both` mode, matrix/RHS assembly, parameter-dependent GMG setup and the reference solution are computed once and shared. Each solver starts from zero, with the same stopping tolerance, memory window and GMG smoother. With warmup enabled, all four solvers run on the first parameter before timing. Measured solves rotate their execution order across samples and repetitions. Reported solve times are per-parameter medians, with all repetitions retained for inspection. Single-policy modes retain their existing timing protocol.

Shared assembly time is charged equally to each method. The same measured GMG setup time is charged in full only to methods that actually apply GMG; it is not divided between methods. Thus `total_seconds = assembly_seconds + charged_gmg_setup_seconds + median_solve_seconds` estimates each method's individual per-query cost, rather than the wall time of the comparison harness. References, warmup, diagnostics and extra timing repetitions are excluded. One-time affine assembly, GMG geometry construction and basis loading are stored separately in the paired summary; include applicable one-time costs when reporting a whole-batch cost.

New paired comparisons use the ordinary archive layout, with `compare-` prepended to each policy's experiment name: `offline-results/compare-adaptive-...`, `offline-results/compare-fixed-...`, and the same names under `online-results/`. Offline directories contain the respective bases and cost tables; online directories contain the respective histories plus the shared `performance.csv`, `average_performance.csv`, `iteration_comparison.csv` (all test parameters), `shared_setup_reference.csv`, `timing_repeats.csv`. The shared comparison figure is in `plot/<adaptive-run>/`. All four directories contain the combined `workflow_summary.mat`, `workflow.txt` and `workflow.pdf`. Timestamped original logs live in the usual `offline-results/worklogs/`. The returned `output_dir` points to the adaptive online directory; `variants{k}.config` gives all four paths. The two cost-percentage tables use the same shared CG baseline. Paired archives are excluded from single-policy pruning so neither half is removed independently. Paired timing uses version `paired-shared-setup-median-v1`; existing measurements are not rewritten.

Set `snapshot_dir` to reuse an existing compatible snapshot directory. Mesh, PDE version and snapshot settings must agree. The main entry currently defaults to an 80 x 80 x 80 mesh, 30 online samples and seed 10086. All workflows compare MSRB-FCG with CG and GMG-FCG on the same seeded test parameters. Keep their online settings consistent when comparing independent archives.

## Coefficient and parameter domain

`run_msrb_fcg_fixed.m` also keeps its configuration and complete workflow in the entry script. Set `fixed_rank_workflow_config.parameter_bounds` and a matching `snapshot_dir` at the top. `pod_tolerances` determines the number of levels and each fixed POD truncation. `evaluation_sample_count` and `validation_strategy` select energy-diagnostic samples; they do not enable adaptive rank selection. Fixed-run geometry diagnostics directly compute `e'*A*e`, `(e-w)'*A*(e-w)` and post-FCG error energy. The optional `slowest` sample strategy also uses directly computed before/after energies. Fixed selection therefore retains zero rank-search evaluation cost; optional geometry diagnostics remain separately timed.

The Isotropic diffusion model uses

```text
phi = (x-0.5)^2 + 4*(y-0.5)^2 + (z-0.5)^2
kappa = 1 + 10^mu1 * sin(20*pi*phi)^2
g_D = (3-mu2)*cos(10*pi*phi) + (mu2-2)*cos(10*pi*(x+y+z))
mu1 in [a1,b1], mu2 in [a2,b2]
```

The source remains fixed; the Dirichlet data use the formula above. Set `config.parameter_bounds = [a1 b1; a2 b2]` in `setup_isotropic_fcg.m` to choose the run's domain. Online tests sample uniformly in this box; internal validation selects from the loaded training parameters. This setting does not modify the global model file or generate new snapshots. Set `snapshot_dir` to data with the same domain in its model metadata. To generate new data, set the default bounds in `materials/isotropic_model_definition.m` and the two training grids in `generate_snapshot_isotropic.m`; generator checks read those model bounds. Omitting the workflow option uses the model defaults. Offline snapshots and online bases are checked against the selected domain, which is saved with the run and bases.

The boundary weights sum to 1. For `mu2` in `[2,3]` they are nonnegative, with endpoint data `g_radial` and `g_planar`. The default domain is `[2,3]^2`, with 11 points per parameter (121 snapshots), and model identity `unshifted-dirichlet-sum1-v3`. Entry scripts use `data/unshifted-box2-3`. Existing data can be reused only when its domain and boundary formula match the model metadata; otherwise regenerate snapshots and retrain.

The exact affine expansion is `A = A0 + 10^mu1*A1`, with component fields `1` and `sin(20*pi*phi)^2`. Boundary elimination and reduced operators use these two components.

## Manual settings

- Adaptive: `tau_rel`, `tau_rel_growth`, `alpha_svd`, `total_aware_level`, `memory`, and evaluation sample count. No prescribed first-level POD tolerance is needed.
- For fixed first-level POD followed by adaptive selection, set `run_mode='adaptive'` in `run_msrb_fcg_comparison.m` and `first_level_selection='fixed-pod'` in `setup_isotropic_fcg.m`.
- Fixed: `pod_tolerances = [1e-3, 1e-3]` prescribes one POD tolerance per level. Its length determines the number of levels; different tolerances at different levels are supported. The resulting dimensions are selected by POD, not prescribed directly.
- Online: `ntest`, `test_seed`, `tol`, `maxit`, reference-solve settings, and optional `save_solution_fields` for the existing 3-D field plots.
- Plot: `plot_figure_05_residual_bounds` defaults to `result_source='compare'`. Empty experiment names select the newest completed comparison matching the current model in `online-results/compare-adaptive-*/`. All four methods come from that shared run. Grid, aware levels, memory and fixed POD tolerances are read from the archive. Set `adaptive_experiment` to an exact folder name to select an older comparison; an optional `fixed_experiment` must name its paired fixed archive. `fixed_pod_tolerances=[]` accepts the saved tolerances; a scalar or vector filters comparisons. Use `result_source='independent'` for the previous selection of compatible individual online summaries. `sample_index` and `max_iteration` control the displayed sample and residual plot iteration limit. Incompatible test parameters or solver settings are rejected.

## Rank selection and FCG

The adaptive target is `tau_m = tau_rel * tau_rel_growth^(m-1)`. For example, `tau_rel=1e-3` and `tau_rel_growth=5` give `1e-3`, `5e-3`, `2.5e-2` for three levels. Growth `1` restores a constant target; all targets must be below `1`. The active target is saved in `rank_summary_*.txt` and each basis's `rank_selection.tau_rel`. This is an offline selection target; online stopping tolerance and energy-bound definitions are unchanged.

In `run_msrb_fcg_comparison.m`, every level, including level 1, chooses its POD tolerance by checking the level's `tau_rel` target on ten representative active training samples by default. The search starts internally at `1e-1` and multiplies the candidate tolerance by `alpha_svd = 0.1` until all selected samples pass, or the numerical full rank is reached. The internal `eps_svd_initial` field is only a search seed, not an accepted first-level tolerance; advanced callers may override it. Only tolerance-derived ranks are tested, and repeated ranks are skipped. A full-rank failure is recorded through `target_met=false` and `fallback_used=true`. The selected tolerance is saved as `expansion_pod_tolerance` in the rank summary and `pod_tolerance` in the cost table. Level 1 now incurs validation cost and uses the same Cholesky-cache reuse as later levels. New adaptive archives have an `alllevels` selection tag and cannot silently reuse old fixed-first bases. The fixed-POD workflow continues to use its prescribed per-level tolerances.

The origin adaptive workflow fixes level 1 directly from `eps_svd_initial`, without checking its energy target. Its level-1 evaluation cost is zero. Levels 2 and later restart their tolerance search at `eps_svd_initial` and use the same level-indexed target schedule as the automatic workflow (thus level 2 uses `tau_rel*tau_rel_growth`). Origin archives use `origin-ini` in the folder name and the original `firstpod` basis tags; their selection metadata is distinct from all-level adaptive runs, so both configurations survive result retention. Matching older fixed-first bases remain loadable through this policy.

The adaptive Galerkin ROM criterion uses Eqs. (4.21)–(4.25). For each validation sample it computes the denominator `E=r'*e` once per level and reuses it across randomized sketch expansions. At each candidate rank it extends the Cholesky factor and accumulates the squared norm of the forward solution by adding `norm(y_new)^2`. A sample passes when its cumulative captured energy is at least `(1-tau_rel^2)*E`. Back substitution uses the final cached factors and forward solutions in the FCG update. The energy identity assumes `r=A*e`. Signed tail estimates are saved for diagnostics, including negative values caused by roundoff or a mismatch between the residual and reference error. Only the displayed maximum error is floored at zero before taking its square root. Verification time and count are zero.

The default Isotropic diffusion offline FCG update projects and reconstructs one sample at a time. Reduced solves and history orthogonalization remain separate for each parameter. Available evaluation factors are reused. Converged training trajectories retain the existing active-sample filtering rule. Online queries remain independent.

## Archives and timing

Each invocation writes to a fresh timestamped directory. For single-policy runs, after both numerical stages and their completion logs succeed, older completed offline/online pairs with the same numerical configuration are removed. Thus each single-policy configuration retains only its newest completed result; a failed run never deletes the previous completed pair. Paired comparisons are retained with the `compare-` prefix described above.

- `offline-results/<experiment>/`: configuration, bases, per-level timing/rank tables, detailed offline summary, workflow stage times and summary. After the online CG baseline is available, `offline_cost_seconds.txt`, `offline_cost_percent.txt`, and `offline_cost_table.tex` report the four offline cost columns separately.
- `online-results/<experiment>/`: per-sample and average performance, both 2-norm and A-inverse residual histories, reference accuracy, geometry diagnostics, and `energy_bounds.txt`.
- Both archive directories contain `workflow.txt` and `workflow.pdf`. Timestamped originals remain in `offline-results/worklogs/`.
- `offline-results/latest_adaptive.mat` and `offline-results/latest_fixed.mat` point to the newest retained completed run of each mode and are refreshed before removing duplicates.
- `plot_figure_05_residual_bounds.m` exports two independent figures in `plot/` with suffixes `-residual` and `-energy-error`. Each has a single-column legend and is saved as vector EPS and 300 dpi PNG. Both legends sit inside the upper-right corner of their axes and have the same width.

Offline production wall time includes loading, assembly, basis construction and result writes; it excludes snapshot generation and optional geometry/benchmark diagnostics. Rank verification that determines acceptance remains part of rank selection. Online production totals include per-parameter assembly, the solver, and GMG setup only for methods that actually apply GMG; reference solves, energy/bound diagnostics and final true-residual verification are excluded. Workflow stage wall times include diagnostics and reporting, and are stored separately from production timings.

The `active-operators-v2` timing definition separates operator construction from evaluation at every level. `operator_build_seconds` equals `operator_affine_seconds`: it includes the within-level projections of the two nonzero affine components. Cross-level operators are not constructed or required. The loader reads only the active operators and checks PDE metadata and per-level targets; bases from another parameter domain must be retrained. Archived timings retain their original interpretation.

`evaluation_seconds` (also exposed as `rank_selection_seconds`) excludes operator projections but includes validation residual projection, small-matrix assembly, Cholesky updates, error evaluation, and acceptance-critical verification. `rank_selection_wall_seconds` retains the inclusive rank-selection interval. The legacy `rank_projection_seconds` is an aggregate of operator and validation-residual projections, not an additional cost to sum; `rank_residual_projection_seconds` isolates the latter.

The runtime audit also removed repeated training right-hand-side construction/norms, contraction-energy calculations unused by the representative-sample strategy, unused zero fine-action vectors/setup, eager assembly of unvisited online ROM levels, and an empty GMG-cache timing placeholder. Contraction energies remain enabled for the `slowest` sampling strategy. Geometry sampling and history collection are excluded from per-level production times; diagnostic-table construction is excluded from workflow production time via `diagnostic_reporting_seconds`. Online diagnostic array initialization is included in the excluded diagnostic interval.

The comparison driver constructs the grid hierarchy and prolongations once per online run via `build_isotropic_gmg_geometry`. `setup_isotropic_gmg(A, nelems, geometry)` reuses these across samples while rebuilding all parameter-dependent coarse matrices, forward/backward GS triangular factors and the coarse Cholesky factor. The original two-argument setup call still constructs its own geometry. A mismatched grid is rejected. The per-parameter hierarchy is shared with ROM-FCG if needed. ROM-FCG is charged this setup only when its `gmg_application_count` is positive; the count includes both a GMG fine action and fallback steps. Pure-ROM steps no longer increment `fine_application_count`. Under online timing version `selectable-gmg-protocol-v5` (previously `sgs-gmg-protocol-v4`), `gmg_geometry_seconds` records the one-time shared geometry construction separately from per-query totals; `workflow_result.online_shared_geometry_seconds` preserves it in the workflow summary. Include it once when reporting whole-batch production cost. CG and GMG-FCG initialize the residual directly as `b` for omitted/empty or explicitly zero initial guesses; nonzero initial guesses retain `b-A*x0`. Snapshot/reference solves, bound and geometry evaluations, optional rank benchmarks, and final true-residual verification remain outside production solver costs. Acceptance-critical rank verification, FCG history products, and the final offline FCG update remain included because they determine the trajectory or the reported per-level FCG cost. Output writing remains part of the independent offline production wall time; it is not added to any of the four table columns.

The exported cost tables use the same experiment's average CG `total_seconds` as their normalization baseline. Evaluation, basis construction, and operator construction are per-level totals; only FCG is divided by the original training sample count. No column is averaged over levels. `workflow_summary.mat` stores both tables and the normalization metadata. The measured total offline wall time remains independent because it also includes loading, assembly, and output work. Old archives retain their original measurements and timing version. Rerun the workflow to obtain current costs; do not relabel old totals by merely subtracting cross-level projection time, since this cleanup also removes other work and changes when GMG setup is charged.

## Residual history and bounds

The upper panel plots the solver's relative 2-norm residual and includes its stopping-tolerance line. The lower panel plots the relative energy error

```text
E_m = ||r_m||_{A^{-1}} / ||r_0||_{A^{-1}}.
```

The stored `Ainv_residual_history` evaluates this using the reference-based energy error `sqrt((u_ref-u_m)'*A*(u_ref-u_m))`, normalized by its initial value. Equality with the A-inverse residual norm is exact for an exact reference; actual evaluation is limited by reference-solve accuracy. The original 2-norm stopping condition is unchanged. The lower panel has no stopping-tolerance line.

The upper panel shows CG, GMG-FCG, MSRB-FCG and AD-MSRB-FCG, starting at `m=0` and displaying at most 20 updates by default. The lower panel shows every completed adaptive FCG update, including the GMG phase:

```text
one-step bound  = epsilon_m * E_{m-1}
cumulative bound = E_0 * product(epsilon_j, j=1,...,m)
```

Here `epsilon_m = ||e_{m-1}-w_m||_A / ||e_{m-1}||_A` uses the actual ROM or GMG correction. In exact arithmetic, A-orthogonalization against retained directions and the FCG line search give `||e_m||_A <= ||e_{m-1}-w_m||_A`, so the same defect bound and its cumulative product apply through the GMG phase. Pure-Galerkin angle identities remain restricted to ROM steps. These numerical diagnostics use the same high-accuracy reference as the energy histories.

New runs save all steps in `online_result.energy_bounds` and `energy_bounds.txt`, with `is_rom_step` identifying the phase. Older archives already store every correction defect in `runs{sample,1}.inexactness`; the plot reconstructs the complete bounds from these saved values without rerunning the solver or changing archived timings. The last-ROM annotation continues to mark the last ROM update, rather than the final GMG update.

## Six-group sensitivity batch

`run_ad_msrb_fcg_sensitivity.m` is the entry for a jointly timed Table 8. Its editable
`settings` matrix contains the six rows in the table, ending with
`Nw=3, t=3, tau=[.1 .1 .1]`. By default it trains all six ROMs, then runs
them together with one GMG-FCG baseline and one CG baseline. For each test
parameter, matrix/RHS assembly, GMG construction and the reference solution
are performed once and shared. Every ROM is charged the same full assembly
and GMG setup time, including queries converging before GMG fallback; CG is
charged assembly only. Thus differences between ROM total times come from
their measured solve times. Each ROM uses its own memory setting; the GMG
baseline uses `baseline_memory=1`.

The default timing protocol warms up each solver on the first parameter,
rotates the order across samples and repeats, and uses three-repeat median
solve times per parameter. Reference solves, warmup and diagnostics are
excluded from online totals. One-time affine assembly, GMG geometry and
basis loading are reported separately. These costs are not divided by six.
`online_isotropic_paired` supports this six-ROM experiment while retaining the
original adaptive/fixed comparison's setup charging based on actual GMG use.

Each sensitivity batch stores models under `offline-results/shared-six-<timestamp>/` and figures under `plot/shared-six-<timestamp>/`. The matching `online-results/shared-six-<timestamp>/` folder contains the combined
`workflow_summary.mat` and TXT/PDF worklog, `performance.csv`,
`shared_setup_reference.csv` (including construction counts),
`timing_repeats.csv`, `sensitivity_summary.txt`, `angle_summary.txt`,
`table8_sensitivity.tex`, the third-step diagnostic table `angle_gain.tex`, and per-group online archives plus
`worklogs/run01` through `run06` TXT/PDF reports. Break-even counts include
recorded snapshot assembly/solve costs and offline training; unavailable
snapshot costs produce an unavailable break-even count rather than zero.

Set `sensi_config.reuse_batch_dir` to an existing six-group batch to reuse
matching trained bases and their original offline production costs while
remeasuring the entire online comparison. All offline selection settings
are checked, and the reuse source is saved. Leave it empty to retrain.
`poi_sensi_overrides` allows the same settings to be supplied programmatically.

## Verification

Small-grid checks cover the automatic, origin and fixed workflows, nonuniform fixed tolerances, saved energy/product bounds, direct A-inverse norm agreement, PDF worklogs and combined figure export. Full-size numerical experiments are run separately with the chosen settings.

Run the following checks from the repository root.

```matlab
addpath('3d_examples_FCG/isotropic_diffusion/tests')
test_isotropic_affine_model
test_parameter_bounds
test_fixed_inline_workflow
test_paired_workflow
test_galerkin_verification
test_randomized_pod
test_active_operator_workflow
test_online_geometry_and_initial_guess
test_result_retention
```

It covers automatic, origin and fixed workflows, first-level energy acceptance checked against a direct Galerkin solve using the prescribed initial tolerance, nonzero-component projections, compatible archives with unused fields, rejection of phase-dependent bases and of fixed-first bases under all-level selection, coexistence of origin and automatic archives, disjoint timings and CG normalization, early ROM convergence without GMG, empty-space fallback, energy bounds, and text/LaTeX exports. Test archives are written to temporary directories.

The geometry/initial-guess test uses a multilevel grid, two parameters, cached and uncached setups, a mismatched grid, and zero, nonzero, omitted, and already-converged initial guesses.

## POD decomposition choice

`setup_isotropic_fcg.m` exposes `svd_method = 'standard'` (the default economy SVD) or `'randomized'`. Randomized mode is available for Euclidean pure-ROM adaptive selection with `tau_rel` checked at every level. Its controls are `randomized_svd_rank` (initial target rank, default 20), `randomized_svd_oversampling` (10), `randomized_svd_power_iterations` (1), and `randomized_svd_seed` (10086). A private random stream leaves the online test parameter stream unchanged.

Randomized POD forms a range basis, performs SVD on the projected matrix, and explicitly measures the snapshot component outside that range. POD candidate tails and reported equivalent tolerances include that component. If either the evaluated ROM energy target or the selected POD tolerance fails, the target sketch rank grows; reaching the full matrix dimension uses ordinary SVD. Every attempt is included in basis, operator and evaluation costs. Basis metadata records the actual method, discarded tail, attempted space sizes and any standard-SVD fallback. A distinct `_rs` basis tag and complete randomization metadata prevent loading an incompatible basis. Run `tests/test_randomized_pod` for deterministic/error-accounting and small-grid workflow checks. This option does not guarantee a speedup; benchmark the saved production costs on the intended problem.

## Three-dimensional solution fields

Enable `save_solution_fields = true` in the workflow settings to save nodal solution and residual fields. Run `plotting/plot_figure_05_solution.m` directly; it adds its own dependencies and selects the newest paired adaptive run in `online-results` with a complete matching set of field files. Set `experiment_name` to an exact archive folder name to choose a specific run, and `test_index` to choose the test sample. The configuration tag is taken from the saved filenames, so tolerances do not need to be entered again. PNG and EPS figures are written to `plot/` as `figure_05_field_ini<initial tolerance>-rel<target>-t<memory>_solution` and `_residual`, using the saved `config.mat`. Filenames contain no timestamp or sample number: plotting another run or sample with the same ini/rel/t replaces those figures.

All-level adaptive runs use the distinct prefix `figure_05_field_auto-start<search seed>-rel<target>-growth<factor>-t<memory>` so their plots do not overwrite older fixed-first figures. Solution exports include the prescribed Dirichlet boundary values. The plotter also restores those values for older archives that left boundary rows at zero. Nodal residuals are defined on free nodes and remain zero on prescribed boundary nodes.

## Result retention

`prune_isotropic_results(root)` previews retention; `prune_isotropic_results(root, false)` removes duplicate completed pairs. The workflow calls it after successful completion. Grouping compares the saved numerical configuration, including mesh, method, POD tolerances, memory, selection settings, snapshot source, solver tolerances, test count and seed. Output paths, `save_solution_fields`, and optional benchmark reporting are excluded. Different solver tolerances remain different configurations. Both result directories are removed together for each superseded run; incomplete/unreadable records are left intact. Snapshot data, worklogs, and `plot/` are outside this cleanup.

## GMG and energy diagnostics

`run_msrb_fcg_comparison.m` defaults to forward GS before coarse correction and backward GS after it for both the GMG baseline and fallback. It exports `gmg_spd_setup.csv` with each parameter's single setup time, structural symmetry checks, randomized bilinear symmetry defect and projected minimum eigenvalue. Probes are diagnostics and do not prove positivity on the entire fine space; the SPD argument uses the SPD PDE, Galerkin coarse operators, adjoint smoothing and exact coarse Cholesky solve. Probe time is excluded from solver timing. The one-time geometry construction is reported separately.

The adaptive entry also exports `residual_energy_protocol.png/.pdf`: paired residual histories and actual reference-based A-energy errors with one-step/product energy bounds on the pure-ROM prefix. Reference solves are checked using their true residual, with up to two additional restarts when needed. These diagnostics do not add a 2-norm error bound.

## GMG smoother switch

Set `gmg_smoother` in `setup_isotropic_fcg.m` for the adaptive entry. Choose `weighted-jacobi` or `symmetric-gauss-seidel`; the default remains symmetric GS. The Isotropic diffusion fixed-rank entry exposes the same switch. The setting controls both the GMG baseline and ROM-FCG fallback. Pure-ROM Galerkin steps retain their existing correction.

```matlab
adaptive_workflow_config.gmg_smoother = 'weighted-jacobi'; % Or 'symmetric-gauss-seidel'.
adaptive_workflow_config.gmg_jacobi_weight = 2/3;
```

Weighted Jacobi uses the specified weight (default 2/3) for one pre- and one post-sweep. Symmetric GS uses forward pre-smoothing and backward post-smoothing. Both retain the same Galerkin hierarchy and coarse Cholesky solve. The GMG weight is independent of `jacobi_omega`, which belongs to an optional ROM fine action. If that fine action itself is GMG, it also inherits the selected GMG smoother and records its identity in basis metadata.

For symmetric GS, `setup_isotropic_gmg.m` precomputes `lower=tril(A)`, `upper=lower'`, and `strict_lower=tril(A,-1)` at each noncoarsest level. `apply_isotropic_gmg.m` retains the zero-initial-guess forward sweep `lower\r` and uses `upper\(r-strict_lower*x)` for each backward sweep. This is algebraically equivalent to `x+upper\(r-A*x)` and replaces that full sparse product with a strict-lower product. Triangular extraction stays outside the V-cycle, at the cost of storing the additional sparse matrix. The optimization applies to both the GMG baseline and fallback, including multiple sweeps and block right-hand sides. Weighted Jacobi is unchanged.

`tests/test_gmg_sgs_post_smoothing.m` checks the backward Gauss-Seidel update, symmetry, positivity and Krylov convergence on small grids with vector and block right-hand sides.

Saved configurations and `gmg_spd_setup.csv` identify the smoother and weight. SPD diagnostics handle both branches; for Jacobi they additionally report a row-sum spectral upper bound and whether `omega * bound < 2` certifies sufficient damping. A false damping certificate is inconclusive because the bound can overestimate the spectrum; randomized positivity probes are not a full-space proof. No automatic damping change is made. Previous results retain their original settings and timings. This switch was added by source inspection only; no experiments were rerun.

</details>
