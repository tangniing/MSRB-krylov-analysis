# Anisotropic diffusion · Tables 9–10 and Figure 6

Compare two ways to evaluate candidate ranks on the same training trajectory in Section 5.2.2. The online study compares CG, GMG-FCG and three MSRB-FCG models.

[FCG guide](../README.md) · [Paper timings and figures](../README.md#paper-records) · [Local data paths](../../2d_example_results/README.md)

**Snapshot generation and workflow**

Start a fresh MATLAB session in this folder. All paths below are relative to `2d_example_results/FCG/anisotropic_diffusion/` inside the project. Generate the snapshots locally before the first run.

```matlab
generate_snapshot_anisotropic  % Only if snapshots are missing
run_direct_vs_incremental      % Table 9
run_ad_msrb_fcg                % Table 10, adaptive
run_msrb_fcg_fixed             % Table 10, loose or tight
```

**Settings**

- For Table 9, use `benchmark_repeats = 3`. The direct method solves the reduced system and evaluates the error explicitly. The incremental method updates a Cholesky factor.
- For Table 10, use `memory = 2` and adaptive targets `[1e-4 1e-3 1e-2]`. Run the fixed script separately for each `santo_config.pod_tolerances` vector listed below.
- Use sample 6 for both panels of Figure 6. The two plotting scripts read different saved runs.

**Checks**

```matlab
addpath('tests')
test_direct_rom_error
test_adaptive_only_workflow
test_fixed_tolerance_workflow
```

## Paper experiments

| Experiment | Script | Settings and local inputs |
| --- | --- | --- |
| Training snapshots | [`generate_snapshot_anisotropic.m`](generate_snapshot_anisotropic.m) | Generate the 600 training samples only if compatible snapshots are unavailable. |
| Table 9, direct vs. incremental | [`run_direct_vs_incremental.m`](run_direct_vs_incremental.m) | `benchmark_repeats = 3`. Compare direct evaluation with incremental Cholesky on the same trajectory. |
| Table 10, CG and GMG-FCG | [`run_ad_msrb_fcg.m`](run_ad_msrb_fcg.m) | Each standard workflow includes both baselines. |
| Table 10, loose | [`run_msrb_fcg_fixed.m`](run_msrb_fcg_fixed.m) | `santo_config.pod_tolerances = [1e-3 1e-3 1e-3]`. |
| Table 10, adaptive | [`run_ad_msrb_fcg.m`](run_ad_msrb_fcg.m) | `santo_config.tau_rel = 1e-4` and `santo_config.tau_rel_growth = 10`. |
| Table 10, tight | [`run_msrb_fcg_fixed.m`](run_msrb_fcg_fixed.m) | `santo_config.pod_tolerances = [1e-5 1e-5 1e-5]`. |
| Figure 6, left | [`plot_figure_06_solution.m`](plot_figure_06_solution.m) | Use sample 6 and the bases from the latest adaptive run. |
| Figure 6, right | [`plot_figure_06_residual_bounds.m`](plot_figure_06_residual_bounds.m) | Use sample 6. Set `fixed_pod_tolerances = 1e-3` to require a loose run. |

**Optional isolated measurements.** Run [rerun.m](paper_results/table_10_baselines/rerun.m) after both standard workflows have completed with the paper settings. It reads their local configurations and trains the three variants under `paper_results/table_10_baselines/`. Use [resume_online.m](paper_results/table_10_baselines/resume_online.m) to repeat the isolated online stage.

<details>
<summary>Detailed workflow, output files and diagnostics</summary>

## Figure 6 settings

`plot_figure_06_solution.m` reads `online_results/*/workflow_summary.mat`. Set `plot3d_config.experiment` (empty means latest completed adaptive run) and `sample_index` at the top. It uses the archived parameter, mesh, bases and solver settings. Since current online summaries omit full solution vectors, the first invocation assembles and replays only that one sample, verifies its true residual, and saves a `-field.mat` cache under `figures/solution_fields/`. Subsequent invocations reuse the cache; `rebuild_solution=true` refreshes it. This visualization computation does not modify experimental timings or rerun offline training. The PNG/EPS/FIG outputs preserve the old transparent isosurfaces, boundary mesh and view; view angles, contour fractions/opacity and slice coordinate are editable at the top. EPS is rasterized to preserve transparency; FIG retains editable objects. Batch settings use `santo_plot3d_overrides`, and exported paths/metadata are returned in `santo_plot3d_result`. The figure filenames include the sample number. The saved plot data identify the source archive.

The residual plot selects the newest completed adaptive run and prefers a compatible fixed run with `1e-3` at all levels. If no loose run exists, it reports the tolerances of the newest compatible fixed run. Set `fixed_pod_tolerances` explicitly to require a particular tolerance. Set `fixed_experiment = 'none'` to omit the fixed curve.

The upper panel shows relative Euclidean residuals (default maximum iteration 30); the lower panel shows the complete adaptive relative energy-error history and bounds reconstructed from saved per-step `inexactness`, including GMG fallback. The gold cumulative bound is dashed, and the purple one-step bound is dash-dot and drawn last. These are diagnostics based on the saved reference solution, not certified bounds on the upper-panel residual. The plot uses a single selected parameter, not averages. Outputs go to `figures/`, with the source adaptive experiment, selected fixed POD tolerances and sample in the filename; the `-data.mat` file records both source archives and settings. The editable plotting settings are at the top of the entry, and batch overrides use `santo_plot_overrides`:

```matlab
santo_plot_overrides = struct( ...
    'adaptive_experiment','', ...
    'fixed_pod_tolerances',1e-3, ...
    'sample_index',6,'max_iteration',30);
plot_figure_06_residual_bounds
```

## Table 10 workflow settings

In `run_msrb_fcg_fixed.m`, edit `pod_tolerances` to prescribe one POD cutoff per level, with `N_w` derived from the vector length. Defaults are `[1e-5,1e-5,1e-5]`, memory 2, weighted Jacobi, grid `[80 80 80]`, and 30 test parameters. For a loose model, use `[1e-3,1e-3,1e-3]`; nonuniform per-level tolerances are also supported. The fixed entry performs no adaptive target search and loads only this model's bases. It uses the same assembly-excluded timing and failed-CG break-even policy as the adaptive entries. Check the smoother settings when pairing runs. Results are saved under `offline_results/run_msrb_fcg_fixed_<timestamp>/` (bases, ranks, offline costs and checkpoint) and `online_results/run_msrb_fcg_fixed_<timestamp>/` (online metrics, histories, figures and complete summary). Matching TXT/PDF worklogs are saved in `worklogs/worklog_run_msrb_fcg_fixed_<timestamp>.*`. Batch overrides use `santo_fixed_tolerance_overrides`; the returned workspace variable is `santo_fixed_tolerance_result`. Scalar fixed-POD configurations in the existing loose/tight workflow retain their original behavior and basis metadata.

`run_ad_msrb_fcg.m` is an independent adaptive-only entry: its settings, single-model training and exports are visible in that script. It loads only one set of ROM bases and does not invoke or train the loose/tight variants. It retains the Anisotropic diffusion FCG algorithm (AD-MSRB-FCG), CG and GMG-FCG timing baselines, detailed online iteration reporting and the recorded-time break-even policy. Initial defaults follow the current adaptive entry: `[80 80 80]`, `N_w=3`, `t=2`, targets `(1e-4,1e-3,1e-2)`, weighted Jacobi with weight `2/3`, 30 test samples, solver tolerance `1e-10` and reference tolerance `1e-12`. Optional overrides use `santo_test_adaptive_overrides`; results are returned as `santo_test_adaptive_result` and saved under matching `offline_results/run_ad_msrb_fcg_<timestamp>/` and `online_results/run_ad_msrb_fcg_<timestamp>/` directories. Matching TXT/PDF logs are saved in `worklogs/worklog_run_ad_msrb_fcg_<timestamp>.*`. The workflow saves an offline checkpoint before starting online tests, and exports a worklog PDF even if an online reference check fails. Compatible snapshots are still required.

Defaults are `[80 80 80]`: 512,000 hexahedral elements and 531,441 nodes before imposing boundary conditions. `generate_snapshot_anisotropic.m` requests 600 training parameters with seed 10086. The paper entries use three ROM levels, memory 2, pure Galerkin ROM, 10 representative active evaluation samples and 30 paired test parameters with seed 10086. The physical model remains the seven-parameter anisotropic model with a nonaffine source. Training snapshots retain their existing mesh/model validation. No speedup, Pareto advantage or target achievement is assumed.

Each entry now contains its editable settings, experiment groups, offline training loop, cost accounting and result saving. Open the entry itself to inspect or change the experimental design; it no longer forwards the whole experiment to a helper.

Numerical components remain shared: `offline_msrb_fcg.m` trains one variant and `solvers/online_anisotropic_diffusion.m` solves the paired test systems and exports their metrics and figures. Each entry calls the offline script through a local function so its temporary workspace cannot overwrite the experiment loop.

Use `santo_test_adaptive_overrides`, `santo_fixed_tolerance_overrides` or `santo_cholesky_overrides` to configure the corresponding entry. New paired runs write to `paper_results/table_09_direct_vs_incremental_<timestamp>/`.

## Offline targets and Table 9

Every adaptive level, including Level 1, performs energy-target validation. The schedule is `tau_m = tau_rel * tau_rel_growth^(m-1)`: defaults `1e-4`, `1e-3`, `1e-2`. Every target must lie in `(0,1)`; growth 1 gives a constant target. The POD search starts at `eps_svd_initial=1e-1` each level and tightens by `alpha_svd=0.1`. Repeated ranks are skipped. A full numerical-rank failure is retained explicitly in `target_met`, rather than presented as a successful target check.

Bases record the initial target and each level's actual target. The metadata version and filename tag distinguish the new target schedule and first-level policy; old fixed-first bases cannot silently enter this workflow. Explicit fixed-POD mode remains available for the loose and tight comparisons, where validation is intentionally absent and the same cutoff is used at every level.

`table9_offline_costs.csv/.mat/.tex` records level, target, rank, evaluation count/status, `evaluation_seconds`, `svd_seconds`, `operator_build_seconds` and `fcg_mean_seconds`. Evaluation excludes affine operator construction. Only FCG is divided by the original training sample count; the other columns are per-level totals. The exported file records seconds. The published Table 9 divides costs by the mean CG time of 4.652930129167 s.

Table 9 compares two rank evaluators. Direct (labelled `naive` in the saved files) rebuilds each candidate's reduced operators, solves the reduced system by LU and computes the remaining error energy explicitly. Incremental extends a Cholesky factor and accumulates the captured energy of the new block. It tests `norm(y)^2 >= (1-tau_rel^2)*E` with `E=r'*e` and reuses the factors for the final FCG back substitution.

The Cholesky workflow replays both evaluators on identical frozen snapshots, residuals, selected evaluation indices and POD ordering. It does not take a second FCG trajectory. Three timing repetitions alternate execution order. `rank_evaluator_repeats.csv` includes evaluator, repetition/order, rank/candidate agreement, total selector time, operator time, evaluation time, factor time and verification time. `table9_cholesky_ablation.*` reports medians, full-selector speedup and factor-time speedup. Factor timing includes the reduced matrix assembly and either the direct LU solve or the incremental Schur complement, Cholesky and forward solve. A decision mismatch is flagged; such a speedup is not a pure reuse comparison. Replay time is excluded from production offline costs.

## GMG protocol and Table 10

The Table 10 entries default to weighted Jacobi with weight 2/3 before and after Galerkin coarse correction, with an exact Cholesky solve at the coarsest level. Shared affine hierarchy construction occurs once. Each test parameter has a single GMG setup, reused across the methods.

For symmetric GS, setup stores `lower=tril(A)`, `upper=lower'`, and `strict_lower=tril(A,-1)` on every noncoarsest level. The zero-initial-guess pre-sweep is `lower\r`; the post-sweep is `upper\(r-strict_lower*x)`, algebraically equivalent to `x+upper\(r-A*x)`. No triangular extraction occurs inside the V-cycle. With one pre/post sweep, this replaces one full sparse matrix-vector product by a strict-lower product, at the cost of storing that extra sparse matrix. The same post-sweep identity applies to multiple sweeps and block right-hand sides; the Jacobi branch is unchanged.

`gmg_spd_setup.csv` records per-parameter setup seconds, structural symmetry checks, randomized bilinear symmetry error, projected minimum eigenvalue and separate diagnostic seconds. Random probes supplement the SPD construction argument; they are not a full-spectrum SPD proof. Probe failure stops the workflow.

Run `run_ad_msrb_fcg.m` once and `run_msrb_fcg_fixed.m` for each POD tolerance vector. Each run trains one model and evaluates it alongside CG and GMG-FCG on the same seeded test parameters.

`table10_online.*` and `online_per_sample.csv` include convergence flags, true final residuals, iteration counts, setup/solve/total times, basis-vector counts, production offline costs, one-time startup costs, speedups, Pareto status and break-even counts against both baselines. The three ROM methods are tested for dominance in basis count and mean online time; no advantage is pre-labelled.

The online stage prints each test parameter and reference-solve verification, then reports each method's iteration history as soon as that timed solve finishes. Histories show the iteration number, CG/ROM/GMG phase, recursive relative residual and relative A-energy error. Each method ends with its convergence status, flag, recomputed true residual and solve/setup/total times; ROM methods also report ROM application time and the number of GMG fallback steps. Reporting occurs outside solver timing.

`online_iterations.log` saves the complete text report and `online_iteration_history.csv` saves every iteration, including iteration zero, at full numeric precision. `online_log_stride=1` in `run_ad_msrb_fcg.m` prints every iteration; a larger value reduces only console output, retaining the initial and final iteration and all rows in both files. `online_per_sample.csv` is updated after each completed parameter so failed CG runs and their actual elapsed times are retained.

Per-query total is parameter GMG setup when used + solver time. Full-order affine-component assembly and per-parameter A,b assembly are neither timed nor exported in the online results. Speedups and break-even savings use this assembly-excluded total. ROM-training production time includes loading, assembly, training and numerical output writes, excluding separately recorded snapshot solves and explicitly timed geometry/benchmark diagnostics. For break-even accounting, `offline_seconds = rom_training_seconds + snapshot_seconds`; the original `variants.offline_seconds` remains the measured ROM-training component. Snapshot cost is the sum of `solve_times` saved in `snapshots/snapshot_matrix.mat`, excluding full-order assembly, verification, reporting and file I/O. The full shared snapshot cost is charged once to each standalone ROM deployment, rather than divided among methods. Missing or incompatible snapshot timing raises an error instead of silently charging zero. One-time startup comprises the GMG hierarchy where provisioned and basis loading for ROM. A fallback hierarchy is conservatively provisioned once for each ROM deployment even if this particular test set never invokes it. Reference solves, SPD probes, energy diagnostics and final true-residual checks are outside solver time.

For baseline B, `N_BE = max(0,ceil((T_off + T_start,ROM - T_start,B)/(mean(T_B)-mean(T_ROM))))`. Nonpositive savings give `Inf`. At the user's request, the CG baseline uses recorded times from **all** test samples, including those that reach the iteration limit or otherwise fail convergence; they are not filtered out and do not by themselves force `N_BE_vs_cg` to `NaN`. ROM convergence is still required. Break-even against GMG also continues to require convergence of the GMG baseline. The summary retains `all_converged`, `failed_count`, `mean_true_relative_residual`, and `N_BE_vs_cg_uses_failed_runs`; the saved result records `cg_break_even_policy`. Thus a CG-based count may describe amortization against unsuccessful baseline attempts rather than solves at equal attained accuracy. The common affine startup cancels between methods. Snapshot solves are included in `T_off`. Snapshot metadata is also saved as `snapshot_cost_accounting.mat` in the offline_results directory.

## Reference solution and energy bounds

Each query has one shared reference solution `u*`, verified against the configured true relative residual tolerance; at most three CG passes with a tighter internal tolerance address recurrence drift. Failure aborts the reference-based diagnostics. The stored A-energy error is `sqrt((u*-u)'*A*(u*-u)) / sqrt(u*'*A*u*)`. Its equivalence to the A-inverse residual norm is exact only for an exact reference.

`figure6_residual_energy.png/.pdf` has separate panels for the residual histories of the methods in the run and the adaptive method's actual relative energy error, one-step energy bound and product energy bound. The latter two use measured correction inexactness and are restricted to the uninterrupted pure-ROM prefix. The measured error history continues through GMG fallback. No condition-number-scaled 2-norm error bound is used. Histories and reference accuracy are retained in `workflow_summary.mat`.

## Verification

After generating adaptive, loose and tight runs with the standard settings, use `test_snapshot_cost_accounting` and `test_saved_residual_bound_plot` to check the local measurements and plots. The tests use the newest completed runs and write plot fixtures to a temporary directory.

`tests/test_online_reporting.m` also passes in MATLAB R2026a. It uses a `[10 10 10]` grid with 12 training and two test parameters, exercises CG iteration-limit failures and a converged CG baseline, checks that failed-run times enter the break-even denominator, verifies complete per-iteration CSV/log output and ROM/GMG phase labels, and confirms that console subsampling does not change solver histories. Run it after adding `tests` to the MATLAB path. This reporting/accounting change did not rerun the full production study.

`tests/test_gmg_sgs_post_smoothing.m` validates the optimized backward GS update against the previous full-residual formula on grids with 4, 10, and 20 elements per direction. It covers one to three hierarchy levels, one to three sweeps and vector/block right-hand sides. The maximum relative action difference was `2.302e-16`; symmetry/positivity probes, a complete small-grid preconditioner Cholesky check and Krylov convergence comparisons passed. Jacobi actions were unchanged. No full-grid performance claim is inferred from these correctness tests.

`tests/test_adaptive_only_workflow.m` passes in MATLAB R2026a on a `[10 10 10]` grid with 12 training and two test parameters. It verifies that the new entry trains/loads only one adaptive ROM, runs exactly CG/GMG-FCG/ROM-adaptive, exports complete histories, tables and figures, and retains the offline checkpoint when reference verification fails. The full `[80 80 80]` adaptive-only experiment has not been run as part of this change.

## GMG smoother switch

The adaptive and fixed entry scripts expose `gmg_smoother` near the beginning. Choose `weighted-jacobi` or `symmetric-gauss-seidel`; the default is weighted Jacobi. The setting controls both the GMG baseline and ROM-FCG fallback. Pure-ROM Galerkin steps retain their existing correction.

```matlab
santo_config.gmg_smoother = 'weighted-jacobi'; % Or 'symmetric-gauss-seidel'.
santo_config.gmg_jacobi_weight = 2/3;
```

Weighted Jacobi uses the specified weight (default 2/3) for one pre- and one post-sweep. Symmetric GS uses forward pre-smoothing and backward post-smoothing. Both retain the same Galerkin hierarchy and coarse Cholesky solve. The GMG weight is independent of `jacobi_omega`, which belongs to an optional ROM fine action. If that fine action itself is GMG, it also inherits the selected GMG smoother and records its identity in basis metadata.

Saved configurations and `gmg_spd_setup.csv` identify the smoother and weight. SPD diagnostics handle both branches; for Jacobi they additionally report a row-sum spectral upper bound and whether `omega * bound < 2` certifies sufficient damping. A false damping certificate is inconclusive because the bound can overestimate the spectrum; randomized positivity probes are not a full-space proof. No automatic damping change is made. Previous results retain their original settings and timings.

The fixed and adaptive-only entries use `output_root` as the parent of `offline_results`, `online_results` and `worklogs` under the anisotropic diffusion results directory by default. A shared entry-name/timestamp identifies all three outputs. Offline directories contain basis MAT files, rank/selection summaries, per-level costs in seconds and percentages of mean CG time, and normalization metadata. Online directories contain per-sample and average performance, residual/energy histories and figures. PDF logs are paginated MATLAB command-window transcripts; previous diary settings are restored after each run. Earlier `paper_results` archives are retained.

</details>
