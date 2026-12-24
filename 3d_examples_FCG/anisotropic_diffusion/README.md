# Anisotropic diffusion · Tables 9–10 and Figure 6

Compare two ways to evaluate candidate ranks on the same training trajectory in Section 5.2.2. The online study compares CG, GMG-FCG and three MSRB-FCG models.

[FCG guide](../README.md) · [Paper tables and figures](../README.md#paper-records) · [Local data paths](../README.md#data-and-results)

**Snapshot generation and workflow**

Start a fresh MATLAB session in this folder. Generate snapshots only if compatible inputs are missing. The default output paths are relative to this example folder.

```matlab
generate_snapshot_anisotropic  % Only if snapshots are missing
run_direct_vs_incremental      % Table 9
run_ad_msrb_fcg                % Table 10, adaptive
run_msrb_fcg_fixed             % Table 10, loose or tight
```

## Three separate Table 10 runs

Choose either the full workflows above or the separate runs below. For separate runs, start each block in this folder in a fresh MATLAB process. After the block finishes, exit that process before starting the next one to release its memory. Each workflow uses the same test seed and measures its own CG and GMG-FCG baselines. Use the same `snapshot_dir` in all three runs. To select an external archive, set that field in `santo_fixed_tolerance_overrides` for each fixed run, `santo_test_adaptive_overrides` for adaptive training or `santo_online_overrides` for online-only testing. The default is `data/`, which must contain `snapshot_matrix.mat` with the recorded `solve_times`.

**Loose**

```matlab
santo_fixed_tolerance_overrides = struct('pod_tolerances', [1e-3 1e-3 1e-3]);
run_msrb_fcg_fixed
clc; clear
```

**Adaptive**

```matlab
run_ad_msrb_fcg
clc; clear
```

**Tight**

```matlab
santo_fixed_tolerance_overrides = struct('pod_tolerances', [1e-5 1e-5 1e-5]);
run_msrb_fcg_fixed
clc; clear
```

To reuse the Table 9 model, replace the adaptive block with the following online-only run. Set `model` to the actual Table 9 folder. The reference tolerance below matches the Table 10 workflows.

```matlab
santo_online_overrides = struct( ...
    'model', fullfile(pwd,'offline-results','table_09_direct_vs_incremental_<timestamp>'), ...
    'reference_tol', 1e-12, 'ntest', 30, 'test_seed', 10086);
online_msrb_fcg
clc; clear
```

Before combining rows, compare the three `test_parameters.csv` files and check the solver settings. For each variant, read `speedup_vs_cg` and `N_BE_vs_cg` from its own `table10_online.csv`. Both use the CG mean measured in that run. For a single pair of CG and GMG-FCG rows, use the adaptive run and identify it as the source. The Table 9 normalization is independent of these paired comparisons.

## Run online from a saved model

Both FCG examples provide `offline_msrb_fcg.m` and `online_msrb_fcg.m` in the example folder. For anisotropic diffusion, run the following after training. The default selects the newest local standalone, adaptive, fixed or Table 9 offline checkpoint.

```matlab
clear santo_online_overrides
online_msrb_fcg
```

To choose a particular model, set `model` to its offline run folder, `workflow_summary.mat` or `offline_summary_*.mat`. The following example uses the path available immediately after `run_ad_msrb_fcg`, before clearing the workspace.

```matlab
santo_online_overrides = struct('model',santo_test_adaptive_result.offline_output_dir, ...
    'ntest',30,'test_seed',10086);
online_msrb_fcg
```

The entry loads the trained bases and reduced operators, preserving the mesh, selection policy and memory. Keep all `basis_U_*.mat` files with the checkpoint and the matching snapshot timing archive. Set `snapshot_dir` if the archive moved. Older standalone summaries also need their matching `training.mat` or `workflow_costs.mat`. New standalone summaries record training time through basis and diagnostic export, excluding timed diagnostics and the final summary write. Paired workflows keep their original outer training timer.

Each standalone run returns `online_result` and `online_output_dir` and writes a fresh `online-results/online_msrb_fcg_<timestamp>/` under `output_root` (defaulting to this example). The offline checkpoint is read-only. Standalone online saves the numerical summary and iteration logs. The paired drivers handle the workflow transcript and PDF. Clear `santo_online_overrides` to return to the defaults.

**Settings**

- For Table 9, use `benchmark_repeats = 3`. The direct method solves the reduced system and evaluates the error explicitly. The incremental method updates a Cholesky factor.
- With at least three levels, the default internal Galerkin workflow reuses the last error matrix for SVD and keeps the original validation columns. With complete cached history, it also rebuilds the other residuals by batch from the load, step lengths and cached matrix-vector products. The final FCG step still computes directions, step lengths and diagnostics. It skips writing full updated errors and residuals that no later level consumes.
- Set `rebuild_final_residual = false` to keep the full residual matrix or `reuse_final_error = false` to disable both optimizations. The disk storage option also disables both. The summary reports `retained_error_columns`, `residual_rebuild_count` and `residual_rebuild_seconds`. The FCG time already includes residual reconstruction.
- To test temporary disk storage during basis construction, set `santo_cholesky_overrides.spill_svd_state = true` before `run_direct_vs_incremental`, or `chapter_config.spill_svd_state = true` before `offline_msrb_fcg`. The default is false. Allow extra disk space for the residual and history arrays during SVD. The training total includes `spill_write_seconds` and `spill_read_seconds` separately from `svd_seconds`. The read timer includes temporary file removal.
- For Table 10, use `memory = 2` and adaptive targets `[1e-4 1e-3 1e-2]`. Run the fixed script separately for each `santo_config.pod_tolerances` vector listed below.
- Use sample 6 for both panels of Figure 6. The two plotting scripts read different saved runs.

**Checks**

```matlab
addpath('tests')
test_permanent_gmg_fallback
test_svd_state_spill
test_direct_rom_error
test_adaptive_only_workflow
test_fixed_tolerance_workflow
test_online_reporting
```

## Paper experiments

| Experiment | Script | Settings and local inputs |
| --- | --- | --- |
| Training snapshots | [`generate_snapshot_anisotropic.m`](generate_snapshot_anisotropic.m) | Generate the 600 training samples only if compatible snapshots are unavailable. |
| Table 9, direct vs. incremental | [`run_direct_vs_incremental.m`](run_direct_vs_incremental.m) | `benchmark_repeats = 3`. Compare direct evaluation with incremental Cholesky on the same trajectory. |
| Table 10, CG and GMG-FCG | [`run_ad_msrb_fcg.m`](run_ad_msrb_fcg.m) | Each standard workflow includes both baselines. |
| Table 10, loose | [`run_msrb_fcg_fixed.m`](run_msrb_fcg_fixed.m) | `santo_config.pod_tolerances = [1e-3 1e-3 1e-3]`. |
| Table 10, adaptive | [`run_ad_msrb_fcg.m`](run_ad_msrb_fcg.m) | `config.tau_rel = 1e-4` and `config.tau_rel_growth = 10`. |
| Table 10, tight | [`run_msrb_fcg_fixed.m`](run_msrb_fcg_fixed.m) | `santo_config.pod_tolerances = [1e-5 1e-5 1e-5]`. |
| Figure 6, left | [`plot_figure_06_solution.m`](plot_figure_06_solution.m) | Use sample 6 and the bases from the latest adaptive run. |
| Figure 6, right | [`plot_figure_06_residual_bounds.m`](plot_figure_06_residual_bounds.m) | Use sample 6. Set `fixed_pod_tolerances = 1e-3` to require a loose run. |

**Optional isolated measurements.** Run [rerun.m](paper_results/table_10_baselines/rerun.m) after both standard workflows have completed with the paper settings. It reads their local configurations and trains the three variants under `offline-results/table_10_baselines/`. Use [resume_online.m](paper_results/table_10_baselines/resume_online.m) to repeat the isolated online stage.

<details>
<summary>Detailed workflow, output files and diagnostics</summary>

## Figure 6 settings

`plot_figure_06_solution.m` reads `online-results/*/workflow_summary.mat`. Set `plot3d_config.experiment` (empty means latest completed adaptive run) and `sample_index` at the top. It uses the archived parameter, mesh, bases and solver settings. Since current online summaries omit full solution vectors, the first invocation assembles and replays only that one sample, verifies its true residual, and saves a `-field.mat` cache under `plot/solution_fields/`. Subsequent invocations reuse the cache; `rebuild_solution=true` refreshes it. This visualization computation does not modify experimental timings or rerun offline training. The PNG/EPS/FIG outputs preserve the old transparent isosurfaces, boundary mesh and view; view angles, contour fractions/opacity and slice coordinate are editable at the top. EPS is rasterized to preserve transparency; FIG retains editable objects. Batch settings use `santo_plot3d_overrides`, and exported paths/metadata are returned in `santo_plot3d_result`. The figure filenames include the sample number. The saved plot data identify the source archive.

The residual plot selects the newest completed adaptive run and prefers a compatible fixed run with `1e-3` at all levels. If no loose run exists, it reports the tolerances of the newest compatible fixed run. Set `fixed_pod_tolerances` explicitly to require a particular tolerance. Set `fixed_experiment = 'none'` to omit the fixed curve.

The script exports independent `-residual` and `-energy-error` figures in EPS, PNG and MATLAB FIG formats. Each figure has a single-column legend. Both legends sit inside the upper-right corner of their axes and have the same width. The residual plot shows relative Euclidean residuals through iteration 30 by default. The energy plot shows the complete adaptive relative energy-error history and bounds reconstructed from saved per-step `inexactness`, including GMG fallback. The gold cumulative bound is dashed, and the purple one-step bound is dash-dot and drawn last. These are diagnostics based on the saved reference solution, not certified bounds on the Euclidean residual. The plot uses a single selected parameter, not averages. Outputs go to `plot/`, with the source adaptive experiment, selected fixed POD tolerances and sample in the filename; the `-data.mat` file records both source archives and settings. The editable plotting settings are at the top of the entry, and batch overrides use `santo_plot_overrides`:

```matlab
santo_plot_overrides = struct( ...
    'adaptive_experiment','', ...
    'fixed_pod_tolerances',1e-3, ...
    'sample_index',6,'max_iteration',30);
plot_figure_06_residual_bounds
```

## Table 10 workflow settings

In `run_msrb_fcg_fixed.m`, edit `pod_tolerances` to prescribe one POD cutoff per level, with `N_w` derived from the vector length. Defaults are `[1e-5,1e-5,1e-5]`, memory 2, weighted Jacobi, grid `[80 80 80]`, and 30 test parameters. For a loose model, use `[1e-3,1e-3,1e-3]`; nonuniform per-level tolerances are also supported. The fixed entry performs no adaptive target search and loads only this model's bases. It uses the same separate assembly reporting and failed-CG break-even policy as the adaptive entries. Check the smoother settings when pairing runs. Results are saved under `offline-results/run_msrb_fcg_fixed_<timestamp>/` (bases, ranks, offline costs and checkpoint) and `online-results/run_msrb_fcg_fixed_<timestamp>/` (online metrics, histories and complete summary). Matching TXT/PDF worklogs are saved in `offline-results/worklogs/worklog_run_msrb_fcg_fixed_<timestamp>.*`. Batch overrides use `santo_fixed_tolerance_overrides`; the returned workspace variable is `santo_fixed_tolerance_result`. Scalar fixed-POD configurations in the existing loose/tight workflow retain their original behavior and basis metadata.

`run_ad_msrb_fcg.m` is an independent adaptive-only entry. It shares [setup_anisotropic_fcg.m](setup_anisotropic_fcg.m) with the standalone stages. It loads only one set of ROM bases and does not invoke or train the loose/tight variants. It retains the Anisotropic diffusion FCG algorithm (AD-MSRB-FCG), CG and GMG-FCG timing baselines, detailed online iteration reporting and the recorded-time break-even policy. Initial defaults follow the current adaptive entry: `[80 80 80]`, `N_w=3`, `t=2`, targets `(1e-4,1e-3,1e-2)`, weighted Jacobi with weight `2/3`, 30 test samples, solver tolerance `1e-10` and reference tolerance `1e-12`. Optional overrides use `santo_test_adaptive_overrides`; results are returned as `santo_test_adaptive_result` and saved under matching `offline-results/run_ad_msrb_fcg_<timestamp>/` and `online-results/run_ad_msrb_fcg_<timestamp>/` directories. Matching TXT/PDF logs are saved in `offline-results/worklogs/worklog_run_ad_msrb_fcg_<timestamp>.*`. The workflow saves an offline checkpoint before starting online tests, and exports a worklog PDF even if an online reference check fails. Compatible snapshots are still required.

Defaults are `[80 80 80]`: 512,000 hexahedral elements and 531,441 nodes before imposing boundary conditions. `generate_snapshot_anisotropic.m` requests 600 training parameters with seed 10086. The paper entries use three ROM levels, memory 2, pure Galerkin ROM, 10 representative active evaluation samples and 30 paired test parameters with seed 10086. The physical model remains the seven-parameter anisotropic model with a nonaffine source. Training snapshots retain their existing mesh/model validation. No speedup, Pareto advantage or target achievement is assumed.

Edit `setup_anisotropic_fcg.m` for the shared adaptive defaults. Fixed POD tolerances and Table 9 benchmark settings remain in their respective scripts.

Both standard workflows run [offline_msrb_fcg.m](offline_msrb_fcg.m) and [online_msrb_fcg.m](online_msrb_fcg.m). The online entry passes the trained model to `solvers/online_anisotropic_diffusion.m` for paired solves, metrics and figures. Each entry calls the offline script through a local function so its temporary workspace cannot overwrite the experiment loop.

Use `santo_test_adaptive_overrides`, `santo_fixed_tolerance_overrides` or `santo_cholesky_overrides` to configure the corresponding entry. Both Table 10 workflows save `workflow.pdf` and `workflow.txt` in the matching offline and online run directories.

## Offline targets and Table 9

`run_direct_vs_incremental.m` calls only `offline_msrb_fcg.m`. It saves `workflow.pdf` and `workflow.txt` in `offline-results/table_09_direct_vs_incremental_<timestamp>/` and its `ROM-adaptive/offline/` subdirectory.

Every adaptive level, including Level 1, performs energy-target validation. The schedule is `tau_m = tau_rel * tau_rel_growth^(m-1)`: defaults `1e-4`, `1e-3`, `1e-2`. Every target must lie in `(0,1)`; growth 1 gives a constant target. The POD search starts at `eps_svd_initial=1e-1` each level and tightens by `alpha_svd=0.1`. Repeated ranks are skipped. A full numerical-rank failure is retained explicitly in `target_met`, rather than presented as a successful target check.

Bases record the initial target and each level's actual target. The metadata version and filename tag distinguish the new target schedule and first-level policy; old fixed-first bases cannot silently enter this workflow. Explicit fixed-POD mode remains available for the loose and tight comparisons, where validation is intentionally absent and the same cutoff is used at every level.

`table9_offline_costs.csv/.mat/.tex` records level, target, rank, evaluation count/status, `evaluation_seconds`, `svd_seconds`, `operator_build_seconds` and `fcg_mean_seconds`. Evaluation excludes affine operator construction. Only FCG is divided by the original training sample count; the other columns are per-level totals. The exported file records seconds. To normalize Table 9, choose and document a reference mean CG time, then divide the unrounded costs by it. The offline-only benchmark does not measure CG.

Table 9 compares two rank evaluators. Direct (labelled `naive` in the saved files) rebuilds each candidate's reduced operators, solves the reduced system by LU and computes the remaining error energy explicitly. Incremental extends a Cholesky factor and accumulates the captured energy of the new block. It tests `norm(y)^2 >= (1-tau_rel^2)*E` with `E=r'*e` and reuses the factors for the final FCG back substitution.

The Cholesky workflow replays both evaluators on identical frozen snapshots, residuals, selected evaluation indices and POD ordering. It does not take a second FCG trajectory. Three timing repetitions alternate execution order. `rank_evaluator_repeats.csv` includes evaluator, repetition/order, rank/candidate agreement, total selector time, operator time, evaluation time, factor time and verification time. `table9_cholesky_ablation.*` reports medians, full-selector speedup and factor-time speedup. Factor timing includes the reduced matrix assembly and either the direct LU solve or the incremental Schur complement, Cholesky and forward solve. A decision mismatch is flagged; such a speedup is not a pure reuse comparison. Replay time is excluded from production offline costs. For the selection speedup, sum the median evaluation and operator times for each evaluator, then divide the direct sum by the incremental sum. The full-selector speedup also includes other selector work.

## GMG protocol and Table 10

The Table 10 entries default to weighted Jacobi with weight 2/3 before and after Galerkin coarse correction, with an exact Cholesky solve at the coarsest level. Shared affine hierarchy construction occurs once. Each test parameter has a single GMG setup, reused across the methods.

For symmetric GS, setup stores `lower=tril(A)`, `upper=lower'`, and `strict_lower=tril(A,-1)` on every noncoarsest level. The zero-initial-guess pre-sweep is `lower\r`; the post-sweep is `upper\(r-strict_lower*x)`, algebraically equivalent to `x+upper\(r-A*x)`. No triangular extraction occurs inside the V-cycle. With one pre/post sweep, this replaces one full sparse matrix-vector product by a strict-lower product, at the cost of storing that extra sparse matrix. The same post-sweep identity applies to multiple sweeps and block right-hand sides; the Jacobi branch is unchanged.

`gmg_spd_setup.csv` records per-parameter setup seconds, structural symmetry checks, randomized bilinear symmetry error, projected minimum eigenvalue and separate diagnostic seconds. Random probes supplement the SPD construction argument; they are not a full-spectrum SPD proof. Probe failure stops the workflow.

Run `run_ad_msrb_fcg.m` once and `run_msrb_fcg_fixed.m` for each POD tolerance vector. Each run trains one model and evaluates it alongside CG and GMG-FCG on the same seeded test parameters.

`online_per_sample.csv` records convergence, true residuals, iterations and timings for each method and parameter. `table10_online.csv` adds averages, basis counts, offline and startup costs, speedups and break-even counts. The `pareto_optimal` flag compares only models present in that run. To compare three separately trained ROMs, use their basis counts and mean online times across all three files.

The online stage prints each test parameter and reference-solve verification, then reports each method's iteration history as soon as that timed solve finishes. Histories show the iteration number, CG/ROM/GMG phase, recursive relative residual and relative A-energy error. Each method ends with its convergence status, flag, recomputed true residual and solve/setup/total times; ROM methods also report ROM application time and the number of GMG fallback steps. Reporting occurs outside solver timing.

`online_iterations.log` saves the complete text report and `online_iteration_history.csv` saves every iteration, including iteration zero, at full numeric precision. `online_log_stride=1` in `run_ad_msrb_fcg.m` prints every iteration; a larger value reduces only console output, retaining the initial and final iteration and all rows in both files. `online_per_sample.csv` is updated after each completed parameter so failed CG runs and their actual elapsed times are retained.

Each query measures full-order A and b assembly once. The per-sample and average tables report `assembly_seconds` separately. Speedups and break-even savings use `total_seconds = gmg_setup_seconds + solve_seconds`. Reduced assembly, projection and reconstruction remain in solver time. For archived results, check the timing definition and sum the two components if the recorded total included full-order assembly. ROM-training production time includes loading, assembly, training and numerical output writes, excluding separately recorded snapshot solves and explicitly timed geometry/benchmark diagnostics. For break-even accounting, `offline_seconds = rom_training_seconds + snapshot_seconds`; the original `variants.offline_seconds` remains the measured ROM-training component. Snapshot cost is the sum of `solve_times` saved in `data/snapshot_matrix.mat`, excluding full-order assembly, verification, reporting and file I/O. The full shared snapshot cost is charged once to each standalone ROM deployment, rather than divided among methods. Missing or incompatible snapshot timing raises an error instead of silently charging zero. One-time startup comprises the GMG hierarchy where provisioned and basis loading for ROM. A fallback hierarchy is conservatively provisioned once for each ROM deployment even if this particular test set never invokes it. Reference solves, SPD probes, energy diagnostics and final true-residual checks are outside solver time.

For baseline B, `N_BE = max(0,ceil(T_off/(mean(T_B)-mean(T_ROM))))`. Nonpositive savings give `Inf`. The CG baseline uses recorded times from **all** test samples, including those that reach the iteration limit or otherwise fail convergence; they are not filtered out and do not by themselves force `N_BE_vs_cg` to `NaN`. ROM convergence is still required. Break-even against GMG also continues to require convergence of the GMG baseline. The summary retains `all_converged`, `failed_count`, `mean_true_relative_residual`, and `N_BE_vs_cg_uses_failed_runs`; the saved result records `cg_break_even_policy`. Thus a CG-based count may describe amortization against unsuccessful baseline attempts rather than solves at equal attained accuracy. Only snapshot solves and ROM training contribute to `T_off`. The reported GMG hierarchy and basis-loading startup times are excluded for both baselines. The paired workflows also save `snapshot_cost_accounting.mat` in the offline run directory.

## Reference solution and energy bounds

Each query has one shared reference solution `u*`, verified against the configured true relative residual tolerance; at most three CG passes with a tighter internal tolerance address recurrence drift. Failure aborts the reference-based diagnostics. The stored A-energy error is `sqrt((u*-u)'*A*(u*-u)) / sqrt(u*'*A*u*)`. Its equivalence to the A-inverse residual norm is exact only for an exact reference.

`figure6_residual_energy.png/.pdf` has separate panels for the residual histories of the methods in the run and the adaptive method's actual relative energy error, one-step energy bound and product energy bound. The latter two use measured correction inexactness and are restricted to the uninterrupted pure-ROM prefix. The measured error history continues through GMG fallback. No condition-number-scaled 2-norm error bound is used. Histories and reference accuracy are retained in `workflow_summary.mat`.

## Verification

After generating adaptive, loose and tight runs with the standard settings, use `test_snapshot_cost_accounting` and `test_saved_residual_bound_plot` to check the local measurements and plots. The tests use the newest completed runs and write plot fixtures to a temporary directory.

- `test_online_reporting` checks CG failure accounting, iteration histories, phase labels and logging frequency.
- `test_gmg_sgs_post_smoothing` checks the backward Gauss-Seidel update, symmetry, positivity and Krylov convergence on small grids.
- `test_adaptive_only_workflow` checks that the workflow trains a single adaptive ROM, exports the comparisons and preserves the offline checkpoint if reference verification fails.

## GMG smoother switch

Set `gmg_smoother` in `setup_anisotropic_fcg.m` for adaptive runs and in `run_msrb_fcg_fixed.m` for fixed runs. Choose `weighted-jacobi` or `symmetric-gauss-seidel`; the default is weighted Jacobi. The setting controls both the GMG baseline and ROM-FCG fallback. Pure-ROM Galerkin steps retain their existing correction.

```matlab
santo_config.gmg_smoother = 'weighted-jacobi'; % Or 'symmetric-gauss-seidel'.
santo_config.gmg_jacobi_weight = 2/3;
```

Weighted Jacobi uses the specified weight (default 2/3) for one pre- and one post-sweep. Symmetric GS uses forward pre-smoothing and backward post-smoothing. Both retain the same Galerkin hierarchy and coarse Cholesky solve. The GMG weight is independent of `jacobi_omega`, which belongs to an optional ROM fine action. If that fine action itself is GMG, it also inherits the selected GMG smoother and records its identity in basis metadata.

Saved configurations and `gmg_spd_setup.csv` identify the smoother and weight. SPD diagnostics handle both branches; for Jacobi they additionally report a row-sum spectral upper bound and whether `omega * bound < 2` certifies sufficient damping. A false damping certificate is inconclusive because the bound can overestimate the spectrum; randomized positivity probes are not a full-space proof. No automatic damping change is made. Previous results retain their original settings and timings.

Each workflow writes bases and costs to `offline-results/<run>/`, measurements to `online-results/<run>/` and diagnostic figures to `plot/<run>/`. Command-window logs are stored under `offline-results/worklogs/`. The optional isolated benchmark writes its online summaries and table exports to `online-results/table_10_baselines/`.

</details>
