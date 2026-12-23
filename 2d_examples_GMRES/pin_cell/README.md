# Pin-cell · Tables 1–3 and Figures 1–2

Compare direct and sweep-free rank selection for the pin-cell problem in Section 5.1.1. Table 3 varies the training grid and residual targets. Appendix B varies the number of samples used for direct evaluation.

[FGMRES guide](../README.md) · [Paper timings and figures](../README.md#paper-records) · [Local data paths](../../2d_example_results/README.md)

**Snapshot generation and workflow**

Start a fresh MATLAB session in this folder. All paths below are relative to `2d_example_results/GMRES/pin_cell/` inside the project. Generate the snapshots locally before the first run.

```matlab
generate_converged_snapshot_gmres_dsa  % Only for missing training grids
run_ad_msrb_fgmres_direct             % Tables 1 and 2, direct
run_ad_msrb_fgmres_sweep_free         % Tables 1 and 2, sweep-free
```

**Settings**

- For Tables 1 and 2, use a 7 × 7 training grid and two targets of `1e-2`. Set `enable_gmres_dsa = true` in the sweep-free script to measure the baseline.
- Use the [six settings for Table 3](#table-3-settings) one at a time. Match the generator to the 5 × 5 or 7 × 7 grid.
- Run `calculate_true_residual` after the sweep-free workflow and before plotting the bounds. Figure 2 also requires the direct run and a GMRES-DSA baseline.

**Checks**

```matlab
addpath('tests')
test_sidsa_snapshot_generation
test_residual_reduction_relaxation
test_ad_msrb_fgmres_direct
test_latest_experiment_storage
```

## Paper experiments

| Experiment | Script | Settings or input |
| --- | --- | --- |
| Training snapshots | [`generate_converged_snapshot_gmres_dsa.m`](generate_converged_snapshot_gmres_dsa.m) | Generate the training set once for each mesh and parameter grid. |
| Tables 1 and 2, direct | [`run_ad_msrb_fgmres_direct.m`](run_ad_msrb_fgmres_direct.m) | `evaluation_sample_count = 10` and `evaluation_seed = 10086`. |
| Tables 1 and 2, sweep-free | [`run_ad_msrb_fgmres_sweep_free.m`](run_ad_msrb_fgmres_sweep_free.m) | `residual_reduction_factor = 1e-2` and `residual_reduction_growth = 1`. |
| Tables 1–3, GMRES-DSA | [`run_ad_msrb_fgmres_sweep_free.m`](run_ad_msrb_fgmres_sweep_free.m) | Set `enable_gmres_dsa = true` in the sweep-free workflow. |
| Table 3, sensitivity | [`run_ad_msrb_fgmres_sweep_free.m`](run_ad_msrb_fgmres_sweep_free.m) | Run each of the six configurations below separately. |
| Figure 1, solution panels | [`plot_figure_01_reference.m`](plot_figure_01_reference.m) | Plot samples 2 and 8 from the latest sweep-free run. |
| Figure 2, left | [`plot_figure_02_residual_history.m`](plot_figure_02_residual_history.m) | Compare the two Table 2 runs at `test_index = 2`. |
| Figure 2, right | [`plot_figure_02_bounds.m`](plot_figure_02_bounds.m) | Run `calculate_true_residual` for sample 2 first. |
| Figure 2, diagnostic check | [`calculate_true_residual.m`](calculate_true_residual.m) | Set `test_indices = 2` to recompute the true residual. |

## Appendix Table B.11

Use [`run_ad_msrb_fgmres_direct.m`](run_ad_msrb_fgmres_direct.m) with `evaluation_sample_count` set to 1, 10 or 49.

## Table 3 settings

Edit `nosweep_workflow_config` in [`run_ad_msrb_fgmres_sweep_free.m`](run_ad_msrb_fgmres_sweep_free.m). Set both `N_training_s` and `N_training_a` to the grid size per axis. The first target is `residual_reduction_factor`. Multiply it by `residual_reduction_growth` to obtain the second target. Keep `total_aware_level = 2` and `N_test = 10`.

| Training count | Grid size per axis | Level targets | Factor | Growth |
| --- | --- | --- | --- | --- |
| 25 | 5 | `[1e-1 1e-3]` | `1e-1` | `0.01` |
| 25 | 5 | `[1e-3 1e-1]` | `1e-3` | `100` |
| 25 | 5 | `[1e-3 1e-2]` | `1e-3` | `10` |
| 49 | 7 | `[1e-1 1e-3]` | `1e-1` | `0.01` |
| 49 | 7 | `[1e-3 1e-1]` | `1e-3` | `100` |
| 49 | 7 | `[1e-3 1e-2]` | `1e-3` | `10` |

<details>
<summary>Detailed workflow, output files and diagnostics</summary>

## Run

Open MATLAB in this directory. Review the mesh and angular discretization in `set_up_problem_and_discretization.m`, and the parameter block in the workflow you want to run.

```matlab
generate_converged_snapshot_gmres_dsa  % Once, unless compatible inputs already exist in data/.
run_ad_msrb_fgmres_sweep_free                 % Adaptive POD tolerance, offline and online.
```

For offline selection using directly computed defects followed by online tests,
run `run_ad_msrb_fgmres_direct`.
Its editable settings default to the same `7 x 7` training grid, two ROM levels
and constant reduction target `1e-2`. At each level it draws
`evaluation_sample_count` distinct active training parameter pairs (all of them
if fewer remain), using a local random stream with `evaluation_seed = 10086`.
The subset stays fixed across that
level's candidate tolerances; all active samples still form the POD snapshots
and undergo Arnoldi updates. Online MSRB-FGMRES then uses these freshly trained
bases/operators. Its editable defaults are `N_test = 10`, `max_iter = 50`, and
`rho_gmres_tol = 1e-11`; SI-DSA, GMRES-DSA and bound diagnostics are disabled,
matching the current sweep-free entry. Online parameters use the same seed 10086
as the other workflows for paired comparisons. If training ends early, online
uses only the completed ROM levels before switching to DSA.

The acceptance quantity is the actual defect `epsilon_m = norm(v_m - A*z_m,2)`,
where `v_m` is the unit Arnoldi direction and `z_m` is the ROM-preconditioned
direction. As in the sweep-free workflow, the budget is `tau_1` at level 1 and
`tau_m*sqrt(1-previous_ratio^2)` thereafter. Only the sampled parameters are
checked: passing does not certify all training parameters. The search starts
at `1e-1`, tightens geometrically, skips repeated ranks, and reports an
uncertified full-rank fallback if the target cannot be met.

New Direct archives have `epsilon<count>-seed<seed>` in their names. They
create matching experiment folders under `data/`, `offline_results/`,
`online_results/` and `figures/`, and keep complete offline/online logs in
`worklogs/direct/` and the offline archive. `latest_epsilon_run.mat` is updated
after both stages finish successfully. Existing sweep-free latest-run pointers
and logs are preserved. Online outputs use variant `adaptive-epsilon` and
include `online_summary.txt`, `all_methods.txt`, residual histories and
`online_comparison-*.mat`. `workflow_stage_times.txt` records setup, offline
and online wall times separately; offline production costs exclude online work.
`pod_selection_<level>_*.txt` records the sampled IDs, parameter values, budgets
and accepted defects; `epsilon_trials_<level>.txt` records every candidate's
defects, sweep counts and per-sample times. `epsilon_evaluation_times.txt`
summarizes preparation, ROM solves, direct operator sweeps and total evaluation
time per level. `sample_seconds` includes ROM solves and sweeps, so these
overlapping columns must not be added together. All direct-evaluation work is
included in `evaluation_seconds` and the offline production totals; it is not
excluded as diagnostic overhead. Initial snapshot generation remains separate.

Alternatively, run `generate_converged_snapshot_sidsa` to generate the same snapshot
format with SI-DSA. Its settings at the top default to a `7 x 7` uniform training
grid, SI-DSA stopping tolerance `1e-12`, independently checked true relative
2-norm tolerance `1e-12`, and at most 100 iterations. It prints every iteration
and each sample's progress and phase times. A finite sample that reaches the
iteration limit without converging retains its final iterate and generation
continues. After all samples finish, it replaces the matching count-tagged inputs
in `data/`. Nonfinite solutions or residuals still stop generation.
`convergence-snapshot-<Nx>-<Ny>-train<N>.txt` records each sample's parameters,
iteration count, true residual and convergence flag; dataset metadata also stores
these residuals, convergence flags and unconverged sample IDs.

Each invocation automatically records a TXT log in `worklogs/snapshot_sidsa/`
and exports a PDF on normal completion or a caught error, using the basename
`worklog_generate_converged_snapshot_sidsa`. Reruns replace these logs, and the
previous MATLAB diary settings are restored. Snapshot arrays are written after
the entire training loop; there is no per-sample checkpoint or automatic resume.

The SI-DSA generator saves `time-snapshot-<Nx>-<Ny>-train<N>.txt` with each sample's
cross-section, RHS, DSA setup, SI-DSA solve, residual check, angular reconstruction
and total times. `solve_sweep_seconds` and `dsa_apply_seconds` are subcomponents
of `sidsa_solve`. The summary `timing-summary-<Nx>-<Ny>-train<N>.txt` records stage
totals and `total_seconds`: the full elapsed generation cost through writing the
snapshot dataset, including setup, allocation, verification and reconstruction.
Final timing-report serialization and worklog/PDF export are excluded. Use this `total_seconds`
once per ROM method when including initial snapshots in the break-even cost;
then add that method's `offline_totals.total_seconds`. The timing tables and
dataset metadata are also saved in `snapshot_timing-<Nx>-<Ny>-train<N>.mat`.

Training grid sizes, online sample counts, iteration limits and solver tolerances are editable in each workflow. Online parameters use seed 10086; keep the sample count and parameter ranges equal across experiments for paired comparisons. The snapshot generator and workflow must use the same training grid, discretization and physics. Compatible snapshots can be copied into `data/`; snapshot generation is a separate step and is not included in offline construction time.

The initial POD tolerance defaults to `1e-1` in both entries. They use an internal search seed of `1e-1` when the setting is omitted or empty; standalone offline training uses the same default. Every adaptive level starts with this looser candidate, and its selected tolerance is still determined by the reduction criterion. Uncomment the setting only to override the search seed.

The adaptive settings are editable at the top of each workflow. The target at level `m` is `tau_m = residual_reduction_factor * residual_reduction_growth^(m-1)`. For example, an initial target of `1e-3` and growth of `5` gives `1e-3`, `5e-3`, `2.5e-2`, `1.25e-1`, ...; an initial target of `1e-4` and growth of `100` gives `1e-4`, `1e-2`, `1` for three levels. Edit the initial target and growth in `run_ad_msrb_fgmres_sweep_free.m`; setting growth to `1` restores a constant target. Any positive growth is supported: values below `1` tighten the targets, for example `residual_reduction_factor = 1e-1` and `residual_reduction_growth = 1e-2` give targets `[1e-1, 1e-3]` for two levels. Every target must lie in `(0,1]`; `1` permits non-expansion without guaranteeing strict contraction. Targets above `1` are rejected before training, and the sweep-free acceptance check remains active when the target equals `1`.

Every adaptive level, including level 1, selects its POD tolerance against its residual-reduction target. `pod_tol_ini` is only the search seed. Each level restarts from it, tightens it by `error_reduction_factor = 0.1` after failure, and skips duplicate ranks. Candidate acceptance uses the collision-ellipsoid sweep-free bound: at level 1 the budget is exactly `residual_reduction_factor`, since there is no previous Arnoldi residual ratio; later levels use `tau_m*sqrt(1-previous_ratio^2)`. If no candidate passes, the existing full-rank fallback and uncertified warning remain in effect. The first level now writes `pod_selection_1_*.txt` and incurs evaluation cost. `model_config.pod_selection_policy='all-levels-residual-reduction-v1'` identifies new adaptive models. Only the latest completed result is retained for each experiment name. This changes offline basis selection; online FGMRES uses the resulting bases and retains its separate stopping tolerance `rho_gmres_tol`. Prescribed POD/rank workflows continue to bypass adaptive selection.

`run_ad_msrb_fgmres_sweep_free.m` sets `drop_converged_training = true`: after each training step, samples whose computed relative FGMRES residual is at most `training_retirement_tol` (default `1e-13`) leave the active set. This threshold is independent of the online stopping tolerance `rho_gmres_tol` (`1e-11`). Later snapshot generation, POD and bound checks use only the remaining samples; retired columns remain zero in saved correction snapshots. If no active samples remain, training ends early and online solves use the completed ROM levels before switching to DSA. The effective policy and threshold are saved in `model_config`. Other adaptive entries retain their continuation policy unless this switch is enabled.

Its online stage runs adaptive MSRB-FGMRES with bound diagnostics:
`enable_bound_diagnostics = true` and `enable_nosweep_diagnostics = true` in
`run_ad_msrb_fgmres_sweep_free.m` enable FFOM one-step bounds, sweep-free bounds and their
reference solves. Bound tables, diagnostic costs and the bound figure are saved
along with the MSRB epsilon and FFOM residual histories. `enable_sidsa = false`
and `enable_gmres_dsa = false` keep the comparison baselines disabled; their result
tables are empty and no baseline metric/history TXT files are exported. These
switches do not disable the offline sweep-free selection criterion or the MSRB
solver's DSA fallback. Comparison and bound plots require a saved run with their
respective baselines/diagnostics enabled.

The workflows control baselines and online bounds through their configuration. To restore them, set `enable_sidsa`, `enable_gmres_dsa`, `enable_bound_diagnostics` and `enable_nosweep_diagnostics` as needed; edit `nosweep_reference_tol` and `nosweep_reference_max_iter` for bound reference solves. Set `compare_sweep = true` to additionally compare offline sweep-free candidate bounds with direct sweep defects. These direct diagnostic sweeps do not affect rank acceptance and their measured cost is reported separately.

## Per-experiment output

Each manual run creates matching experiment folders under `offline_results/`, `online_results/` and `data/`. Names encode the training count and adaptive or fixed tolerance settings; adaptive names include `-growth5` for the geometric relaxation multiplier. Repeated configurations reuse the same name without a `-repeatN` suffix. A new run is built in one reusable `.pending/<experiment>/` working directory and publishes its generated files only after success. Matching files are replaced individually. Other files, including optional diagnostics and nested true-residual results, stay in place. Failed runs leave the previous complete result available. No per-experiment plot directory is created. Grouping uses the existing experiment name (training count, strategy, tolerance targets, growth and fixed tolerances/ranks); changing a setting not encoded in that name updates matching files in that group. Full settings remain in `config.mat`.

Offline outputs are saved under `offline_results/<experiment>/`:

- `config.mat`, `ranks.txt`: effective configuration, retained rank and selected POD tolerance at each completed level; adaptive results also record the per-level residual reduction targets. Candidate reports `pod_selection_*.txt` record the current target alongside each sample's effective budget.
- `offline_time_breakdown.txt`: the five nonoverlapping stage times at each level: `evaluation_seconds`, `basis_construction_seconds`, `operator_construction_seconds`, `additional_arnoldi_seconds` and `additional_sweep_seconds`. It also records their sum, other level work, production time, diagnostic time and wall time.
- `offline_totals.txt`: variant, training sample count, completed levels, total production time, diagnostic-inclusive wall time, setup time, all five stage totals and remaining work. Fixed-POD evaluation time is zero because no adaptive selection criterion is evaluated.
- `storage_by_level.txt`, `storage_summary.txt`: retained ranks, angular/scalar basis bytes, reduced-operator bytes, actual model/basis file sizes and separate correction-snapshot checkpoint sizes.
- `rom_model.mat`: effective configuration, POD tolerances, scalar bases and reduced operators. Angular bases and correction snapshots are stored in `data/<experiment>/`.
- `offline_timing_*.mat`: raw timing arrays, the five-stage breakdown, total times, ranks and storage tables in one archive. Legacy per-stage TXT records are also retained.
- `evaluation_preparation.txt`, `pod_selection_*.txt`: preparation costs and adaptive selection results. With `compare_sweep = true`, `defect_comparison.txt` also contains direct defects, ellipsoid/triangle bounds and paired candidate evaluation costs.
- `workflow_stage_times.txt`, `workflow_timing.mat`: the adaptive workflow's full setup/offline/online stage wall times, including diagnostics and reporting within those stages. Use `offline_totals.txt` for the production offline cost.

Online outputs are saved under `online_results/<experiment>/`. Method tables contain only enabled methods; SI-DSA and GMRES-DSA files are omitted when their baselines are disabled. Bound files and plots are written only when their corresponding diagnostics are enabled:

- `all_methods.txt`: per-sample sweep counts, iterations, time, convergence and residual norms for enabled methods. Both `total_sweeps` and `deployment_sweeps` equal `solve_sweeps + rhs_sweeps`, excluding extra residual/reference diagnostics. `sweep_seconds` contains only operator sweeps used by the solver; RHS time is reported separately as `rhs_seconds`.
- `online_summary.txt`: mean deployment sweeps, iterations and time for enabled baselines and the current MSRB variant, with convergence counts and separately reported sweep-free diagnostic cost.
- `ffom_bounds.txt`: the actual MSRB defect `epsilon_m` (also named `defect` for compatibility), FFOM residual, FGMRES residual, exact-defect one-step bound, sweep-free defect bound and sweep-free one-step bound. The TXT contains all test samples; `ffom_bounds.png` plots the first sample.
- `nosweep_bounds.txt`, `nosweep_bounds.mat`: actual defects, raw ellipsoid bounds, reference-residual-corrected bounds, triangle bounds, reference convergence flags, signed bound margins and violations for every ROM step actually used. Sweep-free values are NaN at initialization and after switching from ROM to DSA.
- `nosweep_diagnostic_costs.txt`: collision setup, reference solve, bound evaluation and total diagnostic times, plus reference sweep counts per sample.
- `online_comparison-*.mat`: all three performance tables, residual histories, MSRB epsilon/FFOM histories and sweep-free diagnostic tables. Epsilon, FFOM and sweep-free bounds describe the MSRB trajectory; the baselines provide their own performance and residual histories.

## Selected-sample true residual checks

Run `calculate_true_residual` after editing its settings at the top.
With `experiment_override = ''`, it selects the
newest completed sweep-free online archive matching `training_count`,
`residual_factor`, `residual_growth` and `drop_converged_training`, using the
same metadata-based rule as `plot_figure_02_bounds`. Current defaults are 49 training
parameters, target `1e-2`, growth 1 and retirement enabled. An incomplete
newer offline run is skipped. `experiment_override` takes priority and can name any exact
archive, including Direct runs. No initial-SVD filter is
used. `test_indices = 2` selects the original saved test sample; a vector such
as `[2 5]` selects several samples. No training or baseline solves are performed.

The script loads the archived parameter pairs and scalar ROM model. Empty
`solve_tolerance` and `iteration_limit` reuse the saved online settings.
It replays MSRB-FGMRES with its original computed-residual stopping rule,
then reconstructs each iterate and evaluates `b - A*x_m` using full transport
sweeps. `check_ffom = true` also checks the FFOM iterates. These checks do not
require a high-accuracy reference solution. Step zero is included without
an extra sweep because the initial iterate is zero.

Each execution updates its output files in the selected sample group under
`online_results/<experiment>/true-residual/samples-<indices>/`.
It contains `config.mat`, `true_residual.mat/.txt`, `sample_summary.txt`,
individual `sampleN.mat/.txt`, and `workflow.txt/.pdf` plus the latest driver worklog.
The records distinguish computed and explicitly evaluated residual norms,
their scalar difference, the vector gap against the Arnoldi reconstruction,
and separate replay/verification timings and sweep counts.
Archived bounds are copied into each sample MAT file under
`archived_bound_table`; they are not recomputed or silently relabeled.
`save_krylov_state = true` additionally retains the bases and small systems.

The ninth optional output of `msrb_fgmres_analysis` supplies this reconstruction
state without changing ordinary solver calls. Existing online metrics, figures,
latest-run pointers and production workflow logs are not overwritten.

## Logs

The four `plot_*.m` scripts never create output directories. They save figures
directly in the existing shared `figures/` directory, or beside the scripts if
`figures/` is absent, without creating experiment or comparison subfolders.

`plot_figure_02_residual_history.m` retains its original automatic vertical range and
annotation spacing. `plot_figure_02_bounds.m` uses `residual_y_limits` to match that
reference plot (currently sample 2), with the same main-axis position. To
align with a different reference layout, update only the bound plot's limits;
its annotation offsets do not change those limits.

`plot_figure_02_residual_history.m` compares the Direct workflow with sweep-free
AD-MSRB-FGMRES, plus SI-DSA and GMRES-DSA when those baselines were saved.
The blue curve is `AD-MSRB-FGMRES (direct)` and the red curve is `AD-MSRB-FGMRES (sweep-free)`. The fixed-POD
curve and its `ini_svd` selector have been removed from this plot.
`plot_figure_02_bounds.m` continues to select sweep-free archives and has no initial-SVD setting.
The residual plot matches both workflows by saved training count, reduction
factor/growth and retirement policy. It requires the appropriate selection
policy for each method and never filters by the internal POD search seed.
Both plots automatically select the latest matching completed results. Repeat selectors have been removed.
`epsilon_evaluation_count = []` accepts any evaluation count; set it to 5, 10,
49, etc. to select that Direct configuration. Exact `adaptive_plot_run` and
`epsilon_plot_run` names override the numeric selectors. The scripts print the
selected experiments and do not change saved results or run solvers.
Edit `test_index` to select the sweep-free sample (currently 2). The script
matches its parameter pair in the Direct run and checks the online stopping
tolerances. SI-DSA and GMRES-DSA are loaded from saved `online_comparison-*.mat` files or `baseline_sidsa.mat` / `baseline_gmres_dsa.mat`. The baseline caches retain the latest available measurement when a newer ROM run disables baseline solves, with their original configuration and source time. They are not counted as new measurements in the ROM run. With `baseline_plot_run = ''`, each baseline is taken from the selected
adaptive archive if available, otherwise from the newest compatible archive.
Compatibility requires the same discretization/physics, stopping tolerance and
test parameter pair; the matching sample index may differ between archives.
Set `baseline_plot_run` to an exact experiment name to choose the baseline source.
The script prints each source file and performs no baseline solves. Each curve is trimmed using its recorded
iteration count and plotted through `m = min(iterations,max_plot_iteration)`,
with the initial residual at `m = 0` and ticks every two iterations;
edit `max_plot_iteration` to change the displayed range. Solid curves use
green `[0.13,0.53,0.20]` crosses for SI-DSA, purple `[0.55,0.30,0.65]` diamonds
for GMRES-DSA, blue `[0,0.40,0.70]` right-pointing triangles for the Direct
workflow, and vermilion `[0.85,0.20,0.10]` circles for sweep-free AD-MSRB-FGMRES.
Markers are unfilled.
An unboxed `Last ROM step` label with a short vertical solid arrow uses the
saved number of completed ROM levels, capped by this sample's iteration count.
No FFOM or bound curves are plotted. The legend sits inside the upper-right
corner in two columns; baselines without compatible saved data are omitted from
the curves and legend with a warning.
EPS and PNG files named `figure_02_residual_history_sample<index>.*` are saved
directly in the shared `figures/` folder.

`plot_figure_02_bounds.m` plots one adaptive test sample (edit `test_index`, default 2):
the AD-MSRB-FGMRES true residual in the same vermilion with a solid line and open circles,
the sweep-free residual bound in golden brown `[0.65,0.42,0.05]` with a
dash-dot line and open squares, and the FFOM-based residual bound in
purple `[0.55,0.30,0.65]` with a dash-dot line and plus markers.
A thin black dashed tolerance line at `1e-11` and the same `Last ROM step`
label with a short vertical solid arrow at the actual last ROM step are included.
Formatting matches `plot_figure_02_residual_history.m`: 10 pt tick and last-ROM annotation text,
12 pt axis labels and title, 10 pt legend text, 1.8 pt curve widths, 6 pt markers,
and a 5.5-by-4-inch canvas. Both plots use 1 pt tolerance lines and faint horizontal
and vertical major grid lines (`GridAlpha = 0.15`), with all minor grid lines disabled.
The bound y-axis reads `Relative true residual`.
The tolerance line appears as `Tolerance: $10^{-11}$` with LaTeX rendering in the legends, which have white
backgrounds and black borders.
The bound legend sits inside the upper-right corner in two columns and two rows:
Sweep-free bound and FFOM-based bound on the first row; AD-MSRB-FGMRES and Tolerance
on the second row.
An inset in the middle-right blank area shows the FFOM-based bound divided by
the same-step true residual for `m = 2,...,7`, using a deep blue `[0,0.40,0.70]`
curve on a linear y-axis and a dashed reference at 1. Ratios with zero
residuals or nonfinite results are left as gaps.
Edit `inset_position = [left,bottom,width,height]` in `plot_figure_02_bounds.m` to move or
resize the inset in normalized figure coordinates.
Both legends use compact 18-by-18-point line samples.
It reads the original saved `bound_table` from the selected adaptive archive
and the explicit residual produced by `calculate_true_residual` (set that
script's `experiment_override` to the selected archive name). A run with
bound diagnostics disabled cannot supply a bound plot: select an archive
with both bound diagnostics enabled and a matching true-residual diagnostic.
With `true_residual_file = ''`, it selects the newest compatible `sampleN.mat`
under the experiment's `true-residual/` directory. An explicit file path
overrides that search. The experiment, parameter pair, ROM levels, stopping
tolerance, iteration indices, replayed history and archived bounds must match.
Missing compatible diagnostics raise an error instead of falling back to
computed residuals. The initial residual is plotted at
`m = 0`, as in `plot_figure_02_residual_history.m`; both bounds start at `m = 1`.
Sweep-free bounds are drawn only where recorded (currently the first three ROM
steps), with missing values left as gaps. For sample 2, the sweep-free bound is
plotted at `m = 1,2,3` and the FFOM-based bound at `m = 1,...,8`.
The script does not recompute any
diagnostics. EPS and PNG files named `figure_02_residual_bounds_sample<index>.*` are
saved directly in the same `figures/` folder as the residual comparison figures.

The adaptive workflow saves a full `workflow.txt` and `workflow.pdf` under its offline experiment folder, overwrites one source log per driver in `worklogs/`, and updates the latest `workflow.txt/pdf` in the case results directory. Its log includes configuration, offline/online progress, ranks, all five offline stage times, total time, storage and the online comparison.

Normal run errors are written to the active log before being rethrown. PDF-export failures retain the TXT and issue a warning. PDF export occurs outside the production offline/online timers, and the logger restores the previous MATLAB diary settings.

## Timing and diagnostic interpretation

Additional Arnoldi includes ROM application, its operator sweep and orthogonalization. Additional sweep means the separate transport sweep used to construct correction snapshots. The older `arnoldi_sweep_seconds` field is a subcomponent of Arnoldi and must not be added again. Setup, input loading, snapshot preparation, file writes and bookkeeping contribute to `other_seconds`; the five-stage sum therefore need not equal the total.

`offline_totals.total_seconds` includes setup, snapshot loading, training and core result/model writes, with explicitly timed diagnostics subtracted. `wall_seconds` retains diagnostics. Shared high-fidelity snapshot generation, final summary serialization and worklog/PDF publication are excluded. Online `total_seconds` includes DSA setup, RHS formation, ROM operator combination and the solve. The final independent residual check, direction capture and sweep-free verification are recorded separately and excluded from deployment time and sweeps.

Final GMRES/MSRB residual checks bypass the production sweep counter and timer.
Their costs remain in `diagnostic_sweeps` and `diagnostic_seconds`; they do not
enter `solve_sweeps`, `total_sweeps`, `deployment_sweeps`, `sweep_seconds`,
`solve_seconds`, or `total_seconds`. SI-DSA reuses its iteration residual and
needs no independent final check. Separate sweep-free/projection diagnostic
tables retain the actual verification workload for auditing, outside the
solver performance statistics. These definitions apply to newly generated
results; existing result archives retain the definitions used when they ran.

Online sweep-free diagnostics solve `A*z_reference = v_j` with GMRES-DSA after the timed MSRB solve, using the recorded Arnoldi directions. They reconstruct the same ROM action and evaluate the collision bound on `t = z_reference - z_ROM`. The formula requires no transport sweep, but obtaining the reference vector does. With the measured reference residual `d = v_j - A*z_reference`, the identity `v_j - A*z_ROM = A*t + d` gives the reported defect bound `Delta(t) + norm(d)`. Multiplying by the previous normalized FFOM residual gives the sweep-free one-step bound. Finite, unconverged references retain a false convergence flag and the residual correction; nonfinite diagnostics remain NaN. Violations are exported without clipping bounds to observed defects. This is a reference-based verification experiment.

</details>
