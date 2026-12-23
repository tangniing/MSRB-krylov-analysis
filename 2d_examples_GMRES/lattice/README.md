# Lattice · Tables 4–5 and Figures 3–4

Compare adaptive MSRB-FGMRES with GMRES-DSA and two fixed POD tolerances on the heterogeneous lattice in Section 5.1.2.

[FGMRES guide](../README.md) · [Paper timings and figures](../README.md#paper-records) · [Local data paths](../../2d_example_results/README.md)

**Snapshot generation and workflow**

Start a fresh MATLAB session in this folder. All paths below are relative to `2d_example_results/GMRES/lattice/` inside the project. Generate the snapshots locally before the first run.

```matlab
generate_converged_snapshot_gmres_dsa  % Only if snapshots are missing
run_ad_msrb_fgmres_sweep_free          % Adaptive model and GMRES-DSA
run_msrb_fgmres_fixed                  % One fixed tolerance vector per run
```

**Settings**

- Match the 11 × 11 training grid in the generator and both workflows. Use 10 online test parameters.
- In `nosweep_workflow_config`, use `[1e-3 1e-2 1e-1]` as the three level targets. Keep `enable_gmres_dsa = true` for the baseline.
- Run the fixed script twice. Set `fixed_rank_workflow_config.pod_tolerances` to `[1e-2 1e-2 1e-2]` for the loose run and `[1e-5 1e-5 1e-5]` for the tight run.

**Checks**

```matlab
addpath('tests')
test_sidsa_snapshot_generation
test_residual_reduction_relaxation
test_adaptive_workflow
test_online_switches
```

## Paper experiments

| Experiment | Script | Settings and local inputs |
| --- | --- | --- |
| Training snapshots | [`generate_converged_snapshot_gmres_dsa.m`](generate_converged_snapshot_gmres_dsa.m) | Generate the training set once for each mesh and parameter grid. |
| Tables 4 and 5, adaptive | [`run_ad_msrb_fgmres_sweep_free.m`](run_ad_msrb_fgmres_sweep_free.m) | `residual_reduction_factor = 1e-3` and `residual_reduction_growth = 10`. |
| Table 5, GMRES-DSA | [`run_ad_msrb_fgmres_sweep_free.m`](run_ad_msrb_fgmres_sweep_free.m) | Keep `enable_gmres_dsa = true`. |
| Table 5, loose | [`run_msrb_fgmres_fixed.m`](run_msrb_fgmres_fixed.m) | `pod_tolerances = [1e-2 1e-2 1e-2]`. |
| Table 5, tight | [`run_msrb_fgmres_fixed.m`](run_msrb_fgmres_fixed.m) | `pod_tolerances = [1e-5 1e-5 1e-5]`. |
| Figure 3, solution panels | [`plot_figure_03_reference.m`](plot_figure_03_reference.m) | Plot sample 10 from the latest sweep-free run. |
| Figure 4, left | [`plot_figure_04_residual_history.m`](plot_figure_04_residual_history.m) | Use `test_index = 10` and `fixed_pod_tolerance = 1e-2` for the loose curve. |
| Figure 4, right | [`plot_figure_04_bounds.m`](plot_figure_04_bounds.m) | Run `calculate_true_residual` for sample 10 first. |
| Figure 4, diagnostic check | [`calculate_true_residual.m`](calculate_true_residual.m) | Set `test_indices = 10` to recompute the true residual. |

<details>
<summary>Detailed workflow, output files and diagnostics</summary>

## Setup

The lattice mesh, material definitions and parameter ranges remain in
`set_up_problem_and_discretization.m`. Both workflows default to 11 x 11 training
parameters, 10 test parameters, seed 10086 and an online tolerance of 1e-11.
Snapshot generation is separate and must use the same discretization and
training grid. Existing compatible inputs can be placed in `data/`.

`generate_converged_snapshot_sidsa.m` generates the same count-tagged snapshot
format using the lattice SI-DSA solver and material operators. Defaults are
11 x 11 training parameters, relative 2-norm stopping and independent-check
tolerances of 1e-12, and at most 100 iterations. Finite unconverged samples retain
their last iterate and generation continues; nonfinite results stop the run.
After the entire training loop, the matching `data/*-50-50-train121` files are
replaced. There is no per-sample checkpoint or automatic resume.

Each invocation creates a timestamped TXT log in `worklogs/snapshot_sidsa/`;
normal completion or a caught error also exports a PDF and restores the prior
MATLAB diary settings. Outputs include the scalar/angular/RHS snapshots,
parameters, iteration counts, residual histories and
`convergence-snapshot-<Nx>-<Ny>-train<N>.txt`. Dataset metadata records the
convergence flags and unconverged sample IDs.
`time-snapshot-<Nx>-<Ny>-train<N>.txt` contains per-sample phase times, and
`timing-summary-<Nx>-<Ny>-train<N>.txt` contains `total_seconds`: setup,
allocation, all samples, checks, reconstruction and snapshot dataset writes.
Final timing-report serialization and worklog/PDF export are excluded.
`snapshot_timing-<Nx>-<Ny>-train<N>.mat` archives both timing tables and metadata.
Use `total_seconds` once per method as the snapshot cost in break-even counts,
then add that method's offline ROM construction time.

## Workflow settings

- `run_ad_msrb_fgmres_sweep_free.m` uses initial POD tolerance 1e-1, at most three
  aware levels, level-1 contraction target 1e-3 and tolerance reduction factor 0.1.
  Every level, including level 1, checks its target and restarts the POD search
  from the initial tolerance. An exhausted full-rank search is explicitly
  reported as uncertified. `residual_reduction_growth` defines
  `tau_m = residual_reduction_factor * residual_reduction_growth^(m-1)`.
  Its default is 10; values above 1 relax and values below 1
  tighten later targets. For example, initial 1e-3 and growth 10 give
  `[1e-3, 1e-2, 1e-1]`. Every target must lie in (0,1]; invalid schedules
  are rejected before experiment folders are created.
  `drop_converged_training = true` retires samples whose relative training
  FGMRES residual reaches `training_retirement_tol` (default 1e-11, independent
  of the online stopping tolerance). Retired samples leave subsequent snapshot
  construction, POD and bound checks; their saved snapshot columns remain zero.
  If none remain, training stops and online solves use only the completed ROM
  levels, followed by the existing DSA fallback. Set the switch to false to
  retain converged samples while an Arnoldi direction remains. Online
  sweep-free diagnostics are enabled, with reference tolerance 1e-13 and at
  most 200 reference iterations. These reference solves are diagnostic work.
- `run_msrb_fgmres_fixed.m` takes `pod_tolerances = [1e-2, 1e-2, 1e-2]` by
  default. The number of entries determines the number of aware levels; the
  resulting POD ranks are measured, not prescribed. Change this list for a
  different fixed-accuracy experiment. Training-sample retirement is enabled
  (`drop_converged_training = true`, `training_retirement_tol = 1e-11`):
  converged samples leave subsequent POD levels, and training ends early when
  no active samples remain. SI-DSA, GMRES-DSA, bound and
  reference diagnostics are disabled for this workflow by default. Set
  `fixed_rank_workflow_config.enable_gmres_dsa = true` to enable that baseline.
  Set `fixed_rank_workflow_config.enable_sidsa = true` to include the SI-DSA
  baseline independently.
- `compare_sweep` enables optional offline direct-defect verification.
  It is false in both workflows. The sweep-free criterion remains responsible
  for adaptive selection; verification does not choose the rank.

The online stage has three independent switches in `run_ad_msrb_fgmres_sweep_free.m`:
`enable_sidsa` for the SI-DSA baseline, `enable_gmres_dsa` for the GMRES-DSA
baseline, and `enable_bound_diagnostics` for online bound calculations/exports.
All three default to true. Set both baseline switches to false to run only
the ROM method; disabled baseline tables and histories are empty in the MAT
archive and their metric files are not written for that run.
With bounds enabled, `enable_nosweep_diagnostics` additionally selects the
sweep-free bounds and their reference solves; setting it to false retains only
the FFOM bound diagnostics. Turning off the master bound switch skips both
bound types and all sweep-free reference solves, regardless of this sub-switch.
Reference GMRES-DSA solves used by enabled bounds are independent of the
GMRES-DSA baseline switch. These switches do not disable offline POD target
checks or the ROM solver's DSA fallback. Effective switches are saved with
the online results.

Each configuration uses fixed directories below `data/`, `offline_results/`,
`online_results/` and `figures/`. Starting the same configuration clears and
recreates those generated-output directories, replacing the previous results
without a numbered suffix. Source snapshots directly under `data/` and other
configurations are retained. Existing historical directories remain readable.
Adaptive
experiment names include `-growth<value>` so schedules are separated
from each other and from older first-level-unchecked runs. Plotting and true
residual scripts use `residual_growth` to select these archives; set it to `[]`
to read legacy names. Completed runs
publish `latest_run.mat` or `latest_fixed_rank.mat`.
Both workflows save
`workflow.txt` and `workflow.pdf` at the case results root, in `worklogs/`, and in
its offline archive. The root logs refer to the last finished run.

## Timing and diagnostic records

`offline_results/<experiment>/offline_totals.txt` records setup, input loading,
training and core exports, minus separately measured diagnostic work.
High-fidelity snapshot generation is separate. Final summary serialization,
console summary display and workflow/PDF publication are outside this timer.

- `offline_time_breakdown.txt`: each level's evaluation, basis construction,
  operator construction, additional Arnoldi and additional sweep times,
  plus remaining overhead, diagnostic time and total time. The five principal
  columns are sums over parameters and are never averaged over levels. Only
  the supplementary Arnoldi/sweep `per_parameter` columns divide by the
  number of training parameters.
- `offline_totals.txt`: the same five components summed over all levels,
  remaining overhead, setup time, production total and diagnostic wall time.
- `offline_write_times.txt`: basis and correction-snapshot write times for
  each level. These are already included in the remaining overhead and total;
  do not add them a second time. `offline_timing.model_save_seconds` separately
  records writing the deployable model, also included in the offline total.
- `offline_timing_*.mat`: raw sample/level timings, write-time arrays and all
  the timing/storage summary tables. Existing legacy timing files remain.
- `ranks.txt`: each completed level's rank, POD tolerance and adaptive
  residual-reduction target. `pod_selection_<level>_*.txt` records per-sample
  budgets, active flags and certification for every trained adaptive level.
  `config.mat` and `rom_model.mat` retain the full target schedule, retirement
  settings and `all-levels-residual-reduction-v1` policy identifier.

The operator sweep inside Arnoldi belongs to additional Arnoldi time. The
additional sweep component counts correction-snapshot construction, so the
five principal components do not overlap. Unexecuted requested levels have
zero timing entries; `completed_levels` and `ranks.txt` identify trained levels.

For each online method, `total_seconds` is

```text
DSA setup + RHS formation + reduced-operator combination (MSRB only) + solve
```

Independent final residual checks, diagnostic direction capture and sweep-free
reference/bound calculations are excluded. Their costs remain in diagnostic
fields and `nosweep_diagnostic_costs.txt`. Production sweeps count the RHS and
iteration sweeps; verification/reference sweeps are separate. SI-DSA already
uses the true residual in its iteration, so that algorithmic work stays timed.

`workflow_stage_times.txt` and the workflow wall time include diagnostic work
and reporting. They measure elapsed runtime, not production cost. The MAT
file `workflow_timing.mat` saves these wall times and the offline totals.

Online archives include `online_summary.txt`, per-method metrics,
`all_methods.txt`, and one `online_comparison-*.mat` containing paired
parameters, convergence histories, stopping tolerance and trained level count.
For adaptive runs, `ffom_bounds.txt` also saves the exact defect epsilon_m,
FFOM residual, FFOM-based bound and sweep-free bound. `nosweep_bounds.txt`
contains the reference convergence status and bound diagnostics. Its corrected
bound includes the independently measured reference residual; nonconvergence
is reported rather than hidden.

## Model storage

Each adaptive or fixed offline run saves `rom_model.mat`, containing the scalar
bases, reduced operators, POD tolerances, trained ranks and effective settings.
The settings include the discretization, material operators, source, boundary
conditions and parameter ranges used to validate later online runs.

`storage_by_level.txt` separates angular-basis, scalar-basis, reduced-operator
and correction-snapshot numeric payloads from basis/checkpoint MAT-file sizes.
`storage_summary.txt` totals those columns and records the deployable model's
file size. Numeric payload bytes exclude MATLAB container overhead, metadata,
temporary arrays and shared allocations; they are not peak process memory.
`online_model_payload_bytes` counts only scalar bases and reduced operators.
`model_disk_bytes` includes the model file plus angular-basis files; correction
snapshots are recorded separately.

## Selected-sample true residual checks

Run `calculate_true_residual` after editing its settings at the top.
The default selection is the newest completed adaptive run matching
`training_count = 121`, `residual_factor = 1e-3`, and `residual_growth = 10`,
using the same saved-configuration selector as the plots. No initial SVD
setting or run number is required. `test_indices = 10` selects the original
saved test sample; a vector such as `[2 5]` selects several samples.
`experiment_override` can name an explicit archive, including a fixed-tolerance
run. No training or baseline solves are performed.

The script loads the archived parameter pairs and scalar ROM model. Empty
`solve_tolerance` and `iteration_limit` reuse the saved online settings.
It replays MSRB-FGMRES with its original computed-residual stopping rule,
then reconstructs each iterate and evaluates `b - A*x_m` using full transport
sweeps. `check_ffom = true` also checks the FFOM iterates. These checks do not
require a high-accuracy reference solution. Step zero is included without
an extra sweep because the initial iterate is zero.

Each execution replaces the fixed directory
`online_results/<experiment>/true-residual/samples-<indices>/`.
Previous diagnostics for that sample group are cleared before writing the new
results; other sample groups and the production online results are retained.
It contains `config.mat`, `true_residual.mat/.txt`, `sample_summary.txt`,
individual `sampleN.mat/.txt`, and `workflow.txt/.pdf` plus timestamped worklogs.
The records distinguish computed and explicitly evaluated residual norms,
their scalar difference, the vector gap against the Arnoldi reconstruction,
and separate replay/verification timings and sweep counts.
Archived bounds are copied into each sample MAT file under
`archived_bound_table`; they are not recomputed or silently relabeled.
`save_krylov_state = true` additionally retains the bases and small systems.

The ninth optional output of `msrb_fgmres_analysis` supplies this reconstruction
state without changing ordinary solver calls. Existing online metrics, figures,
latest-run pointers and production workflow logs are not overwritten.

## Plots

`plot_figure_04_residual_history` selects the newest completed adaptive run matching
`residual_factor = 1e-3`, `residual_growth = 10`, and
`plot_training_count = 121`, using saved configuration rather than an initial
SVD tolerance or a constructed directory name. Its fixed MSRB curve selects
the newest completed run with `fixed_pod_tolerance = 1e-2` at every level
and the same training count. A newer fixed run at another tolerance is ignored.
Set `nosweep_plot_run` or `fixed_plot_run` to an explicit experiment name to
select a particular saved experiment; the fixed tolerance is still checked. Set
`fixed_pod_tolerance = 1e-5` to use the tighter fixed experiment. The history
plot also exposes `residual_axis_limits`, `arrow_tip_offset`, `arrow_length`,
and `label_offset` at the top for adjusting the axes and last-ROM annotation.

`plot_figure_04_bounds` uses the same saved-configuration selection for the adaptive run
as `calculate_true_residual` and `plot_figure_04_residual_history`, with target `1e-3`,
growth `10`, and 121 training parameters by default. `nosweep_plot_run` can
select an explicit archive. Both plots print the selected archives. Matching
the history curves uses the parameter pair, not just the row number. The
adaptive archive must contain baseline histories for the history plot and
saved bounds for the bound plot; older lattice archives may lack these data.

The bound plot reads the explicit true residual produced by
`calculate_true_residual`, including the denominator of its effectivity inset.
It uses the original archived upper bounds. With `true_residual_file = ''`,
it selects the newest compatible `sampleN.mat` under the experiment's
`true-residual/` directory; an explicit file path overrides that search.
It checks the experiment, parameter pair, ROM levels, stopping tolerance,
iteration indices, replayed history and archived bounds. Missing compatible
diagnostics raise an error instead of falling back to computed residuals.
The bound y-axis reads `Relative true residual`.

Edit `test_index` near the top of either plot (default 10). The history plot
shows iterations 0 through `max_plot_iteration` (default 18). The initial
residual is at m=0; the last-ROM marker reads the saved level count. The bound
plot includes the FFOM-bound/true-residual ratio for available steps m=1,...,3.
Its opening settings `inset_iteration_range` and `inset_position` control the
inset's iteration range and normalized figure position `[left,bottom,width,height]`.
Both plots use 1.8 pt curves, 12 pt titles/axis labels, 10 pt ticks and legends,
and 10 pt last-ROM labels. Titles use normal weight; the bound inset
uses 8 pt text. Both plots retain faint horizontal and vertical major grids and a 1 pt
black tolerance line labelled from the saved stopping tolerance.

Both figures are saved as PNG and EPS in the same `figures/` directory, using
`figure_04_residual_history_sampleN` and `figure_04_residual_bounds_sampleN`.

## Verification

MATLAB Code Analyzer found no syntax errors in the changed scripts. An isolated
smoke test used 10 x 10 cells, eight angles, four training parameters, two test
parameters and two ROM levels. Both workflows, PDF logs, saved histories,
diagnostic cost separation and PNG/EPS plotting were exercised. Timing totals,
parameter-only averages, per-level write timers and storage sizes were checked
against the raw arrays and files. Loading a model without training inputs
reproduced its iteration counts and residual history. Independent training,
completed-run pointers with decimal tolerances, optional projection diagnostics
and rejection of incompatible models were also checked. The adaptive test
exercised the uncertified full-rank fallback. Production experiments and
performance benchmarks were not run.

</details>
