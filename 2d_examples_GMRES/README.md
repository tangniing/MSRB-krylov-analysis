# 2D radiative transfer examples with FGMRES

| Folder | Test problem |
| --- | --- |
| [pin_cell](pin_cell/README.md) | Pin-cell with varying cross sections. Compare direct and sweep-free rank selection, then vary the training set and residual targets. |
| [lattice](lattice/README.md) | Heterogeneous lattice with scattering and absorption parameters. Compare adaptive rank selection with loose and tight POD tolerances. |

Each folder contains its own solver and snapshot generators. Start a fresh MATLAB session in the selected folder. The two examples use some of the same function names.

[Project overview](../README.md) · [Experiment settings and timing conventions](#paper-records) · [Local data paths](#data-and-results)

**Snapshot generation and workflow**

```matlab
generate_converged_snapshot_gmres_dsa  % Skip if matching snapshots exist
run_ad_msrb_fgmres_sweep_free          % Train and test the adaptive model
```

For the pin-cell comparison, also run `run_ad_msrb_fgmres_direct`. For the lattice comparison, run `run_msrb_fgmres_fixed` once for each POD tolerance vector. The alternative generator `generate_converged_snapshot_sidsa` writes to the same snapshot paths as the GMRES-DSA generator. Choose one generator per training grid.

## Separate offline and online runs

In either example folder, start from a clean workspace with compatible snapshots. The two commands below can run in different MATLAB sessions.

```matlab
clear; clear global
fgmres_strategy = 'sweep-free';
offline_msrb_fgmres
```

```matlab
clear; clear global
online_msrb_fgmres
```

The default strategy is `sweep-free`. Pin-cell also supports `direct`. Lattice supports `loose` and `tight`. Setup runs automatically. The paired scripts and both stages use [pin-cell settings](pin_cell/rom/setup_pin_cell_fgmres.m) or [lattice settings](lattice/rom/setup_lattice_fgmres.m). The training stage saves the effective configuration, scalar bases and reduced operators in `offline-results/offline_<timestamp>/rom_model.mat`. Only optional projection diagnostics require angular basis files from `offline-results/corrections/`.

Standalone online uses the newest local `rom_model.mat` across strategies, including paired runs. If there is no local model, it searches `2d_example_results/GMRES/<case>/offline-results/` alongside the repository. It checks the discretization and parameter ranges. Replay reads the two bound switches from the current setup, including for older models. Explicit online overrides take precedence. Replay caps older iteration limits at the current default unless explicitly overridden. To choose a specific checkpoint, set `fgmres_model_file` to its path before running online. To adjust online options without retraining, set e.g. `fgmres_online_overrides = struct('N_test',2,'enable_gmres_dsa',true)`. Each replay saves its effective settings, model path and comparisons in a new `online-results/online_<timestamp>/`. It leaves the original experiment and paired workflow pointers intact.

GMRES-DSA and MSRB-FGMRES use the same Arnoldi iteration. By default MSRB reports the defect and FFOM one-step bound in `ffom_bounds.txt`. It reuses the operator products from Arnoldi. Additional sweep-free reference solves remain optional. Set `fgmres_online_overrides = struct('enable_bound_diagnostics',false)` before standalone online to skip both bounds.

The metric `solve_seconds` equals `solve_wall_seconds - bound_seconds - direction_capture_seconds`. The independent final residual check runs after the solver timer stops. Use `mean_seconds` from `online_summary.txt` for speedups and break-even calculations. The column `mean_bound_seconds` separately reports the average defect and FFOM diagnostic time. Workflow wall time includes reporting and diagnostics. The summary reports the mean absolute infinity norm of the final residual in `mean_residual_inf`.

For a converged ROM with positive mean time savings, compute `N_BE = ceil((snapshot_seconds + training_seconds) / (mean_baseline_seconds - mean_rom_seconds))`. Use unrounded times. If a baseline is disabled, use a compatible GMRES-DSA measurement on the same test set or enable it for the comparison.

**Settings**

- Match `N_training_s` and `N_training_a` in the generator and workflow. Use 7 × 7 for pin-cell and 11 × 11 for lattice. [Table 3](pin_cell/README.md#table-3-settings) also uses 5 × 5.
- Set `total_aware_level` to 2 for pin-cell or 3 for lattice. The first residual target is `residual_reduction_factor`. Multiply by `residual_reduction_growth` at each subsequent level.
- Use `N_test = 10` and `rho_gmres_tol = 1e-11`. Use `max_iter = 50` for both examples. Enable `enable_gmres_dsa` to time the baseline.
- Set the mesh, angular quadrature and material ranges in `set_up_problem_and_discretization.m`.

**Checks**

Run these tests from either example folder. Each example guide lists additional tests for its workflows.

```matlab
addpath('tests')
test_sidsa_snapshot_generation
test_residual_reduction_relaxation
```

## Data and results

Each example keeps its own snapshots in `data/`. Use the same training grid in the generator and workflow. Repeating a configuration can replace previous results.

Each `run_*.m` workflow calls `set_up_problem_and_discretization.m`, `offline_msrb_fgmres.m` and `online_msrb_fgmres.m` in order. The online stage uses the model trained in that run. Both run directories below receive the same `workflow.pdf` and `workflow.txt` with the complete transcript.

| Location in the example folder | Contents |
| --- | --- |
| `offline-results/<run>/` | Model, ranks and offline timing. Correction snapshots and angular bases are in `offline-results/corrections/<run>/`. |
| `online-results/<run>/` | Solver comparisons and solution fields. Run `calculate_true_residual` to generate the sample diagnostics for the bounds panels. |
| `plot/` | Figures 1–4. Per-run diagnostic figures go to `plot/<run>/`. |

The solution plotters use `online-results/latest_run.mat` to find the latest completed sweep-free run. You can also set `plot_experiment` to a specific run name. Worklogs are in `offline-results/worklogs/`.

**Offline work reuse**

Tables 1 and 4 use four offline costs per level. The selection time is `selection_seconds = evaluation_seconds + operator_construction_seconds`. Sum the unrounded seconds before normalizing by the mean GMRES-DSA solve time. Only additional Arnoldi and correction-snapshot sweep times are averaged over the training set.

The two components remain available for auditing. Evaluation covers parameter assembly, right-hand-side projection, reduced solves and the direct defect or sweep-free bound. Operator construction covers the projection of the affine matrices and the extraction and storage of the accepted blocks. Fixed POD runs still incur operator construction even when evaluation is zero. The raw `selection_wall_seconds` timer may include optional diagnostics and ends before block extraction. Use `selection_seconds` for the tables.

Adaptive selection projects the affine operators once per level and reuses their leading principal blocks. Sweep-free selection uses the inverse action from the training trajectory to compute the density error in Eq. (32). Arnoldi reuses the selected Galerkin coefficients and performs one operator sweep per active sample.

For pin-cell direct selection, Arnoldi reuses both `z` and `A*z` on the sampled subset. In `offline_metrics_*.txt`, `evaluation_sweeps` includes the final candidate and `arnoldi_sweeps` counts only new applications. The `reused_arnoldi_sweeps` column reports the overlap. Each sweep contributes once to `total_sweeps`. Use the saved production training total for break-even accounting.

**AI use**

OpenAI Codex assisted with code inspection, refactoring, regression testing and documentation. The numerical methods follow the paper cited in the [project overview](../README.md).

## Paper records

<details>
<summary>Paper tables, figures and timing conventions</summary>

## [5.1.1 Pin-cell](pin_cell/README.md)

The two adaptive methods use 49 training parameters, 10 test parameters and two levels with targets `[1e-2 1e-2]`. Table 3 varies the training grid and targets.

| Paper result | Experiment | MATLAB entry |
| --- | --- | --- |
| Tables 1 and 2 | Direct evaluation on 10 active parameters per level | [`run_ad_msrb_fgmres_direct.m`](pin_cell/run_ad_msrb_fgmres_direct.m) |
| Tables 1 and 2 | Sweep-free bound on all active parameters | [`run_ad_msrb_fgmres_sweep_free.m`](pin_cell/run_ad_msrb_fgmres_sweep_free.m) |
| Tables 1–3 | GMRES-DSA reference time | [`run_ad_msrb_fgmres_sweep_free.m`](pin_cell/run_ad_msrb_fgmres_sweep_free.m) with `enable_gmres_dsa = true` |
| Table 3 | Six sweep-free runs with 25 or 49 training parameters | [`run_ad_msrb_fgmres_sweep_free.m`](pin_cell/run_ad_msrb_fgmres_sweep_free.m) |
| Figure 1, middle and right | Reference solutions for samples 2 and 8 | [`plot_figure_01_reference.m`](pin_cell/plot_figure_01_reference.m) |
| Figure 2, left | Direct and sweep-free residual histories for sample 2 | [`plot_figure_02_residual_history.m`](pin_cell/plot_figure_02_residual_history.m) |
| Figure 2, right | Direct and sweep-free bounds for sample 2 | [`plot_figure_02_bounds.m`](pin_cell/plot_figure_02_bounds.m) |

**Timing convention.** For each training grid, add the matching snapshot generation cost once to `offline_totals.total_seconds`. For GMRES-DSA snapshots, read `total_before_metadata` from the corresponding `timing-summary-*.txt`. Use the saved GMRES-DSA and ROM mean deployment times on the same test parameters to compute the savings per query.

[Recompute true residuals](pin_cell/calculate_true_residual.m)

## [5.1.2 Lattice](lattice/README.md)

All three runs use an 11 × 11 training grid, 10 test parameters and three levels. The loose and tight rows use the same script with different `pod_tolerances`.

| Paper result | Experiment | MATLAB entry |
| --- | --- | --- |
| Table 4 | Adaptive basis selection and offline costs | [`run_ad_msrb_fgmres_sweep_free.m`](lattice/run_ad_msrb_fgmres_sweep_free.m) |
| Table 5 | GMRES-DSA and adaptive targets `[1e-3 1e-2 1e-1]` | [`run_ad_msrb_fgmres_sweep_free.m`](lattice/run_ad_msrb_fgmres_sweep_free.m) |
| Table 5 | Loose POD tolerances `[1e-2 1e-2 1e-2]` | [`run_msrb_fgmres_fixed.m`](lattice/run_msrb_fgmres_fixed.m) |
| Table 5 | Tight POD tolerances `[1e-5 1e-5 1e-5]` | [`run_msrb_fgmres_fixed.m`](lattice/run_msrb_fgmres_fixed.m) |
| Figure 3, middle and right | Reference solution and its logarithm for sample 10 | [`plot_figure_03_reference.m`](lattice/plot_figure_03_reference.m) |
| Figure 4, left | GMRES-DSA, loose and adaptive residual histories for sample 10 | [`plot_figure_04_residual_history.m`](lattice/plot_figure_04_residual_history.m) |
| Figure 4, right | Direct and sweep-free bounds for sample 10 | [`plot_figure_04_bounds.m`](lattice/plot_figure_04_bounds.m) |

**Timing convention.** Check `model_config.snapshot_source` and use `offline_totals.total_with_snapshots_seconds` for break-even accounting. The total already includes snapshot generation. Keep each dataset with its matching timing file. A missing or incompatible time makes this total unavailable.

[Recompute true residuals](lattice/calculate_true_residual.m)

</details>
