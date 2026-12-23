# 2D radiative transfer examples with FGMRES

| Folder | Test problem |
| --- | --- |
| [pin_cell](pin_cell/README.md) | Pin-cell with varying cross sections. Compare direct and sweep-free rank selection, then vary the training set and residual targets. |
| [lattice](lattice/README.md) | Heterogeneous lattice with scattering and absorption parameters. Compare adaptive rank selection with loose and tight POD tolerances. |

Each folder contains its own solver and snapshot generators. Start a fresh MATLAB session in the selected folder. The two examples use some of the same function names.

[Project overview](../README.md) · [Paper tables and timings](#paper-records) · [Local data paths](#data-and-results)

**Snapshot generation and workflow**

```matlab
generate_converged_snapshot_gmres_dsa  % Skip if matching snapshots exist
run_ad_msrb_fgmres_sweep_free          % Train and test the adaptive model
```

For the pin-cell comparison, also run `run_ad_msrb_fgmres_direct`. For the lattice comparison, run `run_msrb_fgmres_fixed` once for each POD tolerance vector. The alternative generator `generate_converged_snapshot_sidsa` writes to the same snapshot paths as the GMRES-DSA generator. Choose one generator per training grid.

**Settings**

Edit the settings at the top of the relevant MATLAB scripts.

- Match `N_training_s` and `N_training_a` in the generator and workflow. Use 7 × 7 for pin-cell and 11 × 11 for lattice. [Table 3](pin_cell/README.md#table-3-settings) also uses 5 × 5.
- Set `total_aware_level` to 2 for pin-cell or 3 for lattice. The first residual target is `residual_reduction_factor`. Multiply by `residual_reduction_growth` at each subsequent level.
- Use `N_test = 10` and `rho_gmres_tol = 1e-11`. Set `max_iter` to 50 for pin-cell or 100 for lattice. Enable `enable_gmres_dsa` to time the baseline.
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

| Location in the example folder | Contents |
| --- | --- |
| `offline-results/<run>/` | Model, ranks and offline timing. Correction snapshots and angular bases are in `offline-results/corrections/<run>/`. |
| `online-results/<run>/` | Solver comparisons and solution fields. Run `calculate_true_residual` to generate the sample diagnostics for the bounds panels. |
| `plot/` | Figures 1–4. Per-run diagnostic figures go to `plot/<run>/`. |

The solution plotters use `online-results/latest_run.mat` to find the latest completed sweep-free run. You can also set `plot_experiment` to a specific run name. Worklogs are in `offline-results/worklogs/`.

**AI use**

OpenAI Codex assisted with code inspection, refactoring, regression testing and documentation. The numerical methods follow the paper cited in the [project overview](../README.md).

## Paper records

<details>
<summary>Paper tables, figures and timing sources</summary>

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

**Published timings.** The December 5 logs supplied the timings for Tables 1 and 2. The direct and sweep-free training times were 1,848.6199566 s and 1,396.2586045 s. Their mean online times were 77.6917805 s and 33.1284579 s. The common GMRES-DSA mean was 136.2157291875 s. The snapshot logs record 5,534.2601 s for 25 parameters and 8,738.2314 s for 49.

**Table 3 discrepancy.** For 25 training parameters and targets `[1e-3 1e-2]`, the archived mean of 48.89417 s gives 2.79× using the common baseline. The paper reports 2.76×. The original measurements are preserved.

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

**Timing sources.** Table 5 uses a mean GMRES-DSA time of 36.72336578 s. The original table calculation used 5,439.88351125 s for snapshot generation. A subsequent SI-DSA run overwrote the GMRES-DSA snapshot timing file.

[Recompute true residuals](lattice/calculate_true_residual.m)

</details>
