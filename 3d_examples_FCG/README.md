# 3D diffusion examples with FCG

| Folder | Test problem |
| --- | --- |
| [isotropic_diffusion](isotropic_diffusion/README.md) | Isotropic diffusion with two parameters. Compare adaptive and fixed bases, then vary the number of levels, FCG memory and energy error targets. |
| [anisotropic_diffusion](anisotropic_diffusion/README.md) | Anisotropic diffusion. Compare direct evaluation with incremental Cholesky and measure online performance for adaptive, loose and tight bases. |

Each folder contains its own solver and snapshot generator. Start a fresh MATLAB session in the selected folder. Both problems use a three-dimensional grid.

[Project overview](../README.md) · [Experiment settings and timing conventions](#paper-records) · [Local data paths](#data-and-results)

Both FCG solvers switch to GMG on the first missing or empty ROM level or zero Galerkin correction. GMG supplies the correction for that iteration and all remaining iterations. Both examples charge required GMG setup and the solve. Isotropic diffusion also charges parameter assembly. Anisotropic diffusion reports full-order assembly separately from the online total, speedup and break-even calculation. The isotropic sensitivity study uses `gmg_setup_charge = 'all-rom'` to charge setup to every ROM.

**Snapshot generation and workflow**

Run only the block for the selected problem. Skip the first command when compatible snapshots are available.

**Isotropic diffusion**

```matlab
generate_snapshot_isotropic    % 11 x 11 training grid
run_msrb_fcg_comparison        % Tables 6 and 7, paired adaptive and fixed runs
run_ad_msrb_fcg_sensitivity    % Table 8 and orthogonalization angles
```

**Anisotropic diffusion**

```matlab
generate_snapshot_anisotropic  % 600 training samples
run_direct_vs_incremental      % Table 9, paired rank evaluations
run_ad_msrb_fcg                % Table 10, adaptive
run_msrb_fcg_fixed             % Table 10, one fixed tolerance vector per run
```

For Table 10, use [three separate runs](anisotropic_diffusion/README.md#three-separate-table-10-runs) with matching test settings. The adaptive run can reuse the Table 9 checkpoint.

**Settings**

Edit [setup_isotropic_fcg.m](isotropic_diffusion/setup_isotropic_fcg.m) or [setup_anisotropic_fcg.m](anisotropic_diffusion/setup_anisotropic_fcg.m) to change the shared adaptive settings. The fixed-POD, sensitivity and Table 9 entries keep their experiment-specific settings.

- Match `nelems = [80 80 80]` across the generator and workflows.
- Use `memory = 2` and set `total_aware_level` to 2 for isotropic diffusion or 3 for anisotropic diffusion. [Table 8](isotropic_diffusion/README.md#table-8-settings) varies both settings.
- Set `tau_rel = 1e-4` and `tau_rel_growth = 10` for the main adaptive comparisons. Fixed runs use one entry in `pod_tolerances` per level.
- Use `ntest = 30`, `test_seed = 10086`, `tol = 1e-10` and `maxit = 1000` for the online tests.

**Offline FCG reuse**

Both examples keep each training sample's direction, matrix product `Ad` and curvature `d'*Ad` for up to `min(memory,total_aware_level-1)` steps. The `history_product_reuse_count` column of the offline summary counts products read from this window during orthogonalization. Set `config.cache_history_products = false` in the corresponding setup function to recompute the products and save up to `8*nfree*ntrain*min(memory,total_aware_level-1)` bytes. The scalar curvatures remain cached.

When rank selection explicitly forms a validation correction, the FCG update reuses it only at the selected rank. The incremental Cholesky evaluator normally passes the factor and forward solve to the update, which completes the backsolve and reconstruction once.

**Checks**

Run `addpath('tests')` in the selected example folder, then use the corresponding tests.

| Folder | MATLAB commands |
| --- | --- |
| `isotropic_diffusion` | `test_paired_workflow` and `test_ad_msrb_fcg_sensitivity` |
| `anisotropic_diffusion` | `test_direct_rom_error`, `test_adaptive_only_workflow` and `test_fixed_tolerance_workflow` |

## Data and results

Both example folders expose `offline_msrb_fcg.m` for training and `online_msrb_fcg.m` for testing a saved model. See [anisotropic model selection](anisotropic_diffusion/README.md#run-online-from-a-saved-model) for checkpoint and timing requirements.

With compatible snapshots, run `offline_msrb_fcg` by itself to train the adaptive model. In a fresh workspace in the same folder, run `online_msrb_fcg` to test the saved model. Isotropic diffusion reads the matching standalone bases from `offline-results/`. Anisotropic diffusion selects the latest local checkpoint by default.

Each full `run_*.m` workflow calls `offline_msrb_fcg.m` for each new model and then calls `online_msrb_fcg.m` once. The isotropic comparison and sensitivity workflows pass all trained models together so they can share assembly and reference solves. Each workflow saves the same `workflow.pdf` and `workflow.txt` in the matching offline and online run directories. The Table 9 benchmark runs only the offline stage and saves its log with the training results.

Run the generator in each example before training. Isotropic snapshots go to `data/unshifted-box2-3/grid80x80x80/` and anisotropic snapshots go to `data/`. The following locations are relative to the selected example folder.

| Location | Contents |
| --- | --- |
| `offline-results/<run>/` | Basis files, rank decisions and training costs. Table 9 uses `offline-results/table_09_direct_vs_incremental_<timestamp>/`. |
| `online-results/<run>/` | Test data, residual histories, timings and summaries. Table 8 and its angle diagnostics use `online-results/shared-six-<timestamp>/`. |
| `plot/` | Figures 5–6 and run-specific diagnostic plots. |

The paired stages use matching run names. To regenerate Figure 5, save the solution fields in the paired comparison. Figure 6 reads the matching adaptive bases and online records from the anisotropic example.

**AI use**

OpenAI Codex assisted with code inspection, refactoring, regression testing and documentation. The numerical methods follow the paper cited in the [project overview](../README.md).

## Paper records

<details>
<summary>Paper tables, figures and timing conventions</summary>

## [5.2.1 Isotropic diffusion](isotropic_diffusion/README.md)

Tables 6 and 7 use one paired comparison with `run_mode = 'both'`, two levels and FCG memory `t = 2`. The adaptive targets are `[1e-4 1e-3]` and the fixed POD tolerances are `[1e-3 1e-3]`.

| Paper result | Experiment | MATLAB entry |
| --- | --- | --- |
| Table 6 | Adaptive basis selection and offline costs | [`run_msrb_fcg_comparison.m`](isotropic_diffusion/run_msrb_fcg_comparison.m) |
| Table 7 | CG, GMG-FCG, fixed and adaptive MSRB-FCG on the same 30 parameters | [`run_msrb_fcg_comparison.m`](isotropic_diffusion/run_msrb_fcg_comparison.m) |
| Table 8 | Six combinations of levels, memory and targets | [`run_ad_msrb_fcg_sensitivity.m`](isotropic_diffusion/run_ad_msrb_fcg_sensitivity.m) |
| Table 8 companion analysis | Orthogonalization angles from the same six runs | [`run_ad_msrb_fcg_sensitivity.m`](isotropic_diffusion/run_ad_msrb_fcg_sensitivity.m) calls [`export_orthogonalization_angles.m`](isotropic_diffusion/solvers/export_orthogonalization_angles.m) |
| Figure 5, left | Adaptive solution field for sample 18 | [`plotting/plot_figure_05_solution.m`](isotropic_diffusion/plotting/plot_figure_05_solution.m) |
| Figure 5, right | Four residual histories and adaptive energy-error bounds for sample 18 | [`plot_figure_05_residual_bounds.m`](isotropic_diffusion/plot_figure_05_residual_bounds.m) |

**Figure 5 inputs.** Keep `save_solution_fields = true` in the paired comparison to generate the fields for sample 18.

**Timing convention.** Normalize Table 6 by the paired comparison's mean CG `total_seconds`, including assembly. Table 8 has its own shared timing protocol, described in the [isotropic guide](isotropic_diffusion/README.md#table-8-settings).

## [5.2.2 Anisotropic diffusion](anisotropic_diffusion/README.md)

Tables 9 and 10 use three levels and FCG memory `t = 2`. For Table 10, run the fixed script separately for loose and tight tolerances. The adaptive run has its own entry.

| Paper result | Experiment | MATLAB entry |
| --- | --- | --- |
| Table 9 | Direct and incremental rank evaluation, three paired rounds per level | [`run_direct_vs_incremental.m`](anisotropic_diffusion/run_direct_vs_incremental.m) |
| Table 10 | CG and GMG-FCG baselines | [Adaptive](anisotropic_diffusion/run_ad_msrb_fcg.m) or [fixed](anisotropic_diffusion/run_msrb_fcg_fixed.m) workflow |
| Table 10 | Loose POD tolerances `[1e-3 1e-3 1e-3]` | [`run_msrb_fcg_fixed.m`](anisotropic_diffusion/run_msrb_fcg_fixed.m) |
| Table 10 | Adaptive targets `[1e-4 1e-3 1e-2]` | [`run_ad_msrb_fcg.m`](anisotropic_diffusion/run_ad_msrb_fcg.m) |
| Table 10 | Tight POD tolerances `[1e-5 1e-5 1e-5]` | [`run_msrb_fcg_fixed.m`](anisotropic_diffusion/run_msrb_fcg_fixed.m) |
| Figure 6, left | Adaptive solution isosurfaces for sample 6 | [`plot_figure_06_solution.m`](anisotropic_diffusion/plot_figure_06_solution.m) |
| Figure 6, right | Residual histories and energy-error bounds for sample 6 | [`plot_figure_06_residual_bounds.m`](anisotropic_diffusion/plot_figure_06_residual_bounds.m) |

**Table 10 timing.** For each ROM, take both its time and the CG time from the same run's `table10_online.csv`. Use that pair for both `speedup_vs_cg` and `N_BE_vs_cg`. Include elapsed times of CG attempts that reach the iteration limit. The [anisotropic guide](anisotropic_diffusion/README.md#three-separate-table-10-runs) explains how to keep the three runs comparable.

**Table 10 inputs.** Each adaptive or fixed workflow includes CG and GMG-FCG. For the optional isolated benchmark, run [rerun.m](anisotropic_diffusion/paper_results/table_10_baselines/rerun.m) after completing the standard adaptive and fixed workflows. [resume_online.m](anisotropic_diffusion/paper_results/table_10_baselines/resume_online.m) uses the variants trained by that benchmark.

[Baseline export script](anisotropic_diffusion/paper_results/table_10_baselines/publish.py)

The Python script summarizes the optional isolated experiment with a single shared baseline. Use the individual workflow CSVs for the three separately timed comparisons. It writes `table_09_direct_vs_incremental_baseline.tex` and `table_10_anisotropic_baseline.tex` to `online-results/table_10_baselines/` in the anisotropic example.

</details>
