# Local experiment data

The MATLAB workflows read and write data under `MSRB-krylov-analysis/2d_example_results/` by default. They resolve paths from the code location. The separate paper archive outside this project is never searched. Run the generator for each example before its first training run.

| Example | Input folder relative to this directory | Snapshot generator |
| --- | --- | --- |
| [Pin-cell](../2d_examples_GMRES/pin_cell/README.md) | `GMRES/pin_cell/data/` | [Generate pin-cell snapshots](../2d_examples_GMRES/pin_cell/generate_converged_snapshot_gmres_dsa.m) |
| [Lattice](../2d_examples_GMRES/lattice/README.md) | `GMRES/lattice/data/` | [Generate lattice snapshots](../2d_examples_GMRES/lattice/generate_converged_snapshot_gmres_dsa.m) |
| [Isotropic diffusion](../2d_examples_FCG/isotropic_diffusion/README.md) | `FCG/isotropic_diffusion/snapshots/unshifted-box2-3/grid80x80x80/` | [Generate isotropic snapshots](../2d_examples_FCG/isotropic_diffusion/generate_snapshot_isotropic.m) |
| [Anisotropic diffusion](../2d_examples_FCG/anisotropic_diffusion/README.md) | `FCG/anisotropic_diffusion/snapshots/` | [Generate anisotropic snapshots](../2d_examples_FCG/anisotropic_diffusion/generate_snapshot_anisotropic.m) |

## Reading a completed run

Each case has its own `offline_results/`, `online_results/`, `figures/` and `worklogs/` directories. The workflows create them as needed. The offline and online folders for a run share the same name.

| Figures | Input selection |
| --- | --- |
| 1 and 3 | The solution plotters use `latest_run.mat` to locate `online_results/<run>/rho_gmres_plot_data.mat`. Set `plot_experiment` to choose a specific run. |
| 2 and 4 | Run the comparison methods, including GMRES-DSA, and then `calculate_true_residual`. The bounds plotters read `online_results/<run>/true-residual/samples-*/`. |
| 5 | Run `run_msrb_fcg_comparison` with `run_mode = 'both'` and `save_solution_fields = true`. The plots use the paired adaptive summary and its saved nodal fields. |
| 6 | Both plots select a completed adaptive run. The solution plot loads its matching offline bases. The residual plot prefers a compatible loose run and reports the selected tolerances. |

Table 8 and its angle diagnostics use `FCG/isotropic_diffusion/sensitivity_results/shared-six-<timestamp>/`. Table 9 uses `FCG/anisotropic_diffusion/paper_results/table_09_direct_vs_incremental_<timestamp>/`. The standard Table 10 runs save their summaries in `FCG/anisotropic_diffusion/online_results/<run>/`.

Return to the [project overview](../README.md).
