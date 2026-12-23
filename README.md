# Adaptive MSRB Preconditioners for Flexible Krylov Methods

MATLAB examples and Lean 4 proofs for *Analysis and Adaptive Construction of Multispace Reduced Basis Preconditioners for Flexible Krylov Methods* by Ning Tang and Zhichao Peng.

The [Lean 4 proof guide](MSRB-krylov-lean/README.md) links results in Sections 3 and 4 to their formal proofs. See the [quick start](MSRB-krylov-lean/README.md#quick-start) to build the project and check the axioms used by the proofs.

We used [Google DeepMind’s `formalize` skill](MSRB-krylov-lean/README.md#how-we-used-the-formalize-skill) to review and refine the Lean proofs against the manuscript.

## MATLAB examples

The four examples study how to choose a reduced basis for each Krylov iteration. They compare adaptive multispace reduced basis (MSRB) preconditioners with fixed-tolerance MSRB methods and conventional solvers, measuring training cost, convergence and online speedup.

| Example | Paper section | What is tested |
| --- | --- | --- |
| [2D pin-cell](2d_examples_GMRES/pin_cell/README.md) | 5.1.1 and Appendix B | Direct and sweep-free rank selection, the effect of training size and residual targets, and the cost of evaluating more samples. Tables 1–3 and B.11, Figures 1–2. |
| [2D lattice](2d_examples_GMRES/lattice/README.md) | 5.1.2 | How adaptive rank selection and fixed POD tolerances affect transport sweeps, online cost and the number of solves needed to recover training costs. Tables 4–5, Figures 3–4. |
| [3D isotropic diffusion](2d_examples_FCG/isotropic_diffusion/README.md) | 5.2.1 | How the number of reduced spaces, FCG memory and energy error targets affect convergence. Tables 6–8, Figure 5. |
| [3D anisotropic diffusion](2d_examples_FCG/anisotropic_diffusion/README.md) | 5.2.2 | Direct versus incremental rank evaluation, online speedups and break-even counts for adaptive and fixed bases. Tables 9–10, Figure 6. |

## Running the examples

Choose the [FGMRES guide for radiative transfer](2d_examples_GMRES/README.md) or the [FCG guide for diffusion](2d_examples_FCG/README.md). Start a fresh MATLAB session in the selected example folder. Each guide lists the snapshot generators, workflow settings and tests.

**Snapshot data**

You can generate the training snapshots using the scripts in each example folder or contact the authors to request the original snapshot data used in the paper.

## Local data and results

Each example reads and writes files inside its own folder. MATLAB creates the directories as needed. Generated data stay on your machine and are ignored by Git.

| Folder | Contents |
| --- | --- |
| `data/` | Training snapshots and parameter sets for the selected example. |
| `offline-results/` | Reduced bases, training costs, rank selection records and workflow logs. |
| `online-results/` | Test parameters, iteration histories, timing tables and run summaries. |
| `plot/` | Solution plots, residual histories, error bounds and diagnostic figures. |

The [FGMRES guide](2d_examples_GMRES/README.md#data-and-results) and [FCG guide](2d_examples_FCG/README.md#data-and-results) explain how to locate each run. The examples do not search for data outside this project.

## AI use

OpenAI Codex assisted with code inspection, refactoring, dependency organization, regression testing and documentation. The numerical methods follow the paper cited above.
