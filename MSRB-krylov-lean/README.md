# MSRB-krylov proofs in Lean 4 with PaperLib

Lean 4 formalization of *Analysis and Adaptive Construction of Multispace Reduced Basis Preconditioners for Flexible Krylov Methods* by Ning Tang and Zhichao Peng.

[FGMRES and transport (§3)](#section-3-fgmres-and-transport) · [FCG (§4)](#section-4-fcg) · [Algorithms and supporting results](#algorithms-and-supporting-results) · [Quick start](#quick-start) · [Installation](#installation-from-scratch)

## From the paper to the proofs

The tables follow the 29-page manuscript (`Analysis_Trajectory_ROM (2).pdf`). Select a **paper reference** for the assumptions and a proof summary, a **file** for the whole module, or a **declaration** to jump to its source line on GitHub. In a local editor, search for the declaration name.

For example, to check equation (63), open [`exact_identity`](MSRB-krylov/FCG/Theorem.lean#L59). For the inequalities and equality cases in the same theorem, open [`one_step_bounds`](MSRB-krylov/FCG/Theorem.lean#L73).

### Section 3. FGMRES and transport

| Paper | What Lean proves | File | Declaration |
| --- | --- | --- | --- |
| [Proposition 3.1](docs/Crosswalk.md#one-step-residual-bound)<br>(19)–(22) | The previous FFOM residual and the current inverse-action defect bound the next FGMRES residual. | [OneStep.lean](MSRB-krylov/FGMRES/OneStep.lean) | [`one_step_bound_matrix`](MSRB-krylov/FGMRES/OneStep.lean#L120) |
| [Corollary 3.2](docs/Crosswalk.md#accuracy-and-certification)<br>(23) | The scaled defect test guarantees the requested one-step residual reduction. | [Accuracy.lean](MSRB-krylov/FGMRES/Accuracy.lean) | [`accuracy_criterion_matrix`](MSRB-krylov/FGMRES/Accuracy.lean#L63) |
| [Remark 3.3](docs/Crosswalk.md#accuracy-and-certification)<br>(24)–(25), (51) | A successful maximum test certifies each evaluated trajectory. An unseen trajectory needs its own bound. | [Offline.lean](MSRB-krylov/FGMRES/Offline.lean) | [`evaluated_reduction`](MSRB-krylov/FGMRES/Offline.lean#L37) |
| [Lemma 3.4](docs/Crosswalk.md#directional-enclosure)<br>(36)–(38) | The directional solutions and their weighted average lie in the same weighted ball. | [SweepFree.lean](MSRB-krylov/RTE/SweepFree.lean) | [`weighted_enclosure_matrix`](MSRB-krylov/RTE/SweepFree.lean#L283) |
| [Theorem 3.5](docs/Crosswalk.md#defect-and-cost)<br>(43)–(44) | The scalar-flux correction error gives a sweep-free upper bound on the transport defect. | [SweepFree.lean](MSRB-krylov/RTE/SweepFree.lean) | [`sweep_free_bound_matrix`](MSRB-krylov/RTE/SweepFree.lean#L291) |
| [Theorem 3.5](docs/Crosswalk.md#defect-and-cost)<br>(50) | Given the inverse action, two spatial solves suffice to evaluate the weighted terms. | [SweepFree.lean](MSRB-krylov/RTE/SweepFree.lean) | [`two_solves`](MSRB-krylov/RTE/SweepFree.lean#L211) |
| [Remark 3.6](docs/Crosswalk.md#when-is-the-new-bound-sharper)<br>p. 11 | The estimate is at least as sharp as the triangle bound. The proof characterizes strict improvement. | [Comparison.lean](MSRB-krylov/RTE/Comparison.lean) | [`delta_le_triangle`](MSRB-krylov/RTE/Comparison.lean#L90) · [`strict_iff`](MSRB-krylov/RTE/Comparison.lean#L98) |
| [Remark 3.7](docs/Crosswalk.md#diamond-and-weighted-diamond-difference)<br>p. 11 | Cell balances give the energy inequality for diamond and weighted diamond difference. | [CellVolume.lean](MSRB-krylov/RTE/CellVolume.lean) | [`dd`](MSRB-krylov/RTE/CellVolume.lean#L70) · [`wdd`](MSRB-krylov/RTE/CellVolume.lean#L55) |
| [Remark 3.7](docs/Crosswalk.md#step-characteristics)<br>p. 11 | The step-characteristics estimate follows under the stated ray geometry and exact averaging assumptions. | [Characteristics.lean](MSRB-krylov/RTE/Characteristics.lean) | [`step_characteristics`](MSRB-krylov/RTE/Characteristics.lean#L129) |

### Section 4. FCG

| Paper | What Lean proves | File | Declaration |
| --- | --- | --- | --- |
| [Lemma 4.1](docs/Crosswalk.md#retained-directions)<br>(57)–(58) | The current error and search direction are energy-orthogonal to the retained directions. | [Window.lean](MSRB-krylov/FCG/Window.lean) | [`current_orthogonal`](MSRB-krylov/FCG/Window.lean#L92) |
| [Lemma 4.1](docs/Crosswalk.md#retained-directions)<br>(59) | The updated error has minimum energy norm over the local search space. | [Local.lean](MSRB-krylov/FCG/Local.lean) | [`local_minimum`](MSRB-krylov/FCG/Local.lean#L92) |
| [Theorem 4.2, part 1](docs/Crosswalk.md#general-preconditioning)<br>(61) | For a general preconditioner, relative correction error below one guarantees contraction. | [Local.lean](MSRB-krylov/FCG/Local.lean) | [`general_contraction_matrix`](MSRB-krylov/FCG/Local.lean#L140) |
| [Theorem 4.2, part 2](docs/Crosswalk.md#exact-identity-for-a-pure-galerkin-step)<br>(62)–(63) | For a nonzero Galerkin correction, the relative error and projection angle determine the squared contraction factor. | [Theorem.lean](MSRB-krylov/FCG/Theorem.lean) | [`exact_identity`](MSRB-krylov/FCG/Theorem.lean#L59) · [`one_step_bounds`](MSRB-krylov/FCG/Theorem.lean#L73) |
| [Remark 4.3](docs/Crosswalk.md#ipcg-equivalence)<br>p. 15 | IPCG and FCG(1) have the same iterates for matching initial data and preconditioned residuals without breakdown. | [IPCG.lean](MSRB-krylov/FCG/IPCG.lean) | [`same_trajectory`](MSRB-krylov/FCG/IPCG.lean#L160) |
| [Corollary 4.4](docs/Crosswalk.md#forward-solve)<br>(72)–(74) | A Cholesky forward solve gives the squared relative ROM error. | [Cholesky.lean](MSRB-krylov/FCG/Cholesky.lean) | [`cholesky_evaluation`](MSRB-krylov/FCG/Cholesky.lean#L91) |
| [Corollary 4.4](docs/Crosswalk.md#cholesky-evaluation)<br>Factor existence | The finite-dimensional construction supplies the factor from the reduced matrix hypotheses. | [Canonical.lean](MSRB-krylov/FCG/Canonical.lean) | [`canonical_evaluation`](MSRB-krylov/FCG/Canonical.lean#L26) |
| [After Corollary 4.4](docs/Crosswalk.md#appending-modes)<br>(75)–(76) | Appending basis columns preserves the old factor block and updates the error using the new block. | [Cholesky.lean](MSRB-krylov/FCG/Cholesky.lean) | [`incremental_update`](MSRB-krylov/FCG/Cholesky.lean#L195) · [`incremental_gain`](MSRB-krylov/FCG/Cholesky.lean#L220) |
| [Remark 4.5](docs/Crosswalk.md#weighted-pod-tail)<br>pp. 16–17 | The weighted POD tail bounds each nonzero training error and gives a sufficient accuracy test. | [POD.lean](MSRB-krylov/FCG/POD.lean) | [`pod_tail_bound`](MSRB-krylov/FCG/POD.lean#L160) · [`accuracy_test`](MSRB-krylov/FCG/POD.lean#L183) |
| [Remark 4.5](docs/Crosswalk.md#weighted-snapshots)<br>SVD construction | An ordered thin SVD of normalized, weighted snapshots supplies the decomposition for the tail bound. | [Weighted.lean](MSRB-krylov/FCG/Weighted.lean) | [`canonical_pod_bound`](MSRB-krylov/FCG/Weighted.lean#L92) |

### Algorithms and supporting results

The algorithm entries cover the stated recurrences, identities and stopping rules. The examples and counterexamples illustrate the scope of the results. The numerical experiments and the floating-point behavior discussed in Remark 5.1 are outside the formalization.

| Paper | Role in the analysis | File | Declaration |
| --- | --- | --- | --- |
| [Eq. (7)](docs/Crosswalk.md#minimum-rank-for-a-given-tolerance)<br>§2.1 | The retained rank is minimal for the specified POD tolerance. | [Rank.lean](MSRB-krylov/Selection/Rank.lean) | [`minimal`](MSRB-krylov/Selection/Rank.lean#L39) |
| [Eqs. (12)–(15)](docs/Crosswalk.md#offline-algebra)<br>§2 | Reuse inverse actions, assemble the reduced affine operator and rewrite the defect. | [Offline.lean](MSRB-krylov/FGMRES/Offline.lean) | [`inverse_update`](MSRB-krylov/FGMRES/Offline.lean#L18) · [`affine_assembly`](MSRB-krylov/FGMRES/Offline.lean#L30) · [`defect_representation`](MSRB-krylov/FGMRES/Offline.lean#L25) |
| [Algorithm 1](docs/Crosswalk.md#flexible-arnoldi)<br>(17) | Sequential orthogonalization gives the flexible Arnoldi decomposition. | [Arnoldi.lean](MSRB-krylov/FGMRES/Arnoldi.lean) | [`generated_decomposition`](MSRB-krylov/FGMRES/Arnoldi.lean#L217) |
| [Algorithm 1](docs/Crosswalk.md#two-residuals-one-basis)<br>(18) | The small and full residual minimizers coincide. The same basis gives the FFOM residual formula. | [Residuals.lean](MSRB-krylov/FGMRES/Residuals.lean) | [`argmin_iff`](MSRB-krylov/FGMRES/Residuals.lean#L170) · [`ffom_formula`](MSRB-krylov/FGMRES/Residuals.lean#L148) |
| [Algorithm 1](docs/Crosswalk.md#arnoldi-and-least-squares)<br>PaperLib | A completed Arnoldi run satisfies PaperLib’s residual minimality result. | [PaperLib.lean](MSRB-krylov/FGMRES/PaperLib.lean) | [`paperlib_minimal`](MSRB-krylov/FGMRES/PaperLib.lean#L59) |
| [Algorithm 2](docs/Crosswalk.md#stopping-and-acceptance)<br>§3.2 | The single-level loop terminates. Exhausting available modes can stop the loop without certifying the target. | [Loop.lean](MSRB-krylov/Selection/Loop.lean) | [`terminates`](MSRB-krylov/Selection/Loop.lean#L57) · [`first_stop`](MSRB-krylov/Selection/Loop.lean#L68) |
| [Eqs. (24), (51)](docs/Crosswalk.md#two-fgmres-tests-can-increase)<br>Counterexample | Both FGMRES indicators can increase when the rank grows from one to two. | [Nonmonotone.lean](MSRB-krylov/Selection/Nonmonotone.lean) | [`both_increase`](MSRB-krylov/Selection/Nonmonotone.lean#L116) |
| [Eqs. (28)–(34)](docs/Crosswalk.md#density-defect)<br>§3.3 | The transport defect can be expressed through the scalar-flux correction error. | [SweepFree.lean](MSRB-krylov/RTE/SweepFree.lean) | [`defect_eq`](MSRB-krylov/RTE/SweepFree.lean#L194) |
| [Eq. (35)](docs/Crosswalk.md#upwind-dg-coercivity)<br>§3.3 | Discrete face and volume identities give coercivity for upwind DG. | [UpwindDG.lean](MSRB-krylov/RTE/UpwindDG.lean) | [`coercivity`](MSRB-krylov/RTE/UpwindDG.lean#L159) |
| [Eqs. (52)–(53)](docs/Crosswalk.md#pure-galerkin-and-fine-correction)<br>§4.1 | The ROM correction solves the reduced Galerkin system. | [Galerkin.lean](MSRB-krylov/FCG/Galerkin.lean) | [`rom_reduced`](MSRB-krylov/FCG/Galerkin.lean#L70) |
| [Eq. (54)](docs/Crosswalk.md#pure-galerkin-and-fine-correction)<br>§4.1 | An energy test characterizes when a fine correction improves the approximation. | [TwoLevel.lean](MSRB-krylov/FCG/TwoLevel.lean) | [`approximation_iff`](MSRB-krylov/FCG/TwoLevel.lean#L138) |
| [Eq. (54)](docs/Crosswalk.md#correction-quality-versus-step-quality)<br>Example | A better correction can give a worse optimized FCG step. | [FineExample.lean](MSRB-krylov/FCG/FineExample.lean) | [`better_approximation`](MSRB-krylov/FCG/FineExample.lean#L78) |
| [Algorithms 3 and 4](docs/Crosswalk.md#retained-directions)<br>§4.1 and Appendix A | The truncated direction recurrence preserves orthogonality within the retained window. | [Window.lean](MSRB-krylov/FCG/Window.lean) | [`retained_orthogonal`](MSRB-krylov/FCG/Window.lean#L58) |
| [Eqs. (56), (60), (63)](docs/Crosswalk.md#exact-identity-for-a-pure-galerkin-step)<br>Definitions | Relative error, squared projection cosine and squared energy ratio. | [Core.lean](MSRB-krylov/FCG/Core.lean) | [`relativeError`](MSRB-krylov/FCG/Core.lean#L39) · [`projectionRatioSq`](MSRB-krylov/FCG/Core.lean#L42) · [`energyRatioSq`](MSRB-krylov/FCG/Core.lean#L45) |
| [Eqs. (63)–(70)](docs/Crosswalk.md#exact-identity-for-a-pure-galerkin-step)<br>Proof of Theorem 4.2 | The local energy calculation yields the exact contraction identity. | [Identity.lean](MSRB-krylov/FCG/Identity.lean) | [`local_one_step`](MSRB-krylov/FCG/Identity.lean#L64) |
| [Eq. (63)](docs/Crosswalk.md#correction-quality-versus-step-quality)<br>Example | A three-dimensional example gives a squared contraction factor of 1/2. | [Example.lean](MSRB-krylov/FCG/Example.lean) | [`nontrivial`](MSRB-krylov/FCG/Example.lean#L80) |
| [Eq. (71)](docs/Crosswalk.md#fcg-has-a-monotone-indicator)<br>§4.3 | The worst FCG indicator cannot increase for nested spaces and fixed evaluation errors. | [FCG.lean](MSRB-krylov/Selection/FCG.lean) | [`worst_mono`](MSRB-krylov/Selection/FCG.lean#L55) |

[Back to the proof tables](#from-the-paper-to-the-proofs) · [All 311 theorem declarations](INDEX.md) · [Notation](#reading-the-notation) · [Scope and reproducibility](#scope-and-reproducibility)

## Reading and verification

This PaperLib edition preserves 298 original theorem statements and adds 13 results across 29 proof modules. Each proof establishes a mathematical implication under explicit hypotheses.

| Resource | Use it to |
| --- | --- |
| [What Lean proves about MSRB-krylov](What-Lean-Proves-MSRB-krylov.pdf) | Read the paper’s statements alongside the proof ideas, assumptions and Lean source locations. |
| [Manuscript crosswalk](docs/Crosswalk.md) | Read how each argument in the paper translates to Lean. |
| [Source map](#source-map) and [theorem index](INDEX.md) | Browse by folder or look up a fully qualified name for `#check`. |
| [Explore.lean](Explore.lean) and [VS Code instructions](#interactive-proof-inspection-in-vs-code) | Inspect theorem statements and step through a proof. |
| [Verification script](verify.sh) and [audit commands](Audit.lean) | Rebuild the project and check the axiom dependencies. |
| [Build and axiom log](docs/verification.txt) and [PaperLib build excerpt](docs/upstream.txt) | Compare your results with the recorded run. |

## Quick start

**New to Lean?** Start with [Installation from scratch](#installation-from-scratch). If Git, Bash and elan are already available, extract the ZIP and open a terminal in the folder containing this README. On Windows, use the Ubuntu terminal described below.

```bash
ls lean-toolchain lakefile.toml verify.sh
lean --version
lake exe mathlib/cache get
bash verify.sh
```

The first line checks your location. The next two commands select **Lean 4.37.1** and download precompiled artifacts for **Mathlib v4.37.1**. Allow network access for the toolchain, Git dependencies and cache on first use. Keep the supplied `lean-toolchain` and `lake-manifest.json` unchanged. The qualified cache command selects Mathlib’s executable because both dependencies provide a cache tool. Lake builds the required PaperLib and TauCeti modules from source on the first run. Allow extra time and disk space for that step. Running `lake update` is unnecessary for this release.

**How to recognize a successful run**

A successful `bash verify.sh` run exits with status 0. Look for these three messages in the output. The build job count may vary. The final line confirms that the axiom audit passed.

```text
Build completed successfully (10317 jobs).
Original type fingerprints matched for 298 declarations.
Axiom checks passed for 311 declarations.
```

The output is a proof check. There are no numerical iterations, figures or benchmark tables to generate. For a second run, use `bash verify.sh` in the same directory. Lake reuses unchanged build products.

| What you want to do | Command from the project root |
|---|---|
| Build the proof modules without the axiom audit | `lake build` |
| Build and check the axiom allowlist | `bash verify.sh` |
| Inspect the main theorem statements after building | `lake env lean Explore.lean` |
| Check the file containing the FCG identity after building | `lake env lean MSRB-krylov/FCG/Theorem.lean` |
| Check the FGMRES one-step bound (Proposition 3.1) after building | `lake env lean MSRB-krylov/FGMRES/OneStep.lean` |
| Check the Cholesky proofs (Corollary 4.4 and equations (75)–(76)) after building | `lake env lean MSRB-krylov/FCG/Cholesky.lean` |
| Print all axiom dependencies after building | `lake env lean -DwarningAsError=true Audit.lean` |

**Single-file checks can finish silently.** If Lean returns to the terminal prompt without printing anything, run `echo $?` immediately after the check in Bash or Zsh. A result of `0` means the file passed. A nonzero result means the command failed.

In [Explore.lean](Explore.lean), the local command `#statement` displays each theorem in sections. **Parameters** lists the inputs, **Assumptions** lists the hypotheses, and **Definitions** introduces any local abbreviations used in the **Conclusion**. For equation (63), look for the definitions of `B`, `ε` and `c` immediately above the identity. In a separate Lean file, use the standard `#check` command for the compact statement.

Both `bash verify.sh` and the standalone [audit](Audit.lean) group the output by FCG, FGMRES, radiative transfer (RTE), rank selection and additional PaperLib results. Each subsection names the source file relative to `MSRB-krylov/` and the corresponding paper result or topic. For example, search for `Proposition 3.1` or `FGMRES/OneStep.lean` to find the one-step residual bound.

The [recorded verification log](docs/verification.txt) lists all 311 declarations in audit order.

The standalone audit prints the dependencies of each declaration. The shell script also checks for missing results and rejects axioms outside `propext`, `Classical.choice` and `Quot.sound`. The 311 declarations include supporting lemmas and counterexamples.

## Installation from scratch

If you downloaded a ZIP, the examples assume the archive is named `MSRB-krylov-lean.zip` and extracts to `MSRB-krylov-lean/`. Substitute your actual names if they differ. Choose **one** platform below, then follow the shared elan step. The terminal alone is enough for verification. VS Code is optional. See the [official Lean installation manual](https://lean-lang.org/install/manual/) for alternative setups.

### macOS

1. In Finder, double-click `MSRB-krylov-lean.zip` to extract it.
2. Press Command + Space, type **Terminal** and open it. Run `git --version`. If macOS prompts you to install the Command Line Tools, accept and wait for installation. You can also start the installer with `xcode-select --install` if the tools are missing.
3. Check that `git --version` and `curl --version` both work. If you extracted the folder in Downloads, run the following command.

```bash
cd "$HOME/Downloads/MSRB-krylov-lean"
```

For a folder on the Desktop, use `cd "$HOME/Desktop/MSRB-krylov-lean"`. For any other location, type `cd ` with a trailing space, drag the extracted folder from Finder into Terminal and press Return. Continue with [Install elan](#install-elan).

### Linux

On Ubuntu or Debian, install the prerequisites below. On other distributions, install Git, curl, Bash, unzip, zstd and a C build toolchain with your package manager.

```bash
sudo apt update
sudo apt install git curl bash unzip zstd build-essential
```

If the ZIP is in Downloads and has not yet been extracted, run the following once.

```bash
cd "$HOME/Downloads"
unzip MSRB-krylov-lean.zip
cd MSRB-krylov-lean
```

Continue with [Install elan](#install-elan).

### Windows with WSL

The verification script uses Bash and awk. These steps use [Windows Subsystem for Linux](https://learn.microsoft.com/windows/wsl/install) with Ubuntu. If Ubuntu is already set up, skip the first step.

1. Open **PowerShell as Administrator**, run `wsl --install -d Ubuntu` and restart if prompted. Launch Ubuntu and complete its first-run setup.
2. Run the following commands **inside Ubuntu**. Replace `YOUR_WINDOWS_USER` with your Windows profile folder name and adjust the archive path if necessary.

```bash
sudo apt update
sudo apt install git curl bash unzip zstd build-essential
cd "$HOME"
unzip "/mnt/c/Users/YOUR_WINDOWS_USER/Downloads/MSRB-krylov-lean.zip"
cd MSRB-krylov-lean
```

Keep using this Ubuntu terminal for the remaining commands. The project is now in the Linux home directory.

### Install elan

Elan selects the Lean toolchain specified by this project. Lake is included with Lean. If `elan --version` already works, skip the installer. Otherwise run the official installer in the same terminal and follow its prompts.

```bash
curl -sSf https://elan.lean-lang.org/elan-init.sh | sh
source "$HOME/.elan/env"
elan --version
```

Return to [Quick start](#quick-start). Run the commands from the directory containing `lakefile.toml`. On first use, elan may ask to download the pinned toolchain.

## Interactive proof inspection in VS Code

1. Install [VS Code](https://code.visualstudio.com/) and the [Lean 4 extension by leanprover](https://marketplace.visualstudio.com/items?itemName=leanprover.lean4). Under WSL, install VS Code on Windows and the [WSL extension](https://code.visualstudio.com/docs/remote/wsl). Run `code .` from the Ubuntu project directory and install Lean 4 in that WSL window.
2. On macOS or Linux, choose **File → Open Folder** and select the outer `MSRB-krylov-lean` folder containing `lakefile.toml`. Complete the terminal build before inspecting imports.
3. Open [Explore.lean](Explore.lean). Place the cursor on `#statement «MSRB-krylov».FCG.exact_identity`. If the Infoview is hidden, open the Command Palette with Command + Shift + P on macOS or Ctrl + Shift + P on Linux or Windows, search for **Infoview** and select the Lean command to open it.
4. Read the hypotheses and conclusion. Use **Go to Definition** on `exact_identity` to open [Theorem.lean](MSRB-krylov/FCG/Theorem.lean#L59). Inside its proof, move the cursor through the three tactic lines. The Infoview shows the assumptions and the current goal at the cursor.

| Line in the proof of equation (63) | What to look for |
|---|---|
| `have hstep := one_step_rom ...` | The one-step Galerkin result becomes available as `hstep`. |
| `rw [hupdate]` | The next error in the goal is rewritten using the FCG update. |
| `exact hstep.exact_ratio` | The identity closes the remaining goal. |

After the last tactic, look for **No goals** and check the file for errors. This is a local proof state. Use `bash verify.sh` for the whole project.

### Worked example from Theorem 4.2

The following commands also work in a new `Scratch.lean` file saved beside `Explore.lean`. Run it with `lake env lean Scratch.lean`. Keep the `« »` around `MSRB-krylov` in Lean code because the name contains a hyphen.

```lean
import «MSRB-krylov»

#check «MSRB-krylov».FCG.exact_identity
#print axioms «MSRB-krylov».FCG.exact_identity
#check «MSRB-krylov».FCG.Example.nontrivial
```

The first command prints the theorem type, including its assumptions. The second reports the logical dependencies. The third displays an [exact three-dimensional example](MSRB-krylov/FCG/Example.lean#L80). In (63), `c` is the **squared** projection cosine. With squared relative error 2/3 and c = 1/3, the squared contraction is (2/3 − 1/3)/(1 − 1/3) = 1/2.

## PaperLib integration

This edition directly imports [Google DeepMind’s PaperLib](https://github.com/google-deepmind/formal-papers/tree/bad099820035dac0f20e8ee86ef297a3174c1c3e/PaperLib) at `bad099820035dac0f20e8ee86ef297a3174c1c3e`. The [Lake configuration](lakefile.toml) and [lockfile](lake-manifest.json) select Lean and Mathlib 4.37.1 for the whole build. PaperLib targets 4.37.0 upstream. We use its unchanged source and TauCeti v4.37.0 with the root project's newer patch release.

| Manuscript step | Upstream declarations used directly | What the local proof supplies |
|---|---|---|
| Reduced equations and energy geometry | `PaperLib.ReducedBasis.posDef_galerkinMatrix`, `isUnit_galerkinMatrix`, `isGalerkinReducedSol_iff_forall_dotProduct` | [Galerkin](MSRB-krylov/FCG/Galerkin.lean) handles the residual sign, symmetry and conversion to energy orthogonality. |
| Full-space recovery and selection | `eq_snapshot_of_isGalerkinReducedSol`, `isUnit_galerkinMatrix` | [Loop](MSRB-krylov/Selection/Loop.lean) keeps the nonsymmetric case. [FCG](MSRB-krylov/Selection/FCG.lean) obtains invertibility from SPD. |
| Algorithm 1 | `Matrix.IsUnitaryCols.norm_toEuclideanLin`, `Matrix.IsFlexibleArnoldi.norm_linearResidual_eq`, `norm_linearResidual_fgmresUpdate_le` | [Residuals](MSRB-krylov/FGMRES/Residuals.lean) allows a zero final remainder. [PaperLib](MSRB-krylov/FGMRES/PaperLib.lean) uses the completed run and expresses updates relative to the initial residual. |
| Corollary 4.4 | `existsUnique_isGalerkinReducedSol`, `Matrix.PosDef.choleskyFactor_mul_transpose`, `isLowerTriangular_choleskyFactor`, `isUnit_choleskyFactor` | [Canonical](MSRB-krylov/FCG/Canonical.lean) constructs a factor for Fin p. [Cholesky](MSRB-krylov/FCG/Cholesky.lean) retains the supplied-factor theorem and block update. |
| Remark 4.5 | `Matrix.isOrderedThinSVD_canonicalThinSVD`, `weightedSnapshotPod_of_compactSVD`, `IsQOrthonormal.mulVec_injective` and `CompactSVD.IsCompactSVD.dotProduct_col_V` | [Weighted](MSRB-krylov/FCG/Weighted.lean) constructs the original tail data for any split of the thin SVD. [POD](MSRB-krylov/FCG/POD.lean) proves the samplewise bound with factor √(N Γ). |

For example, after building, inspect both versions in a scratch Lean file in the project root.

```lean
import «MSRB-krylov»

#check «MSRB-krylov».FGMRES.Arnoldi.norm_eq
#check «MSRB-krylov».FGMRES.Arnoldi.paperlib_norm
#check «MSRB-krylov».FCG.cholesky_evaluation
#check «MSRB-krylov».FCG.canonical_evaluation
#check «MSRB-krylov».FCG.POD.pod_tail_bound
#check «MSRB-krylov».FCG.POD.canonical_pod_bound
```

The original FGMRES statement covers a final remainder that cannot be normalized. Applying the completed-run theorem everywhere would lose this case. The original FCG analysis allows iteration-dependent corrections and a finite orthogonalization window. Its exact angle identity, the IPCG comparison, the transport estimates and the basis-selection tests remain local. The canonical constructions are separate theorems. They impose no new assumptions on existing callers.

### Checking the original statements

The 298 existing declaration headers were compared with the earlier source. For a second check we recorded the elaborated types after migrating the original proofs to Lean 4.37.1, before integrating PaperLib. All 298 printed core types matched exactly after integration. For repeat checks, [Statements.lean](Statements.lean) reads the renamed declarations in [Audit.lean](Audit.lean) and compares Lean’s type fingerprints with [the baseline](docs/baseline.tsv). The baseline was migrated by changing the namespace prefix in the original names and elaborated types before hashing. Fingerprints are a regression aid, not a proof of logical equivalence. The 13 new declarations follow these names and are included in the axiom audit. This regression check is specific to the pinned toolchain. It does not establish formal equivalence between different Lean kernels or different Mathlib releases.

## Troubleshooting

| Symptom | What to do |
|---|---|
| `elan`, `lean` or `lake` is missing | Run `source "$HOME/.elan/env"` in the shell where elan was installed. If the file is absent, complete the elan installation. Reopen VS Code after changing the environment. |
| `verify.sh` or `lakefile.toml` cannot be found | Run `pwd` and `ls`. Open the folder with this README, not its inner `MSRB-krylov` directory. |
| Lean reports a version other than 4.37.1 | In the project root run `cat lean-toolchain`, `elan show` and `which lean`. Check for a local toolchain override or another Lean executable earlier on PATH. |
| Git exits with code 128 or a download fails | Read the first Git error. Check `git --version`, connectivity to GitHub and any required network proxy. Retry `lake exe mathlib/cache get` once connectivity is restored. |
| Mathlib cache download fails | Check free disk space and network access. With dependency sources already present, `lake build` can compile from source, which takes longer. |
| Unknown module or missing object file | Run `lake build` from the root and use `lake env lean Explore.lean`. Open the same root in VS Code. |
| PowerShell does not recognize Bash | Run the project commands in Ubuntu under WSL. Verify that VS Code is also connected to WSL. |
| The audit appears quiet | Output may be buffered for several minutes. Wait for the final count. If it fails, compare the first reported error with [the reference log](docs/verification.txt). |
| Unexpected axiom or missing declaration | Check for local edits to the proof and `Audit.lean`. Reproduce in a separate clean extraction before changing the audit list. |


## Source map

[MSRB-krylov.lean](MSRB-krylov.lean) imports all proof modules. To work on a smaller part, a file can instead import a specific module such as `«MSRB-krylov».FCG.Theorem`.

| Folder | Modules | Theorems | Main results |
|---|---:|---:|---|
| [FGMRES](MSRB-krylov/FGMRES) | 6 | 62 | Offline identities, Arnoldi, FFOM, Proposition 3.1, Corollary 3.2 and Remark 3.3 |
| [RTE](MSRB-krylov/RTE) | 5 | 74 | Discrete coercivity, Lemma 3.4, Theorem 3.5 and Remarks 3.6–3.7 |
| [FCG](MSRB-krylov/FCG) | 14 | 116 | Two-level comparison, Lemma 4.1, Theorem 4.2, IPCG, Cholesky and POD tails |
| [Selection](MSRB-krylov/Selection) | 4 | 59 | POD ranks, Algorithm 2, a nonmonotone FGMRES example and the FCG test |

**How the counts match the audit.** The folder totals include the 13 declarations added with PaperLib. The [audit](Audit.lean) lists 7 of the 116 FCG declarations and 6 of the 62 FGMRES declarations under a separate PaperLib heading. This leaves 109 entries under FCG and 56 under FGMRES. Both the table and the audit count **311 distinct declarations**.

## Reading the notation

| Paper | Lean convention |
|---|---|
| FGMRES step m | `m = k + 1`. The previous space has dimension k. The first step has k = 0. |
| FCG step m | Starts at 0. `e m`, `w m`, `d m` are the error, correction and search direction. The residual is `A *ᵥ e m`. |
| Energy geometry | `energyForm A` gives the bilinear form. `relativeError`, `projectionRatioSq` and `energyRatioSq` represent (56), (60) and the squared ratio in (63). |
| Retained directions | `retainedIndices t m` ends before m. The local minimization space also includes the new direction. |
| IPCG coefficient | `X.β k` multiplies direction k when constructing direction k + 1. |
| RTE matrices | `T`, `S` and `σ` stand for the total and scattering matrices and a positive lower bound. |
| Candidate rank | `Selection.pick` counts retained modes. Singular values start at index zero. Tightening steps may revisit or skip ranks. |

## Scope and reproducibility

- The formalization uses real arithmetic. The general results accept weighted decomposition data and an exact Cholesky factor. New finite-dimensional variants construct these data from the corresponding matrix hypotheses. The project supplies no rounding-error or numerical-stability certificate.
- Algorithm 1 is treated through its recurrences and residual formulas. Algorithm 2 is modeled at one level. Algorithms 3 and 4 supply FCG recurrences. Sample scheduling, switching policies and end-to-end solver code are outside the checks.
- The transport results assume discrete identities or geometric data. Exact face averaging and the stated boundary conditions matter. The proof does not validate a particular mesh generator or quadrature implementation.
- The offline test certifies evaluated trajectories. Extrapolation to unseen parameters, runtime, break-even statistics and the round-off explanation in Remark 5.1 are outside the audit.
- The recorded macOS run used locally cached dependencies and a clean MSRB-krylov build directory. The Mathlib tag resolves to `58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf`. The public Git manifest is included. Fresh network installation was not exercised in this environment. Machine-specific overrides, dependency caches and compiled files are excluded.
- [SHA256SUMS](SHA256SUMS) records the distributed files except itself. On Linux run `sha256sum -c SHA256SUMS` from this folder. On macOS use `shasum -a 256 -c SHA256SUMS`. If you add a theorem, add its fully qualified name to `Audit.lean` after the existing entries and update the index and expected count.
