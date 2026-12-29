module

import «MSRB-krylov»
public meta import Lean.Elab.Command

open Lean Elab Command Meta

-- Read the actual declaration type, keeping references clickable in the Infoview.
-- A proposition-valued argument is a hypothesis, regardless of its name.
elab "#statement " id:ident : command => liftTermElabM do
  let name ← realizeGlobalConstNoOverloadWithInfo id
  let info ← getConstInfo name
  forallTelescope info.type fun args body => do
    let mut params := #[]
    let mut assumptions := #[]
    for arg in args do
      let decl ← arg.fvarId!.getDecl
      let line := match decl.binderInfo with
        | .instImplicit => m!"[{decl.type}]"
        | .implicit => toMessageData "{" ++ m!"{arg} : {decl.type}" ++ "}"
        | _ => m!"{arg} : {decl.type}"
      if ← isProp decl.type then
        assumptions := assumptions.push line
      else
        params := params.push line

    let block := fun (title : String) (rows : Array MessageData) =>
      let text := if rows.isEmpty then m!"None" else MessageData.joinSep rows.toList "\n"
      m!"\n\n[{title}]{indentD text}"
    let header := m!"\n----- Theorem  {name} -----" ++ block "Parameters" params ++
      block "Assumptions" assumptions

    -- Keep local abbreviations in scope for the conclusion, e.g. B, ε and c in (64).
    letTelescope body fun defs conclusion => do
      let lines ← defs.mapM fun x => do
        let decl ← x.fvarId!.getDecl
        pure m!"{x} := {decl.value true}"
      let locals := if lines.isEmpty then m!"" else block "Definitions" lines
      logInfo (header ++ locals ++ block "Conclusion" #[m!"{conclusion}"])

-- Print the statements and hypotheses with their paper references.
#eval IO.println "======= Algorithm 1 | Flexible Arnoldi decomposition (17) ======="
#statement «MSRB-krylov».FGMRES.Arnoldi.generated_decomposition

#eval IO.println "\n======= Proposition 3.1 | One-step FGMRES residual bound (19) ======="
#statement «MSRB-krylov».FGMRES.one_step_bound_matrix

#eval IO.println "\n======= Corollary 3.2 | FGMRES accuracy criterion (23) ======="
#statement «MSRB-krylov».FGMRES.accuracy_criterion_matrix

#eval IO.println "\n======= Theorem 3.5 | Sweep-free transport defect bound (44) ======="
#statement «MSRB-krylov».RTE.sweep_free_bound_matrix

#eval IO.println "\n======= Theorem 4.2 (2) | Exact FCG energy identity (64) ======="
#statement «MSRB-krylov».FCG.exact_identity

#eval IO.println "\n======= Corollary 4.4 | Cholesky error evaluation (74) ======="
#statement «MSRB-krylov».FCG.cholesky_evaluation

#eval IO.println "\n======= Remark 4.5 | Weighted POD tail bound ======="
#statement «MSRB-krylov».FCG.POD.pod_tail_bound

#eval IO.println "\n======= Algorithm 2 | Termination of rank selection ======="
#statement «MSRB-krylov».Selection.terminates

#eval IO.println "\n======= Counterexample | Nonmonotone FGMRES indicators (24), (51) ======="
#statement «MSRB-krylov».Selection.Counterexample.both_increase

#eval IO.println "\n======= Theorem 4.2 (2) | Axiom dependencies of exact_identity =======\n"
#print axioms «MSRB-krylov».FCG.exact_identity

-- Additional PaperLib results.
#eval IO.println "\n======= PaperLib | Reduced solve and Cholesky factor (Corollary 4.4) ======="
#statement «MSRB-krylov».FCG.reduced_unique
#statement «MSRB-krylov».FCG.canonical_evaluation

#eval IO.println "\n======= PaperLib | Weighted POD and thin SVD (Remark 4.5) ======="
#statement «MSRB-krylov».FCG.POD.column_energy
#statement «MSRB-krylov».FCG.POD.head_gram
#statement «MSRB-krylov».FCG.POD.weighted_data
#statement «MSRB-krylov».FCG.POD.canonical_data
#statement «MSRB-krylov».FCG.POD.canonical_pod_bound

#eval IO.println "\n======= PaperLib | Flexible Arnoldi and FGMRES residuals (Algorithm 1) ======="
#statement «MSRB-krylov».FGMRES.Arnoldi.initial_vector
#statement «MSRB-krylov».FGMRES.Arnoldi.initial_coefficients
#statement «MSRB-krylov».FGMRES.Arnoldi.paperlib_relation
#statement «MSRB-krylov».FGMRES.Arnoldi.paperlib_norm
#statement «MSRB-krylov».FGMRES.Arnoldi.paperlib_minimal
#statement «MSRB-krylov».FGMRES.Arnoldi.gram_arnoldi

#eval IO.println "\n--- Assembly, selection and concrete examples ---"

#eval IO.println "\n--- FCG/Galerkin.lean ---"
#statement «MSRB-krylov».FCG.romError_zero

#eval IO.println "\n--- FCG/IPCG.lean ---"
#statement «MSRB-krylov».FCG.IPCG.regular_example

#eval IO.println "\n--- FCG/POD.lean ---"
#statement «MSRB-krylov».FCG.POD.normalized_zero

#eval IO.println "\n--- FGMRES/Example.lean ---"
#statement «MSRB-krylov».FGMRES.Arnoldi.shear_run

#eval IO.println "\n--- RTE/Assembly.lean ---"
#statement «MSRB-krylov».RTE.snapshot_average
#statement «MSRB-krylov».RTE.signed_defect
#statement «MSRB-krylov».RTE.assembled_bound

#eval IO.println "\n--- RTE/Characteristics.lean ---"
#statement «MSRB-krylov».RTE.Cell.slab_example

#eval IO.println "\n--- RTE/UpwindDG.lean ---"
#statement «MSRB-krylov».RTE.DG.unit_cell

#eval IO.println "\n--- Selection/FCG.lean ---"
#statement «MSRB-krylov».Selection.selected_galerkin

#eval IO.println "\n--- RTE/UpwindDG.lean | General spatial bases (35), (44) ---"
#statement «MSRB-krylov».RTE.DG.reaction_general
#statement «MSRB-krylov».RTE.DG.mass_min_bound
#statement «MSRB-krylov».RTE.DG.gershgorin_le_min
#statement «MSRB-krylov».RTE.DG.combined_bound
#statement «MSRB-krylov».RTE.DG.coercivity_general
#statement «MSRB-krylov».RTE.DG.sweep_free_general
#statement «MSRB-krylov».RTE.DG.unnormalized_q1
