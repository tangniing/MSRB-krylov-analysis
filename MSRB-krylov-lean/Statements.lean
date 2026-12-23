module
import «MSRB-krylov»
import Lean
open Lean
/- Check the original public signatures on the pinned Lean release.
The baseline precedes all PaperLib imports. No proof terms are compared. -/
run_cmd do
  let env ← getEnv
  let src ← IO.FS.readFile "Audit.lean"
  let rows := ((← IO.FS.readFile "docs/baseline.tsv").splitOn "\n").filter (· != "")
  unless rows.length == 298 do throwError "Incomplete baseline"
  let names := ((src.splitOn "\n").filter (·.startsWith "#print axioms ")).take rows.length
  unless names.length == rows.length do throwError "Incomplete audit"
  -- Two vector identities now work for arbitrary index types. Reinsert the former
  -- unused instance binder solely for comparison with the unmodified baseline.
  let generalized := [`«MSRB-krylov».FGMRES.Arnoldi.synth,
    `«MSRB-krylov».FGMRES.Arnoldi.append_trial]
  let mut restored := 0
  for line in names, row in rows do
    let key := (line.replace "#print axioms " "").toName
    let some ci := env.find? key | throwError "Missing declaration {key}"
    let mut signature := ci.type
    if key ∈ generalized then
      let .forallE n dom body bi := signature | throwError "Expected index type in {key}"
      let [u] := ci.levelParams | throwError "Expected one universe in {key}"
      let inst := mkApp (mkConst ``Fintype [.param u]) (mkBVar 0)
      signature := .forallE n dom (.forallE `inst inst (body.liftLooseBVars 0 1) .instImplicit) bi
      restored := restored + 1
    unless row == s!"{key}\t{hash signature}" do
      throwError "Type fingerprint or audit order changed for {key}"
  unless restored == generalized.length do throwError "Incomplete signature comparison"
  IO.println s!"Baseline verified for {rows.length} declarations ({restored} generalized)."
