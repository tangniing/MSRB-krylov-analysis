module
import «MSRB-krylov»
import Lean
open Lean
/- Check the original public signatures on the pinned Lean release.
The baseline precedes all PaperLib imports. No proof terms are compared. -/
set_option maxHeartbeats 0
run_cmd do
  let env ← getEnv
  let src ← IO.FS.readFile "Audit.lean"
  let rows := ((← IO.FS.readFile "docs/baseline.tsv").splitOn "\n").filter (· != "")
  unless rows.length == 298 do throwError "Incomplete baseline"
  let names := ((src.splitOn "\n").filter (·.startsWith "#print axioms ")).take rows.length
  unless names.length == rows.length do throwError "Incomplete audit"
  for line in names, row in rows do
    let key := (line.replace "#print axioms " "").toName
    let some ci := env.find? key | throwError "Missing declaration {key}"
    unless row == s!"{key}\t{hash ci.type}" do
      throwError "Type fingerprint or audit order changed for {key}"
  IO.println s!"Original type fingerprints matched for {rows.length} declarations."
