#!/usr/bin/env bash
# Check the local library with the PaperLib revision selected by lake-manifest.json.
set -euo pipefail
cd "$(dirname "$0")"

lake build --no-ansi -q
scripts=.lake/packages/PaperLib/scripts
python3 "$scripts/check_source_options.py" -j 1 MSRB-krylov MSRB-krylov.lean

# PaperLib takes exact module specs for lint and quoted Lean names for the audits.
modules=(--module '«MSRB-krylov»')
targets=(+MSRB-krylov)
for file in MSRB-krylov/*/*.lean; do
  name=${file%.lean}
  name=${name#MSRB-krylov/}
  name=${name//\//.}
  modules+=(--module "«MSRB-krylov».$name")
  targets+=("+MSRB-krylov.$name")
done

# Import all local modules together to avoid loading Mathlib once per file.
lake env lean --run "$scripts/runLinter.lean" --no-build --fast-no-workspace \
  --in-shard "${targets[@]}"
lake env lean --run "$scripts/ModuleSystem.lean" "${modules[@]}"
lake env lean --run "$scripts/Axioms.lean" "${modules[@]}"
