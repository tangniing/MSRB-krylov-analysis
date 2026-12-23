#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
lake "$@" env lean --version
lake "$@" build
lake "$@" env lean -DwarningAsError=true Statements.lean
audit_log="$(mktemp)"
trap 'rm -f "$audit_log"' EXIT
lake "$@" env lean -DwarningAsError=true Audit.lean | tee "$audit_log"
awk '
  NR == FNR && /^#print axioms / { expected[$3] = 1; next }
  NR == FNR { next }
  /depends on axioms|does not depend on any axioms/ {
    name = substr($1, 2, length($1)-2)
    if (!(name in expected) || ($0 !~ /does not depend on any axioms/ &&
        $0 !~ /depends on axioms: \[(propext|Classical.choice|Quot.sound)(, (propext|Classical.choice|Quot.sound))*\]$/)) {
      print "Unexpected audit result", $0; bad = 1
    }
    delete expected[name]
    count++
  }
  END {
    for (name in expected) { print "Missing audit result", name; bad = 1 }
    if (bad || count < 1) exit 1
    print "Axiom checks passed for", count, "declarations."
  }
' Audit.lean "$audit_log"
