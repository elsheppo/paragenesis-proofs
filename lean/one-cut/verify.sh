#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"

lake build
output="$(lake env lean --trust=0 -DwarningAsError=true Audit.lean)"
printf '%s\n' "$output"

# Ensure every printed axiom dependency uses only Lean's three standard axioms.
bad="$(printf '%s\n' "$output" | grep "depends on axioms:" | grep -vE '\[propext, Classical\.choice, Quot\.sound\]$' || true)"
if [[ -n "$bad" ]]; then
  printf 'ERROR: Unexpected axiom dependency detected:\n%s\n' "$bad" >&2
  exit 1
fi
count="$(printf '%s\n' "$output" | grep -c "depends on axioms:" || true)"
if [[ "$count" -lt 8 ]]; then
  printf 'ERROR: Expected at least 8 audited theorems, got %s\n' "$count" >&2
  exit 1
fi
printf 'All %s OneCut theorems passed with standard axioms only.\n' "$count"
