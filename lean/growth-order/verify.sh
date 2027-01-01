#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"

lake build
lake env lean --trust=0 -DwarningAsError=true Audit.lean
if [[ "${1:-}" == "--replay" ]]; then
  node ../../artifacts/growth-order/pilot.mjs --lean | cmp - GrowthOrder/Measurements.lean
  printf '%s\n' "All 65 simulated input pairs match the frozen certificate exactly."
fi
