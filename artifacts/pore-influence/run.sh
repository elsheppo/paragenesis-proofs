#!/bin/sh
set -eu
cd "$(dirname "$0")"
export RAYON_NUM_THREADS=3
exec "${PORE_INFLUENCE_DATA:-./data}/probe" "$@"
