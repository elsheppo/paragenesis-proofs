#!/bin/sh
# Lönartz, DOI 10.34730/b0a7e1f3d7484d84ace8d5d83f931e94. No experimental media in Git.
set -eu
cd "$(dirname "$0")/.."
mkdir -p out
url=https://b2share.fz-juelich.de/api/files/9436a2f8-9953-4725-830d-f6887d1f5e39
if ! shasum -a 256 -c evidence/CHIP.sha256 >/dev/null 2>&1; then
  curl -fsSL --retry 2 "$url/Exp1-0[1-7].png" -o 'out/Exp1-0#1.png' \
     "$url/Exp2-[1-9].png" -o 'out/Exp2-#1.png' \
     "$url/SI_Pe_Re_Porosity_Effective%20Diffusivity.xlsx" -o out/lab.xlsx
fi
shasum -a 256 -c evidence/CHIP.sha256
