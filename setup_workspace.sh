#!/usr/bin/env bash
# Recreate the working layout of the project next to this clone:
#
#   <workspace>/
#   ├── paca_studying_hcmv/   <- this git clone (branch vadim/step1-distal-landscape)
#   └── results/              <- working folder: reproduction + step1_landscape/ + step2_model/ + data/
#
# Usage (Linux / WSL, from anywhere):  bash paca_studying_hcmv/setup_workspace.sh [--no-download]
# Existing files in <workspace>/results are never overwritten (cp -n), so the script is safe to re-run.
set -euo pipefail
REPO="$(cd "$(dirname "$0")" && pwd)"
WS="$(dirname "$REPO")"
OUT="$WS/results"
PY="${PYTHON:-python3}"

mkdir -p "$OUT"
cp -rn "$REPO/results/." "$OUT/"

for pair in "vadim_step1_distal_landscape:step1_landscape:README_step1.md" \
            "vadim_step2_buffering_model:step2_model:README_step2.md"; do
  src="${pair%%:*}"; rest="${pair#*:}"; dst="${rest%%:*}"; readme="${rest#*:}"
  mkdir -p "$OUT/$dst"
  cp -n "$REPO/$src/results/"* "$OUT/$dst/"
  cp -n "$REPO/$src/scripts/"* "$OUT/scripts/"
  # in the repo images sit in results/, in the working folder next to the README
  [ -e "$OUT/$dst/$readme" ] || sed 's#](results/#](#g' "$REPO/$src/README.md" > "$OUT/$dst/$readme"
done
echo "layout ready: $OUT"

if [ "${1:-}" != "--no-download" ]; then
  cd "$OUT"
  "$PY" scripts/download_non_geo.py        # 12 eLife tables + GENCODE v19  (~172 MB)
  "$PY" scripts/download_geo_portable.py   # 66 processed GEO files         (~7.5 GB)
fi
