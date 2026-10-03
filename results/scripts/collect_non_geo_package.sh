#!/usr/bin/env bash
set -euo pipefail
LOCAL=/mnt/c/Users/User/Desktop/molecularka/results
REMOTE=/l/users/vadim.gvozdev/molecularka_reproduction_20260922
scp dana:"$REMOTE/transfer/non_geo_inputs.zip" dana:"$REMOTE/transfer/non_geo_inputs.zip.sha256" "$LOCAL/"
scp dana:"$REMOTE/metadata/non_geo_archive.json" dana:"$REMOTE/metadata/non_geo_inputs_manifest.json" "$LOCAL/metadata/"
scp dana:"$REMOTE/logs/package-273742.log" "$LOCAL/logs/"
ls -lh "$LOCAL/non_geo_inputs.zip"
