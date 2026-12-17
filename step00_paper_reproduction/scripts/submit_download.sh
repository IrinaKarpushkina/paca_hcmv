#!/usr/bin/env bash
set -euo pipefail
LOCAL=/mnt/c/Users/User/Desktop/molecularka/results
REMOTE=/l/users/vadim.gvozdev/molecularka_reproduction_20260922
scp "$LOCAL"/scripts/{05_download.sbatch,05_download_processed.py,06_inspect_tables.py} dana:"$REMOTE/scripts/"
ssh -o BatchMode=yes dana "cd $REMOTE && sbatch --dependency=afterok:273596 scripts/05_download.sbatch"
scp dana:"$REMOTE/metadata/article.xml" "$LOCAL/metadata/"
scp dana:"$REMOTE/metadata/samples.json" "$LOCAL/metadata/"
