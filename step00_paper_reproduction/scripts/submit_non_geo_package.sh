#!/usr/bin/env bash
set -euo pipefail
LOCAL=/mnt/c/Users/User/Desktop/molecularka/results
REMOTE=/l/users/vadim.gvozdev/molecularka_reproduction_20260922
scp "$LOCAL"/scripts/{12_package_non_geo.py,12_package_non_geo.sbatch} dana:"$REMOTE/scripts/"
ssh -o BatchMode=yes dana "cd $REMOTE && sbatch scripts/12_package_non_geo.sbatch"
