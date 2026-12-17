#!/usr/bin/env bash
set -euo pipefail
LOCAL=/mnt/c/Users/User/Desktop/molecularka/results
REMOTE=/l/users/vadim.gvozdev/molecularka_reproduction_20260922
scp "$LOCAL"/scripts/{03_bootstrap.sbatch,lustre_env.sh,04_inventory.py} dana:"$REMOTE/scripts/"
ssh -o BatchMode=yes dana "cd $REMOTE && sbatch scripts/03_bootstrap.sbatch"
