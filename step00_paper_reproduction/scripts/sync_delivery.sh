#!/usr/bin/env bash
# Administrative file transfer only. Run locally under WSL.
set -euo pipefail
LOCAL=/mnt/c/Users/User/Desktop/molecularka/results
REMOTE=/l/users/vadim.gvozdev/molecularka_reproduction_20260922
scp "$LOCAL"/README.md "$LOCAL"/reproduction_notes.md "$LOCAL"/cluster_rules_review.md "$LOCAL"/index.html "$LOCAL"/lab_journal.ipynb dana:"$REMOTE/"
scp "$LOCAL"/scripts/{rerun_figures.sh,prepare_delivery.py,build_lab_journal.py,validate_delivery.py,sync_delivery.sh} dana:"$REMOTE/scripts/"
scp "$LOCAL"/metadata/journal_steps.json dana:"$REMOTE/metadata/"
ssh -o BatchMode=yes dana "cd $REMOTE && ls -lh README.md lab_journal.ipynb && squeue -u vadim.gvozdev && lfs quota -u vadim.gvozdev /l"
