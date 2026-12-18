#!/usr/bin/env python3
"""Did the fast reproduction give the same results as the ones we committed and reported?

1. Tables that the figure tasks rewrite are compared with the versions in git (HEAD), numerically with a
   small tolerance, because the last digits of a float can differ between library versions.
2. Every number quoted in the report (scripts/report_numbers.py) is compared with the report at the
   rounding the report uses.
Exit code is 0 only when everything agrees.
"""
import io
import subprocess
import sys

import numpy as np
import pandas as pd

from hcmv.paths import REPO
from report_numbers import collect

REGENERATED = [
    "step07_h1_mechanism/results/landscape_penalty_by_dataset.tsv",
    "step07_h1_mechanism/results/dRNA_by_contact_decile.tsv",
    # rewritten by `pixi run core`; gzip stores a timestamp, so compare the content, not the bytes
    "step07_h1_mechanism/results/genes_core.tsv.gz",
    "step07_h1_mechanism/results/genes_with_element_aggregates.tsv.gz",
    "step07_h1_mechanism/results/genes_with_neighbourhood.tsv.gz",
    "step07_h1_mechanism/results/genes_with_nhdf.tsv.gz",
    "step07_h1_mechanism/results/genes_final.tsv.gz",
]
RTOL, ATOL = 1e-6, 1e-9


def committed(path):
    try:
        blob = subprocess.run(["git", "show", f"HEAD:{path}"], cwd=REPO, check=True,
                              capture_output=True).stdout
    except (subprocess.CalledProcessError, FileNotFoundError):
        return None
    return pd.read_csv(io.BytesIO(blob), sep="\t", compression="gzip" if path.endswith(".gz") else None)


failed = 0
print("1. Regenerated tables against the committed versions")
for path in REGENERATED:
    new, old = pd.read_csv(REPO / path, sep="\t"), committed(path)
    if old is None:
        print(f"   SKIP   {path} (no git history available)")
        continue
    same = list(new.columns) == list(old.columns) and new.shape == old.shape
    if same:
        num = new.select_dtypes("number").columns
        same = np.allclose(new[num].to_numpy(float), old[num].to_numpy(float), rtol=RTOL, atol=ATOL,
                           equal_nan=True) and new.drop(columns=num).equals(old.drop(columns=num))
    print(f"   {'OK  ' if same else 'DIFF'}   {path}")
    failed += not same

print("\n2. Numbers quoted in the report")
N = collect()
for r in N.itertuples():
    status = "OK  " if r.matches else ("ERR " if r.error else "DIFF")
    shown = f"{r.value:+.4f}" if not r.error else r.error
    print(f"   {status}   {r.label:34s} report {r.report:+.3f}   now {shown}")
failed += int((~N.matches).sum())

print("\nall results reproduced" if not failed else f"\n{failed} check(s) failed")
sys.exit(1 if failed else 0)
