#!/usr/bin/env python3
"""Table 1 of the report and the other numbers quoted in its text, read from the step results.

Writes outputs/tables/table1.tsv (the table as printed) and outputs/tables/report_numbers.tsv (every number
with its source file, the script that wrote it and whether it matches the value printed in the report).
"""
import sys

import pandas as pd

from hcmv.paths import REPO
from report_numbers import TABLE1, collect

out = REPO / "outputs" / "tables"
out.mkdir(parents=True, exist_ok=True)

N = collect()
N.to_csv(out / "report_numbers.tsv", sep="\t", index=False)
vals = dict(zip(N.key, N.value))
T = pd.DataFrame([dict(check=c, changed=w, value=f.format(**vals)) for c, w, f in TABLE1])
T.to_csv(out / "table1.tsv", sep="\t", index=False)

pd.set_option("display.width", 160)
print("Table 1. The landscape penalty under the main robustness checks\n")
print(T.to_string(index=False))
print(f"\nwritten {out.relative_to(REPO)}/table1.tsv and report_numbers.tsv")
sys.exit(1 if (N.error != "").any() else 0)
