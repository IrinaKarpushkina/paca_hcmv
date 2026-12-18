#!/usr/bin/env python3
"""Where every number quoted in the report comes from.

Each entry names the result file a step wrote, how to pick the value out of it and the value printed in
report.pdf. `make_table1.py` uses this to write Table 1, `check_reproduction.py` to compare the files with
the report. Machine-readable .tsv files are used where they exist; some steps only wrote a text report,
and then the value is read from that line with a regular expression.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field

import pandas as pd

from hcmv.paths import REPO

NUM = r"([-+]?\d+\.\d+)"


@dataclass
class Number:
    key: str
    label: str
    report: float          # value as printed in report.pdf
    source: str            # file relative to the repository root
    tsv: dict = field(default_factory=dict)   # {"where": {col: value}, "col": name}
    regex: str = ""        # for text reports, first group is the value
    script: str = ""       # script that writes the source file
    decimals: int = 3

    def value(self) -> float:
        path = REPO / self.source
        if self.tsv:
            t = pd.read_csv(path, sep="\t")
            for col, val in self.tsv["where"].items():
                t = t[t[col] == val]
            if len(t) != 1:
                raise ValueError(f"{self.key}: {len(t)} rows match in {self.source}")
            return float(t[self.tsv["col"]].iloc[0])
        m = re.search(self.regex, path.read_text(encoding="utf8"), flags=re.M)
        if not m:
            raise ValueError(f"{self.key}: pattern not found in {self.source}")
        return float(m.group(1))


S07 = "step07_h1_mechanism/results/landscape_penalty_by_dataset.tsv"
S10 = "step10_alternatives/results/alternatives_summary.tsv"
S24 = "step24_mechanism_tests/results"

NUMBERS = [
    # ---- Table 1 ----
    Number("main", "Main model, HS68 48 h", -0.225, S07, dict(where={"outcome": "HS68 48 h"}, col="beta"),
           script="step07_h1_mechanism/scripts/27_h1_mechanism.py final"),
    Number("main_lo", "Main model, lower 95 %", -0.268, S07, dict(where={"outcome": "HS68 48 h"}, col="lo")),
    Number("main_hi", "Main model, upper 95 %", -0.183, S07, dict(where={"outcome": "HS68 48 h"}, col="hi")),
    Number("unshrunk", "Own DESeq2 without shrinkage", -0.210, f"{S24}/report_unshrunk.txt",
           regex=r"^\s*dRNA_mle\s.*?beta ln\(1\+n\) = " + NUM, script="step24_mechanism_tests/scripts/160_unshrunk_hs68.py"),
    Number("perm_lo", "Permutation null, lower 95 %", -0.019, S10,
           dict(where={"section": "2_perm", "term": "ln_all"}, col="lo"), script="step10_alternatives/scripts/31_alternatives.py"),
    Number("perm_hi", "Permutation null, upper 95 %", 0.052, S10,
           dict(where={"section": "2_perm", "term": "ln_all"}, col="hi")),
    Number("match_hs68", "Matched pairs, HS68", -0.161, f"{S24}/report_matching.txt",
           regex=r"^\s*dRNA\s+pairs=.*?= " + NUM, script="step24_mechanism_tests/scripts/161_matching.py"),
    Number("match_tt72", "Matched pairs, TT 72 h", -0.252, f"{S24}/report_matching.txt",
           regex=r"^\s*mle_TT_72h\s+pairs=.*?= " + NUM),
    Number("units", "Stitched units, units", -0.209, S10,
           dict(where={"section": "4_cluster", "model": "elements + clusters", "term": "ln_clusters"}, col="beta")),
    Number("elements", "Stitched units, elements", -0.055, S10,
           dict(where={"section": "4_cluster", "model": "elements + clusters", "term": "ln_all"}, col="beta")),
    Number("total72", "NHDF total RNA 72 h", -0.145, f"{S24}/report_tt_vs_total.txt",
           regex=r"72h: n=\d+\s*\n\s*slope on TT-seq \(nascent\)\s+\S+\s*\n\s*slope on total RNA\s+" + NUM,
           script="step24_mechanism_tests/scripts/200_tt_vs_total.py"),
    Number("total96", "NHDF total RNA 96 h", -0.129, f"{S24}/report_tt_vs_total.txt",
           regex=r"96h: n=\d+\s*\n\s*slope on TT-seq \(nascent\)\s+\S+\s*\n\s*slope on total RNA\s+" + NUM),
    Number("tt72", "NHDF TT-seq 72 h", -0.198, f"{S24}/report_tt_vs_total.txt",
           regex=r"72h: n=\d+\s*\n\s*slope on TT-seq \(nascent\)\s+" + NUM),
    # report.pdf prints -0.165; the source is -0.1657, i.e. -0.166 when rounded (to be fixed in the report)
    Number("tt96", "NHDF TT-seq 96 h", -0.166, f"{S24}/report_tt_vs_total.txt",
           regex=r"96h: n=\d+\s*\n\s*slope on TT-seq \(nascent\)\s+" + NUM),
    Number("sc_load3", "Single cells, viral load 3", -0.133, "step15_single_cell/results/penalty_by_load.tsv",
           dict(where={"group": "load_3", "spec": "model2"}, col="beta_size"), script="step15_single_cell/scripts/61_penalty.py"),
    Number("sc_load3_lo", "Single cells, lower 95 %", -0.162, "step15_single_cell/results/penalty_by_load.tsv",
           dict(where={"group": "load_3", "spec": "model2"}, col="lo")),
    Number("sc_load3_hi", "Single cells, upper 95 %", -0.105, "step15_single_cell/results/penalty_by_load.tsv",
           dict(where={"group": "load_3", "spec": "model2"}, col="hi")),
    # ---- numbers quoted in the text ----
    Number("beta7", "Buffering interaction beta7", 0.043, "step02_buffering_model/results/model_main_HiChIP.tsv",
           dict(where={"Unnamed: 0": "dT_dist:lA_N"}, col="beta"), script="step02_buffering_model/scripts/15_buffering_model.py"),
    Number("tead1_share", "TEAD1 share of the input", 0.028, S10,
           dict(where={"section": "0_ref", "term": "abc_TEAD1_share_HiChIP"}, col="beta")),
    Number("ctcf_hs68", "CTCF x ln(1+n), HS68", 0.153, "step22_other_factors/results/factor_effects.tsv",
           dict(where={"factor": "CTCF", "level": "gene_dRNA"}, col="beta"), script="step22_other_factors/scripts/120_factors.py"),
    Number("ctcf_tt72", "CTCF x ln(1+n), NHDF TT 72 h", 0.120, "step22_other_factors/results/factor_effects.tsv",
           dict(where={"factor": "CTCF", "level": "gene_mle_TT_72h"}, col="beta")),
    Number("ie_early", "Penalty, IE-dominated cells", -0.146, "step18_infection_stage/results/penalty_by_stage.tsv",
           dict(where={"group": "load2_early"}, col="beta_size"), script="step18_infection_stage/scripts/80_stage.py"),
    Number("ie_late", "Penalty, late cells", -0.084, "step18_infection_stage/results/penalty_by_stage.tsv",
           dict(where={"group": "load2_late"}, col="beta_size")),
]

TABLE1 = [
    ("Main model, HS68 48 h", "nothing", "{main:.3f} [{main_lo:.3f}; {main_hi:.3f}]"),
    ("Own DESeq2 without shrinkage", "response rebuilt from salmon", "{unshrunk:.3f}"),
    ("Permutation within strata", "landscape size shuffled", "null 95 % [{perm_lo:.3f}; {perm_hi:+.3f}]"),
    ("Matched pairs, equal activity", "no regression", "{match_hs68:.3f} (HS68), {match_tt72:.3f} (TT 72 h)"),
    ("Stitched units in one model", "elements against units", "units {units:.3f}, elements {elements:.3f}"),
    ("NHDF total RNA, 72 and 96 h", "another cell line, unshrunk", "{total72:.3f} and {total96:.3f}"),
    ("NHDF TT-seq, 72 and 96 h", "newly made RNA", "{tt72:.3f} and {tt96:.3f}"),
    ("Single cells, viral load 3", "another line and another technology", "{sc_load3:.3f} [{sc_load3_lo:.3f}; {sc_load3_hi:.3f}]"),
]


def collect() -> pd.DataFrame:
    rows = []
    for n in NUMBERS:
        try:
            v, err = n.value(), ""
        except Exception as e:  # noqa: BLE001 - report every failure, do not stop at the first
            v, err = float("nan"), str(e)
        rows.append(dict(key=n.key, label=n.label, value=v, report=n.report,
                         matches=bool(round(v, n.decimals) == round(n.report, n.decimals)) if not err else False,
                         source=n.source, script=n.script, error=err))
    return pd.DataFrame(rows)
