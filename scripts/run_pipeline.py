#!/usr/bin/env python3
"""Run the analysis stages listed in config/pipeline.tsv, in order.

The stages are the part of the project that recomputes from the raw public data without any tool
outside the pixi environments. Steps 0 to 14 and 16 are not here: they need HOMER, R, bowtie2 or a
cluster-sized machine, and their own READMEs say how to run them.

  python scripts/run_pipeline.py --list              what would run, and whether its data is there
  python scripts/run_pipeline.py --only 21,22        just these steps
  python scripts/run_pipeline.py --from step21_chip  this stage and everything after it
  python scripts/run_pipeline.py --dry-run           print commands, run nothing

A stage whose data is missing is skipped with a message naming what to download. Each stage writes
logs/pipeline/<stage>.log. The exit code is non-zero if any stage failed.
"""
from __future__ import annotations

import argparse
import csv
import os
import subprocess
import sys
import time

from hcmv.paths import DATA, PAPER_DATA, REPO

CONFIG = REPO / "config" / "pipeline.tsv"
LOGS = REPO / "logs" / "pipeline"


def stages():
    with open(CONFIG, newline="", encoding="utf8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def missing_data(stage) -> list[str]:
    return [p for p in (stage["data"] or "").split() if not (DATA / p).exists()]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--list", action="store_true", help="show the stages and stop")
    ap.add_argument("--only", default="", help="comma separated step numbers, e.g. 21,22")
    ap.add_argument("--from", dest="start", default="", help="start at this stage name")
    ap.add_argument("--dry-run", action="store_true", help="print the commands without running them")
    ap.add_argument("--keep-going", action="store_true", help="do not stop at the first failure")
    a = ap.parse_args()

    todo = stages()
    if a.only:
        keep = {s.strip() for s in a.only.split(",")}
        todo = [s for s in todo if s["step"] in keep]
    if a.start:
        names = [s["stage"] for s in todo]
        if a.start not in names:
            print(f"no stage named {a.start}", file=sys.stderr)
            return 2
        todo = todo[names.index(a.start):]
    if not todo:
        print("nothing selected")
        return 0

    if a.list:
        print(f"{'stage':22s} {'step':>4s} {'env':8s} data  (missing data marked)")
        for s in todo:
            miss = missing_data(s)
            mark = "MISSING: " + " ".join(miss) if miss else (s["data"] or "-")
            print(f"{s['stage']:22s} {s['step']:>4s} {s['env']:8s} {mark}")
        print(f"\n{len(todo)} stages; data folder is {DATA}")
        return 0

    LOGS.mkdir(parents=True, exist_ok=True)
    failed, skipped, ran = [], [], []
    for s in todo:
        cmd = s["command"].replace("{DATA}", str(DATA)).replace("{PAPER_DATA}", str(PAPER_DATA))
        miss = missing_data(s)
        if miss:
            print(f"SKIP  {s['stage']:22s} missing {' '.join(miss)} -> pixi run download -- --only {miss[0]}")
            skipped.append(s["stage"])
            continue
        env = s["env"]
        full = cmd if env == "default" else f"pixi run -e {env} {cmd}"
        print(f"\n=== {s['stage']}  (step {s['step']}, {env})\n    {cmd}", flush=True)
        if a.dry_run:
            continue
        t0 = time.time()
        log = LOGS / f"{s['stage']}.log"
        with open(log, "w", encoding="utf8") as fh:
            # stage commands assume the repository root as the working directory
            r = subprocess.run(full, shell=True, cwd=REPO, stdout=fh, stderr=subprocess.STDOUT,
                               env={**os.environ, "HCMV_DATA": str(DATA)})
        dt = time.time() - t0
        if r.returncode:
            print(f"    FAILED rc={r.returncode} in {dt:.0f} s, see {log.relative_to(REPO)}")
            failed.append(s["stage"])
            if not a.keep_going:
                break
        else:
            print(f"    ok, {dt:.0f} s")
            ran.append(s["stage"])

    print(f"\nran {len(ran)}, skipped {len(skipped)}, failed {len(failed)}")
    if skipped:
        print("skipped (data not downloaded): " + ", ".join(skipped))
    if failed:
        print("failed: " + ", ".join(failed))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
