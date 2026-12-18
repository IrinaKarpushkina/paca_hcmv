#!/usr/bin/env python3
"""Delete what the analysis produced, so that it can be built again from nothing.

  python scripts/clean.py --derived    tables, figures and logs written by the steps, and outputs/
  python scripts/clean.py --data       the downloaded raw data (tens of GB) and the restored caches
  python scripts/clean.py --all        both

Everything deleted by --derived is tracked in git, so `git checkout -- .` brings it back, and
everything deleted by --data is public and comes back with `pixi run download`. The script refuses
to touch anything that is not a result, a figure or the data folder, prints what it removes and asks
before deleting unless --yes is given.
"""
from __future__ import annotations

import argparse
import shutil
import subprocess
import sys

from hcmv.paths import DATA, PAPER_DATA, REPO

# folders whose whole content is written by the pipeline
DERIVED_GLOBS = ["step*/results", "step*/logs", "outputs", "logs/pipeline"]
KEEP = {"step13_flexible_models/inputs", "step15_single_cell/inputs"}  # committed inputs, never derived


def derived_paths():
    out = []
    for pattern in DERIVED_GLOBS:
        for p in sorted(REPO.glob(pattern)):
            if p.is_dir() and str(p.relative_to(REPO)) not in KEEP:
                out.append(p)
    return out


def human(n: float) -> str:
    for unit in ("B", "KB", "MB", "GB"):
        if n < 1024 or unit == "GB":
            return f"{n:.1f} {unit}"
        n /= 1024
    return ""


def size_of(p) -> int:
    return sum(f.stat().st_size for f in p.rglob("*") if f.is_file()) if p.is_dir() else 0


def confirm(what: str, paths, yes: bool) -> bool:
    if not paths:
        print(f"nothing to delete for {what}")
        return False
    total = sum(size_of(p) for p in paths)
    print(f"\n{what}: {len(paths)} folders, {human(total)}")
    for p in paths[:12]:
        print(f"   {p.relative_to(REPO) if REPO in p.parents or p == REPO else p}")
    if len(paths) > 12:
        print(f"   ... and {len(paths) - 12} more")
    if yes:
        return True
    return input("delete these? [y/N] ").strip().lower() == "y"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--derived", action="store_true")
    ap.add_argument("--data", action="store_true")
    ap.add_argument("--all", action="store_true")
    ap.add_argument("--yes", "-y", action="store_true", help="do not ask")
    a = ap.parse_args()
    if a.all:
        a.derived = a.data = True
    if not (a.derived or a.data):
        ap.print_help()
        return 2

    if a.derived:
        paths = derived_paths()
        if confirm("results, figures and logs written by the steps", paths, a.yes):
            for p in paths:
                shutil.rmtree(p)
            print(f"removed {len(paths)} folders; `git checkout -- .` restores the committed ones")

    if a.data:
        paths = [p for p in (DATA, PAPER_DATA) if p.exists()]
        if confirm("downloaded raw data", paths, a.yes):
            for p in paths:
                shutil.rmtree(p)
            print("removed the data folders; `pixi run download` and `pixi run download-paper` fetch them again")

    tracked = subprocess.run(["git", "status", "--short"], cwd=REPO, capture_output=True, text=True).stdout
    deleted = sum(1 for line in tracked.splitlines() if line.startswith(" D") or line.startswith("D "))
    if deleted:
        print(f"\ngit now reports {deleted} deleted tracked files; that is expected after --derived")
    return 0


if __name__ == "__main__":
    sys.exit(main())
