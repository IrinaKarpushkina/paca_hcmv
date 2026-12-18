#!/usr/bin/env python3
"""Copy the small derived caches from data_snapshot/ into the data folder, checking SHA-256 first.

Files that are already in place with the right checksum are left alone.
"""
import hashlib
import shutil
import sys

from hcmv.paths import DATA, REPO

SNAP = REPO / "data_snapshot"


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


bad = 0
for line in (SNAP / "SHA256SUMS").read_text().splitlines():
    digest, rel = line.split(maxsplit=1)
    src, dst = SNAP / rel, DATA / rel
    if sha256(src) != digest:
        print(f"CORRUPT in snapshot: {src}")
        bad += 1
        continue
    if dst.exists() and sha256(dst) == digest:
        print(f"ok       {dst}")
        continue
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dst)
    print(f"restored {dst}")
sys.exit(1 if bad else 0)
