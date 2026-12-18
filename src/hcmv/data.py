"""Fetch the public data the analysis needs and check that they arrived intact.

The list of files lives in config/data_manifest.tsv. Each row says where the file goes inside the
data folder, how big it should be, its SHA-256 sum and the address it comes from. The sums were
taken from the copy on which every step from 4 to 24 was last run (MBZUAI cluster, December 2026),
so a match means you are looking at exactly the same bytes we used.

Run it from the repository root:

    python -m hcmv.data download            # everything, about 34 GB
    python -m hcmv.data download --only geo/GSE113394
    python -m hcmv.data verify              # only re-check what is already on disk

Downloads resume where they stopped, so it is safe to start the command again after a dropped
connection. Files that are already there with the right size are not fetched twice.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import shutil
import sys
import tarfile
import time
import urllib.request
from dataclasses import dataclass
from pathlib import Path

from .paths import DATA, REPO

MANIFEST = REPO / "config" / "data_manifest.tsv"


@dataclass
class DataFile:
    path: str
    size: int
    sha256: str
    url: str

    @property
    def local(self) -> Path:
        return DATA / self.path

    def is_present(self) -> bool:
        return self.local.exists() and self.local.stat().st_size == self.size

    def checksum_ok(self) -> bool | None:
        """True or False after hashing the file, None when we never recorded a sum for it."""
        if self.sha256 == "-":
            return None
        h = hashlib.sha256()
        with open(self.local, "rb") as fh:
            for block in iter(lambda: fh.read(1 << 22), b""):
                h.update(block)
        return h.hexdigest() == self.sha256

    def download(self, retries: int = 5) -> None:
        self.local.parent.mkdir(parents=True, exist_ok=True)
        part = self.local.with_name(self.local.name + ".part")
        for attempt in range(1, retries + 1):
            done = part.stat().st_size if part.exists() else 0
            request = urllib.request.Request(self.url, headers={"User-Agent": "hcmv-data-fetch"})
            if done:
                request.add_header("Range", f"bytes={done}-")
            try:
                with urllib.request.urlopen(request, timeout=120) as resp:  # noqa: S310 (fixed public URLs)
                    # A server that ignores Range sends the whole file again, so start over.
                    mode = "ab" if done and resp.status == 206 else "wb"
                    with open(part, mode) as out:
                        shutil.copyfileobj(resp, out, length=1 << 22)
                part.replace(self.local)
                return
            except OSError as err:
                print(f"    attempt {attempt} failed: {err}", file=sys.stderr)
                time.sleep(10 * attempt)
        raise RuntimeError(f"could not download {self.url}")


def read_manifest(only: str | None = None) -> list[DataFile]:
    with open(MANIFEST, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    files = [DataFile(r["path"], int(r["bytes"]), r["sha256"], r["url"]) for r in rows]
    if only:
        files = [f for f in files if f.path.startswith(only)]
    return files


def unpack_extras() -> None:
    """The single-cell data come as one tarball; step 15 reads the unpacked matrix."""
    tar = DATA / "geo/GSE165291/GSM5029518_unperturbed_time_course_processed.tar.gz"
    target = tar.parent / "processed" / "matrix.mtx"
    if tar.exists() and not target.exists():
        print("unpacking the GSE165291 single-cell matrix")
        with tarfile.open(tar) as t:
            t.extractall(tar.parent, filter="data")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("action", choices=["download", "verify", "list"])
    parser.add_argument("--only", help="only files whose path starts with this, e.g. geo/GSE284783")
    parser.add_argument("--no-checksum", action="store_true", help="trust the size, skip hashing (much faster)")
    args = parser.parse_args(argv)

    files = read_manifest(args.only)
    if args.action == "list":
        for f in files:
            print(f"{f.size / 1e6:10.1f} MB  {f.path}")
        print(f"{sum(f.size for f in files) / 1e9:.1f} GB in {len(files)} files")
        return 0

    bad = []
    for i, f in enumerate(files, 1):
        tag = f"[{i}/{len(files)}] {f.path}"
        if not f.is_present():
            if args.action == "verify":
                print(f"{tag}: missing")
                bad.append(f.path)
                continue
            print(f"{tag}: downloading {f.size / 1e6:.0f} MB")
            f.download()
        if args.no_checksum:
            continue
        ok = f.checksum_ok()
        if ok is False:
            print(f"{tag}: checksum differs from ours")
            bad.append(f.path)
        elif ok is None:
            print(f"{tag}: present, we have no checksum to compare with")

    if args.action == "download":
        unpack_extras()
    if bad:
        print(f"\n{len(bad)} file(s) need attention:", *bad, sep="\n  ")
        return 1
    print(f"\nall {len(files)} files are in place under {DATA}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
