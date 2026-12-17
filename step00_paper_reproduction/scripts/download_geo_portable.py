"""Restore the exact 66 processed GEO files from the recorded SHA-256 manifests.

Standard library only. Destination is step00_paper_reproduction/data/geo, independent of cwd.
No GEO discovery, raw reads, SRA, or external command-line clients are used.
"""
from pathlib import Path
import argparse
import concurrent.futures
import hashlib
import json
import sys
import time
import urllib.request

ROOT = Path(__file__).resolve().parents[1]


def manifest(root=ROOT):
    main = json.loads((root / 'metadata/download_manifest_verified.json').read_text())
    extra = json.loads((root / 'metadata/extra_manifest.json').read_text())
    selected = main + [x for x in extra if x['name'].startswith('GSM')]
    items = []
    for x in selected:
        name = x['name']
        assert Path(name).name == name and '/' not in name and '\\' not in name
        assert x['url'].startswith('https://ftp.ncbi.nlm.nih.gov/geo/')
        assert not name.endswith(('.tar', '.bam', '.sra', '.fastq', '.fastq.gz'))
        assert 'allValidPairs' not in name
        items.append(dict(name=name, url=x['url'], bytes=x.get('actual_bytes', x['bytes']), sha256=x['sha256']))
    assert len(items) == len({x['name'] for x in items}) == 66
    assert sum(x['bytes'] for x in items) == 7467390777
    return items


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(4 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def matches(path, item):
    return path.is_file() and path.stat().st_size == item['bytes'] and digest(path) == item['sha256']


def obtain(item, verify_only=False):
    dest = ROOT / 'data/geo' / item['name']
    if matches(dest, item):
        print('VERIFIED', item['name'], flush=True)
        return
    if verify_only:
        raise RuntimeError('Missing or checksum mismatch: ' + str(dest))
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_name(dest.name + '.part')
    for attempt in range(1, 4):
        try:
            request = urllib.request.Request(item['url'], headers={'User-Agent': 'CBIO-reproduction/1.0'})
            with urllib.request.urlopen(request, timeout=180) as response, part.open('wb') as out:
                for block in iter(lambda: response.read(1024 * 1024), b''):
                    out.write(block)
            if not matches(part, item):
                raise RuntimeError('Downloaded file does not match recorded size/SHA-256')
            part.replace(dest)
            print('DOWNLOADED AND VERIFIED', item['name'], item['bytes'], flush=True)
            return
        except Exception as exc:
            print(f'ATTEMPT {attempt}/3 {item["name"]}: {exc}', file=sys.stderr, flush=True)
            if attempt == 3:
                raise
            time.sleep(2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify-only', action='store_true', help='Read existing files; do not download.')
    parser.add_argument('--list', action='store_true', help='Print destination, URL, size and expected SHA-256 only.')
    parser.add_argument('--workers', type=int, default=2, choices=range(1, 5))
    args = parser.parse_args()
    items = manifest()
    if args.list:
        for x in items:
            print(f'data/geo/{x["name"]}\t{x["bytes"]}\t{x["sha256"]}\t{x["url"]}')
        print('TOTAL: 66 files, 7467390777 bytes', file=sys.stderr)
        return
    print('DESTINATION', ROOT / 'data/geo', flush=True)
    print('EXPECTED: 66 files, 7467390777 bytes; SHA-256 must match original download.', flush=True)
    errors = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(obtain, x, args.verify_only): x for x in items}
        for future in concurrent.futures.as_completed(futures):
            try:
                future.result()
            except Exception as exc:
                errors.append((futures[future]['name'], str(exc)))
    if errors:
        print(json.dumps({'errors': errors}, indent=2), file=sys.stderr)
        raise SystemExit(1)
    print('COMPLETE: all 66 processed GEO files match the recorded sizes and SHA-256.', flush=True)


if __name__ == '__main__':
    main()
