"""Restore the non-GEO inputs (12 eLife supplementary tables + GENCODE v19 GTF)
into step00_paper_reproduction/data/, checking size and SHA-256 against metadata/non_geo_inputs_manifest.json.

Alternative to unpacking non_geo_inputs.zip. Standard library only; root = parent of scripts/.
Usage:  python scripts/download_non_geo.py [--verify-only] [--only supp11,supp8]
"""
from pathlib import Path
import argparse, hashlib, json, sys, urllib.request

ROOT = Path(__file__).resolve().parents[1]
ELIFE = 'https://cdn.elifesciences.org/articles/101578/elife-101578-{stem}-v{v}.xlsx'
GENCODE = 'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_19/gencode.v19.annotation.gtf.gz'


def sha(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def ok(p, x):
    return p.exists() and p.stat().st_size == x['bytes'] and sha(p) == x['sha256']


def urls(rel):
    name = Path(rel).name
    if name.startswith('gencode'):
        return [GENCODE]
    stem = name.replace('elife-101578-', '').replace('.xlsx', '')
    return [ELIFE.format(stem=stem, v=v) for v in (1, 2, 3)]


def fetch(url, part):
    req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0 (molecularka restore)'})
    with urllib.request.urlopen(req, timeout=300) as r, open(part, 'wb') as f:
        while True:
            b = r.read(1 << 20)
            if not b:
                break
            f.write(b)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--verify-only', action='store_true')
    ap.add_argument('--only', default='', help='comma-separated substrings of file names')
    a = ap.parse_args()
    files = json.loads((ROOT / 'metadata/non_geo_inputs_manifest.json').read_text())['files']
    if a.only:
        keys = a.only.split(',')
        files = [x for x in files if any(k in x['path'] for k in keys)]
    bad = []
    for x in files:
        p = ROOT / x['path']
        if ok(p, x):
            print('OK      ', x['path']); continue
        if a.verify_only:
            print('MISSING ', x['path']); bad.append(x['path']); continue
        p.parent.mkdir(parents=True, exist_ok=True)
        part = p.with_name(p.name + '.part')
        for u in urls(x['path']):
            try:
                fetch(u, part)
            except Exception as e:
                print('  fail  ', u, str(e)[:120]); continue
            if part.stat().st_size == x['bytes'] and sha(part) == x['sha256']:
                part.replace(p); print('FETCHED ', x['path'], '<-', u); break
            print('  sha256 mismatch', u)
        else:
            if part.exists():
                part.unlink()
            print('FAILED  ', x['path']); bad.append(x['path'])
    if bad:
        sys.exit(f'{len(bad)} file(s) not restored: {bad}')
    print(f'COMPLETE: {len(files)} non-GEO files match the recorded sizes and SHA-256.')


if __name__ == '__main__':
    main()
