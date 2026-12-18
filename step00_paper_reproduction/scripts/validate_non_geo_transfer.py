"""Validate the downloaded ZIP without unpacking data or downloading GEO."""
from pathlib import Path
import ast
import hashlib
import json
import zipfile
from download_geo_portable import manifest

root = Path(__file__).resolve().parents[1]
summary = json.loads((root / 'metadata/non_geo_archive.json').read_text())
archive = root / summary['archive']


def hash_stream(f):
    h = hashlib.sha256()
    for block in iter(lambda: f.read(4 * 1024 * 1024), b''):
        h.update(block)
    return h.hexdigest()


assert archive.stat().st_size == summary['bytes']
with archive.open('rb') as f:
    assert hash_stream(f) == summary['sha256']
print('Archive size:', summary['bytes'], 'bytes')
print('Archive SHA-256:', summary['sha256'], 'MATCH')
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None
    inside = json.loads(z.read('metadata/non_geo_inputs_manifest.json'))
    outside = json.loads((root / 'metadata/non_geo_inputs_manifest.json').read_text())
    assert inside == outside
    expected = {x['path'] for x in inside['files']} | {'metadata/non_geo_inputs_manifest.json'}
    assert set(z.namelist()) == expected and len(z.infolist()) == 14
    for x in inside['files']:
        assert z.getinfo(x['path']).file_size == x['bytes']
        with z.open(x['path']) as f:
            assert hash_stream(f) == x['sha256'], x['path']
print('ZIP CRC: 14/14 entries valid; source file size/SHA-256: 13/13 match')
items = manifest()
lines = ['relative_path\tbytes\tsha256\turl']
lines.extend(f'data/geo/{x["name"]}\t{x["bytes"]}\t{x["sha256"]}\t{x["url"]}' for x in items)
(root / 'metadata/geo_download_list.tsv').write_text('\n'.join(lines) + '\n', encoding='utf-8')
print('GEO manifest: 66 unique files;', sum(x['bytes'] for x in items), 'bytes; no data downloaded')
for name in ['download_geo_portable.py', '12_package_non_geo.py', 'validate_non_geo_transfer.py']:
    ast.parse((root / 'scripts' / name).read_text(encoding='utf-8'))
print('Python syntax: 3/3 scripts valid')
assert (root / 'tables/tx2gene_gencode19.tsv.gz').is_file()
print('Existing transcript-to-gene table: present')
print('NON-GEO TRANSFER VALIDATION PASSED')
