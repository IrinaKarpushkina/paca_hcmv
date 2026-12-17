"""Package published non-GEO inputs only; execute through the companion sbatch."""
from pathlib import Path
import hashlib
import json
import zipfile

root = Path.cwd()
out = root / 'transfer'
out.mkdir(exist_ok=True)
sources = sorted((root / 'data').glob('elife-101578-supp*.xlsx'))
assert len(sources) == 12, len(sources)
sources.append(root / 'data/gencode.v19.annotation.gtf.gz')


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(4 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


entries = [dict(path=p.relative_to(root).as_posix(), bytes=p.stat().st_size, sha256=digest(p)) for p in sources]
assert sum(x['bytes'] for x in entries) == 171610808
manifest = {'description': 'Published eLife supplementary tables and GENCODE v19. Extract into existing results folder.',
            'files': entries, 'source_bytes': sum(x['bytes'] for x in entries),
            'excluded': ['GEO files', 'recomputable signal matrices', 'installed environments', 'caches', 'temporary files'],
            'known_missing_published_supplements': [5, 7]}
archive = out / 'non_geo_inputs.zip'
part = out / 'non_geo_inputs.zip.part'
with zipfile.ZipFile(part, 'w', compression=zipfile.ZIP_STORED, allowZip64=True) as z:
    for p in sources:
        z.write(p, p.relative_to(root).as_posix())
        print('PACKED', p.relative_to(root), p.stat().st_size, flush=True)
    z.writestr('metadata/non_geo_inputs_manifest.json', json.dumps(manifest, indent=2) + '\n')
with zipfile.ZipFile(part) as z:
    assert z.testzip() is None
    assert len(z.infolist()) == 14
part.replace(archive)
summary = dict(archive=archive.name, bytes=archive.stat().st_size, sha256=digest(archive),
               source_files=len(entries), source_bytes=manifest['source_bytes'], zip_entries=14, compression='ZIP_STORED')
(out / 'non_geo_inputs.zip.sha256').write_text(summary['sha256'] + '  ' + archive.name + '\n')
(root / 'metadata/non_geo_inputs_manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
(root / 'metadata/non_geo_archive.json').write_text(json.dumps(summary, indent=2) + '\n')
print(json.dumps(summary, indent=2), flush=True)
