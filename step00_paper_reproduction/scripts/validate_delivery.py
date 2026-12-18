"""Read-only validation of the local delivery; never reruns scientific analyses."""
from pathlib import Path
import ast, hashlib, json
from PIL import Image

root=Path(__file__).resolve().parents[1]
checked=0
for line in (root/'metadata/outputs_sha256.txt').read_text().splitlines():
    digest,name=line.split(None,1)
    path=root/name.strip()
    assert path.is_file(), f'Missing copied file: {name}'
    assert hashlib.sha256(path.read_bytes()).hexdigest()==digest, f'Transfer mismatch: {name}'
    checked+=1
print(f'Cluster-to-local SHA-256 matches: {checked}/{checked}')
figures=list((root/'figures').glob('*.jpg'))
assert len(figures)==12
for path in figures:
    with Image.open(path) as im:
        assert im.format=='JPEG'
        im.verify()
print('JPEG integrity: 12/12')
scripts=list((root/'scripts').glob('*.py'))
for path in scripts:ast.parse(path.read_text(encoding='utf-8'),filename=str(path))
print(f'Python syntax: {len(scripts)}/{len(scripts)} scripts valid')
nb=json.loads((root/'lab_journal.ipynb').read_text(encoding='utf-8'))
assert nb['nbformat']==4 and len(nb['cells'])%3==0
for i in range(0,len(nb['cells']),3):
    texts=[''.join(c['source']) for c in nb['cells'][i:i+3]]
    assert 'Command:' in texts[0] and 'Terminal log' in texts[1] and 'Conclusions' in texts[2]
print(f'Notebook: {len(nb["cells"])} cells; command/log/conclusion triples valid')
registry=json.loads((root/'metadata/journal_steps.json').read_text(encoding='utf-8'))
covered={p for s in registry for p in s.get('logs',[])}
cluster_logs={p.relative_to(root).as_posix() for p in (root/'logs').glob('*.log') if not p.name.startswith(('32_','33_'))}
assert not cluster_logs-covered, f'Unreferenced historical logs: {cluster_logs-covered}'
print(f'Historical terminal logs referenced: {len(cluster_logs)}/{len(cluster_logs)}')
audit=json.loads((root/'metadata/final_audit.json').read_text())
assert audit['counts_passed']==audit['counts_tested']==20
print('Published reference counts: 20/20; no independent statistical refit claimed')
print('LOCAL DELIVERY VALIDATION PASSED')
