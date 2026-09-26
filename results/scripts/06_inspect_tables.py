from pathlib import Path
import openpyxl,json,itertools,xml.etree.ElementTree as ET
out={}
for p in sorted(Path('data').glob('*.xlsx')):
    w=openpyxl.load_workbook(p,read_only=True,data_only=True)
    out[p.name]={}
    for sh in w:
        rows=list(itertools.islice(sh.values,60 if sh.title=='README' else 7))
        out[p.name][sh.title]={'rows':sh.max_row,'cols':sh.max_column,'head':rows}
    w.close()
Path('metadata/supplement_schema.json').write_text(json.dumps(out,indent=2,default=str))
for p in sorted(Path('data/geo').glob('*')):
    if p.name.endswith(('.gz','.sf')) and 'narrowPeak' not in p.name:
        import gzip
        op=gzip.open if p.name.endswith('.gz') else open
        with op(p,'rt') as f:print(p.name,''.join(itertools.islice(f,3))[:2200])
print('SCHEMA SAVED')
import requests
Path('metadata/reference_figures').mkdir(exist_ok=True)
for i in range(1,7):
    url=f'https://cdn.elifesciences.org/articles/101578/elife-101578-fig{i}-v1.tif'
    r=requests.get(url,timeout=180);r.raise_for_status()
    p=Path(f'metadata/reference_figures/original_figure{i}.tif');p.write_bytes(r.content)
    from PIL import Image
    im=Image.open(p).convert('RGB');im.thumbnail((2000,2400));im.save(p.with_suffix('.jpg'),quality=94)
    print('REFERENCE',i,len(r.content))
