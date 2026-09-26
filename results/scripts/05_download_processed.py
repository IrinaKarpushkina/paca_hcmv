from pathlib import Path
import requests,json,hashlib,time,concurrent.futures
from urllib.parse import urljoin,urlparse
from bs4 import BeautifulSoup

root=Path.cwd(); dest=root/'data'/'geo';dest.mkdir(exist_ok=True)
urls=set(json.loads(Path('metadata/geo_urls.json').read_text()))
for p in Path('metadata').glob('GSE*_suppl_index.html'):
    series=p.name.split('_')[0]
    base=f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE254nnn/{series}/suppl/'
    for a in BeautifulSoup(p.read_text(),'html.parser').find_all('a',href=True):
        link=a['href']
        if link.startswith(series) and not link.endswith('/'):
            urls.add(urljoin(base,link))
selected=[]
for url in sorted(urls):
    name=urlparse(url).path.split('/')[-1]
    if 'allValidPairs' in name:continue
    if name.endswith(('.tar','.fastq','.fastq.gz','.sra','.bam')):continue
    if name.endswith('.bw') and 'pooled' not in name:continue
    if not name.endswith(('.bw','.gz','.txt','.sf','.tsv','.bed','.bedpe')):continue
    selected.append(url)
manifest=[]
for url in selected:
    r=requests.head(url,timeout=60);r.raise_for_status()
    manifest.append({'url':url,'name':urlparse(url).path.split('/')[-1],'bytes':int(r.headers.get('Content-Length',0))})
Path('metadata/download_manifest.json').write_text(json.dumps(manifest,indent=2))
total=sum(x['bytes'] for x in manifest)
print('SELECTED',len(manifest),'FILES; BYTES',total,'GiB',total/2**30,flush=True)
if total>35*2**30:raise RuntimeError('Unexpected data size exceeds 35 GiB budget')
def download(item):
    p=dest/item['name'];part=p.with_suffix(p.suffix+'.part')
    if p.exists() and (not item['bytes'] or p.stat().st_size==item['bytes']):
        print('EXISTS',p.name,flush=True)
    else:
        for attempt in range(3):
            try:
                with requests.get(item['url'],stream=True,timeout=(30,180)) as r:
                    r.raise_for_status()
                    with part.open('wb') as f:
                        for block in r.iter_content(1024*1024):f.write(block)
                if item['bytes'] and part.stat().st_size!=item['bytes']:raise RuntimeError('Size mismatch')
                part.replace(p);break
            except Exception:
                if attempt==2:raise
                time.sleep(3)
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(4*1024*1024),b''):h.update(block)
    item.update(actual_bytes=p.stat().st_size,sha256=h.hexdigest())
    print('COMPLETE',p.name,p.stat().st_size,flush=True)
    return item
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
    results=list(pool.map(download,manifest))
Path('metadata/download_manifest_verified.json').write_text(json.dumps(results,indent=2))
print('DOWNLOAD COMPLETE',len(results),flush=True)
