from pathlib import Path
import requests, gzip, json, re, hashlib
from bs4 import BeautifulSoup

root=Path.cwd()
s=requests.Session()
s.headers['User-Agent']='CBIO7102-academic-reproducibility/1.0'
def fetch(url,path):
    path=Path(path)
    if not path.exists():
        r=s.get(url,timeout=120);r.raise_for_status();path.write_bytes(r.content)
    print(f'FETCH {url} -> {path} ({path.stat().st_size} bytes)',flush=True)
    return path

soft=fetch('https://ftp.ncbi.nlm.nih.gov/geo/series/GSE254nnn/GSE254741/soft/GSE254741_family.soft.gz','metadata/GSE254741_family.soft.gz')
text=gzip.decompress(soft.read_bytes()).decode()
Path('metadata/GSE254741_family.soft').write_text(text)
samples=[]; current=None; urls=[]
for line in text.splitlines():
    if line.startswith('^SAMPLE = '):
        current={'accession':line.split(' = ',1)[1]};samples.append(current)
    elif current is not None and line.startswith('!Sample_') and ' = ' in line:
        k,v=line.split(' = ',1);current.setdefault(k[8:],[]).append(v)
    if 'supplementary_file' in line and ' = ' in line:
        url=line.split(' = ',1)[1]
        if url.startswith(('ftp://','https://')):urls.append(url.replace('ftp://','https://'))
Path('metadata/samples.json').write_text(json.dumps(samples,indent=2))
Path('metadata/geo_urls.json').write_text(json.dumps(sorted(set(urls)),indent=2))
for x in samples: print(x['accession'],x.get('title'),x.get('supplementary_file'))
for series in ['GSE254734','GSE254735','GSE254736','GSE254737','GSE254741']:
    url=f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE254nnn/{series}/suppl/'
    try:
        p=fetch(url,f'metadata/{series}_suppl_index.html')
        soup=BeautifulSoup(p.read_text(),'html.parser')
        print(series,soup.get_text(' ',strip=True))
    except Exception as e: print('INDEX ERROR',series,repr(e))
for url,name in [('https://elifesciences.org/articles/101578','article.html'),('https://elifesciences.org/articles/101578.xml','article.xml')]:
    try:fetch(url,'metadata/'+name)
    except Exception as e:print('ARTICLE ERROR',repr(e))
for i in range(1,15):
    url=f'https://cdn.elifesciences.org/articles/101578/elife-101578-supp{i}-v3.xlsx'
    for v in [3,2,1]:
        url=f'https://cdn.elifesciences.org/articles/101578/elife-101578-supp{i}-v{v}.xlsx'
        try:
            p=fetch(url,f'data/elife-101578-supp{i}.xlsx')
            import openpyxl
            w=openpyxl.load_workbook(p,read_only=True,data_only=True)
            print('WORKBOOK',i,[(x.title,x.max_row,x.max_column) for x in w.worksheets]);w.close()
            break
        except Exception as e:
            print('SUPPLEMENT attempt',i,v,str(e)[:160])
            p=Path(f'data/elife-101578-supp{i}.xlsx')
            if p.exists():p.unlink()
print('INVENTORY COMPLETE')
