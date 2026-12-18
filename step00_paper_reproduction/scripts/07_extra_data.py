from pathlib import Path
import json,requests,hashlib,concurrent.futures,gzip,re
root=Path.cwd();meta=root/'metadata';data=root/'data';geo=data/'geo'
urls=[u for u in json.loads((meta/'geo_urls.json').read_text()) if '/samples/' in u and '_ATAC_' in u and u.endswith('.bw')]
urls.append('https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_19/gencode.v19.annotation.gtf.gz')
def get(url):
    name=url.rsplit('/',1)[1];p=(geo if name.startswith('GSM') else data)/name
    if not p.exists():
        for trial in range(3):
            try:
                with requests.get(url,stream=True,timeout=(30,90)) as r:
                    r.raise_for_status()
                    with p.with_suffix(p.suffix+'.part').open('wb') as f:
                        for block in r.iter_content(1024*1024):f.write(block)
                p.with_suffix(p.suffix+'.part').replace(p);break
            except Exception:
                if trial==2:raise
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(4*1024*1024),b''):h.update(block)
    print('EXTRA COMPLETE',name,p.stat().st_size,flush=True)
    return {'url':url,'name':name,'bytes':p.stat().st_size,'sha256':h.hexdigest()}
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:res=list(pool.map(get,urls))
(meta/'extra_manifest.json').write_text(json.dumps(res,indent=2))
rows=[]
with gzip.open(data/'gencode.v19.annotation.gtf.gz','rt') as f:
    for line in f:
        if line.startswith('#'):continue
        cols=line.rstrip().split('\t')
        if cols[2]!='transcript':continue
        a=dict(re.findall(r'(\w+) "([^"]+)"',cols[8]))
        rows.append([a['transcript_id'],a['gene_id'],a.get('gene_name',''),cols[0],int(cols[3])-1,int(cols[4]),cols[6]])
import pandas as pd
pd.DataFrame(rows,columns=['transcript_id','gene_id','gene_name','chr','start','end','strand']).to_csv('tables/tx2gene_gencode19.tsv.gz',sep='\t',index=False)
print('ANNOTATION',len(rows),'transcripts')
