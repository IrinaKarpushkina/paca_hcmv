import sys, json, hashlib, urllib.request, time
from pathlib import Path
from urllib.parse import urlparse

def main():
    verify_only = '--verify-only' in sys.argv
    dest = Path('/l/users/irina.karpushkina/molbio/project/data/geo') if Path('/l/users/irina.karpushkina').exists() else Path.home() / 'molbio/project/data/geo'
    dest.mkdir(parents=True, exist_ok=True)
    
    # 1. Load URLs from Vadim's manifest
    urls = []
    if Path('results/metadata/geo_urls.json').exists():
        urls = json.loads(Path('results/metadata/geo_urls.json').read_text())
    
    # 2. Add URLs for new GSE datasets (using the RAW.tar files)
    urls.extend([
        'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE284nnn/GSE284780/suppl/GSE284780_RAW.tar',
        'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE284nnn/GSE284781/suppl/GSE284781_RAW.tar',
        'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE165nnn/GSE165291/suppl/GSE165291_HCMV_merlin_annotation_gtf.tar.gz'
    ])
    
    # Filter out unused raw files based on Vadim's code
    selected = []
    for u in urls:
        name = urlparse(u).path.split('/')[-1]
        if 'allValidPairs' in name: continue
        if name.endswith(('.fastq', '.fastq.gz', '.sra', '.bam')) and 'gtf' not in name: continue
        if name.endswith('.bw') and 'pooled' not in name: continue
        if not name.endswith(('.bw', '.gz', '.txt', '.sf', '.tsv', '.bed', '.bedpe', '.csv', '.tar')): continue
        selected.append(u)
        
    print(f'Found {len(selected)} target files to process.')
    
    for url in selected:
        name = urlparse(url).path.split('/')[-1]
        p = dest / name
        
        if verify_only:
            if not p.exists():
                print(f'MISSING: {name}')
            else:
                print(f'OK: {name} (Size: {p.stat().st_size})')
            continue
            
        if p.exists() and p.stat().st_size > 0:
            print(f'EXISTS: {name}')
            continue
            
        print(f'DOWNLOADING: {name} ...')
        try:
            req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
            with urllib.request.urlopen(req, timeout=60) as r:
                with p.open('wb') as f:
                    while True:
                        chunk = r.read(1024*1024)
                        if not chunk: break
                        f.write(chunk)
            print(f'FINISHED: {name}')
        except Exception as e:
            print(f'FAILED {name}: {e}')

if __name__ == '__main__':
    main()
