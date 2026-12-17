from plot_common import *
from PIL import Image
import hashlib,os,time

checks=pd.read_csv(TABLES/'reproduction_checks.tsv',sep='\t')
de=pd.read_csv(geo('GSE254735*differential_gene_expression.csv.gz'))
tead=de[de.gene_name=='TEAD1'].iloc[0]
summary={'TEAD1_log2FoldChange':float(tead.log2FoldChange),'TEAD1_fold_decrease':float(2**(-tead.log2FoldChange)),'TEAD1_padj':float(tead.padj),'counts_passed':int(checks['match'].sum()),'counts_tested':len(checks),'GPU_used':False,'independent_statistical_refit':False,'note':'DESeq2, DiffBind, HOMER, Enrichr, RELI outputs reused as published. BigWig matrices and gene TPM recalculated.'}
for cond,expected in [('UI',143882),('HCMV',97815)]:
    observed=len(pd.read_csv(geo(f'GSE254737*_{cond}_pooled.hg19.loops.tsv.gz'),sep='\t'))
    checks.loc[len(checks)]=[f'HiChIP_{cond}_loops',observed,expected,observed==expected]
checks.to_csv(TABLES/'reproduction_checks_final.tsv',sep='\t',index=False)
assert checks['match'].all(), 'A reference count failed'
summary['counts_passed']=int(checks['match'].sum());summary['counts_tested']=len(checks)
images=[]
for p in sorted(FIG.glob('*.jpg')):
    with Image.open(p) as im:
        im.verify()
    with Image.open(p) as im:images.append({'name':p.name,'width':im.width,'height':im.height,'bytes':p.stat().st_size})
assert len(images)==12,images
summary['JPEG_figures']=images
man=json.loads((ROOT/'metadata/download_manifest_verified.json').read_text())
extra=json.loads((ROOT/'metadata/extra_manifest.json').read_text())
summary['download_GEO_bytes']=sum(x['actual_bytes'] for x in man)+sum(x['bytes'] for x in extra if x['name'].startswith('GSM'))
summary['reference_GTF_bytes']=sum(x['bytes'] for x in extra if x['name'].endswith('.gtf.gz'))
summary['source_supplements_bytes']=sum(p.stat().st_size for p in (ROOT/'data').glob('*.xlsx'))
summary['logical_matrix_bytes']=sum(p.stat().st_size for p in (ROOT/'data/matrices').glob('*.npy'))
summary['project_logical_bytes']=sum(p.stat().st_size for p in ROOT.rglob('*') if p.is_file())
summary['matrices']={p.stem:json.loads(p.read_text()) for p in (ROOT/'data/matrices').glob('*.done')}
(ROOT/'metadata/final_audit.json').write_text(json.dumps(summary,indent=2))
hashes=[]
for folder in ['figures','tables','scripts']:
    for p in sorted((ROOT/folder).glob('*')):
        if p.is_file():hashes.append(hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(ROOT).as_posix())
(ROOT/'metadata/outputs_sha256.txt').write_text('\n'.join(hashes)+'\n')
print(json.dumps({k:v for k,v in summary.items() if k not in ['matrices','JPEG_figures']},indent=2))
print('FINAL AUDIT: 12 valid JPEG files; 20/20 reference counts match; known Hippo/GWAS and plotting limitations are documented.')
