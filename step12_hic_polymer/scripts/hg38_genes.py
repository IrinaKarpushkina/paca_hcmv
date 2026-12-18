# hg38 gene table (Ensembl 110): gene_id (no version), chr, start, end, strand, tss, gene_type
import gzip, pandas as pd
rows=[]
with gzip.open('_data_local/ext/Homo_sapiens.GRCh38.110.gtf.gz','rt') as f:
    for l in f:
        if l[0]=='#': continue
        p=l.split('\t',9)
        if p[2]!='gene': continue
        a=p[8]; gid=a.split('gene_id "')[1].split('"')[0]
        bt=a.split('gene_biotype "')[1].split('"')[0] if 'gene_biotype' in a else ''
        s,e=int(p[3]),int(p[4])
        rows.append(('chr'+p[0] if p[0]!='MT' else 'chrM',s,e,p[6],gid,bt))
G=pd.DataFrame(rows,columns=['chr','start','end','strand','gid','gene_type'])
G['tss']=G.start.where(G.strand=='+',G.end); G['tes']=G.end.where(G.strand=='+',G.start)
G=G[G.chr.isin([f'chr{i}' for i in list(range(1,23))+['X']])]
G.to_csv('step12_hic_polymer/results/hg38_genes_ens110.tsv.gz',sep='\t',index=False)
print(len(G), (G.gene_type=='protein_coding').sum())
