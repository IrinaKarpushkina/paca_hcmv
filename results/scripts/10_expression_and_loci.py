from plot_common import *
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Arc,Rectangle
from scipy.stats import zscore
import pyBigWig

mapping=pd.read_csv(TABLES/'tx2gene_gencode19.tsv.gz',sep='\t')
assert not mapping.transcript_id.duplicated().any()
all_tpm=[];quant_audit=[]
sample_names=['UI_rep1','UI_rep2','HCMV_rep1','HCMV_rep2']
for sample in sample_names:
    q=pd.read_csv(geo(f'GSM*_RNA_HS68_{sample}.hg19_TB40-BAC4.quant.sf.gz'),sep='\t')
    merged=q.merge(mapping,left_on='Name',right_on='transcript_id',how='left',validate='one_to_one')
    unmatched=merged[merged.gene_id.isna()]
    human_unmatched=unmatched.Name.str.startswith('ENST').sum()
    quant_audit.append(dict(sample=sample,n_transcripts=len(q),unmatched_human_transcripts=int(human_unmatched),unmatched_other_transcripts=len(unmatched)-human_unmatched,tpm_sum=q.TPM.sum(),human_tpm=merged.loc[merged.gene_id.notna(),'TPM'].sum()))
    assert human_unmatched==0, 'Exact GENCODE mapping required; cannot silently discard transcripts'
    g=merged.groupby('gene_id').TPM.sum().rename(sample);all_tpm.append(g)
    unmatched[['Name','TPM','NumReads']].to_csv(TABLES/f'{sample}_unmapped_nonhuman.tsv',sep='\t',index=False)
tpm=pd.concat(all_tpm,axis=1)
annotations=mapping.drop_duplicates('gene_id').set_index('gene_id')[['gene_name','chr','start','end','strand']]
tpm=tpm.join(annotations)
tpm.to_csv(TABLES/'gene_TPM_from_Salmon.tsv.gz',sep='\t',compression='gzip')
pd.DataFrame(quant_audit).to_csv(TABLES/'Salmon_annotation_audit.tsv',sep='\t',index=False)
print('QUANTIFICATION AUDIT',quant_audit,flush=True)
hippo=excel(13,'hippo_pathway_genes');hippo=hippo[(hippo.padj<.01)&(hippo.log2FoldChange.abs()>1)]
print('HIPPO DIFFERENTIAL',len(hippo),'UP',int((hippo.log2FoldChange>0).sum()),'DOWN',int((hippo.log2FoldChange<0).sum()),flush=True)
order='FAT4 TGFB2 FGF1 RASSF2 BBC3 MYC TEAD1 TGFBR2 WNT5A SMAD3 FRMD6 WNT2 WNT5B FZD7 ACTB SNAI2 CCND1 FZD2 ACTG1 SERPINE1 GDF5 BMP8B PARD6B LLGL2 WNT7B WNT9A PPP2R2C FZD9 WNT4 BMP8A NKD1 FZD5 PPP2R1B BMP6 WWC1 WNT10B BMP7 BMPR1B CCND2 PPP2CA FZD3'.split()
extra=sorted(set(hippo.gene_name)-set(order));missing=sorted(set(order)-set(hippo.gene_name))
print('HIPPO PAPER PANEL DISCREPANCY: additional significant genes in supplied table',extra,'missing',missing,flush=True)
assert not missing, 'A plotted paper gene is absent from the significant set'
pd.DataFrame({'gene_name':extra,'status':'significant in supplementary table, absent from 41-gene original Figure 5C'}).to_csv(TABLES/'Hippo_paper_discrepancy.tsv',sep='\t',index=False)
ht=tpm.set_index('gene_name').loc[order,sample_names]
z=pd.DataFrame(zscore(ht.to_numpy(),axis=1,ddof=0),index=order,columns=sample_names)
z.to_csv(TABLES/'figure5C_Hippo_row_zscores.tsv',sep='\t')
cmap=LinearSegmentedColormap.from_list('paper_div',['#357f79','#303638','#d73168'])
fig,ax=plt.subplots(figsize=(6.5,10))
im=ax.imshow(z,aspect='auto',cmap=cmap,vmin=-1.2,vmax=1.2,interpolation='nearest')
ax.set(xticks=range(4),xticklabels=['UI rep1','UI rep2','HCMV rep1','HCMV rep2'],yticks=range(len(order)),yticklabels=order,title='5C. Differentially expressed Hippo pathway genes')
ax.tick_params(axis='y',labelsize=9);ax.yaxis.tick_right();fig.colorbar(im,ax=ax,location='left',fraction=.045,pad=.04,label='Row Z-score of gene TPM')
for tick in ax.get_yticklabels():
    if tick.get_text()=='TEAD1':tick.set_color('#a51a32');tick.set_fontweight('bold')
fig.tight_layout(rect=(0,.045,1,1));savefig(fig,'figure5C_Hippo_expression','Original 41-gene panel; supplementary table has 42 significant genes (see discrepancy table). Independently summed TPM; row Z-score.')
tead=tpm.set_index('gene_name').loc[['TEAD1','TEAD2','TEAD3','TEAD4'],sample_names]
tead.to_csv(TABLES/'figure5D_TEAD_TPM.tsv',sep='\t');print('TEAD TPM',tead.to_string(),flush=True)
fig,ax=plt.subplots(figsize=(7,4.5))
for j,(cond,cols) in enumerate([('Uninfected',sample_names[:2]),('HCMV',sample_names[2:])]):
    arr=tead[cols].to_numpy();x=np.arange(4)+(j-.5)*.36
    ax.bar(x,arr.mean(axis=1),width=.36,color='#d63369',edgecolor='black',hatch='xx' if j else None,label=cond,yerr=arr.std(axis=1,ddof=1),capsize=3)
    ax.scatter(np.repeat(x,2),arr.ravel(),s=18,c='black',zorder=3)
ax.set(xticks=range(4),xticklabels=tead.index,ylabel='Transcripts per million',title='5D. TEAD family gene expression');ax.legend()
fig.tight_layout(rect=(0,.035,1,1));savefig(fig,'figure5D_TEAD_expression','Sum of transcript TPMs per gene; bars=mean, error bars=sample SD, dots=two biological replicates.')

# QC in a documented transformation, separate from the paper panels.
x=np.log2(tpm[sample_names]+1)
top=x.var(axis=1).nlargest(2000).index
centered=x.loc[top].to_numpy().T;centered-=centered.mean(axis=0)
u,s,v=np.linalg.svd(centered,full_matrices=False);scores=u*s;ratio=s*s/(s*s).sum()
fig,axs=plt.subplots(1,2,figsize=(10,4))
axs[0].scatter(scores[:,0],scores[:,1],c=[UI,UI,CMV,CMV],s=70)
for n,xx,yy in zip(sample_names,scores[:,0],scores[:,1]):axs[0].annotate(n,(xx,yy),xytext=(5,5),textcoords='offset points',fontsize=8)
axs[0].set(xlabel=f'PC1 ({ratio[0]*100:.1f}%)',ylabel=f'PC2 ({ratio[1]*100:.1f}%)',title='RNA-seq PCA')
cor=x.corr();im=axs[1].imshow(cor,vmin=.8,vmax=1,cmap='viridis')
axs[1].set(xticks=range(4),yticks=range(4),xticklabels=sample_names,yticklabels=sample_names,title='Sample Pearson correlation');axs[1].tick_params(axis='x',labelrotation=45)
for i in range(4):
    for j in range(4):axs[1].text(i,j,f'{cor.iloc[j,i]:.3f}',ha='center',va='center',fontsize=8)
fig.colorbar(im,ax=axs[1],fraction=.05);fig.tight_layout(rect=(0,.035,1,1))
savefig(fig,'QC_RNA_PCA_and_correlation','PCA: 2,000 most variable genes, log2(TPM+1), centered without gene scaling. Correlation: all human genes; not DESeq2 VST.')

# 6E, remove summary-block duplicates rather than counting an ancestry twice.
r=pd.read_excel(ROOT/'data/elife-101578-supp14.xlsx',sheet_name='RELI_phenotype',header=None)
d=r[r[0].isin(['Lobe attachment','Optic cup area'])].drop_duplicates([0,2],keep='last')
fig,axs=plt.subplots(1,2,figsize=(8,4))
relirows=[]
for ax,phen in zip(axs,['Lobe attachment','Optic cup area']):
    ss=d[d[0]==phen];vals=ss[[13,14,15]].astype(float).to_numpy()
    ax.bar(range(3),vals.mean(axis=0),yerr=vals.std(axis=0,ddof=1),capsize=4,color='#aaaaaa',edgecolor='black',linewidth=1.5)
    for j,(_,row) in enumerate(ss.iterrows()):
        for k,col in enumerate([13,14,15]):
            color='#ad6bba' if float(row[[10,11,12][k]])>=.01 and k==1 else 'black'
            ax.scatter(k+(j-(len(ss)-1)/2)*.09,float(row[col]),color=color,s=22,zorder=3)
            relirows.append(dict(phenotype=phen,ancestry=row[2],category=['Opened','Closed','Unchanged'][k],enrichment=float(row[col]),corrected_P=float(row[[10,11,12][k]])))
    ax.set(xticks=range(3),xticklabels=['Opened','Closed','Unchanged'],ylabel='GWAS variant enrichment',title='6E. '+phen);ax.tick_params(axis='x',labelrotation=35)
fig.tight_layout(rect=(0,.07,1,1));savefig(fig,'figure6E_GWAS_enrichment','Published RELI output; dots=ancestral groups; bars=mean +/- sample SD. Purple closed-peak dots: corrected P >= 0.01.')
pd.DataFrame(relirows).to_csv(TABLES/'figure6E_RELI_values.tsv',sep='\t',index=False)

# Figure 4B: genomic coordinates chosen to match the displayed paper windows.
loops={cond:pd.read_csv(geo(f'GSE254737*_{cond}_pooled.hg19.loops.tsv.gz'),sep='\t') for cond in ['UI','HCMV']}
import gzip,re
representative={'FRMD6':'ENST00000395718.2','RASSF2':'ENST00000379400.3'}
exons={v:[] for v in representative.values()}
with gzip.open(ROOT/'data/gencode.v19.annotation.gtf.gz','rt') as f:
    for line in f:
        if line.startswith('#'):continue
        fields=line.rstrip().split('\t')
        if fields[2]!='exon':continue
        for tx in exons:
            if f'transcript_id "{tx}"' in fields[8]:exons[tx].append((int(fields[3])-1,int(fields[4])))
tracks=[('RNA-seq','GSE254735_RNA_HS68_{cond}_pooled.hg19.{strand}_strand.bw'),('ATAC-seq','GSE254734_ATAC_HS68_{cond}.pooled.hg19.bw'),('TEAD1','GSE254736_TEAD1_ChIP_HS68_{cond}.pooled.hg19.bw'),('H3K27ac','GSE254736_H3K27ac_ChIP_HS68_{cond}.pooled.hg19.bw'),('CTCF','GSE254736_CTCF_ChIP_HS68_{cond}.pooled.hg19.bw')]
fig=plt.figure(figsize=(16,11));grid=fig.add_gridspec(13,2,hspace=.12,wspace=.2,height_ratios=[.6]+[1]*10+[1.5,1.5])
window_rows=[]
for col,(gene,chrom,start,end,strand) in enumerate([('FRMD6','chr14',52060000,52200000,'forward'),('RASSF2','chr20',4738000,4810000,'reverse')]):
    g=fig.add_subplot(grid[0,col]);g.set_xlim(start,end)
    gm=mapping[mapping.transcript_id==representative[gene]];gene_start=max(start,int(gm.start.min()));gene_end=min(end,int(gm.end.max()))
    g.plot([gene_start,gene_end],[0,0],color='#36346c',lw=1)
    g.annotate('',xy=(gene_end if strand=='forward' else gene_start,0),xytext=(gene_start if strand=='forward' else gene_end,0),arrowprops={'arrowstyle':'->','color':'#36346c'},annotation_clip=True)
    for a,b in exons[representative[gene]]:
        g.add_patch(Rectangle((a,-.15),b-a,.3,color='#36346c',clip_on=True))
    g.set_ylim(-.5,.6)
    g.text(.5,.8,f'{gene} | {chrom}:{start:,}-{end:,} (hg19)',transform=g.transAxes,ha='center',fontsize=11,fontstyle='italic');g.axis('off')
    for assay_index,(label,pat) in enumerate(tracks):
        arrays=[]
        for cond in ['UI','HCMV']:
            bw=pyBigWig.open(str(geo(pat.format(cond=cond,strand=strand))));v=bw.values(chrom,start,end,numpy=True);bw.close()
            v=np.nan_to_num(v,nan=0);v=np.abs(v)
            # 100-bp mean bins preserve signal area and tractable plotting.
            n=(len(v)//100)*100;values=v[:n].reshape(-1,100).mean(axis=1);arrays.append(values)
        ymax=max(float(a.max()) for a in arrays)*1.1
        for j,(cond,values) in enumerate(zip(['UI','HCMV'],arrays)):
            ax=fig.add_subplot(grid[1+assay_index*2+j,col]);xs=start+np.arange(len(values))*100+50
            ax.fill_between(xs,0,values,color=UI if cond=='UI' else CMV,lw=.1)
            ax.set(xlim=(start,end),ylim=(0,ymax),yticks=[0,round(ymax*.8,1)]);ax.tick_params(labelsize=7);ax.set_xticks([])
            ax.text(.995,.72,f'{label} {cond}',transform=ax.transAxes,ha='right',fontsize=8)
            window_rows.append(dict(gene=gene,assay=label,condition=cond,mean_signal=float(values.mean()),max_signal=float(values.max())))
    for j,cond in enumerate(['UI','HCMV']):
        ax=fig.add_subplot(grid[11+j,col]);d=loops[cond]
        q=d[(d.chr1==chrom)&(d.chr2==chrom)&(d.s1<end)&(d.e1>start)&(d.s2<end)&(d.e2>start)].copy()
        # FitHiChIP files are already significant merged loops. No arbitrary top-N subset.
        for row in q.itertuples(index=False):
            x1=(row.s1+row.e1)/2;x2=(row.s2+row.e2)/2
            height=(x2-x1)/(end-start)
            ax.add_patch(Arc(((x1+x2)/2,0),x2-x1,height,theta1=180,theta2=360,color=UI if cond=='UI' else CMV,lw=.65,alpha=.6))
        ax.set(xlim=(start,end),ylim=(-.55,.03),yticks=[]);ax.text(.99,.1,f'HiChIP {cond} ({len(q)} loops)',transform=ax.transAxes,ha='right',fontsize=8)
        if j==0:ax.set_xticks([])
        else:ax.ticklabel_format(axis='x',style='plain',useOffset=False);ax.tick_params(axis='x',labelsize=7);ax.set_xlabel('Genomic position (hg19)')
        q.to_csv(TABLES/f'figure4B_{gene}_{cond}_loops.tsv',sep='\t',index=False)
fig.suptitle('4B. Hippo pathway loci: FRMD6 and RASSF2',y=.97)
savefig(fig,'figure4B_genomic_tracks','Published pooled BigWigs and merged FitHiChIP loops; 100-bp mean bins; RNA shown as absolute strand-specific signal; paired conditions share y-scales.')
pd.DataFrame(window_rows).to_csv(TABLES/'figure4B_window_signals.tsv',sep='\t',index=False)
loopcounts=[{'condition':cond,'GEO_merged_rows':len(d)} for cond,d in loops.items()]
pd.DataFrame(loopcounts).to_csv(TABLES/'HiChIP_loop_counts.tsv',sep='\t',index=False)
print('LOOP COUNTS',loopcounts,flush=True)
print('EXPRESSION AND LOCI COMPLETE',flush=True)
