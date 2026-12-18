from plot_common import *
from matplotlib_venn import venn2
from matplotlib.colors import LinearSegmentedColormap
import re

checks=[]
def check(label,actual,expected):
    checks.append(dict(metric=label,actual=int(actual),expected=int(expected),match=int(actual)==int(expected)))
    print('CHECK',label,actual,expected,int(actual)==int(expected),flush=True)

# Figure 2A/B: categories defined by the authors' differential analysis.
fig,axs=plt.subplots(1,2,figsize=(11,4))
for ax,cell,vals in zip(axs,['HS68','ARPE'],[(38651,49003,139177),(22659,6018,158795)]):
    nums=[len(peak_table(cell,g)) for g in ['UI_enriched','HCMV_enriched','shared']]
    for group,a,e in zip(['closed','opened','unchanged'],nums,vals):check(cell+'_'+group,a,e)
    v=venn2(subsets=nums,set_labels=('Uninfected','HCMV'),set_colors=('#6fa3a0','#db6790'),ax=ax)
    for name in ['10','01','11']:
        if v.get_label_by_id(name):v.get_label_by_id(name).set_text(f'{int(v.get_label_by_id(name).get_text()):,}')
    ax.set_title(f'{"A" if cell=="HS68" else "B"}. Chromatin accessibility: {cell}')
savefig(fig,'figure2AB_accessibility_categories','Categories from published DiffBind output; overlap denotes unchanged, not a newly computed peak intersection.')

# Figure 3: reproduce HOMER values; family assignment is explicit and auditable.
motif=excel(2,'HOMER_-log10pval');pct=excel(2,'HOMER_%_Target_Sequences')
def family(name):
    genes=name.split(':')[1:]
    if any(g.startswith('TEAD') for g in genes):return 'TEAD'
    if 'CTCF' in genes or 'CTCFL' in genes:return 'CTCF'
    if any(g.startswith(('FOS','JUN','BATF')) for g in genes):return 'AP-1'
    if any(g.startswith('CEBP') for g in genes):return 'CEBP'
    if any(g.startswith(('BHLH','BHLHE','BHLHA','BHLHB','MYC','MYF','MYOD','MYOG','NEURO','OLIG','TWIST','USF','TCF3','TCF4','TCF12','MITF','TFEB','TFE3','TFEC','MAX','MXI','MGA','MNT','ASCL','ATOH','HAND','HES','HEY','E2A','SREBF','ARNT','CLOCK','NPAS','EPAS','HIF','NHLH')) for g in genes):return 'E-box'
    return 'Other'
motif['family']=motif['Motif Name'].map(family)
colors={'Other':'#d1d1d1','AP-1':'#be8bbe','CEBP':'#207fb4','CTCF':'#199875','E-box':'#d9780c','TEAD':'#861348'}
fig,axs=plt.subplots(2,3,figsize=(15,9),gridspec_kw={'width_ratios':[1,1,1]})
selected=[]
for row,cell in enumerate(['HFF','ARPE']):
    for col,group in enumerate(['UI_enriched','HCMV_enriched']):
        ax=axs[row,col]
        for f,color in colors.items():
            d=motif[motif.family==f]
            ax.scatter(d['Common_'+cell],d[group+'_'+cell],s=10 if f=='Other' else 18,c=color,label=f,alpha=.8,linewidth=0)
        ax.set(xlabel='Unchanged peaks: -log10(P)',ylabel=('Closed' if col==0 else 'Opened')+' peaks: -log10(P)',title=f'{"A" if row==0 else "B"}. {"HS68 fibroblasts" if row==0 else "ARPE-19"}')
        if row==0 and col==0:ax.legend(fontsize=8,ncol=2,frameon=True)
    ax=axs[row,2]
    # The publication does not identify the representative motif for the bars.
    # Predeclared selection: strongest closed-chromatin TEAD motif; strongest
    # unchanged-chromatin CTCF motif. One motif per factor and cell type.
    for j,f in enumerate(['TEAD','CTCF']):
        candidates=motif[motif.family==f]
        select_col=('UI_enriched_' if f=='TEAD' else 'Common_')+cell
        best=candidates.sort_values([select_col,'Motif Name'],ascending=[False,True]).iloc[0]['Motif Name']
        entry=pct.set_index('Motif Name').loc[best]
        values=[entry[g+'_'+cell] for g in ['Common','UI_enriched','HCMV_enriched']]
        xs=np.arange(3)+j*4
        ax.bar(xs,values,color=['#a70977','#ed5c97','#f8b8bf'] if f=='TEAD' else ['#27843e','#7ea962','#bfe299'],edgecolor='black')
        for x,y,g in zip(xs,values,['Unchanged','Closed','Opened']):
            ax.text(x,y+2,g,ha='center',va='bottom',rotation=90,fontsize=8)
        selected.append(dict(cell=cell,factor=f,motif=best,unchanged=values[0],closed=values[1],opened=values[2]))
    ax.set(xticks=[1,5],xticklabels=['TEAD','CTCF'],ylim=(0,100),ylabel='Target sequences (%)',title=f'{"C" if row==0 else "D"}. Motif presence')
fig.tight_layout(rect=(0,.045,1,1))
savefig(fig,'figure3_motif_enrichment','Published HOMER statistics. C/D: explicit representative-motif selection; exact motif IDs in figure3_selected_motifs.tsv.')
pd.DataFrame(selected).to_csv(TABLES/'figure3_selected_motifs.tsv',sep='\t',index=False)
motif.to_csv(TABLES/'figure3_motif_family_assignment.tsv.gz',sep='\t',index=False)
print('MOTIF SELECTION',selected,flush=True)

# Figure 5A: exclude viral genes before checking human DEG counts.
de=pd.read_csv(geo('GSE254735*differential_gene_expression.csv.gz'))
human=de[de.Geneid.str.startswith('ENSG',na=False)].copy()
sig=(human.padj<.01)&(human.log2FoldChange.abs()>1)
up=sig&(human.log2FoldChange>0);down=sig&(human.log2FoldChange<0)
check('human_DEG_up',up.sum(),1155);check('human_DEG_down',down.sum(),1197)
check('viral_DEG',((de.classification=='DEG')&~de.Geneid.str.startswith('ENSG',na=False)).sum(),159)
fig,ax=plt.subplots(figsize=(7,6))
for mask,color,label in [(~sig,'#d3b56c','Not significant'),(down,'#39867f','Down-regulated'),(up,'#d43168','Up-regulated')]:
    d=human.loc[mask].dropna(subset=['padj','log2FoldChange'])
    ax.scatter(d.log2FoldChange,-np.log10(d.padj.clip(lower=1e-320)),s=5,c=color,label=label,linewidth=0,alpha=.75)
ax.axvline(-1,color='grey',ls='--');ax.axvline(1,color='grey',ls='--');ax.axhline(2,color='grey',ls='--')
ax.set(xlim=(-8,8),ylim=(-5,360),xlabel='log2 fold change (HCMV / uninfected)',ylabel='-log10(adjusted P)',title='5A. HCMV-dependent human gene expression')
ax.text(-7.5,345,f'{down.sum():,} genes down',va='top');ax.text(1.5,345,f'{up.sum():,} genes up',va='top')
ax.legend(loc='upper right',bbox_to_anchor=(1,.87),markerscale=2)
savefig(fig,'figure5A_gene_expression','Published DESeq2 output; human genes only. Underflowed P=0 values displayed at 320, not re-estimated.')
human.loc[sig].to_csv(TABLES/'human_DEGs.tsv',sep='\t',index=False)

# Figure 5B: original KEGG 2021 Enrichr results, separate down/up lists.
enrich=[]
for direction,sh in [('Down','down-DEG_KEGG_2021_Human'),('Up','up-DEG_KEGG_2021_Human')]:
    d=excel(13,sh);d=d[d['Adjusted P-value']<.05].copy();d['direction']=direction;enrich.append(d)
enrich=pd.concat(enrich)
order=(enrich.assign(score=-np.log10(enrich['Adjusted P-value'])).groupby('Term').score.max().sort_values(ascending=False).index.tolist())
fig,ax=plt.subplots(figsize=(10, max(9,len(order)*.25)))
for direction,x in [('Down',0),('Up',1)]:
    d=enrich[enrich.direction==direction]
    sc=ax.scatter(np.repeat(x,len(d)),[order.index(x) for x in d.Term],s=d['Odds Ratio']**2*15,c=-np.log10(d['Adjusted P-value']),cmap='afmhot',vmin=1.3,vmax=13,edgecolor='#555555',linewidth=.7)
ax.set(xticks=[0,1],xticklabels=['Down','Up'],yticks=np.arange(len(order)),yticklabels=order,xlim=(-.6,1.6),ylim=(-1,len(order)),title='5B. KEGG pathway enrichment')
ax.grid(alpha=.25);ax.set_axisbelow(True)
for label in ax.get_yticklabels():
    if label.get_text() in ['Hippo signaling pathway','Wnt signaling pathway','TGF-beta signaling pathway']:label.set_color('#b42742');label.set_fontweight('bold')
fig.colorbar(sc,ax=ax,pad=.08,label='-log10(adjusted P)',fraction=.035)
fig.tight_layout(rect=(0,.03,1,1));savefig(fig,'figure5B_pathway_enrichment','Published Enrichr KEGG_2021_Human results, adjusted P < 0.05. Bubble area proportional to squared odds ratio.')
enrich.to_csv(TABLES/'figure5B_enrichment.tsv',sep='\t',index=False)

# Figure 6E: the workbook contains a summary block and ancestry-specific blocks.
raw=pd.read_excel(ROOT/'data/elife-101578-supp14.xlsx',sheet_name='RELI_phenotype',header=None)
raw.to_csv(TABLES/'figure6E_source_rows.tsv',sep='\t',index=False,header=False)
print('RELI ROWS',raw.to_string(index=False,header=False),flush=True)

# QC figures are drawn from published metrics, not recalculated from raw reads.
qc=excel(1,'ENCODE_QC_summary')
fig,axs=plt.subplots(1,2,figsize=(12,4))
for ax,col in zip(axs,['TSS enrichment','FRiP(ENCODE standard p_value)']):
    ax.bar(np.arange(len(qc)),qc[col],color=[CMV if 'HCMV' in str(s) or 'CMV' in str(s) else UI for s in qc.Sample])
    ax.set(xticks=np.arange(len(qc)),xticklabels=qc.Sample,ylabel=col,title='Published ATAC-seq quality metrics')
    ax.tick_params(axis='x',labelrotation=70,labelsize=8)
fig.tight_layout(rect=(0,.04,1,1));savefig(fig,'QC_ATAC_published','QC values taken from supplementary file 1; no read-level QC rerun.')
for factor,expected in [('TEAD1',(30740,237,48298)),('H3K27ac',(40656,8542,80589)),('CTCF',(1197,1262,65237))]:
    for group,e in zip(['UI_enriched','HCMV_enriched','shared'],expected):
        d=pd.read_csv(geo(f'GSE254736_{factor}_ChIP_HS68_{group}.tsv.gz'),sep='\t')
        check(f'{factor}_{group}',len(d),e)
pd.DataFrame(checks).to_csv(TABLES/'reproduction_checks.tsv',sep='\t',index=False)
print('TABLE REPRODUCTION COMPLETE',flush=True)
