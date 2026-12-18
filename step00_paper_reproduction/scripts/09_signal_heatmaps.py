from plot_common import *
import pyBigWig,concurrent.futures,time,os
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.gridspec import GridSpec

CACHE=ROOT/'data'/'matrices';CACHE.mkdir(exist_ok=True)
GROUPS=['shared','UI_enriched','HCMV_enriched']
LABELS=['Unchanged','Closed','Opened']
def regions(cell):
    ds=[]
    for group in GROUPS:
        d=peak_table(cell,group)
        d['group']=group;ds.append(d)
    d=pd.concat(ds,ignore_index=True)
    # GEO table is a GRanges export: width=end-start+1 (1-based, closed).
    assert ((d.end-d.start+1)==d.width).all()
    d['center']=((d.start-1+d.end)//2).astype(int)
    return d

def compute(args):
    name,path,cell,flank=args
    out=CACHE/(name+'.npy');done=CACHE/(name+'.done')
    if out.exists() and done.exists():return name
    d=regions(cell)
    m=np.lib.format.open_memmap(out,mode='w+',dtype=np.float32,shape=(len(d),100))
    bw=pyBigWig.open(str(path));sizes=bw.chroms();start=time.time()
    nmissing=0
    for i,(chrom,center) in enumerate(zip(d.seqnames,d.center)):
        if chrom not in sizes:nmissing+=1;m[i]=0;continue
        left=int(center)-flank;right=int(center)+flank
        a=max(0,left);b=min(sizes[chrom],right)
        if b<=a:m[i]=0;continue
        v=bw.values(chrom,a,b,numpy=True)
        v=np.nan_to_num(v,nan=0,posinf=0,neginf=0)
        if a!=left or b!=right:
            vv=np.zeros(2*flank,dtype=np.float32);vv[a-left:b-left]=v;v=vv
        m[i]=v.reshape(100,-1).mean(axis=1)
        if (i+1)%50000==0:print('MATRIX',name,i+1,'/',len(d),'seconds',round(time.time()-start),flush=True)
    m.flush();bw.close()
    done.write_text(json.dumps({'n_regions':len(d),'flank_bp':flank,'bins':100,'missing_chromosome_rows':nmissing,'elapsed_seconds':time.time()-start,'method':'exact per-base BigWig mean; missing bases=0; no subsampling'}))
    print('MATRIX COMPLETE',name,'seconds',round(time.time()-start),flush=True)
    return name

def collapse_rows(m,order,maxrows):
    # Pixel reduction averages all source rows: no random subset is selected.
    vals=np.asarray(m[order],dtype=np.float32)
    if len(vals)<=maxrows:return vals
    boundaries=np.linspace(0,len(vals),maxrows+1,dtype=int)
    return np.stack([vals[a:b].mean(axis=0) for a,b in zip(boundaries[:-1],boundaries[1:])])

def orders(d,names):
    score=sum(np.load(CACHE/(n+'.npy'),mmap_mode='r').mean(axis=1) for n in names)/len(names)
    return [np.flatnonzero(d.group.eq(g))[np.argsort(-score[d.group.eq(g)],kind='stable')] for g in GROUPS]

def plot_block(fig,outer,d,names,titles,flank,vmaxs,show_ylabel=True):
    lengths=[int((d.group==g).sum()) for g in GROUPS]
    grid=outer.subgridspec(5,len(names),height_ratios=lengths+[sum(lengths)*.032,sum(lengths)*.024],hspace=.025,wspace=.10)
    order=orders(d,names[:2] if len(names)==10 else names)
    cmap=LinearSegmentedColormap.from_list('paper_heat',['#080909','#461112','#b51313','#f46420','#ffc286','#fff6e9'])
    for c,name in enumerate(names):
        mat=np.load(CACHE/(name+'.npy'),mmap_mode='r')
        for row,ix in enumerate(order):
            ax=fig.add_subplot(grid[row,c]);display=collapse_rows(mat,ix,max(60,round(1500*len(ix)/len(d))))
            im=ax.imshow(display,aspect='auto',cmap=cmap,vmin=0,vmax=vmaxs[c],interpolation='nearest',extent=(-flank/1000,flank/1000,len(ix),0))
            ax.set_yticks([])
            if c==0 and show_ylabel:ax.set_ylabel(f'{LABELS[row]}\nn={len(ix):,}',fontsize=8)
            if row==0:ax.set_title(titles[c],fontsize=9)
            if row==2:ax.set_xticks([-flank/1000,0,flank/1000],labels=[f'-{flank//1000} kb','0',f'{flank//1000} kb'],fontsize=7)
            else:ax.set_xticks([])
        cax=fig.add_subplot(grid[4,c]);fig.colorbar(im,cax=cax,orientation='horizontal',ticks=[0,vmaxs[c]/2,vmaxs[c]]);cax.tick_params(labelsize=7)
        pd.DataFrame({'group':LABELS,'n':lengths,'mean_all_bins':[float(mat[ix].mean()) for ix in order],'mean_center_200bp':[float(mat[ix,50-max(1,int(100/flank*50)):50+max(1,int(100/flank*50))].mean()) for ix in order]}).to_csv(TABLES/(name+'_group_signals.tsv'),sep='\t',index=False)

if __name__=='__main__':
    tasks=[];repnames={}
    for cell in ['HS68','ARPE']:
        repnames[cell]=[]
        for cond in ['UI','HCMV']:
            for rep in [1,2]:
                name=f'ATAC_{cell}_{cond}_rep{rep}_1kb';repnames[cell].append(name)
                path=geo(f'GSM*_ATAC_{cell}_{cond}_rep{rep}.hg19.bw')
                tasks.append((name,path,cell,1000))
    poolnames=[];titles=[];vmax=[]
    for assay,pat,maximum in [('ATAC','GSE254734_ATAC_HS68_{cond}.pooled.hg19.bw',1.8),('HiChIP','GSE254737_H3K27ac_HiChIP_HS68_{cond}_pooled.hg19.bw',.5),('TEAD1','GSE254736_TEAD1_ChIP_HS68_{cond}.pooled.hg19.bw',.5),('CTCF','GSE254736_CTCF_ChIP_HS68_{cond}.pooled.hg19.bw',.5),('H3K27ac','GSE254736_H3K27ac_ChIP_HS68_{cond}.pooled.hg19.bw',1)]:
        for cond in ['UI','HCMV']:
            name=f'{assay}_{cond}_5kb';poolnames.append(name);titles.append(f'{assay}\n{cond}');vmax.append(maximum)
            tasks.append((name,geo(pat.format(cond=cond)),'HS68',5000))
    print('COMPUTE',len(tasks),'signal matrices; all published differential regions',flush=True)
    with concurrent.futures.ProcessPoolExecutor(max_workers=min(8,int(os.environ.get('SLURM_CPUS_PER_TASK',8)))) as ex:
        for name in ex.map(compute,tasks):print('READY',name,flush=True)
    fig=plt.figure(figsize=(13,13));outer=fig.add_gridspec(1,2,wspace=.22)
    for c,cell in enumerate(['HS68','ARPE']):
        plot_block(fig,outer[c],regions(cell),repnames[cell],['UI rep1','UI rep2','HCMV rep1','HCMV rep2'],1000,[2.1 if cell=='HS68' else 3.1]*4)
    fig.suptitle('2C/D. ATAC-seq signal: HS68 fibroblasts (left), ARPE-19 (right)',y=.93)
    savefig(fig,'figure2CD_ATAC_heatmaps','All regions; exact means in 20-bp bins, +/-1 kb around interval center. Common row ordering across replicates; displayed rows averaged.')
    fig=plt.figure(figsize=(18,10));outer=fig.add_gridspec(1,1)
    plot_block(fig,outer[0],regions('HS68'),poolnames,titles,5000,vmax)
    fig.suptitle('4A. Concordant chromatin changes following HCMV infection',y=.96)
    savefig(fig,'figure4A_multiomics_heatmap','All 226,831 HS68 regions; exact means in 100-bp bins, +/-5 kb. Row order shared across modalities; published BPM-normalized signals.')
    print('SIGNAL HEATMAPS COMPLETE',flush=True)
