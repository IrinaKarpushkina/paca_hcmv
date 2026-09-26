from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path.cwd()
GEO=ROOT/'data'/'geo'
FIG=ROOT/'figures';FIG.mkdir(exist_ok=True)
TABLES=ROOT/'tables';TABLES.mkdir(exist_ok=True)
UI='#346ca8';CMV='#ce4646';SHARED='#777777'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'savefig.dpi':250,'figure.dpi':120,'pdf.fonttype':42})

def savefig(fig,name,note=None):
    if note:fig.text(.01,.008,note,fontsize=7,color='#555555',ha='left')
    fig.savefig(FIG/(name+'.jpg'),dpi=250,bbox_inches='tight',facecolor='white',pil_kwargs={'quality':96})
    plt.close(fig)
    print('FIGURE',name,flush=True)

def excel(n,sheet,**kwargs):
    cache=TABLES/(f'supp{n}_'+sheet.replace('/','_').replace('%','pct')+'.tsv.gz')
    if cache.exists() and not kwargs:return pd.read_csv(cache,sep='\t')
    df=pd.read_excel(ROOT/'data'/f'elife-101578-supp{n}.xlsx',sheet_name=sheet,**kwargs)
    if not kwargs:df.to_csv(cache,sep='\t',index=False,compression='gzip')
    return df

def geo(pattern):
    files=list(GEO.glob(pattern))
    if len(files)!=1:raise ValueError((pattern,len(files)))
    return files[0]

def peak_table(cell,group):
    return pd.read_csv(geo(f'GSE254734_ATAC_{cell}_{group}.tsv.gz'),sep='\t')
