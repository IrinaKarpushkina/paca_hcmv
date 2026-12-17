import numpy as np, pandas as pd, statsmodels.api as sm
from scipy.stats import spearmanr, pearsonr
P="./"  # run from repo root; writes D.tsv.gz to cwd
G=pd.read_csv(P+"step09_contact_vs_mark/results/genes_contact.tsv.gz",sep="\t")
for c in ['dT_dist','dT_prom','cls']: G[c]=G[c].fillna(0)
G['ln_win']=np.log1p(G.n_distal_win)
BASE=['logTPM','prom_CpG_oe','log_len','prom_ATAC','prom_K27','cls']; TE=['dT_dist','dT_prom']
D=G[np.isfinite(G.dRNA)&(G.n_all>=1)].copy()
def fit(d,y,xs,show,w=None):
    d=d[[y]+xs+(['_w'] if w is not None else [])].replace([np.inf,-np.inf],np.nan).dropna()
    X=sm.add_constant(d[xs])
    m=(sm.WLS(d[y],X,weights=d['_w']) if w is not None else sm.OLS(d[y],X)).fit(cov_type='HC3')
    s=" ".join(f"{k} {m.params[k]:+.3f}[{m.conf_int().loc[k,0]:+.3f};{m.conf_int().loc[k,1]:+.3f}]" for k in show)
    return m,len(d),s
m,n,s=fit(D,'dRNA',['ln_all']+TE+BASE,['ln_all']); print("REPRO model2:",n,s,"R2=%.3f"%m.rsquared)
m0,_,_=fit(D,'dRNA',TE+BASE,[]); print("covariates only R2=%.3f -> landscape adds %.3f"%(m0.rsquared,m.rsquared-m0.rsquared))
# --- noise ceiling from Salmon TPM replicates
T=pd.read_csv(P+"step00_paper_reproduction/tables/gene_TPM_from_Salmon.tsv.gz",sep="\t").drop_duplicates('gene_id').set_index('gene_id')
T=T.loc[T.index.intersection(D.gene_id)]
l1=np.log2((T.HCMV_rep1+1)/(T.UI_rep1+1)); l2=np.log2((T.HCMV_rep2+1)/(T.UI_rep2+1))
l1b=np.log2((T.HCMV_rep1+1)/(T.UI_rep2+1)); l2b=np.log2((T.HCMV_rep2+1)/(T.UI_rep1+1))
r=np.mean([pearsonr(l1,l2)[0],pearsonr(l1b,l2b)[0]]); rel=2*r/(1+r)
print(f"\nNOISE: split-half r={r:.3f}, Spearman-Brown reliability of mean LFC={rel:.3f} (max explainable R2 ~ this); n={len(T)}")
D=D.merge(pd.DataFrame({'gene_id':T.index,'lfc_tpm':((l1+l2+l1b+l2b)/4).values,'half_diff':(l1-l2).values}),on='gene_id',how='left')
print("corr shrunk dRNA vs unshrunk TPM-LFC: pearson %.3f"%D[['dRNA','lfc_tpm']].corr().iloc[0,1])
# --- shrinkage / expression robustness
print("\nROBUSTNESS of ln_all (model 2 covariates):")
for lab,d in [("all",D),("baseMean>=50",D[D.baseMean>=50]),("baseMean>=200",D[D.baseMean>=200]),("baseMean>=1000",D[D.baseMean>=1000]),("TPM_UI>=5",D[D.TPM_UI>=5])]:
    m,n,s=fit(d,'dRNA',['ln_all']+TE+BASE,['ln_all']); print(f"  {lab:15s} n={n} {s}")
m,n,s=fit(D,'lfc_tpm',['ln_all']+TE+BASE,['ln_all']); print(f"  unshrunk TPM-LFC outcome n={n} {s}")
m,n,s=fit(D,'dRNA',['ln_all']+TE+[b for b in BASE if b!='logTPM'],['ln_all']); print(f"  without baseline TPM n={n} {s}")
D['_w']=1/(D.half_diff**2/2+0.05)
m,n,s=fit(D,'lfc_tpm',['ln_all']+TE+BASE,['ln_all'],w=True); print(f"  unshrunk, inverse-noise weighted n={n} {s}")
# --- count vs contact
print("\nCOUNT vs CONTACT:")
for xs in [['ln_all'],['l_sum_cc'],['ln_all','l_sum_cc'],['ln_win'],['ln_win','l_sum_cc'],['ln_win','ln_all','l_sum_cc']]:
    m,n,s=fit(D,'dRNA',xs+TE+BASE,xs); print(f"  {'+'.join(xs):22s} R2={m.rsquared:.4f} {s}")
for y in ['y_total_72h','y_total_96h','y_TT_72h','y_TT_96h']:
    m,n,s=fit(D,y,['ln_win','ln_all','l_sum_cc']+TE+BASE,['ln_win','ln_all','l_sum_cc']); print(f"  NHDF {y}: {s}")
# within contact deciles: slope of ln_all
D['ccq']=pd.qcut(D.l_sum_cc,5,labels=False)
print("  ln_all slope within contact quintiles:")
for q,d in D.groupby('ccq'):
    m,n,s=fit(d,'dRNA',['ln_all']+TE+BASE,['ln_all']); print(f"    q{q} n={n} {s}")
D['nq']=pd.qcut(D.ln_all.rank(method='first'),5,labels=False)
print("  l_sum_cc slope within count quintiles:")
for q,d in D.groupby('nq'):
    m,n,s=fit(d,'dRNA',['l_sum_cc']+TE+BASE,['l_sum_cc']); print(f"    q{q} n={n} {s}")
D.to_csv("D.tsv.gz",sep="\t",index=False)
