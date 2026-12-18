"""Does the loss of HiChIP contact carry the size and the distance effects?

Regresses the response of every gene on the number of its distal elements split by distance
(near / mid / far), on the contact-weighted distance, and then on the gene-level contact change
of step 9, for HS68 and for the four NHDF outcomes. Writes results/report_distance2.txt.
"""
import numpy as np, pandas as pd, statsmodels.api as sm
OUT='step12_hic_polymer/results/'; LOG=open(OUT+'report_distance2.txt','w')
def log(*a):
    s=' '.join(str(x) for x in a); print(s,flush=True); LOG.write(s+'\n')
G=pd.read_csv('step09_contact_vs_mark/results/genes_contact.tsv.gz',sep='\t')
for c in ['dT_dist','dT_prom','cls']: G[c]=G[c].fillna(0)
G['ln_win']=np.log1p(G.n_distal_win)
X=pd.read_csv(OUT+'genes_distance.tsv.gz',sep='\t').drop(columns='gene_name')
D=G.merge(X,on='gene_id'); D=D[np.isfinite(D.dRNA)&(D.n_all>=1)].copy()
for c in ['n_near','n_mid','n_far']: D['l'+c]=np.log1p(D[c])
BASE=['logTPM','prom_CpG_oe','log_len','prom_ATAC','prom_K27','cls']; TE=['dT_dist','dT_prom']
YS=[('dRNA','HS68'),('y_total_72h','NHDF tot72'),('y_total_96h','NHDF tot96'),('y_TT_72h','NHDF TT72'),('y_TT_96h','NHDF TT96')]
def fit(d,y,xs):
    d=d[[y]+xs].replace([np.inf,-np.inf],np.nan).dropna()
    return sm.OLS(d[y],sm.add_constant(d[xs])).fit(cov_type='HC3'),len(d)
def f(m,k): ci=m.conf_int().loc[k]; return f"{k} {m.params[k]:+.3f} [{ci[0]:+.3f};{ci[1]:+.3f}] p={m.pvalues[k]:.1e}"
log("dC_gene = gene-level HiChIP contact change (step 9). Question: does contact loss carry the size and distance effects?")
log(f"corr(wdist, dC_gene) {D.wdist.corr(D.dC_gene):.2f}; corr(l_sum_cc, dC_gene) {D.l_sum_cc.corr(D.dC_gene):.2f}; corr(wdist,l_sum_cc) {D.wdist.corr(D.l_sum_cc):.2f}; corr(wdist,log_len) {D.wdist.corr(D.log_len):.2f}")
for y,lab in YS:
    log(f"-- {lab}")
    m,n=fit(D,y,['ln_near','ln_mid','ln_far','wdist']+TE+BASE); log(f"   bins+wdist n={n} {f(m,'ln_far')} | {f(m,'wdist')}")
    m,n=fit(D,y,['l_sum_cc','ln_win','wdist']+TE+BASE); log(f"   no dC   : {f(m,'l_sum_cc')} | {f(m,'wdist')}")
    m,n=fit(D,y,['l_sum_cc','ln_win','wdist','dC_gene']+TE+BASE); log(f"   with dC : {f(m,'l_sum_cc')} | {f(m,'wdist')} | {f(m,'dC_gene')}  R2={m.rsquared:.3f}")
