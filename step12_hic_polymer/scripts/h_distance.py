#!/usr/bin/env python3
"""Hypothesis A vs D: does the distal-input penalty depend on enhancer DISTANCE at fixed input size?
A (loop extrusion weakened): far links lose more contact; far enhancers cost more than near ones.
D (resource sequestration): loss independent of distance.
Run from repo root on Ira's machine. Writes step12_hic_polymer/results/report_distance.txt
"""
import os, numpy as np, pandas as pd, statsmodels.api as sm
OUT='step12_hic_polymer/results/'; os.makedirs(OUT,exist_ok=True)
LOG=open(OUT+'report_distance.txt','w')
def log(*a):
    s=' '.join(str(x) for x in a); print(s,flush=True); LOG.write(s+'\n')
L=pd.read_csv('vadim_step9_contact_vs_mark/results/links_contact.tsv.gz',sep='\t')
G=pd.read_csv('vadim_step9_contact_vs_mark/results/genes_contact.tsv.gz',sep='\t')
for c in ['dT_dist','dT_prom','cls']: G[c]=G[c].fillna(0)
G['ln_win']=np.log1p(G.n_distal_win)
BASE=['logTPM','prom_CpG_oe','log_len','prom_ATAC','prom_K27','cls']; TE=['dT_dist','dT_prom']
YS=[('dRNA','HS68'),('y_total_72h','NHDF tot72'),('y_total_96h','NHDF tot96'),('y_TT_72h','NHDF TT72'),('y_TT_96h','NHDF TT96')]
def fit(d,y,xs,groups=None):
    d=d[[y]+xs+([groups] if groups else [])].replace([np.inf,-np.inf],np.nan).dropna()
    if groups:
        m=sm.OLS(d[y],sm.add_constant(d[xs])).fit(cov_type='cluster',cov_kwds={'groups':pd.factorize(d[groups])[0]})
    else:
        m=sm.OLS(d[y],sm.add_constant(d[xs])).fit(cov_type='HC3')
    return m,len(d)
def fmt(m,k):
    ci=m.conf_int().loc[k]; return f"{k} {m.params[k]:+.3f} [{ci[0]:+.3f};{ci[1]:+.3f}] p={m.pvalues[k]:.1e}"

log("=== Distances of HiChIP links (bp) ===")
log(L.distance.describe(percentiles=[.1,.25,.5,.75,.9]).round(0).to_string())
L['ldist']=np.log10(L.distance.clip(lower=1000))
L['bin']=pd.cut(L.distance,[0,50e3,200e3,500e3,1e9],labels=['<50kb','50-200kb','200-500kb','>500kb'])

log("\n=== A1. Link level: contact change vs distance ===")
for y in ['dC','dC_kr']:
    log(f"-- {y}: median by distance bin")
    log(L.groupby('bin',observed=True)[y].agg(['count','median','mean']).round(3).to_string())
    for xs,lab in [(['ldist'],'distance only'),(['ldist','dK27','dATAC','logK27','logATAC'],'+ own element mark change and level')]:
        m,n=fit(L,y,xs,groups='gene_id')
        log(f"   {lab:40s} n={n} {fmt(m,'ldist')}  (per 10x distance; clustered by gene)")

log("\n=== A2. Gene level: near / mid / far enhancer counts ===")
L['near']=L.distance<50e3; L['mid']=(L.distance>=50e3)&(L.distance<200e3); L['far']=L.distance>=200e3
agg=L.groupby('gene_id').agg(n_near=('near','sum'),n_mid=('mid','sum'),n_far=('far','sum'),
    cc_near=('cc',lambda s: s[L.loc[s.index,'near']].sum()),cc_far=('cc',lambda s: s[L.loc[s.index,'far']].sum()),
    wdist=('ldist',lambda s: np.average(s,weights=L.loc[s.index,'cc'].clip(lower=1e-6))))
D=G.merge(agg,left_on='gene_id',right_index=True,how='left')
for c in ['n_near','n_mid','n_far','cc_near','cc_far']: D[c]=D[c].fillna(0)
D=D[np.isfinite(D.dRNA)&(D.n_all>=1)].copy()
for c in ['n_near','n_mid','n_far']: D['l'+c]=np.log1p(D[c])
D['lcc_near']=np.log1p(D.cc_near); D['lcc_far']=np.log1p(D.cc_far)
log(f"genes {len(D)}; mean links near/mid/far {D.n_near.mean():.2f}/{D.n_mid.mean():.2f}/{D.n_far.mean():.2f}; corr(ln_near, ln_far) {D.ln_near.corr(D.ln_far):.2f}")
for y,lab in YS:
    log(f"-- {lab}")
    m,n=fit(D,y,['ln_near','ln_mid','ln_far']+TE+BASE)
    w=m.t_test('ln_far - ln_near = 0')
    log(f"   counts n={n}  {fmt(m,'ln_near')} | {fmt(m,'ln_mid')} | {fmt(m,'ln_far')}")
    log(f"   far - near = {float(w.effect[0]):+.3f}  p={float(w.pvalue):.1e}   (A predicts far more negative)")
    m,n=fit(D,y,['lcc_near','lcc_far']+TE+BASE)
    w=m.t_test('lcc_far - lcc_near = 0')
    log(f"   contact n={n}  {fmt(m,'lcc_near')} | {fmt(m,'lcc_far')} | far-near {float(w.effect[0]):+.3f} p={float(w.pvalue):.1e}")
    m,n=fit(D,y,['l_sum_cc','ln_win','wdist']+TE+BASE)
    log(f"   fixed size: {fmt(m,'l_sum_cc')} | {fmt(m,'wdist')}  (contact-weighted log10 distance; A predicts negative)")
D[['gene_id','gene_name','n_near','n_mid','n_far','cc_near','cc_far','wdist']].to_csv(OUT+'genes_distance.tsv.gz',sep='\t',index=False)
log("\nwritten genes_distance.tsv.gz")
