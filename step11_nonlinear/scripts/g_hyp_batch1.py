#!/usr/bin/env python3
"""Step 11, hypotheses batch 1 (run from repo root on Ira's machine).
 G1.1 promoter class modulates the landscape penalty (Bergman 2022: housekeeping/CpG promoters less enhancer-responsive)
 G-id  identity/pathway confound (Hallmark gene-set fixed effects)
 G1.2  saturating multiplicative form  dRNA = Xb + log2((1 + k r)/(1 + r)),  r = E/(c P)
 G1.3  one global k across input compositions
"""
import re, sys, numpy as np, pandas as pd, statsmodels.api as sm, twobitreader
from scipy.optimize import least_squares
from scipy.stats import chi2
OUT='step11_nonlinear/results/'; LOG=open(OUT+'report_hyp_batch1.txt','w')
def log(*a):
    s=' '.join(str(x) for x in a); print(s,flush=True); LOG.write(s+'\n')
G=pd.read_csv('vadim_step9_contact_vs_mark/results/genes_contact.tsv.gz',sep='\t')
for c in ['dT_dist','dT_prom','cls']: G[c]=G[c].fillna(0)
G['ln_win']=np.log1p(G.n_distal_win)
D=G[np.isfinite(G.dRNA)&(G.n_all>=1)].copy()
BASE=['logTPM','prom_CpG_oe','log_len','prom_ATAC','prom_K27','cls']; TE=['dT_dist','dT_prom']
YS=[('dRNA','HS68'),('y_total_72h','NHDF tot72'),('y_total_96h','NHDF tot96'),('y_TT_72h','NHDF TT72'),('y_TT_96h','NHDF TT96')]
def fit(d,y,xs):
    d=d[[y]+xs].replace([np.inf,-np.inf],np.nan).dropna()
    return sm.OLS(d[y],sm.add_constant(d[xs])).fit(cov_type='HC3'),len(d)
def fmt(m,k): ci=m.conf_int().loc[k]; return f"{k} {m.params[k]:+.3f} [{ci[0]:+.3f};{ci[1]:+.3f}] p={m.pvalues[k]:.1e}"

# ---------- promoter motifs (hg19, TSS -250..+50, strand-aware)
tb=twobitreader.TwoBitFile('_data_local/bw/hg19.2bit')
comp=str.maketrans('ACGTN','TGCAN')
GABPA=re.compile(r'(?=(CCGGAAG|CTTCCGG))'); YY1=re.compile(r'(?=(AA.ATGGCG|CGCCAT.TT|GCCATCTT|AAGATGGC))')
def promseq(r):
    t=int(r.gene_tss)
    if r.strand=='+': s=tb[r.chr][max(0,t-250):t+50].upper()
    else: s=tb[r.chr][max(0,t-50):t+250].upper()[::-1].translate(comp)
    return s
seqs=D.apply(promseq,axis=1)
D['n_GABPA']=seqs.map(lambda s: len(GABPA.findall(s))); D['n_YY1']=seqs.map(lambda s: len(YY1.findall(s)))
D['hk_motif']=((D.n_GABPA>0)|(D.n_YY1>0)).astype(float)
D['CGI']=((D.prom_GC>=0.55)&(D.prom_CpG_oe>=0.6)).astype(float)
log(f"genes {len(D)}; CGI promoters {D.CGI.mean():.2f}; GABPA motif {(D.n_GABPA>0).mean():.2f}; YY1 motif {(D.n_YY1>0).mean():.2f}; either {D.hk_motif.mean():.2f}")
log(f"  CGI share among hk_motif {D.loc[D.hk_motif==1,'CGI'].mean():.2f} vs others {D.loc[D.hk_motif==0,'CGI'].mean():.2f}")

log("\n=== G1.1  Does promoter class weaken the penalty? (positive interaction = weaker penalty) ===")
D['cpg_c']=D.prom_CpG_oe-D.prom_CpG_oe.mean()
for size in ['l_sum_cc','ln_win','ln_all']:
    D[size+'_c']=D[size]-D[size].mean()
for y,lab in YS:
    log(f"-- {lab}")
    for size in ['l_sum_cc','ln_win']:
        for mod,mv in [('CpG o/e (cont.)','cpg_c'),('CGI class','CGI'),('GABPA/YY1 motif','hk_motif')]:
            D['_ix']=D[size+'_c']*D[mv]
            xs=[size+'_c',mv,'_ix']+TE+[b for b in BASE if b!='prom_CpG_oe' or mv!='cpg_c']
            m,n=fit(D,y,xs)
            log(f"   {size:9s} x {mod:16s} n={n}  main {m.params[size+'_c']:+.3f}  interaction {m.params['_ix']:+.3f} [{m.conf_int().loc['_ix',0]:+.3f};{m.conf_int().loc['_ix',1]:+.3f}] p={m.pvalues['_ix']:.1e}")
log("\n  Slopes by class (HS68, l_sum_cc, model-2 covariates):")
for mv,lab in [('CGI','CGI'),('hk_motif','GABPA/YY1')]:
    for v in [0,1]:
        m,n=fit(D[D[mv]==v],'dRNA',['l_sum_cc','ln_win']+TE+BASE)
        log(f"   {lab}={v} n={n}  {fmt(m,'l_sum_cc')}  {fmt(m,'ln_win')}")
D['cpgq']=pd.qcut(D.prom_CpG_oe,4,labels=['Q1 low','Q2','Q3','Q4 high'])
for q,d in D.groupby('cpgq',observed=True):
    m,n=fit(d,'dRNA',['l_sum_cc']+TE+[b for b in BASE if b!='prom_CpG_oe'])
    log(f"   CpG o/e {q:8s} n={n}  {fmt(m,'l_sum_cc')}")

log("\n=== G-id  Identity/pathway confound: Hallmark gene-set fixed effects ===")
H={}
for line in open('_data_local/ext/h.all.v7.0.symbols.gmt'):
    f=line.rstrip('\n').split('\t'); H[f[0].replace('HALLMARK_','')]=set(f[2:])
HS=[]
for k,v in H.items():
    c='H_'+k; D[c]=D.gene_name.isin(v).astype(float)
    if D[c].sum()>=15: HS.append(c)
D['n_hallmark']=D[HS].sum(1); log(f"Hallmark sets with >=15 linked genes: {len(HS)}; genes in >=1 set: {(D.n_hallmark>0).mean():.2f}")
top=D.l_sum_cc>=D.l_sum_cc.quantile(.75)
enr=[(c[2:],D.loc[top,c].mean(),D.loc[~top,c].mean()) for c in HS]
enr=sorted(enr,key=lambda t:-(t[1]+1e-3)/(t[2]+1e-3))[:8]
log("  sets most enriched among top-quartile-contact genes (share top / rest): "+"; ".join(f"{a} {b:.3f}/{c:.3f}" for a,b,c in enr))
for y,lab in YS:
    m0,n=fit(D,y,['l_sum_cc','ln_win']+TE+BASE); m1,_=fit(D,y,['l_sum_cc','ln_win']+TE+BASE+HS)
    log(f"  {lab:10s} without sets: {fmt(m0,'l_sum_cc')} | {fmt(m0,'ln_win')}   R2={m0.rsquared:.3f}")
    log(f"  {'':10s} + {len(HS)} Hallmark FE: {fmt(m1,'l_sum_cc')} | {fmt(m1,'ln_win')}   R2={m1.rsquared:.3f}")
m,n=fit(D[D.n_hallmark==0],'dRNA',['l_sum_cc','ln_win']+TE+BASE); log(f"  HS68, genes in NO Hallmark set (n={n}): {fmt(m,'l_sum_cc')} | {fmt(m,'ln_win')}")
for c in ['H_EPITHELIAL_MESENCHYMAL_TRANSITION','H_TGF_BETA_SIGNALING','H_INTERFERON_ALPHA_RESPONSE','H_TNFA_SIGNALING_VIA_NFKB']:
    if c in HS:
        m,n=fit(D[D[c]==0],'dRNA',['l_sum_cc','ln_win']+TE+BASE); log(f"  HS68, excluding {c[2:]} (n={n}): {fmt(m,'l_sum_cc')}")

log("\n=== G1.2  Saturating multiplicative form ===")
D['P']=np.sqrt(D.prom_K27_UI_bw.clip(lower=0)*D.prom_ATAC_UI_bw.clip(lower=0))+0.05
D['E_cc']=D.sum_cc; D['E_abc']=D.A_T+D.A_N
XC=TE+BASE
def nls(d,y,E,P,groups=None):
    d=d[[y,E]+XC+([P] if P else [])+([groups] if groups else [])].replace([np.inf,-np.inf],np.nan).dropna()
    Y=d[y].values; X=np.column_stack([np.ones(len(d)),d[XC].values]); Ev=d[E].values; Pv=d[P].values if P else np.ones(len(d))
    g=d[groups].values.astype(int) if groups else np.zeros(len(d),int); ng=g.max()+1
    def f(th):
        b=th[:X.shape[1]]; lc=th[X.shape[1]]; kk=1/(1+np.exp(-th[X.shape[1]+1:]))
        r=Ev/(np.exp(lc)*Pv); k=kk[g]
        return X@b+np.log2((1+k*r)/(1+r))-Y
    best=None
    for lc0 in [np.log(np.median(Ev/Pv))+s for s in (-2,0,2)]:
        th0=np.r_[np.linalg.lstsq(X,Y,rcond=None)[0],lc0,np.zeros(ng)]
        r=least_squares(f,th0,method='trf')
        if best is None or r.cost<best.cost: best=r
    rss=2*best.cost; n=len(Y); p=len(best.x)
    kk=1/(1+np.exp(-best.x[X.shape[1]+1:]))
    return dict(n=n,rss=rss,aic=n*np.log(rss/n)+2*p,k=kk,c=np.exp(best.x[X.shape[1]]),p=p)
def ols_aic(d,y,xs):
    d=d[[y]+xs].replace([np.inf,-np.inf],np.nan).dropna(); m=sm.OLS(d[y],sm.add_constant(d[xs])).fit()
    rss=(m.resid**2).sum(); n=len(d); return n*np.log(rss/n)+2*(len(xs)+1), n
for y,lab in YS:
    a_lin,n=ols_aic(D,y,['ln_all']+XC); a_lin2,_=ols_aic(D,y,['l_sum_cc']+XC); a_none,_=ols_aic(D,y,XC)
    r1=nls(D,y,'E_cc','P'); r2=nls(D,y,'E_cc',None); r3=nls(D,y,'E_abc','P')
    log(f"-- {lab} n={n}: AIC covariates only {a_none:.1f} | linear log(1+n) {a_lin:.1f} | linear log contact {a_lin2:.1f}")
    log(f"     saturating, E=contact, P=promoter activity: AIC {r1['aic']:.1f}  k={r1['k'][0]:.3f} (output kept per unit enhancer input; log2 k={np.log2(r1['k'][0]):+.2f})  c={r1['c']:.3g}")
    log(f"     saturating, E=contact, no promoter term:   AIC {r2['aic']:.1f}  k={r2['k'][0]:.3f}")
    log(f"     saturating, E=ABC sum, P=promoter:         AIC {r3['aic']:.1f}  k={r3['k'][0]:.3f}")

log("\n=== G1.3  One global k? (likelihood-ratio test of group-specific k, E=contact, P=promoter) ===")
D['g_T']=(D.n_T>0).astype(int)
D['g_Ebox']=(D.share_Ebox>D.share_Ebox.median()).astype(int)
D['g_AP1']=(D.share_AP1>D.share_AP1.median()).astype(int)
D['g_CGI']=D.CGI.astype(int)
D['g_dT']=(D.dT_dist<D.dT_dist.median()).astype(int)
for y,lab in YS[:1]+YS[3:4]:
    r0=nls(D,y,'E_cc','P')
    for g,glab in [('g_T','has TEAD1 element'),('g_Ebox','E-box share > median'),('g_AP1','AP-1 share > median'),('g_dT','TEAD1 loss > median'),('g_CGI','CGI promoter')]:
        r=nls(D,y,'E_cc','P',groups=g); n=r['n']
        lr=n*np.log(r0['rss']/r['rss']); p=chi2.sf(lr,1)
        log(f"  {lab:8s} {glab:22s} k[0]={r['k'][0]:.3f} k[1]={r['k'][1]:.3f}  LR={lr:.2f} p={p:.2g}")
D.drop(columns=[c for c in D.columns if c.startswith('H_')]+['_ix']).to_csv(OUT+'genes_hyp_batch1.tsv.gz',sep='\t',index=False)
log('\ndone')
