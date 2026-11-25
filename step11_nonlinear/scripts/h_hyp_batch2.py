#!/usr/bin/env python3
"""Step 11, hypotheses batch 2 (run from repo root).
 G7.1 composite TEAD+AP-1 elements WITHOUT a TEAD1 peak behave like TEAD1 elements (Zanconato 2015); pure AP-1 elements are stable
 G7.2 continuous TEAD1 signal / continuous TEAD1 loss instead of the peak threshold: does composition then matter for the gene?
Motif scan re-implements Vadim's step-5 scanner (same HOMER matrices, centre +-150 bp) without touching step-5 outputs.
"""
import numpy as np, pandas as pd, statsmodels.api as sm, twobitreader, pyBigWig
from pathlib import Path
from sklearn.model_selection import GroupKFold
from sklearn.ensemble import HistGradientBoostingRegressor as HGB
from sklearn.linear_model import LinearRegression
R=Path('.'); OUT=R/'step11_nonlinear/results'; CACHE=R/'_data_local/cache'; CACHE.mkdir(exist_ok=True)
LOG=open(OUT/'report_hyp_batch2.txt','w')
def log(*a):
    s=' '.join(str(x) for x in a); print(s,flush=True); LOG.write(s+'\n')
def fit(d,y,xs):
    d=d[[y]+xs].replace([np.inf,-np.inf],np.nan).dropna()
    return sm.OLS(d[y],sm.add_constant(d[xs].astype(float))).fit(cov_type='HC3'),len(d)
def fmt(m,k): ci=m.conf_int().loc[k]; return f"{k} {m.params[k]:+.3f} [{ci[0]:+.3f};{ci[1]:+.3f}] p={m.pvalues[k]:.1e}"
X=pd.read_csv('vadim_step4_nontead1_elements/results/elements_annotated.tsv.gz',sep='\t')
X=X[X.active].reset_index(drop=True); X['mid']=(X.start+X.end)//2
log(f"active distal elements: {len(X)}; TEAD1 peak {X.TEAD1_peak.mean():.2f}; HiChIP-linked {X.linked.mean():.2f}")
# ---------------- motif scan (cached)
MF=CACHE/'element_motifs_step11.tsv.gz'
MOTIFS=['TEAD','TEAD1','AP1','FRA1','ATF3','TWIST','TCF4','CEBP']
if MF.exists(): M=pd.read_csv(MF,sep='\t')
else:
    def read_motif(fn):
        L=open(fn).read().strip().split('\n'); thr=float(L[0].split('\t')[2])
        P=np.array([[float(v) for v in l.split()] for l in L[1:]]); P=P/P.sum(1,keepdims=True)
        return np.log(np.maximum(P,1e-3)/0.25),thr
    def scan(codes,LO,thr):
        w=LO.shape[0]; Lq=codes.shape[1]; LOx=np.vstack([LO.T,np.full((1,w),-10.)]); rc=LO[::-1,::-1]; RCx=np.vstack([rc.T,np.full((1,w),-10.)])
        best=np.full(codes.shape[0],-np.inf)
        for Mx in (LOx,RCx):
            sc=np.zeros((codes.shape[0],Lq-w+1))
            for j in range(w): sc+=Mx[codes[:,j:Lq-w+1+j],j]
            best=np.maximum(best,sc.max(1))
        return best>=thr
    tb=twobitreader.TwoBitFile('_data_local/bw/hg19.2bit'); lut=np.full(256,4,np.uint8)
    for i,b in enumerate('ACGT'): lut[ord(b)]=i; lut[ord(b.lower())]=i
    seqs=[np.frombuffer(tb[r.chr][r.mid-150:r.mid+150].upper().encode(),np.uint8) for r in X.itertuples()]
    codes=lut[np.vstack(seqs)]; M=pd.DataFrame({'element_id':X.element_id})
    for m in MOTIFS:
        LO,thr=read_motif(f'vadim_step5_ebox_program/scripts/motifs/{m}.motif')
        M[m]=np.concatenate([scan(codes[i:i+2000],LO,thr) for i in range(0,len(codes),2000)]).astype(int)
    M.to_csv(MF,sep='\t',index=False)
X=X.merge(M,on='element_id')
X['TEADany']=((X.TEAD+X.TEAD1)>0).astype(int); X['AP1any']=((X.AP1+X.FRA1+X.ATF3)>0).astype(int)
log("motif frequency (TEAD1-peak / non-peak): "+"; ".join(f"{m} {X.loc[X.TEAD1_peak,m].mean():.2f}/{X.loc[~X.TEAD1_peak,m].mean():.2f}" for m in ['TEADany','AP1any','TWIST','TCF4']))
# ---------------- continuous TEAD1 signal UI/HCMV (cached)
TF=CACHE/'element_TEAD1_cont_step11.tsv.gz'
if TF.exists(): T=pd.read_csv(TF,sep='\t')
else:
    bws={k:pyBigWig.open(f'_data_local/bw/{f}') for k,f in [('UI1','GSM8056995_TEAD1_ChIP_HS68_UI_rep1.hg19.bw'),('UI2','GSM8056996_TEAD1_ChIP_HS68_UI_rep2.hg19.bw'),('HC1','GSM8056997_TEAD1_ChIP_HS68_HCMV_rep1.hg19.bw'),('HC2','GSM8056998_TEAD1_ChIP_HS68_HCMV_rep2.hg19.bw')]}
    T=pd.DataFrame({'element_id':X.element_id})
    for k,b in bws.items():
        T[k]=[ (b.stats(r.chr,int(r.mid-250),int(r.mid+250))[0] or 0.0) for r in X.itertuples()]
    T.to_csv(TF,sep='\t',index=False)
X=X.merge(T,on='element_id')
ps=0.02
X['T_UI']=(X.UI1+X.UI2)/2; X['T_HC']=(X.HC1+X.HC2)/2
X['lT_UI']=np.log2(X.T_UI+ps); X['dT_cont']=np.log2((X.T_HC+ps)/(X.T_UI+ps))
X['dT_cont_r1']=np.log2((X.HC1+ps)/(X.UI1+ps)); X['dT_cont_r2']=np.log2((X.HC2+ps)/(X.UI2+ps))
log(f"continuous TEAD1 (±250 bp): rho(dT_cont, DiffBind dT) on peak elements = {X.loc[X.TEAD1_peak,['dT_cont','dT']].corr('spearman').iloc[0,1]:.2f}; "
    f"replicate agreement of dT_cont r = {X[['dT_cont_r1','dT_cont_r2']].corr().iloc[0,1]:.2f}")
X['T_dec']=pd.qcut(X.lT_UI.rank(method='first'),10,labels=False)
log("median dT_cont and dAct by decile of UI TEAD1 signal (non-peak elements in deciles 1-9 show the sub-threshold continuum):")
log(X.groupby('T_dec').agg(peak_share=('TEAD1_peak','mean'),dT_cont=('dT_cont','median'),dAct=('dAct','median'),n=('dAct','size')).round(3).to_string())
# ---------------- G7.1 element classes
def ecl(r):
    if r.TEAD1_peak: return '1 TEAD1 peak'
    if r.TEADany and r.AP1any: return '2 composite TEAD+AP-1 (no peak)'
    if r.TEADany: return '3 TEAD motif only (no peak)'
    if r.AP1any: return '4 AP-1 only (no peak)'
    return '5 neither (ref)'
X['cl']=X.apply(ecl,axis=1)
log("\n=== G7.1 element activity change by class (all active elements; medians) ===")
log(X.groupby('cl').agg(n=('dAct','size'),dAct=('dAct','median'),dK27=('dK27','median'),dATAC=('dATAC','median'),dT_cont=('dT_cont','median'),lT_UI=('lT_UI','median')).round(3).to_string())
X['GC']=pd.read_csv('vadim_step9_contact_vs_mark/results/elements_with_composition.tsv.gz',sep='\t').set_index('element_id').GC_full.reindex(X.element_id).values
X['GC2']=X.GC**2
for c in sorted(X.cl.unique())[:-1]: X['c_'+c[0]]=(X.cl==c).astype(int)
CL=['c_1','c_2','c_3','c_4']; ADJ=['GC','GC2','logATAC','logK27']
for y in ['dAct','dK27','dATAC','dT_cont']:
    m,n=fit(X,y,CL+ADJ); log(f"  {y:7s} (n={n}) vs 'neither', adj GC,GC²,baseline: "+" | ".join(f"{k}:{m.params[k]:+.3f}[{m.conf_int().loc[k,0]:+.2f};{m.conf_int().loc[k,1]:+.2f}]" for k in CL))
m,n=fit(X,'dAct',CL+ADJ+['lT_UI']); log(f"  dAct + continuous UI TEAD1 signal: "+" | ".join(f"{k}:{m.params[k]:+.3f}" for k in CL)+f" | {fmt(m,'lT_UI')}")
m,n=fit(X,'dAct',CL+ADJ+['dT_cont']); log(f"  dAct + continuous TEAD1 loss:      "+" | ".join(f"{k}:{m.params[k]:+.3f}" for k in CL)+f" | {fmt(m,'dT_cont')}")
# does the composite class differ from TEAD1-peak? Wald test
m,n=fit(X,'dAct',CL+ADJ); w=m.t_test('c_1 - c_2 = 0'); log(f"  dAct: TEAD1-peak minus composite = {float(np.squeeze(w.effect)):+.3f}, p={float(np.squeeze(w.pvalue)):.1e}")
w=m.t_test('c_4 = 0'); log(f"  dAct: AP-1-only vs neither = {float(np.squeeze(w.effect)):+.3f}, p={float(np.squeeze(w.pvalue)):.1e}")
# ---------------- G7.2 gene level with continuous composition
L=pd.read_csv('vadim_step1_distal_landscape/results/element_gene_links.tsv.gz',sep='\t'); L=L[L.link=='HiChIP']
L=L.merge(X[['element_id','lT_UI','dT_cont','cl','TEADany','AP1any','dAct']],on='element_id',how='inner')
L['w']=L.abc_fraction.fillna(0)+1e-9
def agg(g):
    w=g.w.values; return pd.Series({'cT_load':np.average(g.lT_UI,weights=w),'cT_loss':np.average(g.dT_cont,weights=w),
        'sh_comp':np.average((g.cl.str[0]=='2'),weights=w),'sh_TEADmotif':np.average(g.TEADany,weights=w),'sh_AP1':np.average(g.AP1any,weights=w),
        'sh_peak':np.average((g.cl.str[0]=='1'),weights=w),'n_el_l':len(g)})
A=L.groupby('gene_id').apply(agg).reset_index()
G=pd.read_csv('vadim_step9_contact_vs_mark/results/genes_contact.tsv.gz',sep='\t')
for c in ['dT_dist','dT_prom','cls']: G[c]=G[c].fillna(0)
G['ln_win']=np.log1p(G.n_distal_win)
D=G[np.isfinite(G.dRNA)&(G.n_all>=1)].merge(A,on='gene_id',how='left')
BASE=['logTPM','prom_CpG_oe','log_len','prom_ATAC','prom_K27','cls']; SIZE=['l_sum_cc','ln_win']
log(f"\n=== G7.2 gene level (n genes with aggregates {D.cT_load.notna().sum()}) ===")
log("  correlations: "+", ".join(f"{a}~{b} {D[[a,b]].corr('spearman').iloc[0,1]:+.2f}" for a,b in [('cT_load','abc_TEAD1_share_HiChIP'),('cT_loss','dT_dist'),('sh_comp','sh_peak'),('cT_load','l_sum_cc')]))
YS=[('dRNA','HS68'),('y_total_72h','NHDF tot72'),('y_TT_72h','NHDF TT72'),('y_TT_96h','NHDF TT96')]
for y,lab in YS:
    m0,n=fit(D,y,SIZE+['dT_dist','dT_prom']+BASE)
    m1,_=fit(D,y,SIZE+['dT_prom','cT_loss','cT_load','sh_comp','sh_AP1']+BASE)
    m2,_=fit(D,y,SIZE+['dT_dist','dT_prom','abc_TEAD1_share_HiChIP']+BASE)
    log(f"-- {lab} n={n}")
    log(f"   peak-based (model 2 style): {fmt(m0,'l_sum_cc')} | {fmt(m0,'dT_dist')}  R2={m0.rsquared:.4f}")
    log(f"   + binary TEAD1 share:       {fmt(m2,'abc_TEAD1_share_HiChIP')}  R2={m2.rsquared:.4f}")
    log(f"   continuous composition:     {fmt(m1,'l_sum_cc')} | {fmt(m1,'cT_loss')} | {fmt(m1,'cT_load')} | {fmt(m1,'sh_comp')} | {fmt(m1,'sh_AP1')}  R2={m1.rsquared:.4f}")
# CV: does continuous composition add out-of-sample skill beyond size + covariates?
F0=SIZE+['dT_dist','dT_prom']+BASE+['l_max_act','l_mean_act','share_max','lA_T','lA_N']
F1=F0+['cT_load','cT_loss','sh_comp','sh_TEADmotif','sh_AP1']
D=D.reset_index(drop=True); folds=list(GroupKFold(6).split(D,D.dRNA,D.chr))
def cvr2(fs,kind,y='dRNA'):
    Xv=D[fs].replace([np.inf,-np.inf],np.nan); Yv=D[y].values; p=np.full(len(D),np.nan)
    for tr,te in folds:
        ok=np.isfinite(Yv[tr])
        if kind=='ols':
            med=Xv.iloc[tr].median(); Xi=Xv.fillna(med).values; m=LinearRegression().fit(Xi[tr][ok],Yv[tr][ok]); p[te]=m.predict(Xi[te])
        else:
            m=HGB(max_depth=3,learning_rate=0.04,max_iter=600,min_samples_leaf=40,l2_regularization=1.0,early_stopping=True,validation_fraction=0.15,random_state=0).fit(Xv.values[tr][ok],Yv[tr][ok]); p[te]=m.predict(Xv.values[te])
    ok=np.isfinite(Yv)&np.isfinite(p); y_,p_=Yv[ok],p[ok]; return 1-((y_-p_)**2).sum()/((y_-y_.mean())**2).sum(), p
log("\n  chromosome-blocked CV R2, base (size+covariates+activity shape) vs + continuous composition:")
chroms=D.chr.unique(); rng=np.random.default_rng(3); idx={c:np.where(D.chr.values==c)[0] for c in chroms}
for y,lab in [('dRNA','HS68'),('y_TT_72h','NHDF TT72 (trained on NHDF, same features)')]:
    for k in ['ols','gbm']:
        r0,p0=cvr2(F0,k,y); r1,p1=cvr2(F1,k,y); Y=D[y].values
        bs=[]
        for _ in range(500):
            ii=np.concatenate([idx[c] for c in rng.choice(chroms,len(chroms))]); ok=np.isfinite(Y[ii])&np.isfinite(p0[ii])
            yy,a,b=Y[ii][ok],p0[ii][ok],p1[ii][ok]; v=((yy-yy.mean())**2).sum(); bs.append(((yy-a)**2).sum()/v-((yy-b)**2).sum()/v)
        log(f"   {lab:40s} {k}: {r0:.4f} -> {r1:.4f}  dR2 {r1-r0:+.4f} [{np.percentile(bs,2.5):+.4f};{np.percentile(bs,97.5):+.4f}]")
log('\ndone')
