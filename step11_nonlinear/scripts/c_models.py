import numpy as np, pandas as pd, warnings; warnings.filterwarnings('ignore')
from scipy.stats import spearmanr
from sklearn.model_selection import GroupKFold
from sklearn.linear_model import LinearRegression
from sklearn.ensemble import HistGradientBoostingRegressor as HGB
from pygam import LinearGAM, s, te, l
D=pd.read_csv("D.tsv.gz",sep="\t"); D=D[np.isfinite(D.dRNA)].reset_index(drop=True)
D['l_mean_dist']=np.log(D.mean_dist); D['nb_200kb']=D.nb_200kb.fillna(0)
SIZE=['ln_all','ln_win','l_sum_cc','l_sumUI']
COMP=['abc_TEAD1_share_HiChIP','lA_T','lA_N','share_AP1','share_Ebox','mean_GC','mean_CpG']
SHAPE=['l_max_act','l_mean_act','share_max','l_mean_dist','nb_200kb','nb_1Mb']
PROM=['logTPM','prom_CpG_oe','prom_GC','log_len','log_exons','prom_ATAC','prom_K27','prom_T','cls']
CHG=['dT_dist','dT_prom','dprom_ATAC','dprom_K27','dprom_TEAD1','mean_dAct','sum_w_dAct','dC_gene','frac_retained','log_cc_ratio']
A=SIZE+COMP+SHAPE+PROM; B=A+CHG
for c in B: D[c]=D[c].replace([np.inf,-np.inf],np.nan)
print("genes:",len(D))
grp=D.chr.values; folds=list(GroupKFold(n_splits=6).split(D,D.dRNA,grp))
def mat(fs,tr):
    X=D[fs].copy()
    for c in fs:
        if X[c].isna().any(): X[c+'_na']=X[c].isna().astype(float); X[c]=X[c].fillna(X.loc[tr,c].median() if tr is not None else X[c].median())
    return X.values
def oof(fs,kind,y='dRNA',ytest=None):
    """train on y over train chromosomes, predict held-out chromosomes; returns oof predictions"""
    pred=np.full(len(D),np.nan); Y=D[y].values
    for tr,te_ in folds:
        if kind=='ols':
            X=mat(fs,D.index[tr]); ok=np.isfinite(Y[tr]); m=LinearRegression().fit(X[tr][ok],Y[tr][ok])
        else:
            X=D[fs].values; ok=np.isfinite(Y[tr])
            m=HGB(max_depth=3,learning_rate=0.04,max_iter=600,min_samples_leaf=40,l2_regularization=1.0,early_stopping=True,validation_fraction=0.15,random_state=0).fit(X[tr][ok],Y[tr][ok])
        pred[te_]=m.predict(X[te_])
    return pred
def r2(y,p): ok=np.isfinite(y)&np.isfinite(p); y,p=y[ok],p[ok]; return 1-((y-p)**2).sum()/((y-y.mean())**2).sum()
def r2cal(y,p): ok=np.isfinite(y)&np.isfinite(p); c=np.polyfit(p[ok],y[ok],1); return r2(y,np.polyval(c,p))
chroms=np.unique(grp); rng=np.random.default_rng(1)
def boot_dr2(y,p_full,p_red,B=1000,cal=False):
    f=r2cal if cal else r2; vals=[]
    idx={c:np.where(grp==c)[0] for c in chroms}
    for _ in range(B):
        ii=np.concatenate([idx[c] for c in rng.choice(chroms,len(chroms))]); vals.append(f(y[ii],p_full[ii])-f(y[ii],p_red[ii]))
    return np.percentile(vals,[2.5,97.5])
Y=D.dRNA.values; P={}
print("\n1. HS68 dRNA, chromosome-blocked 6-fold CV (out-of-fold R2, Spearman)")
M2=['ln_all','dT_dist','dT_prom','logTPM','prom_CpG_oe','log_len','prom_ATAC','prom_K27','cls']
for nm,fs in [('model2',M2),('A',A),('B',B)]:
    for k in ['ols','gbm']:
        P[(nm,k)]=oof(fs,k); print(f"  {nm:7s} {k} R2={r2(Y,P[(nm,k)]):.3f} rho={spearmanr(Y,P[(nm,k)],nan_policy='omit')[0]:.3f}")
lo,hi=boot_dr2(Y,P[('B','gbm')],P[('B','ols')]); print(f"  gbm-ols gain (B) = {r2(Y,P[('B','gbm')])-r2(Y,P[('B','ols')]):+.3f} [chrom bootstrap {lo:+.3f};{hi:+.3f}]")
print("\n2. Drop-group tests, set B (out-of-fold R2 loss, chromosome-bootstrap 95% CI)")
for gname,g in [('SIZE all',SIZE),('HiChIP count',['ln_all']),('contact sum',['l_sum_cc','l_sumUI']),('window count',['ln_win']),('COMPOSITION',COMP),('TEAD1 share',['abc_TEAD1_share_HiChIP','lA_T','lA_N']),('TEAD1 loss',['dT_dist','dT_prom','dprom_TEAD1']),('contact change',['dC_gene','frac_retained','log_cc_ratio']),('element dAct',['mean_dAct','sum_w_dAct'])]:
    fs=[f for f in B if f not in g]; row=f"  drop {gname:14s}"
    for k in ['ols','gbm']:
        pr=oof(fs,k); lo,hi=boot_dr2(Y,P[('B',k)],pr,B=500); row+=f"  {k} {r2(Y,P[('B',k)])-r2(Y,pr):+.4f}[{lo:+.4f};{hi:+.4f}]"
    print(row)
print("\n3. Leakage-free transfer: train HS68 on train chromosomes, predict NHDF on held-out chromosomes")
for y in ['y_total_72h','y_total_96h','y_TT_72h','y_TT_96h']:
    yy=D[y].values; row=f"  {y:12s}"
    for nm in ['model2','A','B']:
        for k in ['ols','gbm']:
            p=P[(nm,k)]; row+=f" {nm}-{k} {spearmanr(yy,p,nan_policy='omit')[0]:.3f}({r2cal(yy,p):.3f})"
    ps=oof(B,'gbm',y=y); row+=f" | NHDF-self gbm {spearmanr(yy,ps,nan_policy='omit')[0]:.3f}({r2(yy,ps):.3f})"
    lo,hi=boot_dr2(yy,P[('B','gbm')],P[('model2','ols')],B=500,cal=True); row+=f" | B-gbm vs model2 dR2 [{lo:+.3f};{hi:+.3f}]"
    print(row)
print("   reference: HS68 dRNA itself as predictor of NHDF:", " ".join(f"{y}:{spearmanr(D[y],Y,nan_policy='omit')[0]:.3f}({r2cal(D[y].values,Y):.3f})" for y in ['y_total_72h','y_TT_72h']))
print("\n4. GAM (HS68): shapes and interactions for the hypotheses")
G=D[['dRNA','ln_win','l_sum_cc','ln_all','dT_dist','lA_N','lA_T','logTPM','prom_CpG_oe','log_len','prom_ATAC','prom_K27','dT_prom']].dropna()
Xg=G.drop(columns='dRNA').values; yg=G.dRNA.values
cols=list(G.columns[1:]); ix={c:i for i,c in enumerate(cols)}
base_terms=s(ix['logTPM'])+s(ix['prom_CpG_oe'])+s(ix['log_len'])+s(ix['prom_ATAC'])+s(ix['prom_K27'])+s(ix['dT_prom'])
g1=LinearGAM(s(ix['ln_win'])+s(ix['l_sum_cc'])+s(ix['ln_all'])+s(ix['dT_dist'])+s(ix['lA_N'])+s(ix['lA_T'])+base_terms).gridsearch(Xg,yg,progress=False)
g2=LinearGAM(te(ix['ln_win'],ix['l_sum_cc'])+s(ix['ln_all'])+te(ix['dT_dist'],ix['lA_N'])+s(ix['lA_T'])+base_terms).gridsearch(Xg,yg,progress=False)
print(f"  additive GAM: n={len(G)} pseudoR2={g1.statistics_['pseudo_r2']['explained_deviance']:.3f} AIC={g1.statistics_['AIC']:.0f}")
print(f"  with te(count,contact)+te(TEAD1 loss, alt landscape): pseudoR2={g2.statistics_['pseudo_r2']['explained_deviance']:.3f} AIC={g2.statistics_['AIC']:.0f}")
ps=g1.statistics_['p_values']
for i,c in enumerate(['ln_win','l_sum_cc','ln_all','dT_dist','lA_N','lA_T']):
    XX=g1.generate_X_grid(term=i,n=5,percentiles=(5,95)) if False else None
    grid=np.quantile(G[c],[.05,.25,.5,.75,.95]); Xm=np.tile(np.median(Xg,0),(5,1)); Xm[:,ix[c]]=grid
    pdv=g1.partial_dependence(term=i,X=Xm); print(f"  s({c:8s}) p={ps[i]:.1e}  q05..q95 {np.round(grid,2)} -> {np.round(pdv-pdv[2],3)}")
# buffering surface: effect of dT_dist from q75 (-0.97) to q25 (-1.84) at small vs large alt landscape
for alt in np.quantile(G.lA_N,[.1,.5,.9]):
    Xm=np.tile(np.median(Xg,0),(2,1)); Xm[:,ix['lA_N']]=alt; Xm[0,ix['dT_dist']]=-0.97; Xm[1,ix['dT_dist']]=-1.84
    p=g2.predict(Xm); print(f"  te(dT_dist,lA_N): lA_N={alt:.2f}: dRNA change for TEAD1 loss q75->q25 = {p[1]-p[0]:+.3f}")
for cc in np.quantile(G.l_sum_cc,[.1,.5,.9]):
    Xm=np.tile(np.median(Xg,0),(2,1)); Xm[:,ix['l_sum_cc']]=cc; Xm[0,ix['ln_win']]=np.quantile(G.ln_win,.25); Xm[1,ix['ln_win']]=np.quantile(G.ln_win,.9)
    p=g2.predict(Xm); print(f"  te(ln_win,l_sum_cc): contact={cc:.2f}: window count q25->q90 = {p[1]-p[0]:+.3f}")
