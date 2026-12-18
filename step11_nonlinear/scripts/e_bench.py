import numpy as np, pandas as pd, warnings, time; warnings.filterwarnings('ignore')
from scipy.stats import spearmanr
exec(open('c_models.py').read().split('Y=D.dRNA.values; P={}')[0])
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler, SplineTransformer, PolynomialFeatures
from sklearn.impute import SimpleImputer
from sklearn.linear_model import RidgeCV, ElasticNetCV
from sklearn.ensemble import RandomForestRegressor, ExtraTreesRegressor
from sklearn.svm import SVR
from sklearn.neighbors import KNeighborsRegressor
from sklearn.neural_network import MLPRegressor
import lightgbm as lgb
Y=D.dRNA.values
imp=lambda: SimpleImputer(strategy='median',add_indicator=True)
MODELS={
 'OLS':lambda: make_pipeline(imp(),StandardScaler(),RidgeCV(alphas=[1e-3])),
 'Ridge+splines':lambda: make_pipeline(imp(),StandardScaler(),SplineTransformer(n_knots=5,degree=3),RidgeCV(alphas=np.logspace(-1,3,9))),
 'ElasticNet+pairwise':lambda: make_pipeline(imp(),StandardScaler(),PolynomialFeatures(2,include_bias=False),StandardScaler(),ElasticNetCV(l1_ratio=[.5,.9],alphas=20,cv=3,max_iter=3000,n_jobs=4)),
 'kNN (k=50)':lambda: make_pipeline(imp(),StandardScaler(),KNeighborsRegressor(n_neighbors=50,weights='distance')),
 'SVR (RBF)':lambda: make_pipeline(imp(),StandardScaler(),SVR(C=1.0,epsilon=0.2,gamma='scale')),
 'Random forest':lambda: make_pipeline(imp(),RandomForestRegressor(500,min_samples_leaf=10,max_features=0.33,n_jobs=4,random_state=0)),
 'Extra trees':lambda: make_pipeline(imp(),ExtraTreesRegressor(500,min_samples_leaf=10,max_features=0.5,n_jobs=4,random_state=0)),
 'HistGB (step 11)':lambda: HGB(max_depth=3,learning_rate=0.04,max_iter=600,min_samples_leaf=40,l2_regularization=1.0,early_stopping=True,validation_fraction=0.15,random_state=0),
 'LightGBM (dart-free, tuned-ish)':lambda: lgb.LGBMRegressor(n_estimators=800,learning_rate=0.02,num_leaves=15,min_child_samples=40,subsample=0.8,subsample_freq=1,colsample_bytree=0.6,reg_lambda=5,verbose=-1,n_jobs=4,random_state=0),
 'MLP (64-32)':lambda: make_pipeline(imp(),StandardScaler(),MLPRegressor(hidden_layer_sizes=(64,32),alpha=1.0,learning_rate_init=1e-3,max_iter=400,early_stopping=True,random_state=0)),
}
def oofm(make,fs,y='dRNA'):
    X=D[fs].values; Yv=D[y].values; p=np.full(len(D),np.nan)
    for tr,te_ in folds:
        ok=np.isfinite(Yv[tr]); m=make().fit(X[tr][ok],Yv[tr][ok]); p[te_]=m.predict(X[te_])
    return p
NH=['y_total_72h','y_total_96h','y_TT_72h','y_TT_96h']
rows=[];PRED={}
for fsn,fs in [('A',A),('B',B)]:
    for nm,mk_ in MODELS.items():
        t0=time.time(); p=oofm(mk_,fs); PRED[(fsn,nm)]=p
        r=dict(features=fsn,model=nm,HS68_R2=r2(Y,p),HS68_rho=spearmanr(Y,p,nan_policy='omit')[0])
        for y in NH: r[y+'_rho']=spearmanr(D[y],p,nan_policy='omit')[0]; r[y+'_R2cal']=r2cal(D[y].values,p)
        r['sec']=time.time()-t0; rows.append(r); print(f"{fsn} {nm:32s} R2={r['HS68_R2']:.3f} rho={r['HS68_rho']:.3f} TT72={r['y_TT_72h_rho']:.3f} tot72={r['y_total_72h_rho']:.3f} ({r['sec']:.0f}s)",flush=True)
    # ensemble: average of the best tree model, SVR, MLP, spline ridge
    ens=np.nanmean([PRED[(fsn,k)] for k in ['LightGBM (dart-free, tuned-ish)','SVR (RBF)','MLP (64-32)','Ridge+splines','Random forest']],0)
    r=dict(features=fsn,model='Ensemble (mean of 5)',HS68_R2=r2(Y,ens),HS68_rho=spearmanr(Y,ens)[0])
    for y in NH: r[y+'_rho']=spearmanr(D[y],ens,nan_policy='omit')[0]; r[y+'_R2cal']=r2cal(D[y].values,ens)
    rows.append(r); print(f"{fsn} Ensemble R2={r['HS68_R2']:.3f} TT72={r['y_TT_72h_rho']:.3f}",flush=True)
R=pd.DataFrame(rows); R.to_csv('bench.tsv',sep='\t',index=False)
# bootstrap: best vs HistGB, best vs OLS (set B)
RB=R[R.features=='B'].set_index('model'); best=RB.HS68_R2.idxmax()
for ref in ['OLS','HistGB (step 11)']:
    if best!=ref:
        lo,hi=boot_dr2(Y,PRED[('B',best)] if best!='Ensemble (mean of 5)' else ens,PRED[('B',ref)],B=1000); print(f"best={best} vs {ref}: dR2 CI [{lo:+.3f};{hi:+.3f}]")
import pickle; pickle.dump(PRED,open('bench_pred.pkl','wb'))
