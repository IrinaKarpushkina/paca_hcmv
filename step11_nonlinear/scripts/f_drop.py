exec(open('e_bench.py').read().split("NH=[")[0])
import pickle; PRED=pickle.load(open('bench_pred.pkl','rb'))
for nm in ['Ridge+splines','Random forest','LightGBM (dart-free, tuned-ish)','MLP (64-32)']:
    row=f"{nm:32s}"
    for gname,g in [('SIZE',SIZE),('contact',['l_sum_cc','l_sumUI']),('COMPOSITION',COMP),('TEAD1 share',['abc_TEAD1_share_HiChIP','lA_T','lA_N']),('TEAD1 loss',['dT_dist','dT_prom','dprom_TEAD1']),('ALL distal',SIZE+COMP+SHAPE+['mean_dAct','sum_w_dAct','dC_gene','frac_retained','log_cc_ratio','dT_dist'])]:
        p=oofm(MODELS[nm],[f for f in B if f not in g]); lo,hi=boot_dr2(Y,PRED[('B',nm)],p,B=400)
        row+=f" | {gname} {r2(Y,PRED[('B',nm)])-r2(Y,p):+.4f}[{lo:+.3f};{hi:+.3f}]"
    print(row,flush=True)
# SHAP-like shape from LightGBM: partial dependence
m=MODELS['LightGBM (dart-free, tuned-ish)']().fit(D[B].values,Y); X=D[B].values
for f in ['l_sum_cc','ln_win','ln_all','lA_N']:
    j=B.index(f); qs=np.nanquantile(D[f],[.05,.25,.5,.75,.95]); v=[]
    for q in qs: Xq=X.copy(); Xq[:,j]=q; v.append(m.predict(Xq).mean())
    v=np.array(v)-v[2]; print(f"PD {f:9s} {np.round(qs,2)} -> {np.round(v,3)}")
