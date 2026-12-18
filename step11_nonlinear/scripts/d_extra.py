exec(open('c_models.py').read().split('Y=D.dRNA.values; P={}')[0])
Y=D.dRNA.values
PROMCHG=PROM+['dT_prom','dprom_ATAC','dprom_K27','dprom_TEAD1']
for nm,fs in [('promoter+expr only',PROM),('promoter+its changes',PROMCHG),('B',B)]:
    for k in ['ols','gbm']:
        p=oof(fs,k); print(f"{nm:22s} {k} R2={r2(Y,p):.3f}", " NHDF TT72 rho=%.3f"%spearmanr(D.y_TT_72h,p,nan_policy='omit')[0])
