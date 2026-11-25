# Gene-level Hi-C contact change at HiChIP links (links_hic.py) vs the size penalty (model 2 + l_sum_cc, HC3).
import numpy as np, pandas as pd, statsmodels.api as sm
OUT = 'step12_hic_polymer/results/'; LOG = open(OUT + 'report_gene_dH.txt', 'w')
def log(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); LOG.write(s + '\n')
G = pd.read_csv(OUT + 'genes_hic_features.tsv.gz', sep='\t').merge(pd.read_csv(OUT + 'genes_dH_hic.tsv.gz', sep='\t'), on='gene_id', how='left')
BASE = ['logTPM', 'prom_CpG_oe', 'log_len', 'prom_ATAC', 'prom_K27', 'cls']; TE = ['dT_dist', 'dT_prom']
YS = [('dRNA', 'HS68', '72'), ('y_total_72h', 'NHDF tot72', '72'), ('y_total_96h', 'NHDF tot96', '96'), ('y_TT_72h', 'NHDF TT72', '72'), ('y_TT_96h', 'NHDF TT96', '96')]
D = G[G.n_all >= 1]
def f(m, k): ci = m.conf_int().loc[k]; return f"{k} {m.params[k]:+.3f} [{ci[0]:+.3f};{ci[1]:+.3f}] p={m.pvalues[k]:.1e}"
log(f'corr(l_sum_cc, dH_gene_72) {D.l_sum_cc.corr(D.dH_gene_72):+.3f}; corr(dC_gene HiChIP, dH_gene_72) {D.dC_gene.corr(D.dH_gene_72):+.3f}; corr(dH_gene_72, dE1_72) {D.dH_gene_72.corr(D.dE1_72):+.3f}')
for y, lab, t in YS:
    HF = ['E1_mock72', f'dE1_{t}', 'ins_mock', f'dIns_{t}', f'venr{t}']
    for dh in [f'dH_gene_{t}', f'dHoe_gene_{t}']:
        d = D[[y, 'l_sum_cc', 'ln_win', dh, 'dC_gene'] + TE + BASE + HF].replace([np.inf, -np.inf], np.nan).dropna()
        X0 = ['l_sum_cc', 'ln_win'] + TE + BASE
        m0 = sm.OLS(d[y], sm.add_constant(d[X0])).fit(cov_type='HC3')
        m1 = sm.OLS(d[y], sm.add_constant(d[X0 + [dh]])).fit(cov_type='HC3')
        m2 = sm.OLS(d[y], sm.add_constant(d[X0 + [dh, 'dC_gene'] + HF])).fit(cov_type='HC3')
        log(f'{lab:10s} {dh:12s} n={len(d)} l_sum_cc {m0.params.l_sum_cc:+.3f} -> +dH {m1.params.l_sum_cc:+.3f} -> +dH+HiChIP+Hi-C feats {m2.params.l_sum_cc:+.3f} | {f(m1, dh)} | in full model {f(m2, dh)}')
