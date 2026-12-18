import pandas as pd
import numpy as np
import subprocess
from scipy import stats


print("=== 1. LOADING THE HiChIP LOOPS (UI) ===")
loops_file = 'step00_paper_reproduction/data/geo/GSE254737_H3K27ac_HiChIP_HS68_UI_pooled.hg19.loops.tsv.gz'
df_loops = pd.read_csv(loops_file, sep='\t')
print(f"Control loops loaded: {len(df_loops):,}")

df_loops['loop_id'] = np.arange(len(df_loops))

# Save the Anchor1 and Anchor2 anchors
a1 = df_loops[['chr1', 's1', 'e1', 'loop_id']].copy()
a2 = df_loops[['chr2', 's2', 'e2', 'loop_id']].copy()

a1.to_csv('step00_paper_reproduction/data/tmp_anchor1.bed', sep='\t', header=False, index=False)
a2.to_csv('step00_paper_reproduction/data/tmp_anchor2.bed', sep='\t', header=False, index=False)

print("=== 2. LINKING THE LOOPS TO PROMOTERS ===")
subprocess.run('bedtools intersect -a step00_paper_reproduction/data/tmp_anchor1.bed -b data/expressed_promoters.bed -wa -wb > step00_paper_reproduction/data/tmp_a1_prom.bed', shell=True, check=True)
subprocess.run('bedtools intersect -a step00_paper_reproduction/data/tmp_anchor2.bed -b data/expressed_promoters.bed -wa -wb > step00_paper_reproduction/data/tmp_a2_prom.bed', shell=True, check=True)

p1 = pd.read_csv('step00_paper_reproduction/data/tmp_a1_prom.bed', sep='\t', header=None, usecols=[3, 7], names=['loop_id', 'gene'])
p2 = pd.read_csv('step00_paper_reproduction/data/tmp_a2_prom.bed', sep='\t', header=None, usecols=[3, 7], names=['loop_id', 'gene'])

prom_a1 = pd.merge(p1, a2, on='loop_id').rename(columns={'chr2':'e_chr', 's2':'e_start', 'e2':'e_end'})
prom_a2 = pd.merge(p2, a1, on='loop_id').rename(columns={'chr1':'e_chr', 's1':'e_start', 'e1':'e_end'})

gene_enh = pd.concat([prom_a1, prom_a2], ignore_index=True)[['gene', 'loop_id', 'e_chr', 'e_start', 'e_end']].dropna().drop_duplicates()
gene_enh['e_start'] = gene_enh['e_start'].astype(int)
gene_enh['e_end'] = gene_enh['e_end'].astype(int)
print(f"Promoter-distal element contacts linked: {len(gene_enh):,}")

gene_enh[['e_chr', 'e_start', 'e_end', 'loop_id']].to_csv('step00_paper_reproduction/data/tmp_distal.bed', sep='\t', header=False, index=False)

print("=== 3. ANNOTATION: TEAD1+ vs TEAD1- ENHANCERS ===")
subprocess.run('bedtools intersect -a step00_paper_reproduction/data/tmp_distal.bed -b step00_paper_reproduction/data/TEAD1_diff_binding.bed -wa -wb > step00_paper_reproduction/data/tmp_enh_tead.bed', shell=True, check=True)

tead_hits = pd.read_csv('step00_paper_reproduction/data/tmp_enh_tead.bed', sep='\t', header=None, usecols=[3, 7], names=['loop_id', 'enh_tead_lfc'])
tead_loop_agg = tead_hits.groupby('loop_id')['enh_tead_lfc'].mean().reset_index()

gene_enh = pd.merge(gene_enh, tead_loop_agg, on='loop_id', how='left')
gene_enh['has_tead'] = gene_enh['enh_tead_lfc'].notna()

arch = gene_enh.groupby('gene').agg(
    n_total_enh=('loop_id', 'nunique'),
    n_tead_enh=('has_tead', lambda x: x.sum()),
    n_non_tead_enh=('has_tead', lambda x: (~x).sum()),
    sum_enh_tead_lfc=('enh_tead_lfc', lambda x: x.sum(skipna=True))
).reset_index()

print("=== 4. MERGING INTO THE FINAL TABLE ===")
clusters = pd.read_csv('step00_paper_reproduction/tables/Phase2_TEAD1_Promoters_Clustered.tsv', sep='\t')
final_df = pd.merge(clusters, arch, left_on='gene_name', right_on='gene', how='left').fillna({
    'n_total_enh': 0, 'n_tead_enh': 0, 'n_non_tead_enh': 0, 'sum_enh_tead_lfc': 0
})

out_table = 'step00_paper_reproduction/tables/TEAD1_regulatory_landscape_and_regression.tsv'
final_df.to_csv(out_table, sep='\t', index=False)
print(f"Table saved successfully: {out_table}")

print("\n=== 5. LINEAR REGRESSION: DO ENHANCERS PROTECT THE GENE? ===")
subset = final_df[final_df['tead_lfc'] < -0.3].copy()
y = subset['log2FoldChange'].values

X_vars = ['tead_lfc', 'n_non_tead_enh', 'n_tead_enh', 'sum_enh_tead_lfc']
X = subset[X_vars].values
X = np.column_stack([np.ones(len(X)), X])

beta, residuals, rank, s = np.linalg.lstsq(X, y, rcond=None)
y_pred = X @ beta
ss_tot = np.sum((y - np.mean(y))**2)
ss_res = np.sum((y - y_pred)**2)
r2 = 1 - ss_res / ss_tot

dof = len(y) - X.shape[1]
sigma2 = ss_res / dof
cov_beta = sigma2 * np.linalg.inv(X.T @ X)
se_beta = np.sqrt(np.diagonal(cov_beta))
t_stats = beta / se_beta
p_vals = 2 * (1 - stats.t.cdf(np.abs(t_stats), df=dof))

summary = pd.DataFrame({
    'Factor': ['Intercept (constant)', 'TEAD1 delta at the promoter', 'Number of enhancers WITHOUT TEAD1 (Q4)', 'Number of enhancers WITH TEAD1', 'Total TEAD1 loss across the enhancers (Vadim)'],
    'Beta (coefficient)': beta,
    'Std Error': se_beta,
    't-stat': t_stats,
    'p-value': p_vals
})

print(f"Number of genes analysed: {len(subset)}")
print(f"Model R-squared: {r2:.4f}\n")
print(summary.to_string(index=False))

for f in ['tmp_anchor1.bed', 'tmp_anchor2.bed', 'tmp_a1_prom.bed', 'tmp_a2_prom.bed', 'tmp_distal.bed', 'tmp_enh_tead.bed']:
    try: subprocess.run(f'rm step00_paper_reproduction/data/{f}', shell=True)
    except: pass
print("\nALL COMPUTATIONS COMPLETED SUCCESSFULLY!")
