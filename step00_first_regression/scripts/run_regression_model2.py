import pandas as pd
import numpy as np
from scipy import stats

df = pd.read_csv('step00_paper_reproduction/tables/TEAD1_regulatory_landscape_and_regression.tsv', sep='\t')

# Select the genes with a loss of TEAD1 (LFC < -0.3)
subset_all = df[df['tead_lfc'] < -0.3].copy()

# STRATIFICATION: keep ONLY the genes that actually have alternative enhancers
subset_hybrid = subset_all[subset_all['n_non_tead_enh'] > 0].copy()

print(f"Total genes with a loss of TEAD1: {len(subset_all)}")
print(f"Of these, genes with alternative enhancers (WITHOUT TEAD1): {len(subset_hybrid)}")
print(f"Genes excluded because they depend on TEAD1 alone: {len(subset_all) - len(subset_hybrid)}\n")

def fit_ols(data, x_cols, model_name):
    y = data['log2FoldChange'].values
    X = data[x_cols].values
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
    
    res_df = pd.DataFrame({
        'Factor': ['Intercept'] + x_cols,
        'Beta': beta,
        'Std Error': se_beta,
        't-stat': t_stats,
        'p-value': p_vals
    })
    print(f"=== {model_name} (N = {len(data)}, R2 = {r2:.4f}) ===")
    print(res_df.to_string(index=False))
    print()

# Model 2: test the unbiased effect of the alternative enhancers among the genes where they are actually present
fit_ols(subset_hybrid, ['tead_lfc', 'n_non_tead_enh'], "MODEL 2: Only genes with alternative enhancers")

# Model 3: add the total loss of TEAD1 within the hybrid group
fit_ols(subset_hybrid, ['tead_lfc', 'n_non_tead_enh', 'sum_enh_tead_lfc'], "MODEL 3: Full model for the hybrid genes")
