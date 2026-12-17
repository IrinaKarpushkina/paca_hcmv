import pandas as pd
import numpy as np
from scipy import stats

df = pd.read_csv('step00_paper_reproduction/tables/TEAD1_regulatory_landscape_and_regression.tsv', sep='\t')

# Отбираем гены с падением TEAD1 (LFC < -0.3)
subset_all = df[df['tead_lfc'] < -0.3].copy()

# СТРАТИФИКАЦИЯ: оставляем ТОЛЬКО гены, у которых реально есть альтернативные энхансеры
subset_hybrid = subset_all[subset_all['n_non_tead_enh'] > 0].copy()

print(f"Всего генов с падением TEAD1: {len(subset_all)}")
print(f"Из них имеют альтернативные энхансеры (БЕЗ TEAD1): {len(subset_hybrid)}")
print(f"Исключено генов, завязанных только на TEAD1: {len(subset_all) - len(subset_hybrid)}\n")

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
        'Фактор': ['Intercept'] + x_cols,
        'Beta': beta,
        'Std Error': se_beta,
        't-stat': t_stats,
        'p-value': p_vals
    })
    print(f"=== {model_name} (N = {len(data)}, R2 = {r2:.4f}) ===")
    print(res_df.to_string(index=False))
    print()

# Модель 2: Тестируем честный эффект альтернативных энхансеров среди генов, где они реально присутствуют
fit_ols(subset_hybrid, ['tead_lfc', 'n_non_tead_enh'], "МОДЕЛЬ 2: Только гены с альтернативными энхансерами")

# Модель 3: Добавляем учет суммарной потери TEAD1 внутри гибридной группы
fit_ols(subset_hybrid, ['tead_lfc', 'n_non_tead_enh', 'sum_enh_tead_lfc'], "МОДЕЛЬ 3: Полная модель для гибридных генов")
