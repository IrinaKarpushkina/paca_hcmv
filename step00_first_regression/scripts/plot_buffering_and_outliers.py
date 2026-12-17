import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

df = pd.read_csv('step00_paper_reproduction/tables/TEAD1_regulatory_landscape_and_regression.tsv', sep='\t')

# Отбираем гены с реальным падением TEAD1 на промоторе (LFC < -0.5)
subset = df[df['tead_lfc'] < -0.5].copy()

# 1. Ищем гены-исключения (Resilient / Escapees):
# TEAD1 упал сильно (LFC < -1.0), а экспрессия НЕ упала или выросла (RNA LFC >= -0.2)
resilient = subset[(subset['tead_lfc'] < -1.0) & (subset['log2FoldChange'] >= -0.2)].copy()
resilient = resilient.sort_values('log2FoldChange', ascending=False)

print("=== ТОП ГЕНОВ-ИСКЛЮЧЕНИЙ (TEAD1 рухнул, а экспрессия выжила/выросла) ===")
print(resilient[['gene_name', 'log2FoldChange', 'tead_lfc', 'n_non_tead_enh', 'n_tead_enh']].head(12).to_string(index=False))

# 2. Строим двухпанельный график
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6))

# Панель A: Scatter plot
scatter = ax1.scatter(subset['tead_lfc'], subset['log2FoldChange'], 
                      c=subset['n_non_tead_enh'], cmap='viridis', 
                      alpha=0.7, edgecolors='none', s=45)
cbar = plt.colorbar(scatter, ax=ax1)
cbar.set_label('Число активных энхансеров БЕЗ TEAD1', fontsize=10)

ax1.axhline(0, color='gray', linestyle='--', lw=0.8)
ax1.axvline(-1.0, color='gray', linestyle='--', lw=0.8)
ax1.set_xlabel('Дельта TEAD1 на промоторе (ChIP log2FC)', fontsize=11)
ax1.set_ylabel('Изменение экспрессии (RNA log2FC)', fontsize=11)
ax1.set_title('A. Влияние TEAD1 на экспрессию генов\n(Цвет = энхансеры без TEAD1)', fontsize=12, fontweight='bold')

# Подписываем ключевые гены
key_genes = ['FRMD6', 'RASSF2', 'CYR61', 'CAV1', 'DCN', 'TPM1']
for gene in key_genes:
    row = subset[subset['gene_name'] == gene]
    if not row.empty:
        ax1.annotate(gene, (row['tead_lfc'].values[0], row['log2FoldChange'].values[0]),
                     xytext=(6, 6), textcoords='offset points', fontsize=9, fontweight='bold', color='crimson')

# Подписываем топ-3 генов-беглецов
for gene in resilient['gene_name'].head(4):
    row = resilient[resilient['gene_name'] == gene]
    ax1.annotate(f"{gene} (выжил)", (row['tead_lfc'].values[0], row['log2FoldChange'].values[0]),
                 xytext=(6, -10), textcoords='offset points', fontsize=8, fontweight='bold', color='darkgreen')

# Панель B: Боксплот по группам энхансеров
def get_enh_group(n):
    if n == 0: return '0 энхансеров'
    elif n <= 2: return '1-2'
    elif n <= 5: return '3-5'
    else: return '>5 энхансеров'

subset['enh_group'] = subset['n_non_tead_enh'].apply(get_enh_group)
group_order = ['0 энхансеров', '1-2', '3-5', '>5 энхансеров']
box_data = [subset[subset['enh_group'] == grp]['log2FoldChange'].values for grp in group_order]

bp = ax2.boxplot(box_data, labels=group_order, patch_artist=True,
                 boxprops=dict(facecolor='#a8c8e4', color='navy'),
                 medianprops=dict(color='crimson', lw=2))

ax2.axhline(0, color='gray', linestyle='--', lw=0.8)
ax2.set_xlabel('Количество независимых энхансеров (без TEAD1)', fontsize=11)
ax2.set_ylabel('Изменение экспрессии гена (RNA log2FC)', fontsize=11)
ax2.set_title('B. Спасают ли энхансеры от падения?\n(Медиана экспрессии по группам)', fontsize=12, fontweight='bold')

# Добавляем подписи числа генов в группах
for i, grp in enumerate(group_order):
    n_genes = len(subset[subset['enh_group'] == grp])
    ax2.text(i+1, ax2.get_ylim()[0] + 0.5, f'n={n_genes}', ha='center', fontsize=9, color='darkslategray')

plt.tight_layout()
out_fig = 'step00_paper_reproduction/figures/TEAD1_buffering_and_outliers.png'
plt.savefig(out_fig, dpi=300)
print(f"\nГрафик успешно сохранен в: {out_fig}")
