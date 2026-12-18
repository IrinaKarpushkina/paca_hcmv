import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

df = pd.read_csv('step00_paper_reproduction/tables/TEAD1_regulatory_landscape_and_regression.tsv', sep='\t')

# Select the genes with a real loss of TEAD1 at the promoter (LFC < -0.5)
subset = df[df['tead_lfc'] < -0.5].copy()

# 1. Look for the exception genes (Resilient / Escapees):
# TEAD1 dropped strongly (LFC < -1.0), while expression did NOT drop or even rose (RNA LFC >= -0.2)
resilient = subset[(subset['tead_lfc'] < -1.0) & (subset['log2FoldChange'] >= -0.2)].copy()
resilient = resilient.sort_values('log2FoldChange', ascending=False)

print("=== TOP EXCEPTION GENES (TEAD1 collapsed, yet expression survived/rose) ===")
print(resilient[['gene_name', 'log2FoldChange', 'tead_lfc', 'n_non_tead_enh', 'n_tead_enh']].head(12).to_string(index=False))

# 2. Build the two-panel figure
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(15, 6))

# Panel A: Scatter plot
scatter = ax1.scatter(subset['tead_lfc'], subset['log2FoldChange'], 
                      c=subset['n_non_tead_enh'], cmap='viridis', 
                      alpha=0.7, edgecolors='none', s=45)
cbar = plt.colorbar(scatter, ax=ax1)
cbar.set_label('Number of active enhancers WITHOUT TEAD1', fontsize=10)

ax1.axhline(0, color='gray', linestyle='--', lw=0.8)
ax1.axvline(-1.0, color='gray', linestyle='--', lw=0.8)
ax1.set_xlabel('TEAD1 change at the promoter (ChIP log2FC)', fontsize=11)
ax1.set_ylabel('Change in expression (RNA log2FC)', fontsize=11)
ax1.set_title('A. Effect of TEAD1 on gene expression\n(Colour = enhancers without TEAD1)', fontsize=12, fontweight='bold')

# Label the key genes
key_genes = ['FRMD6', 'RASSF2', 'CYR61', 'CAV1', 'DCN', 'TPM1']
for gene in key_genes:
    row = subset[subset['gene_name'] == gene]
    if not row.empty:
        ax1.annotate(gene, (row['tead_lfc'].values[0], row['log2FoldChange'].values[0]),
                     xytext=(6, 6), textcoords='offset points', fontsize=9, fontweight='bold', color='crimson')

# Label the top-3 escapee genes
for gene in resilient['gene_name'].head(4):
    row = resilient[resilient['gene_name'] == gene]
    ax1.annotate(f"{gene} (survived)", (row['tead_lfc'].values[0], row['log2FoldChange'].values[0]),
                 xytext=(6, -10), textcoords='offset points', fontsize=8, fontweight='bold', color='darkgreen')

# Panel B: Box plot by enhancer group
def get_enh_group(n):
    if n == 0: return '0 enhancers'
    elif n <= 2: return '1-2'
    elif n <= 5: return '3-5'
    else: return '>5 enhancers'

subset['enh_group'] = subset['n_non_tead_enh'].apply(get_enh_group)
group_order = ['0 enhancers', '1-2', '3-5', '>5 enhancers']
box_data = [subset[subset['enh_group'] == grp]['log2FoldChange'].values for grp in group_order]

bp = ax2.boxplot(box_data, labels=group_order, patch_artist=True,
                 boxprops=dict(facecolor='#a8c8e4', color='navy'),
                 medianprops=dict(color='crimson', lw=2))

ax2.axhline(0, color='gray', linestyle='--', lw=0.8)
ax2.set_xlabel('Number of independent enhancers (without TEAD1)', fontsize=11)
ax2.set_ylabel('Change in gene expression (RNA log2FC)', fontsize=11)
ax2.set_title('B. Do enhancers rescue genes from the drop?\n(Median expression per group)', fontsize=12, fontweight='bold')

# Add labels with the number of genes in each group
for i, grp in enumerate(group_order):
    n_genes = len(subset[subset['enh_group'] == grp])
    ax2.text(i+1, ax2.get_ylim()[0] + 0.5, f'n={n_genes}', ha='center', fontsize=9, color='darkslategray')

plt.tight_layout()
out_fig = 'step00_paper_reproduction/figures/TEAD1_buffering_and_outliers.png'
plt.savefig(out_fig, dpi=300)
print(f"\nFigure saved successfully to: {out_fig}")
