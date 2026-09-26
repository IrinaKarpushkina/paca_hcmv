import pandas as pd
from pathlib import Path

supp11 = Path.home() / 'molbio/project/results/data/elife-101578-supp11.xlsx'
df = pd.read_excel(supp11, 'DEG')
print('Total genes in DEG sheet:', len(df))
if 'baseMean' in df.columns and 'gene_name' in df.columns:
    expressed = df[df['baseMean'] > 10]['gene_name'].dropna().unique()
    print('Expressed genes (baseMean > 10):', len(expressed))
    Path.home().joinpath('molbio/project/results/data/expressed_genes.txt').write_text('\n'.join(expressed))
else:
    print('Missing columns in DEG sheet. Columns are:', df.columns.tolist())
