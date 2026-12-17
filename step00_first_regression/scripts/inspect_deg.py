import pandas as pd
from pathlib import Path
from hcmv.paths import PAPER_DATA

supp11 = PAPER_DATA / 'elife-101578-supp11.xlsx'
df = pd.read_excel(supp11, 'DEG')
print('Total genes in DEG sheet:', len(df))
if 'baseMean' in df.columns and 'gene_name' in df.columns:
    expressed = df[df['baseMean'] > 10]['gene_name'].dropna().unique()
    print('Expressed genes (baseMean > 10):', len(expressed))
    (PAPER_DATA / 'expressed_genes.txt').write_text('\n'.join(expressed))
else:
    print('Missing columns in DEG sheet. Columns are:', df.columns.tolist())
