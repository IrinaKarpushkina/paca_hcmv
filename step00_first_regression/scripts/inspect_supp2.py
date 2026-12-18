import pandas as pd
from pathlib import Path
from hcmv.paths import PAPER_DATA

supp2 = PAPER_DATA / 'elife-101578-supp2.xlsx'
df = pd.read_excel(supp2, 'HFF_HCMV_vs_UI_deseq2')
print('Total genes in supp2:', len(df))
if 'baseMean' in df.columns:
    expressed = df[df['baseMean'] > 10]['gene_name'].dropna().unique()
    print('Expressed genes in supp2:', len(expressed))
    (PAPER_DATA / 'all_expressed_genes.txt').write_text('\n'.join(expressed))
