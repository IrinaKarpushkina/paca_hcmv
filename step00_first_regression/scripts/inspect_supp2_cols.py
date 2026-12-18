import pandas as pd
from pathlib import Path
from hcmv.paths import PAPER_DATA

supp2 = PAPER_DATA / 'elife-101578-supp2.xlsx'
df = pd.read_excel(supp2, 'HFF_HCMV_vs_UI_deseq2')
print('Columns:', df.columns.tolist())
