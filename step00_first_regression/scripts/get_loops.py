import pandas as pd
from pathlib import Path
import json
from hcmv.paths import REPO, PAPER_DATA

schema_f = REPO / 'step00_paper_reproduction/metadata/supplement_schema.json'
schema = json.loads(schema_f.read_text())
for f, info in schema.items():
    for sheet, sinfo in info.items():
        if 'loop' in sheet.lower() or 'hichip' in sheet.lower():
            print(f'File {f}, Sheet {sheet}')
            
# Or let's just check the data structure in supp8 or supp14
supp6 = PAPER_DATA / 'elife-101578-supp6.xlsx'
if supp6.exists():
    xls = pd.ExcelFile(supp6)
    for sh in xls.sheet_names:
        if 'loop' in sh.lower():
            df = pd.read_excel(xls, sh)
            print(sh, df.columns.tolist())
