import pandas as pd
from pathlib import Path

tpm_path = Path.home() / 'molbio/project/results/tables/gene_TPM_from_Salmon.tsv.gz'
df = pd.read_csv(tpm_path, sep='\t')
print('Columns:', df.columns.tolist())
# Assume columns like gene_name, TPM_UI_1, TPM_UI_2, TPM_HCMV_1, TPM_HCMV_2
tpm_cols = [c for c in df.columns if 'TPM' in c or 'rep' in c.lower()]
print('TPM columns:', tpm_cols)
if tpm_cols:
    expressed = df[df[tpm_cols].max(axis=1) > 1.0]
    out = Path.home() / 'molbio/project/data/expressed_genes_tpm1.txt'
    out.parent.mkdir(exist_ok=True, parents=True)
    out.write_text('\n'.join(expressed['gene_name'].dropna().unique()))
    print('Expressed genes > 1.0 TPM:', len(expressed))
