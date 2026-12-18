"""List the genes that carry a TEAD1 motif in their promoter (HOMER annotation of
promoters_with_tead1.txt) and write, for each of them, the candidate distal windows used by this
early step: 2 to 100 kb upstream and downstream of the TSS."""
import pandas as pd
from pathlib import Path
from hcmv.paths import REPO
HERE = REPO / 'step00_first_regression' / 'data'  # small helper files of this early step

f = HERE / 'promoters_with_tead1.txt'
df = pd.read_csv(f, sep='\t')
motif_col = [c for c in df.columns if 'TEAD1' in c and 'Distance From Peak' in c][0]
id_col = df.columns[0]
with_motif = df[df[motif_col].notna() & (df[motif_col] != '') & (df[motif_col].astype(str).str.strip() != '')]
genes = with_motif['Gene Name'].dropna().unique()
print(f'Genes with TEAD1 motif in promoter: {len(genes)}')
(HERE / 'tead1_genes.txt').write_text('\n'.join(genes))

tss_bed = HERE / 'expressed_tss_clean.bed'
candidate_bed = HERE / 'candidate_enhancers.bed'
genes_set = set(genes)

with open(tss_bed, 'r') as b, open(candidate_bed, 'w') as out:
    for line in b:
        if line.strip():
            chrom, start_str, end_str, gene, score, strand = line.strip().split('\t')
            if gene in genes_set:
                start, end = int(start_str), int(end_str)
                up_start = max(0, start - 100000)
                up_end = max(0, start - 2000)
                if up_end > up_start:
                    out.write(f'{chrom}\t{up_start}\t{up_end}\t{gene}_upstream\t0\t{strand}\n')
                dn_start = start + 2000
                dn_end = start + 100000
                if dn_end > dn_start:
                    out.write(f'{chrom}\t{dn_start}\t{dn_end}\t{gene}_downstream\t0\t{strand}\n')
