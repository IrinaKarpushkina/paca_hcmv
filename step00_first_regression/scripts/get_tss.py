"""Write one TSS per expressed gene to BED, reading the gene records of the GENCODE v19
annotation and keeping the genes listed in expressed_genes_tpm1.txt."""
import gzip
from pathlib import Path
from hcmv.paths import PAPER_DATA
from hcmv.paths import REPO
HERE = REPO / 'step00_first_regression' / 'data'  # small helper files of this early step

expressed_file = HERE / 'expressed_genes_tpm1.txt'
expressed = set(expressed_file.read_text().splitlines())

gtf = PAPER_DATA / 'gencode.v19.annotation.gtf.gz'
tss_file = HERE / 'expressed_tss.bed'

with gzip.open(gtf, 'rt') as f, open(tss_file, 'w') as out:
    for line in f:
        if line.startswith('#'): continue
        parts = line.split('\t')
        if parts[2] == 'gene':
            info = parts[8]
            gene_name = ''
            for attr in info.split(';'):
                if attr.strip().startswith('gene_name'):
                    gene_name = attr.split('"')[1]
                    break
            if gene_name in expressed:
                chrom = parts[0]
                strand = parts[6]
                if strand == '+':
                    start = int(parts[3])
                    out.write(f'{chrom}\t{start-1}\t{start}\t{gene_name}\t0\t{strand}\n')
                else:
                    end = int(parts[4])
                    out.write(f'{chrom}\t{end-1}\t{end}\t{gene_name}\t0\t{strand}\n')
