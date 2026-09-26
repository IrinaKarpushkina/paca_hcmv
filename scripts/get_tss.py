import gzip
from pathlib import Path

expressed_file = Path.home() / 'molbio/project/data/expressed_genes_tpm1.txt'
expressed = set(expressed_file.read_text().splitlines())

gtf = Path.home() / 'molbio/project/results/data/gencode.v19.annotation.gtf.gz'
tss_file = Path.home() / 'molbio/project/data/expressed_tss.bed'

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
