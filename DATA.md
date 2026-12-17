# Where the data comes from

All data in this project is public, we did not sequence anything ourselves. The files are not in git because
together they weight around 41 GB. Instead for every file we wrote down where it was downloaded from, how big it
is and its SHA-256 checksum. A checksum is just a fingerprint of the file content, so after downloading you can
make sure you have exactly the same bytes we used.

Everything can be downloaded with one command from the repository root:

```bash
make data
```

The data lives in two folders, and this is for historical reasons. The first steps were done on a copy of the
working folder where Vadim reproduced the paper, and from step 4 on we switched to a common folder `_data_local/`.
We did not rewrite the old scripts for the new layout, so we dont risk the results we already have.

## Folder `step00_paper_reproduction/data/`, used by step 0 and steps 1 to 3, around 7.6 GB

Here go the files that the authors of Sayeed et al. put to GEO, their supplementary tables from eLife and the
GENCODE v19 annotation. The list with checksums was made already during the paper reproduction and it is kept in
`step00_paper_reproduction/metadata/`. Two scripts download it and both of them check every file:

```bash
python step00_paper_reproduction/scripts/download_geo_portable.py
python step00_paper_reproduction/scripts/download_non_geo.py
```

The first one gets 66 GEO files, about 7.5 GB, and the second one the eLife tables and GENCODE v19, about 170 MB.
The ENCODE blacklist hg19-blacklist.v2 and the Enrichr gene sets are downloaded by steps 1 and 2 themselves on the
first run. Same for the HTSeq counts of NHDF from GSE284780 and GSE284781, step 3 gets the `_RAW.tar` archives on
its own.

## Folder `_data_local/`, used by steps 4 to 24, around 34 GB

We downloaded this whole folder again from the original sources on 5 December 2026 on the MBZUAI server and ran
all steps from 4 to 24 on it. The full list of 229 files with addresses and checksums is in
`config/data_manifest.tsv`. The module `hcmv.data` downloads it, it can continue a broken download and it does
not download a file twice if it is already there:

```bash
python -m hcmv.data download
python -m hcmv.data download --only geo/GSE113394
python -m hcmv.data verify
python -m hcmv.data list
```

The second line downloads only one dataset, `verify` only checks the checksums again and `list` shows what is
there and how big. You can keep the folder anywhere, for example on a big disk. Just set the environment
variable `HCMV_DATA=/path/to/folder` and the scripts will find it.

## What are these datasets

| Dataset | What is inside | Genome | Size | Used in steps |
|---|---|---|---|---|
| [GSE254741](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE254741), subseries GSE254734 ATAC, GSE254735 RNA, GSE254736 ChIP, GSE254737 HiChIP | HS68 fibroblasts 48 h, mock and HCMV TB40/E. bigWig per replicate for ATAC, H3K27ac, TEAD1 and RNA, salmon quantifications, pooled H3K27ac HiChIP `.hic` | hg19 | 6.6 GB | 0 to 9, 16, 21, 24 |
| eLife [101578](https://elifesciences.org/articles/101578) supplementary tables | DiffBind for TEAD1 and H3K27ac in supp8, DESeq2 for RNA in supp11 with shrunken LFC, ATAC in supp2, HiChIP loops in supp5, KEGG in supp13 | hg19 | 0.2 GB | almost all |
| [GSE284780](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE284780), [GSE284781](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE284781) | NHDF 72 and 96 h, siControl, TT-seq and total RNA, HTSeq counts and normalised coverage | hg38 | 0.8 GB | 3, 12, 19 |
| [GSE284783](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE284783) | NHDF Hi-C, mock and HCMV 72 and 96 h, with a viral contig | hg38 | 22.9 GB | 12, 19, 24 |
| [GSE165291](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE165291) | single cell RNA of HFF over time after infection | gene table | 0.2 GB, 1 GB unpacked | 15, 18, 20, 23 |
| [GSE113394](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE113394) | PRO-seq of HFF, uninfected, TB40/E 4 h and Towne 96 h | hg38 | 0.6 GB | 24 |
| [GSE193026](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE193026), [GSE185618](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE185618) | ChIP of the viral protein IE2 and of Pol II, and UL87, in infected HFF | hg38 | 5.1 GB | 24 |
| [ChIP-Atlas](https://chip-atlas.org/) | peaks with threshold Q < 1e-5 for 15 factors in fibroblasts and for GABPA, NRF1, YY1 in any cells, plus the experiment list | hg19 | 0.6 GB | 21, 22 |
| [JASPAR](https://jaspar.elixir.no/) | eight motif matrices for TEAD, GABPA, NRF1, YY1, CTCF and some more | | 5 KB | 21 |
| [MSigDB Hallmark](https://data.broadinstitute.org/gsea-msigdb/msigdb/release/7.0/) v7.0 | 50 Hallmark programs | | 50 KB | 11, 20, 23 |
| UCSC hg19 | genome sequence `hg19.2bit`, `refGene`, GENCODE v19 attributes, IMR90 Repli-chip replication timing and the liftOver chain hg38 to hg19 | hg19 | 0.9 GB | 4 to 6, 8, 9, 11, 16, 21, 24 |
| Ensembl 110 | GRCh38 gene annotation to move gene coordinates to hg38 | hg38 | 54 MB | 12, later via its tables |
| [HRT Atlas](https://housekeeping.unicamp.br/) | list of human housekeeping genes | | 0.1 MB | 8, 16 |

The series GSE284782 from the same Rosencrance and Walsh superseries was not used in our analysis.

## What can differ from our checksums

Most files in GEO, eLife, Ensembl and JASPAR never change and the checksums will match. But some sources update
by themselves, this is `refGene.txt.gz` at UCSC, the ChIP-Atlas experiment list and sometimes the ChIP-Atlas peak
files. If `verify` complains exactly about them, it is expected and most likely does not change the conclusions,
but then we can not promise you get the same numbers to the last digit. For the HRT Atlas list we have no
checksum, because this file was not on the server and the local copy was downloaded earlier without a record.

One more thing about the single cell data. The GSE165291 archive is unpacked after download into a `processed/`
folder next to it, and step 15 reads the unpacked matrix.
