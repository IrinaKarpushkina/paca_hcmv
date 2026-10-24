# Computing environments (recorded 24.10.2026)

| where | used for | key versions | file |
|---|---|---|---|
| WSL, `/home/v/miniconda3` (conda **base**) | step 9 (needs `hic-straw` for `.hic`); most likely also steps 4–6 | Python 3.12.2, statsmodels 0.15.0, numpy 2.3.4, pandas 2.3.3, scipy 1.18.1, pyBigWig 0.3.26, hic-straw 1.3.1, matplotlib 3.11.1 | `wsl_miniconda3_base_*` |
| WSL, HOMER manual install `/mnt/d/acomys/evol` (`configureHomer.pl`, `homer.v5.1.zip`) | steps 4–5, `findMotifs.pl` (known motifs) | **HOMER v5.1** | — |
| Claude desktop bridge VM (Ubuntu 22.04) | step 7, step 10, checks of 21–24 Oct | Python 3.10.12, numpy 2.2.6, pandas 2.3.3, matplotlib 3.10.9 (no scipy/statsmodels) | `bridge_vm_pip_freeze.txt` |
| DANA, `$ROOT/envs/align` (micromamba) | step 8 job 324408 | bowtie2 2.5.5, samtools 1.24, fastq-dump 3.4.1 | `vadim_step8_normalisation/results/dana_324408/` |
| DANA, `$ROOT/envs/R-library`, `analysis` | step 3 (NHDF DE, R) | see `vadim_step3_nhdf_external/envs/r_de.yml` and `results/step21_nhdf_de/sessionInfo.txt` | — |

Not fully resolved:
* the README of step 5 says *Python 3.10*, while the WSL base env is 3.12. Python 3.10 envs with statsmodels and
  pyBigWig in WSL are `grn_env`, `sc_env`, `scenic_stable` (their `pip freeze` is saved here); which one was used
  is not recorded;
* `twobitreader` (step 5) is not installed in any of the recorded conda envs.
