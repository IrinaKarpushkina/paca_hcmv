#!/bin/bash
#SBATCH --job-name=install-tools
#SBATCH --partition=ws-ia
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --chdir=/l/users/irina.karpushkina/molbio/project
#SBATCH --output=/l/users/irina.karpushkina/molbio/project/logs/install-%j.log
set -euo pipefail
source ~/.bashrc

conda create -y -n motif_env -c conda-forge -c bioconda bedtools homer meme grep
conda env update -n motif_env --file <(echo '
dependencies:
  - python=3.10
  - pip
  - pip:
    - biopython
    - pandas
    - pyBigWig
    - requests
')
