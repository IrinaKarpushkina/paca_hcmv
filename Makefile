# A few shortcuts for setting the project up with conda, kept for people who do not want pixi.
# The supported route is `pixi run reproduce` (see the README); these targets only install the
# environment and fetch data, they do not run the analysis.
#
#   make env          create the conda environment (once)
#   make data         download everything the analysis reads, about 41 GB in total
#   make verify       re-check the downloaded files against our SHA-256 sums
#   make check        quick sanity check that every script at least compiles
#
# The analysis itself is run step by step. Each stepNN folder has a README that says which
# scripts to run and in what order. Everything is meant to be started from this folder.

PYTHON ?= python

.PHONY: help env data data-paper data-main verify check

help:
	@sed -n '2,10p' Makefile

env:
	conda env create -f environment.yml
	@echo "now run: conda activate hcmv && pip install -e ."

# Step 0 and steps 1 to 3 read the files the paper authors deposited (66 GEO files, the eLife
# supplementary tables and GENCODE v19, about 7.6 GB). Their own downloaders check every file.
data-paper:
	$(PYTHON) step00_paper_reproduction/scripts/download_geo_portable.py
	$(PYTHON) step00_paper_reproduction/scripts/download_non_geo.py

# Steps 4 to 24 read _data_local/ (about 34 GB). The list is in config/data_manifest.tsv.
data-main:
	$(PYTHON) -m hcmv.data download

data: data-paper data-main

verify:
	$(PYTHON) -m hcmv.data verify
	$(PYTHON) step00_paper_reproduction/scripts/download_non_geo.py --verify-only

check:
	$(PYTHON) -m compileall -q src step*/scripts
