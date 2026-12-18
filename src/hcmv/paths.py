"""Where things live.

Every script used to carry its own idea of the project root, often an absolute path on somebody's
cluster account. Here we keep one answer for the whole repository. You can move the data elsewhere
by setting the HCMV_DATA environment variable, everything else is found relative to the repository.
"""

from __future__ import annotations

import os
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]

# Downloaded public data for steps 4 to 24 (about 34 GB, see DATA.md).
DATA = Path(os.environ.get("HCMV_DATA", REPO / "_data_local")).resolve()

# Raw inputs of the paper reproduction (step 0) and of steps 1 to 3. They are fetched by the
# step 0 downloaders, which check every file against the authors' sizes and SHA-256 sums.
PAPER_DATA = Path(os.environ.get("HCMV_PAPER_DATA", REPO / "step00_paper_reproduction" / "data")).resolve()

# Small tables produced while reproducing the paper (TPM, tx2gene, KEGG lists and so on).
PAPER_TABLES = REPO / "step00_paper_reproduction" / "tables"


def step_dir(number: int) -> Path:
    """Folder of a step by its number, for example step_dir(7) gives step07_h1_mechanism."""
    hits = sorted(REPO.glob(f"step{number:02d}_*"))
    if not hits:
        raise FileNotFoundError(f"no folder for step {number} in {REPO}")
    return hits[0]


def step_results(number: int) -> Path:
    """The results folder of a step. Later steps read the tables that earlier steps left here."""
    return step_dir(number) / "results"
