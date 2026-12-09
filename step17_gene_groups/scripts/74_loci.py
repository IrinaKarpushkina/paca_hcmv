#!/usr/bin/env python3
"""Step 17.5 - locus figures: the same landscape size, the opposite outcome.

For each chosen gene a window around its TSS is drawn with pooled replicate means of
ATAC, H3K27ac and TEAD1 (mock = UI vs HCMV), the distal elements linked to that gene by HiChIP
(TEAD1-positive elements marked), and the gene's RNA log2FC.

Usage: python 74_loci.py [window_kb]
Writes results/fig_loci.png and results/loci_tracks.tsv.gz
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
import pyBigWig
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = pathlib.Path(__file__).resolve().parents[1] / "results"
BW = ROOT / "_data_local/bw"
WIN = int(sys.argv[1]) * 1000 if len(sys.argv) > 1 else 300_000
BIN = 2000

GENES = [("THBS1", "много энхансеров, падает сильно"),
         ("NFIL3", "столько же энхансеров, не падает"),
         ("NDUFB2", "один энхансер, не падает")]
MARKS = {
    "ATAC": ("GSM8056975_ATAC_HS68_UI_rep1", "GSM8056976_ATAC_HS68_UI_rep2",
             "GSM8056977_ATAC_HS68_HCMV_rep1", "GSM8056978_ATAC_HS68_HCMV_rep2"),
    "H3K27ac": ("GSM8056987_H3K27ac_ChIP_HS68_UI_rep1", "GSM8056988_H3K27ac_ChIP_HS68_UI_rep2",
                "GSM8056989_H3K27ac_ChIP_HS68_HCMV_rep1", "GSM8056990_H3K27ac_ChIP_HS68_HCMV_rep2"),
    "TEAD1": ("GSM8056995_TEAD1_ChIP_HS68_UI_rep1", "GSM8056996_TEAD1_ChIP_HS68_UI_rep2",
              "GSM8056997_TEAD1_ChIP_HS68_HCMV_rep1", "GSM8056998_TEAD1_ChIP_HS68_HCMV_rep2"),
}
UI, INF = "#2b6cb0", "#c0392b"

G = pd.read_csv(ROOT / "vadim_step13_flexible_models/inputs/genes.tsv.gz", sep="\t")
E = pd.read_csv(ROOT / "vadim_step13_flexible_models/inputs/elements.tsv.gz", sep="\t")
E[["e_chr", "e_rest"]] = E.element_id.str.split(":", expand=True)
E[["e_start", "e_end"]] = E.e_rest.str.split("-", expand=True).astype(int)


def prof(files, chrom, start, end):
    """mean of replicate bigWigs over fixed bins, log1p"""
    n = (end - start) // BIN
    acc = np.zeros(n)
    for f in files:
        p = BW / f"{f}.hg19.bw"
        if not p.exists():
            raise SystemExit(f"missing {p}")
        with pyBigWig.open(str(p)) as b:
            c = chrom if chrom in b.chroms() else chrom.replace("chr", "")
            v = np.array(b.stats(c, start, start + n * BIN, type="mean", nBins=n), dtype=float)
        acc += np.nan_to_num(v)
    return np.log1p(acc / len(files))


rows, tracks = [], []
fig, axes = plt.subplots(len(MARKS) + 1, len(GENES), figsize=(5.2 * len(GENES), 7.6),
                         sharex=False, gridspec_kw=dict(height_ratios=[1, 1, 1, 0.55], hspace=.32, wspace=.18))
for j, (gname, note) in enumerate(GENES):
    g = G[G.gene_name == gname]
    if g.empty:
        raise SystemExit(f"{gname} not in gene table")
    g = g.iloc[0]
    tss, chrom = int(g.gene_tss), str(g.chr)
    start, end = tss - WIN, tss + WIN
    el = E[(E.gene_id == g.gene_id) & (E.e_start > start) & (E.e_end < end)]
    x = (np.arange((end - start) // BIN) * BIN + start - tss) / 1000.0
    for i, (mark, files) in enumerate(MARKS.items()):
        ax = axes[i, j]
        a = prof(files[:2], chrom, start, end)
        b = prof(files[2:], chrom, start, end)
        ax.fill_between(x, a, color=UI, alpha=.55, lw=0, label="mock")
        ax.plot(x, b, color=INF, lw=.9, label="HCMV")
        ax.set_ylabel(mark, fontsize=9)
        ax.set_xlim(x[0], x[-1])
        if i == 0:
            ax.set_title(f"{gname} — {note}\nΔRNA = {g.dRNA:+.2f} log2, элементов: {int(g.n_all)}",
                         fontsize=10)
            ax.legend(fontsize=7, frameon=False, loc="upper right")
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        tracks.append(pd.DataFrame(dict(gene=gname, mark=mark, pos_kb=x, mock=a, hcmv=b)))
    ax = axes[-1, j]
    ax.set_ylim(0, 1)
    ax.set_xlim(x[0], x[-1])
    ax.axvline(0, color="#444", lw=1)
    ax.text(0, .86, "TSS", ha="center", fontsize=8, color="#444")
    for _, e in el.iterrows():
        xm = (e.e_start + e.e_end) / 2 / 1000 - tss / 1000
        col = "#8e44ad" if e.TEAD1_peak else "#2e7d32"
        ax.add_patch(Rectangle((xm - 2, .42), 4, .16, color=col, lw=0))
        ax.plot([xm, xm / 2, 0], [.42, .2, .42], color="#9aa", lw=.6, alpha=.8)
    ax.set_yticks([])
    ax.set_xlabel("расстояние от TSS, кб", fontsize=9)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    n_t = int(el.TEAD1_peak.sum()) if len(el) else 0
    ax.text(.01, .02, f"в окне ±{WIN//1000} кб: {len(el)} связанных элементов "
                      f"({n_t} с TEAD1, фиолетовые)", transform=ax.transAxes, fontsize=7.5, color="#555")
    rows.append(dict(gene=gname, chrom=chrom, tss=tss, n_elements_window=len(el),
                     n_TEAD1=n_t, dRNA=g.dRNA, n_all=g.n_all))

fig.suptitle("Один и тот же размер дистального ландшафта — разный исход при инфекции HCMV (HS68, 48 ч)",
             fontsize=11.5, y=.985)
fig.savefig(OUT / "fig_loci.png", dpi=170, bbox_inches="tight")
pd.concat(tracks).to_csv(OUT / "loci_tracks.tsv.gz", sep="\t", index=False)
pd.DataFrame(rows).to_csv(OUT / "loci_summary.tsv", sep="\t", index=False)
print(pd.DataFrame(rows).to_string(index=False))
print("written", OUT / "fig_loci.png")
