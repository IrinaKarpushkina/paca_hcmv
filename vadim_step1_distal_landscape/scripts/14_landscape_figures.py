"""Figures for step 1 (baseline distal regulatory landscape)."""
from pathlib import Path
import json, numpy as np, pandas as pd, matplotlib, matplotlib.ticker
matplotlib.use('Agg'); import matplotlib.pyplot as plt
O = Path('/l/users/vadim.gvozdev/molecularka_reproduction_20260922/step1_landscape')
s = json.loads((O/'step1_stats.json').read_text())
g = pd.read_csv(O/'gene_landscape.tsv.gz', sep='\t'); L = pd.read_csv(O/'element_gene_links.tsv.gz', sep='\t')
B, R, GR, INK = '#2F6DB5', '#D9822B', '#9AA0A6', '#333333'
plt.rcParams.update({'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.edgecolor': GR, 'axes.labelcolor': INK})
fig, ax = plt.subplots(2, 2, figsize=(11, 8), dpi=200)
# A funnel
lab = ['ATAC UI (merged)', 'minus blacklist', 'distal (>2.5 kb from TSS)', 'active (H3K27ac)', 'active + TEAD1']
val = [s['atac_merged'], s['atac_no_blacklist'], s['distal_elements'], s['active_distal'], s['active_distal_TEAD1']]
a = ax[0, 0]; a.barh(lab[::-1], val[::-1], color=[R] + [B] * 4, height=0.6)
for y, v in enumerate(val[::-1]): a.text(v, y, f' {v:,}', va='center', color=INK)
a.set_xlim(0, max(val) * 1.25); a.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda x, p: f'{x/1000:.0f}k')); a.set_title('A. Distal elements, HS68 uninfected', loc='left', fontweight='bold'); a.set_xlabel('elements')
# B elements per gene
h = g[g.n_distal_HiChIP > 0]; bins = np.arange(0.5, 31.5, 1)
a = ax[0, 1]
for m, c, n in [(h.TEAD1_distal_gene, R, 'TEAD1-linked genes'), (~h.TEAD1_distal_gene, B, 'other expressed genes')]:
    a.hist(h.n_distal_HiChIP[m].clip(upper=30), bins=bins, density=True, histtype='step', lw=2, color=c, label=f'{n} (n={m.sum():,})')
a.set_xlabel('HiChIP-linked active distal elements per gene (capped at 30)'); a.set_ylabel('density'); a.legend(frameon=False)
a.set_title('B. Size of the distal landscape', loc='left', fontweight='bold')
# C distance
H = L[L.link == 'HiChIP']; a = ax[1, 0]; bins = np.linspace(1, 6.5, 45)
for m, c, n in [(H.TEAD1_peak, R, 'TEAD1-bound'), (~H.TEAD1_peak, B, 'no TEAD1')]:
    a.hist(np.log10(H.distance[m].clip(lower=10)), bins=bins, density=True, histtype='step', lw=2, color=c, label=f'{n} links (n={m.sum():,})')
a.set_xlabel('element-TSS distance, log10 bp'); a.set_ylabel('density'); a.legend(frameon=False)
a.set_title('C. HiChIP link distances', loc='left', fontweight='bold')
# D TEAD1 share
t = g[g.TEAD1_distal_gene]; a = ax[1, 1]
a.hist(t.abc_TEAD1_share_HiChIP, bins=np.linspace(0, 1, 21), color=R, edgecolor='white', lw=1)
a.axvline(t.abc_TEAD1_share_HiChIP.median(), color=INK, lw=1, ls='--')
a.text(t.abc_TEAD1_share_HiChIP.median(), a.get_ylim()[1] * 0.95, f'median {t.abc_TEAD1_share_HiChIP.median():.2f}  ', color=INK, va='top', ha='right')
a.set_xlabel('share of ABC-weighted distal input from TEAD1-bound elements'); a.set_ylabel('TEAD1-linked genes')
a.set_title(f'D. TEAD1 vs other distal input (n={len(t):,} genes)', loc='left', fontweight='bold')
fig.tight_layout(); fig.savefig(O/'step1_landscape_overview.jpg', pil_kwargs={'quality': 92}); print('figure saved')
