#!/usr/bin/env python3
"""Step 21 (plan item 4.1) - is resistance written in the promoter?

Step 16 planned A3: do genes whose promoter carries GABPA or YY1 motifs hold up better at the same number
of distal elements? If so, a gene that "stands on its own promoter" depends less on its enhancers, and the
landscape-size penalty should be weaker for it.

The trap is GC. GABPA, YY1, NRF1 and SP1 all sit in GC-rich, CpG-island promoters, and GC alone predicts
the response (step 16 A2c). So promoter GC and CpG o/e are mandatory covariates, and the quantity of
interest is the interaction motif x ln(1+n), not the motif's main effect.

Promoters are scanned with JASPAR PWMs over TSS-900..+300 bp (hg19, oriented by strand), log-odds against
the promoter's own base composition, a hit being >= 85% of the matrix's maximum score.

Usage: python 110_motifs.py <genes.tsv.gz> <hg19.2bit> <jaspar_dir> <out_dir>
"""
from __future__ import annotations
import sys, pathlib, math
import numpy as np, pandas as pd
import twobitreader
import statsmodels.api as sm
import statsmodels.formula.api as smf

GEN, TWO, JD, OUT = (pathlib.Path(p) for p in sys.argv[1:5])
OUT.mkdir(parents=True, exist_ok=True)
REP = open(OUT / "report_motifs.txt", "w", encoding="utf8")
UP, DN, THR = 900, 300, 0.85
NAMES = {"MA0062.2": "GABPA", "MA0095.2": "YY1", "MA0506.1": "NRF1", "MA0079.5": "SP1",
         "MA0060.3": "NFYA", "MA0090.3": "TEAD1", "MA0028.2": "ELK1", "MA0139.1": "CTCF"}
COV = ["prom_GC", "prom_CpG_oe", "logTPM", "log_len", "prom_ATAC", "prom_K27",
       "dT_dist", "dT_prom", "abc_TEAD1_share_HiChIP"]
IDX = {c: i for i, c in enumerate("ACGT")}


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    REP.write(s + "\n")
    REP.flush()


def read_pwm(path):
    rows = {}
    for line in open(path):
        line = line.strip()
        if line.startswith(">") or not line:
            continue
        b = line[0]
        rows[b] = [float(x) for x in line[line.index("[") + 1:line.index("]")].split()]
    M = np.array([rows[b] for b in "ACGT"], dtype=float)
    return M / M.sum(0, keepdims=True)


def scan(seq_i, lo, maxs):
    """best score and number of hits >= THR * max, both strands"""
    n, w = len(seq_i), lo.shape[1]
    if n < w:
        return np.nan, 0
    win = np.lib.stride_tricks.sliding_window_view(seq_i, w)
    ok = (win >= 0).all(1)
    sc = np.full(len(win), -np.inf)
    if ok.any():
        sc[ok] = lo[win[ok], np.arange(w)].sum(1)
    rc = lo[::-1, ::-1]                                  # reverse complement of the log-odds matrix
    sc2 = np.full(len(win), -np.inf)
    if ok.any():
        sc2[ok] = rc[win[ok], np.arange(w)].sum(1)
    both = np.maximum(sc, sc2)
    return float(both.max()), int((both >= THR * maxs).sum())


G = pd.read_csv(GEN, sep="\t")
tb = twobitreader.TwoBitFile(str(TWO))
pwms = {NAMES[p.stem]: read_pwm(p) for p in sorted(JD.glob("*.jaspar")) if p.stem in NAMES}
log(f"=== step 21, promoter motifs ===")
log(f"genes: {len(G)}; motifs: {', '.join(pwms)}; window TSS-{UP}..+{DN}, hit at {THR:.0%} of max")

seqs = []
for r in G.itertuples():
    c = str(r.chr)
    if c not in tb:
        seqs.append(None); continue
    s = int(r.gene_tss) - UP if r.strand == "+" else int(r.gene_tss) - DN
    e = int(r.gene_tss) + DN if r.strand == "+" else int(r.gene_tss) + UP
    try:
        q = tb[c][max(0, s):e].upper()
    except Exception:
        q = None
    seqs.append(q)
good = sum(x is not None and len(x) > 100 for x in seqs)
log(f"promoters read from the 2bit: {good}")

enc = []
for q in seqs:
    if q is None:
        enc.append(np.array([], dtype=int)); continue
    a = np.full(len(q), -1, dtype=int)
    for b, i in IDX.items():
        a[np.frombuffer(q.encode(), dtype="S1") == b.encode()] = i
    enc.append(a)

for name, M in pwms.items():
    bg = np.array([0.25] * 4)[:, None]
    lo = np.log2((M + 1e-3) / (bg + 1e-3)).T           # (w, 4) -> indexed as lo[base, pos] after T
    lo = lo.T                                           # (4, w)
    maxs = lo.max(0).sum()
    best, hits = [], []
    for a in enc:
        b, h = scan(a, lo, maxs) if len(a) else (np.nan, 0)
        best.append(b); hits.append(h)
    G[f"{name}_best"] = best
    G[f"{name}_hit"] = (np.array(hits) > 0).astype(float)
    log(f"  {name:6s} width {lo.shape[1]:2d}  promoters with a hit: "
        f"{np.nanmean(G[f'{name}_hit']):.1%}")

G["ln1n"] = np.log1p(G.n_all)
G.to_csv(OUT / "genes_motifs.tsv.gz", sep="\t", index=False)

log("\nmotif presence against promoter GC (the confounder to beat):")
for name in pwms:
    m = G[G[f"{name}_hit"] == 1].prom_GC.median()
    n = G[G[f"{name}_hit"] == 0].prom_GC.median()
    log(f"  {name:6s} GC with motif {m:.3f}, without {n:.3f}, difference {m - n:+.3f}")

log("\ninteraction motif x ln(1+n) - does the promoter motif weaken the landscape penalty?")
log("(positive = genes with the motif lose less per element; covariates include GC and CpG o/e)")
rows = []
for y in ["dRNA", "mle_TT_72h", "mle_total_72h"]:
    if y not in G.columns:
        continue
    log(f"\n  response {y}:")
    for name in pwms:
        d = G[[y, "ln1n", f"{name}_hit"] + COV].replace([np.inf, -np.inf], np.nan).dropna().copy()
        d = d.rename(columns={f"{name}_hit": "mot", y: "yv"})
        d["c_ln"] = d.ln1n - d.ln1n.mean()
        d["ix"] = d.c_ln * d.mot
        cols = ["c_ln", "mot", "ix"] + COV
        m = sm.OLS(d.yv.astype(float), sm.add_constant(d[cols].astype(float))).fit(cov_type="HC3")
        ci = m.conf_int()
        log(f"    {name:6s} n={len(d):5d}  motif effect {m.params['mot']:+.3f} "
            f"[{ci.loc['mot', 0]:+.3f}; {ci.loc['mot', 1]:+.3f}]   "
            f"interaction {m.params['ix']:+.3f} [{ci.loc['ix', 0]:+.3f}; {ci.loc['ix', 1]:+.3f}] "
            f"p={m.pvalues['ix']:.1e}")
        rows.append(dict(response=y, motif=name, n=len(d), main=m.params["mot"],
                         main_p=m.pvalues["mot"], ix=m.params["ix"], ix_lo=ci.loc["ix", 0],
                         ix_hi=ci.loc["ix", 1], ix_p=m.pvalues["ix"]))
T = pd.DataFrame(rows)
T.to_csv(OUT / "motif_interactions.tsv", sep="\t", index=False)

log("\nhow many survive Bonferroni over the motifs tested, per response:")
for y, sub in T.groupby("response"):
    k = (sub.ix_p < 0.05 / len(sub)).sum()
    log(f"  {y}: {k} of {len(sub)}")

log("\nsame question without motifs: does promoter GC itself weaken the penalty?")
COV_NOGC = [c for c in COV if c != "prom_GC"]           # prom_GC would be collinear with its own z-score
for y in ["dRNA", "mle_TT_72h"]:
    if y not in G.columns:
        continue
    d = G[[y, "ln1n", "prom_GC"] + COV_NOGC].replace([np.inf, -np.inf], np.nan).dropna().copy()
    d["c_ln"] = d.ln1n - d.ln1n.mean()
    d["zgc"] = (d.prom_GC - d.prom_GC.mean()) / d.prom_GC.std()
    d["ix"] = d.c_ln * d.zgc
    m = sm.OLS(d[y].astype(float),
               sm.add_constant(d[["c_ln", "zgc", "ix"] + COV_NOGC].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    log(f"  {y}: ln(1+n) x promoter GC = {m.params['ix']:+.3f} "
        f"[{ci.loc['ix', 0]:+.3f}; {ci.loc['ix', 1]:+.3f}] p={m.pvalues['ix']:.1e}")

WIN = ["GABPA", "NRF1", "ELK1", "YY1"]
log("\nare GABPA, NRF1 and ELK1 one signal or three? overlap of the motif calls:")
sub = G[[f"{w}_hit" for w in WIN]].dropna()
log(sub.rename(columns={f"{w}_hit": w for w in WIN}).corr().round(3).to_string())
log("\nelements per gene by motif (is a motif-positive gene simply a gene with fewer enhancers?):")
for w in WIN:
    log(f"  {w:6s} median elements with motif {G[G[f'{w}_hit'] == 1].n_all.median():.0f}, "
        f"without {G[G[f'{w}_hit'] == 0].n_all.median():.0f}")

log("\nall of them in one model, each with its own interaction:")
for y in ["dRNA", "mle_TT_72h"]:
    if y not in G.columns:
        continue
    cols = [f"{w}_hit" for w in WIN]
    d = G[[y, "ln1n"] + cols + COV].replace([np.inf, -np.inf], np.nan).dropna().copy()
    d["c_ln"] = d.ln1n - d.ln1n.mean()
    ix = []
    for w in WIN:
        d[f"ix_{w}"] = d.c_ln * d[f"{w}_hit"]
        ix.append(f"ix_{w}")
    m = sm.OLS(d[y].astype(float),
               sm.add_constant(d[["c_ln"] + cols + ix + COV].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    log(f"  {y}: penalty without any of them {m.params['c_ln']:+.3f} "
        f"[{ci.loc['c_ln', 0]:+.3f}; {ci.loc['c_ln', 1]:+.3f}]")
    for w in WIN:
        k = f"ix_{w}"
        log(f"     + {w:6s} {m.params[k]:+.3f} [{ci.loc[k, 0]:+.3f}; {ci.loc[k, 1]:+.3f}] "
            f"p={m.pvalues[k]:.1e}")

log("\nthe penalty by number of these promoter factors present (GABPA, NRF1, ELK1):")
G["n_mot"] = G[[f"{w}_hit" for w in ["GABPA", "NRF1", "ELK1"]]].sum(1)
for y in ["dRNA", "mle_TT_72h"]:
    if y not in G.columns:
        continue
    out = []
    for k in [0, 1, 2, 3]:
        d = G[(G.n_mot == k)][[y, "ln1n"] + COV].replace([np.inf, -np.inf], np.nan).dropna()
        if len(d) < 150:
            out.append(f"{k}: n={len(d)}, too few"); continue
        m = sm.OLS(d[y].astype(float),
                   sm.add_constant(d[["ln1n"] + COV].astype(float))).fit(cov_type="HC3")
        c = m.conf_int().loc["ln1n"]
        out.append(f"{k}: {m.params['ln1n']:+.3f} [{c[0]:+.3f}; {c[1]:+.3f}] (n={len(d)})")
    log(f"  {y}: " + " | ".join(out))

log("\nis this just 'housekeeping gene' under another name? gene class as covariate AND interaction:")
for y in ["dRNA", "mle_TT_72h"]:
    if y not in G.columns or "cls" not in G.columns:
        continue
    cols = ["GABPA_hit", "NRF1_hit"]
    d = G[[y, "ln1n", "cls"] + cols + COV].replace([np.inf, -np.inf], np.nan).dropna().copy()
    d["c_ln"] = d.ln1n - d.ln1n.mean()
    d["ix_cls"] = d.c_ln * d.cls
    for w in ["GABPA", "NRF1"]:
        d[f"ix_{w}"] = d.c_ln * d[f"{w}_hit"]
    use = ["c_ln"] + cols + ["ix_GABPA", "ix_NRF1", "cls", "ix_cls"] + [c for c in COV if c != "cls"]
    m = sm.OLS(d[y].astype(float), sm.add_constant(d[use].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    log(f"  {y} (n={len(d)}):")
    for k, lab in [("ix_GABPA", "ln(1+n) x GABPA"), ("ix_NRF1", "ln(1+n) x NRF1"),
                   ("ix_cls", "ln(1+n) x gene class")]:
        log(f"     {lab:24s} {m.params[k]:+.3f} [{ci.loc[k, 0]:+.3f}; {ci.loc[k, 1]:+.3f}] "
            f"p={m.pvalues[k]:.1e}")

log("\nmotif presence by gene class (cls), share with the motif:")
if "cls" in G.columns:
    log(G.groupby("cls")[["GABPA_hit", "NRF1_hit", "YY1_hit"]].mean().round(3).to_string())

G.to_csv(OUT / "genes_motifs.tsv.gz", sep="\t", index=False)
log("\ndone")
