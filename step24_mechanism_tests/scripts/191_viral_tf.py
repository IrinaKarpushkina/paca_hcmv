#!/usr/bin/env python3
"""Step 24, B3 of the plan. Do viral proteins sit on the host's distal elements?

This tests the hypothesis Ira put: that viral proteins act as alternative transcription factors on
host enhancers, taking over where TEAD1 left. If that is right, three things should be true at once:
    * IE2 occupancy on distal elements is above a matched background,
    * it is HIGHER on the elements that lost TEAD1, not lower,
    * elements carrying it are protected - they keep H3K27ac and keep contact with their gene.
If IE2 is simply piled up wherever chromatin is open, the Pol II ChIP covariate will absorb it and
nothing will remain.

IE2 does not exist in an uninfected cell, so there is no mock to subtract. Every statement here is
therefore a comparison BETWEEN elements of the infected sample, with two controls doing the work
of a mock:
    background  - each element shifted 500 kb along its own chromosome, same assay, same library,
    Pol II ChIP - from the same series: the hyper-ChIPability of open active chromatin.

Also here, because the files sit in the same place: an uninfected/infected Pol II ChIP pair in HFF
(GSE185618). B2 found with PRO-seq that polymerase at elements near the virus is preserved at every
distance. A different assay in a different lab either reproduces that or it does not.

Usage: python 191_viral_tf.py <bw_dir> <elements.tsv.gz> <promoters.tsv.gz> <out_dir>
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
import pyBigWig
import statsmodels.api as sm
from scipy import stats

BWD, ELE, PRO, OUT = (pathlib.Path(p) for p in sys.argv[1:5])
OUT.mkdir(parents=True, exist_ok=True)
REP = open(OUT / "report_viral_tf.txt", "w", encoding="utf8")
SHIFT = 500_000
WIN = 1000

TRK = {"IE2_rep1": "GSM5771622_IE2-GFP_Standard_ChIP_Rep_1.hg38.bw",
       "IE2_rep2": "GSM5771623_IE2-GFP_Standard_ChIP_Rep_2_hg38.bw",
       "IE2_DFF": "GSM5771625_Native_IE2-GFP_DFF-ChIP.hg38.bw",
       "PolII_ctl": "GSM5771621_Pol_II_ChIP.hg38.bw",
       "UL87": "GSM5620722_Exp4_HFF_Towne_UL87_hg38.bw",
       "PolII_mock": "GSM5620715_Exp3_HFF_Pol-II_hg38.bw",
       "PolII_inf": "GSM5620717_Exp3_HFF_TB40e_Pol-II_hg38.bw"}
VIRAL = ["IE2_rep1", "IE2_rep2", "IE2_DFF", "UL87"]
ECOV = ["activity", "GC_full", "CpG_oe", "log_dist", "E1"]


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    REP.write(s + "\n")
    REP.flush()


def mean_sig(bw, sizes, chrom, pos, win=WIN):
    n = sizes.get(chrom)
    if n is None:
        return np.nan
    lo, hi = max(0, int(pos) - win), min(int(n), int(pos) + win)
    if hi <= lo:
        return np.nan
    v = bw.stats(chrom, lo, hi, type="mean", exact=True)[0]
    return 0.0 if v is None else abs(float(v))


log("=== step 24 / B3: viral proteins on the host's distal elements ===")
E = pd.read_csv(ELE, sep="\t").dropna(subset=["pos38", "chrom"]).copy()
P = pd.read_csv(PRO, sep="\t").dropna(subset=["tss38", "chrom"]).copy()
log(f"elements: {len(E)}; genes: {len(P)}")

have = {k: v for k, v in TRK.items() if (BWD / v).exists()}
log(f"tracks present: {', '.join(have)}")
for k, f in have.items():
    bw = pyBigWig.open(str(BWD / f))
    sz = bw.chroms()
    E[k] = [mean_sig(bw, sz, c, p) for c, p in zip(E.chrom.astype(str), E.pos38.astype(int))]
    E[f"{k}_bg"] = [mean_sig(bw, sz, c, p + SHIFT)
                    for c, p in zip(E.chrom.astype(str), E.pos38.astype(int))]
    P[k] = [mean_sig(bw, sz, c, t) for c, t in zip(P.chrom.astype(str), P.tss38.astype(int))]
    sc = np.nanmean(E[f"{k}_bg"])                       # scale: the background of this very track
    for d in (E, P):
        for col in [k] + ([f"{k}_bg"] if f"{k}_bg" in d.columns else []):
            d[col] = d[col] / sc
    log(f"   {k:11s} elements covered {(E[k] > 0).mean() * 100:5.1f}%  "
        f"median element/background = {(E[k] / E[f'{k}_bg'].replace(0, np.nan)).median():.3f}")
    bw.close()

for k in [x for x in VIRAL if x in have]:
    E[f"l_{k}"] = np.log2(E[k] + 0.05)
if "PolII_ctl" in have:
    E["l_polII"] = np.log2(E.PolII_ctl + 0.05)
E["ln1n"] = np.log1p(E.n_all)
P["ln1n"] = np.log1p(P.n_all)

# ------------------------------------------- 1. is there anything on the host at all?
log("\n1. element against its own background 500 kb away, same track (Wilcoxon on log2 ratio)")
for k in [x for x in VIRAL + ["PolII_ctl"] if x in have]:
    s = E[[k, f"{k}_bg"]].replace([np.inf, -np.inf], np.nan).dropna()
    r = np.log2((s[k] + 0.05) / (s[f"{k}_bg"] + 0.05))
    w = stats.wilcoxon(s[k], s[f"{k}_bg"])
    log(f"   {k:11s} median log2(element/background) = {r.median():+.3f}  "
        f"share above background {(r > 0).mean() * 100:4.1f}%  Wilcoxon p={w.pvalue:.1e}")
if "IE2_rep1" in have and "IE2_rep2" in have:
    s = E[["IE2_rep1", "IE2_rep2"]].replace([np.inf, -np.inf], np.nan).dropna()
    log(f"   IE2 replicate agreement across elements: Spearman "
        f"{s.IE2_rep1.corr(s.IE2_rep2, method='spearman'):+.3f} - this is the ceiling for"
        " anything below")

log("\n   distal elements against promoters, same track (medians of the scaled signal)")
for k in [x for x in VIRAL + ["PolII_ctl"] if x in have]:
    log(f"   {k:11s} elements {E[k].median():.3f}   promoters {P[k].median():.3f}   "
        f"ratio {P[k].median() / max(E[k].median(), 1e-9):.2f}x")


def fit(d, y, xs, label, report):
    s = d[[y] + xs].replace([np.inf, -np.inf], np.nan).dropna()
    if len(s) < 300:
        log(f"   {label:44s} too few rows ({len(s)})")
        return
    m = sm.OLS(s[y].astype(float), sm.add_constant(s[xs].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    parts = "  ".join(f"{c}={m.params[c]:+.3f} [{ci.loc[c, 0]:+.3f}; {ci.loc[c, 1]:+.3f}]"
                      f" p={m.pvalues[c]:.1e}" for c in report)
    log(f"   {label:44s} n={len(s):6d}  {parts}")


# --------------------------------- 2. does the viral protein go where TEAD1 left?
log("\n2. does viral occupancy follow the LOSS of TEAD1? (dT negative = TEAD1 lost)")
log("   Ira's hypothesis predicts a NEGATIVE coefficient: more viral protein where TEAD1 went")
for k in [x for x in VIRAL if x in have]:
    fit(E, f"l_{k}", ["dT"] + ECOV, f"{k} on dT", ["dT"])
    if "l_polII" in E.columns:
        fit(E, f"l_{k}", ["dT", "l_polII"] + ECOV, f"{k} on dT, + Pol II ChIP control",
            ["dT", "l_polII"])
log("\n   and on TEAD1 presence in the uninfected cell, for comparison")
for k in [x for x in VIRAL if x in have]:
    fit(E, f"l_{k}", ["TEAD1_peak"] + ECOV, f"{k} on having a TEAD1 peak", ["TEAD1_peak"])

# --------------------------------- 3. does viral occupancy protect the element?
log("\n3. is an element with viral protein on it protected? (dK27, dC, dATAC)")
for k in [x for x in VIRAL if x in have]:
    for y in ["dK27", "dC", "dATAC"]:
        if y not in E.columns:
            continue
        xs = [f"l_{k}"] + ECOV + (["l_polII"] if "l_polII" in E.columns else [])
        fit(E, y, xs, f"{y} on {k}", [f"l_{k}"])

# --------------------------------- 4. gene level: does a landscape with IE2 fall less?
log("\n4. gene level: does the gene's penalty depend on how much of its landscape carries IE2?")
best = "IE2_DFF" if "IE2_DFF" in have else ("IE2_rep1" if "IE2_rep1" in have else None)
if best:
    thr = E[best].quantile(0.8)
    ag = E.assign(hit=(E[best] >= thr).astype(float)).groupby("gene_id").agg(
        share_IE2=("hit", "mean"), n_el=("hit", "size"),
        mean_IE2=(f"l_{best}", "mean")).reset_index()
    M = P.merge(ag, on="gene_id", how="inner")
    log(f"   IE2 'occupied' = top quintile of {best} ({thr:.3f}); genes {len(M)}; "
        f"median share of a landscape occupied {M.share_IE2.median():.2f}")
    GCOV = ["logTPM", "prom_CpG_oe", "log_len", "prom_ATAC", "prom_K27", "dT_dist", "dT_prom",
            "cls", "abc_TEAD1_share_HiChIP"]
    for y in ["dRNA", "mle_TT_72h", "mle_total_72h"]:
        if y not in M.columns:
            continue
        fit(M, y, ["ln1n", "share_IE2"] + GCOV, f"{y}: penalty and IE2 share",
            ["ln1n", "share_IE2"])
        M["i_ie2"] = (M.ln1n - M.ln1n.mean()) * (M.share_IE2 - M.share_IE2.mean())
        fit(M, y, ["ln1n", "share_IE2", "i_ie2"] + GCOV, f"{y}: + their interaction", ["i_ie2"])
    # The sham-factor control. share_IE2 is built from a ChIP signal, and ChIP signal is high
    # wherever chromatin is open. So the same construction is repeated with the Pol II ChIP of the
    # same series in place of IE2: it is not a viral factor, so whatever it produces here is the
    # part of the IE2 result that open chromatin alone can make.
    if "PolII_ctl" in have:
        tp = E.PolII_ctl.quantile(0.8)
        ag2 = E.assign(hit=(E.PolII_ctl >= tp).astype(float)).groupby("gene_id").agg(
            share_sham=("hit", "mean")).reset_index()
        M = M.merge(ag2, on="gene_id", how="left")
        log("")
        log("   sham control: the same with Pol II ChIP in place of IE2")
        for y in ["dRNA", "mle_TT_72h", "mle_total_72h"]:
            if y not in M.columns:
                continue
            M["i_sham"] = (M.ln1n - M.ln1n.mean()) * (M.share_sham - M.share_sham.mean())
            fit(M, y, ["ln1n", "share_sham", "i_sham"] + GCOV, f"{y}: sham interaction",
                ["i_sham"])
            fit(M, y, ["ln1n", "share_IE2", "i_ie2", "share_sham", "i_sham"] + GCOV,
                f"{y}: IE2 interaction with the sham in the model", ["i_ie2", "i_sham"])
    M.to_csv(OUT / "genes_IE2.tsv.gz", sep="\t", index=False)

# --------------------------------- 5. the independent Pol II ChIP pair
if "PolII_mock" in have and "PolII_inf" in have:
    log("\n5. independent check of B2: Pol II ChIP, uninfected against infected HFF (GSE185618)")
    pc = np.nanmedian(E.PolII_mock[E.PolII_mock > 0]) * 0.1
    E["dPolII_chip"] = np.log2((E.PolII_inf + pc) / (E.PolII_mock + pc))
    E["c_v"] = E.viral_norm - E.viral_norm.mean()
    fit(E, "dPolII_chip", ["c_v"] + ECOV, "d Pol II ChIP on viral contact", ["c_v"])
    BINS = [2e4, 5e4, 1.5e5]
    E["dbin"] = np.digitize(10 ** E.log_dist, BINS)
    for b, lab in enumerate(["<20 kb", "20-50 kb", "50-150 kb", ">150 kb"]):
        fit(E[E.dbin == b], "dPolII_chip", ["c_v"] + ECOV, f"   {lab}", ["c_v"])
    log("   B2 found with PRO-seq: +0.25 at every distance. Same sign here means two assays,")
    log("   two labs, same conclusion.")

E.to_csv(OUT / "elements_viral_tf.tsv.gz", sep="\t", index=False)
log("\n6. how to read this")
log("   above background, follows TEAD1 loss, and protects -> Ira's alternative-factor hypothesis")
log("   survives. Above background but absorbed by the Pol II control -> it is ChIPability, not")
log("   binding. Above background, no relation to TEAD1 loss, no protection -> the virus is on the")
log("   host's elements but is not replacing TEAD1 there.")
log("\ndone")
