#!/usr/bin/env python3
"""Step 24, B2 of the plan. Nascent polymerase: is the landscape penalty at initiation or later?

Everything the project measures is RNA - steady-state (total) or an hour's worth (TT-seq). RNA
cannot say WHERE a gene loses: fewer polymerases loaded, or the same number stalling. PRO-seq can,
because it maps the polymerase itself at nucleotide resolution.

Data: GSE113394 (Parida et al.), HFF - human foreskin fibroblasts, the same lineage as HS68 - in
hg38, which is the assembly our viral-contact bins are already in. Two DMSO pairs:
    96 h Towne   against uninfected   <- the primary comparison, closest to our 72-96 h
     4 h TB40/E  against uninfected   <- the early control: at 4 h the landscape effect should be
                                         absent, so it is a built-in negative control, not a
                                         second attempt at the same question.
The flavopiridol arms are left alone: that drug blocks pause release by design and would answer a
different question.

Three windows per gene, on its own strand:
    pause   TSS -50 .. +300      polymerase loaded and paused at the promoter
    body    TSS +500 .. +10000   polymerase that has been released and is elongating
    index   pause - body         the standard pausing index, in log2
and per element, both strands, +-1 kb of its hg38 position (eRNA is bidirectional).

LIMITATION, stated rather than hidden: these libraries have no spike-in, so each is scaled to the
total signal over all host promoter bodies. Every absolute level is therefore arbitrary. All the
tests below are slopes and interactions, which a global scale factor cannot create or destroy -
this is the same constraint step 16 identified for the BPM tracks.

Usage: python 181_proseq.py <bw_dir> <promoters.tsv.gz> <elements.tsv.gz> <out_dir>
"""
from __future__ import annotations
import sys, pathlib
import numpy as np, pandas as pd
import pyBigWig
import statsmodels.api as sm

BWD, PRO, ELE, OUT = (pathlib.Path(p) for p in sys.argv[1:5])
OUT.mkdir(parents=True, exist_ok=True)
REP = open(OUT / "report_proseq.txt", "w", encoding="utf8")

LIB = {"mock_Towne": "GSM3104912_UninfTowne-DMSO-hg38-PRO-Seq-dedup",
       "inf96_Towne": "GSM3104914_96hTowne-DMSO-hg38-PRO-Seq-dedup",
       "mock_TB40E": "GSM3104909_PRO-Seq-DMSO-UninfTB40E-hg38",
       "inf4_TB40E": "GSM3104910_PRO-Seq-DMSO-4hTB40E-hg38"}
PAIRS = [("Towne_96h", "inf96_Towne", "mock_Towne", "primary, 96 h"),
         ("TB40E_4h", "inf4_TB40E", "mock_TB40E", "early control, 4 h"),
         ("mockVmock", "mock_Towne", "mock_TB40E", "TECHNICAL NULL")]
# The third pair compares the two UNINFECTED libraries of the two experiments against each other.
# Nothing biological separates them, so any slope it produces is made by library depth, the
# pseudo-count and mappability. It is the yardstick the other two pairs are read against: a slope
# the null also produces is not a result.
GCOV = ["logTPM", "prom_CpG_oe", "log_len", "prom_ATAC", "prom_K27", "dT_dist", "dT_prom",
        "cls", "abc_TEAD1_share_HiChIP"]
ECOV = ["activity", "GC_full", "CpG_oe", "E1"]


def log(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    REP.write(s + "\n")
    REP.flush()


def opener(stem: str) -> tuple:
    return (pyBigWig.open(str(BWD / f"{stem}-FW.bw")),
            pyBigWig.open(str(BWD / f"{stem}-RV.bw")))


def grab(bw, chrom: str, lo: int, hi: int, sizes: dict) -> float:
    n = sizes.get(chrom)
    if n is None:
        return np.nan
    lo, hi = max(0, int(lo)), min(int(n), int(hi))
    if hi <= lo:
        return np.nan
    v = bw.stats(chrom, lo, hi, type="sum", exact=True)[0]
    return 0.0 if v is None else abs(float(v))


log("=== step 24 / B2: nascent polymerase (PRO-seq, GSE113394, HFF, hg38) ===")
P = pd.read_csv(PRO, sep="\t")
E = pd.read_csv(ELE, sep="\t")
P = P.dropna(subset=["tss38", "chrom"]).copy()
E = E.dropna(subset=["pos38", "chrom"]).copy()
log(f"genes with an hg38 TSS: {len(P)};  elements with an hg38 position: {len(E)}")

bws = {k: opener(v) for k, v in LIB.items()}
sizes = {k: v[0].chroms() for k, v in bws.items()}
ex = next(iter(sizes.values()))
log(f"bigWig chromosomes: {len(ex)}, example names {list(ex)[:3]}")

# ------------------------------------------------------------------ extract signal
for k, (fw, rv) in bws.items():
    sz = sizes[k]
    sense = np.where(P.strand.astype(str).str.startswith("-"), 1, 0)   # 1 -> RV is the sense track
    pa, bo = [], []
    for i, (c, t, s) in enumerate(zip(P.chrom.astype(str), P.tss38.astype(int), sense)):
        bw = rv if s else fw
        if s:                                    # minus strand: downstream is decreasing coordinate
            pa.append(grab(bw, c, t - 300, t + 50, sz))
            bo.append(grab(bw, c, t - 10_000, t - 500, sz))
        else:
            pa.append(grab(bw, c, t - 50, t + 300, sz))
            bo.append(grab(bw, c, t + 500, t + 10_000, sz))
    P[f"pause_{k}"], P[f"body_{k}"] = pa, bo
    el = [grab(fw, c, p - 1000, p + 1000, sz) + grab(rv, c, p - 1000, p + 1000, sz)
          for c, p in zip(E.chrom.astype(str), E.pos38.astype(int))]
    E[f"el_{k}"] = el
    scale = np.nansum(P[f"body_{k}"])
    log(f"   {k:12s} total promoter-body signal {scale:.3g}; "
        f"elements with signal > 0: {(np.array(el) > 0).mean() * 100:.1f}%")
    for d, col in ((P, f"pause_{k}"), (P, f"body_{k}"), (E, f"el_{k}")):
        d[col] = d[col] / scale * 1e6                       # per million of host promoter signal

# ------------------------------------------------------------------ log2 changes
for name, inf, mk, _ in PAIRS:
    for d, pref in ((P, "pause"), (P, "body"), (E, "el")):
        a, b = d[f"{pref}_{inf}"], d[f"{pref}_{mk}"]
        pc = np.nanmedian(b[b > 0]) * 0.1
        d[f"d{pref}_{name}"] = np.log2((a + pc) / (b + pc))
    P[f"dindex_{name}"] = P[f"dpause_{name}"] - P[f"dbody_{name}"]

# A log-ratio of two near-empty windows is pseudo-count noise, and how much noise depends on the
# library's depth - which is exactly how a spurious slope on ln(1+n) gets made. So each comparison
# is also run on the genes where BOTH libraries have real coverage.
for name, inf, mk, _ in PAIRS:
    thr = P[f"body_{mk}"][P[f"body_{mk}"] > 0].quantile(0.25)
    P[f"cov_{name}"] = (P[f"body_{mk}"] >= thr) & (P[f"body_{inf}"] > 0)
    log(f"   {name}: genes with usable coverage in both libraries "
        f"{P[f'cov_{name}'].sum()} of {len(P)}")

P["ln1n"] = np.log1p(P.n_all)
E["ln1n"] = np.log1p(E.n_all)
P.to_csv(OUT / "proseq_genes.tsv.gz", sep="\t", index=False)
E.to_csv(OUT / "proseq_elements.tsv.gz", sep="\t", index=False)

# ---------------------------------------------- 0. does this dataset's response resemble ours?
log("\n0. sanity: does the public dataset agree with our own responses at all?")
for name, _, _, note in PAIRS:
    for y in ["dRNA", "mle_TT_72h", "mle_total_72h"]:
        if y not in P.columns:
            continue
        s = P[[f"dbody_{name}", y]].replace([np.inf, -np.inf], np.nan).dropna()
        log(f"   {name:10s} ({note:19s}) Spearman(d body PolII, {y:14s}) = "
            f"{s[f'dbody_{name}'].corr(s[y], method='spearman'):+.3f}  n={len(s)}")


def fit(d: pd.DataFrame, y: str, xs: list[str], label: str, report: list[str]) -> None:
    s = d[[y] + xs].replace([np.inf, -np.inf], np.nan).dropna()
    if len(s) < 300:
        log(f"   {label:46s} too few rows ({len(s)})")
        return
    m = sm.OLS(s[y].astype(float), sm.add_constant(s[xs].astype(float))).fit(cov_type="HC3")
    ci = m.conf_int()
    parts = "  ".join(f"{c}={m.params[c]:+.3f} [{ci.loc[c, 0]:+.3f}; {ci.loc[c, 1]:+.3f}]"
                      f" p={m.pvalues[c]:.1e}" for c in report)
    log(f"   {label:46s} n={len(s):5d}  {parts}")


# ------------------------------------ 1. the penalty in nascent polymerase, at the gene level
log("\n1. does the landscape penalty exist in nascent polymerase, and at which step?")
log("   body  = polymerase elongating (release and beyond)")
log("   pause = polymerase loaded at the promoter (initiation)")
log("   index = pause - body: positive means polymerase arrives but does not leave")
for name, _, _, note in PAIRS:
    for pref in ["body", "pause", "index"]:
        fit(P, f"d{pref}_{name}", ["ln1n"] + GCOV, f"{name} ({note}): d {pref}", ["ln1n"])
    log("      the same, restricted to genes with real coverage in both libraries:")
    for pref in ["body", "pause", "index"]:
        fit(P[P[f"cov_{name}"]], f"d{pref}_{name}", ["ln1n"] + GCOV,
            f"   {name}, covered only: d {pref}", ["ln1n"])

# ----------------------------------- 2. elements: does polymerase follow contact or not?
log("\n2. elements: polymerase against contact with the virus, with the distance interaction")
log("   this is the same model as B1, with d PolII in place of d contact")
E["c_v"] = E.viral_norm - E.viral_norm.mean()
E["c_ld"] = E.log_dist - E.log_dist.mean()
E["v_ld"] = E.c_v * E.c_ld
for name, _, _, note in PAIRS:
    fit(E, f"del_{name}", ["c_v", "c_ld", "v_ld"] + ECOV, f"{name}: d PolII at elements",
        ["c_v", "c_ld", "v_ld"])
log("\n   and inside distance bins, as B1 did")
BINS = [0, 2e4, 5e4, 1.5e5, np.inf]
E["dbin"] = np.digitize(10 ** E.log_dist, BINS[1:-1])    # log_dist is log10, as in B1
log(f"   median element distance: {10 ** E.log_dist.median() / 1000:.0f} kb; "
    f"bin sizes {E.dbin.value_counts().sort_index().to_dict()}")
for name, _, _, _ in PAIRS:
    for b in range(4):
        s = E[E.dbin == b]
        lab = ["<20 kb", "20-50 kb", "50-150 kb", ">150 kb"][b]
        fit(s, f"del_{name}", ["c_v"] + ECOV, f"{name}, {lab}", ["c_v"])

# --------------------------- 3. per-element loss against the size of the landscape
log("\n3. per-element polymerase loss against how many elements the gene has")
log("   a model where every distal element simply becomes less productive predicts no slope here")
ag = E.groupby("gene_id").agg(**{f"mean_del_{n}": (f"del_{n}", "mean") for n, *_ in PAIRS},
                              n_el=("activity", "size")).reset_index()
M = P.merge(ag, on="gene_id", how="inner")
for name, _, _, note in PAIRS:
    fit(M, f"mean_del_{name}", ["ln1n"] + GCOV, f"{name}: mean d PolII per element", ["ln1n"])

log("\n4. how to read this")
log("   penalty in `body` but not in `pause` -> the landscape acts after initiation: polymerase is")
log("   loaded and fails to be released or to elongate.")
log("   penalty in `pause` too -> fewer polymerases are loaded, i.e. the landscape acts on")
log("   initiation itself, which is what an enhancer is classically supposed to control.")
log("   the 4 h pair should show much less of whatever the 96 h pair shows; if it shows the same,")
log("   the signal is not infection-driven and nothing here can be concluded.")
log("\ndone")
