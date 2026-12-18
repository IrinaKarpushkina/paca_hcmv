# Step 12, test 2: NHDF Hi-C (Rosencrance & Walsh 2025, GSE284783) against the penalty for the size of the distal input

*4 November 2026, run on Ira's computer (WSL, venv `_data_local/venv_hic`: hic-straw, pyBigWig). Scripts are in `scripts/`, reports in `results/report_*.txt`.*

## 0. Data

* **Hi-C** (`.hic`, hg38+TB40E, normalisations NONE/VC/VC_SQRT/SCALE; the files carry no KR, so we used **SCALE**). We downloaded 6 of the 19 files (22 GB):
  72 h mock r1/r2 (HiC01, HiC05), 72 h MOI5 r1/r2 (HiC02, HiC06), 96 h MOI5 r1/r2 (HiC15, HiC16).
  **There is no 96 h mock in GEO**, so 96 h is compared against the 72 h mock. Not downloaded (the ~25 GB budget): 120 h mock/MOI5 ×2 (15.6 GB)
  and siControl/siSUN1/siATAT1 at 72 h (≈27 GB). Links, sizes and sha256 are in `_data_local/geo/GSE284783/MANIFEST.tsv`.
* **bigWig** (`cov_norm`, unstranded) exist only for siControl-A/B, mock and MOI5, 96 h rep2 and 72 h rep1:
  TT-seq, 8 files in `_data_local/geo/GSE284780/`, and total RNA, 8 files in `_data_local/geo/GSE284781/` (the manifests are in the same folders).
* Genes were carried from hg19 to hg38 by Ensembl gene_id (Ensembl 110 GTF, `_data_local/ext/`): 98.8% of 6 995 genes.
* Depth: cis contacts from 10 kb to 10 Mb are 0.9 and 1.2×10⁸ in mock, 0.8 and 1.0×10⁸ in inf72, 0.23 and 0.48×10⁸ in inf96 (inf96 r1 is a shallow library).

## 1. P(s): the curve barely changes between 50 kb and 1 Mb, and contacts beyond 1 Mb are lost (`report_ps.txt`)

* Slope of log P(s) between 50 kb and 1 Mb: mock −1.050/−1.056; inf72 −1.067/−1.074; inf96 −1.072/−1.082 (the replicates agree).
* log2 P_inf/P_mock (the shape of the curve) by band, <50 / 50–200 / 200–500 / 500–1000 kb / >1 Mb:
  inf72 ≈ +0.04…+0.13 / +0.02…+0.05 / +0.02…+0.07 / −0.03…+0.03 / **−0.28…−0.45**; inf96 ≈ +0.15…+0.20 / −0.04…−0.06 / −0.04…−0.06 / −0.09…−0.11 / **−0.39…−0.61**.
  Slope of the ratio between 50 kb and 1 Mb: −0.04…−0.11 log2 per 10× (in HiChIP it was −0.46…−0.61).
* The peak of the derivative (the cohesin loop size) is at ~114 kb in every sample (inf96 r2 at 144 kb). **There is no shift.**
* So on the genome average the loop extrusion effect (50 kb to 1 Mb) is weak. The main change is the loss of long-range (>1 Mb, compartmental) contacts together with a gain of the very shortest ones.

## 2. But on the HiChIP links themselves, Hi-C does reproduce the drop with distance (`report_links_hic.txt`)

The E–P links from HiChIP HS68 (35 469) were placed in hg38 as TSS(hg38) plus the offset taken from hg19; contact is the sum of a 3×3 block of 10 kb bins.

| band | HiChIP dC (raw / KR) | Hi-C inf72 | expected from P(s) | observed − expected | Hi-C inf96 |
|---|---|---|---|---|---|
| <50 kb | +0.15 / +0.25 | +0.10 | +0.03 | +0.06 | +0.23 |
| 50–200 kb | −0.22 / 0.00 | −0.02 | +0.03 | −0.05 | −0.08 |
| 200–500 kb | −0.50 / −0.22 | −0.12 | +0.05 | −0.17 | −0.17 |
| >500 kb | −0.82 / −0.39 | −0.29 | 0.00 | −0.27 | −0.31 |

* Slope per 10× of distance: inf72 **−0.29** [−0.31; −0.27], or −0.26 after subtracting the overall P(s); inf96 −0.43 (−0.31). Adjusting for the element's own dK27/dATAC changes nothing.
* Correlation between the change in contact on the HiChIP links (HS68, 48 h) and in Hi-C (NHDF, 72 h): Spearman 0.38 (0.40 for well covered links).
* **Conclusion:** the pattern "distant E–P contacts are lost more" is real and reproduces in an independent cell type and an independent method. It is not a HiChIP artefact.
  Its size is roughly that of HiChIP-KR, about half of raw. It is a property of the active E–P links specifically, on top of the genome-average P(s), and not of the whole curve.

## 3. Compartments (`report_compartments.txt`, `saddle_strength.tsv`)

* E1 at 100 kb (computed per chromosome arm, phased on the pooled mock, oriented by gene density): mock replicates r = 0.97; inf72 r = 0.87; mock vs inf 0.79–0.87.
* **Saddle strength (AA+BB)/2AB on the mock E1: mock 3.68 / 3.70 → inf72 2.30 / 2.33 → inf96 2.45 / 2.61** (≈ −35%). AB grows (0.44 → 0.59) and AA falls (1.44 → 1.09–1.20).
* ΔE1 averages −0.41 SD (72 h) and −0.30 SD (96 h). Strong A→B transitions affect 3.4% of bins and B→A 0.2%. Compartments weaken and A bins shift towards B.

## 4. Insulation (25 kb, 250 kb diamond)

Mock replicates give r = 0.91, but ΔIns between pairs of replicates only r = 0.51 (noisy). Mean ΔIns is ≈ 0 (72 h) and −0.03 (96 h): there is no appreciable global weakening of boundaries.

## 5. Viral contacts (host–chrTB40E, 100 kb)

Host–virus trans contacts: inf72 3.6 and 5.6 million, inf96 0.17 and 1.1 million, mock 70 and 245 (background). Replicate profiles for inf72 agree at r = 0.97.
Enrichment (per bin coverage) correlates with the mock E1 (r = 0.58): the virus contacts mainly the A compartment. VER = the top 10% of bins.

## 6. Genes: Hi-C features do not explain the penalty for input size (`report_gene_hic.txt`, `report_gene_dH.txt`)

Model 2 (BASE + dT_dist, dT_prom + l_sum_cc + ln_win, HC3), on the same set of genes with and without the Hi-C features.

| response | l_sum_cc without Hi-C | with E1, ΔE1, Ins, ΔIns, virus | + HiChIP dC_gene |
|---|---|---|---|
| HS68 | −0.121 | −0.116 (−4%) | −0.123 |
| NHDF tot72 | −0.088 | −0.087 (−1%) | −0.093 |
| NHDF tot96 | −0.083 | −0.081 (−2%) | −0.087 |
| NHDF TT72 | −0.127 | −0.124 (−2%) | −0.130 |
| NHDF TT96 | −0.104 | −0.110 (+6%) | −0.115 |

* The features themselves are strong (R² +0.013…+0.05): **ΔE1 +0.20…+0.26** (genes whose bin moves towards B fall more), **viral contact +0.09…+0.26**
  (genes next to viral DNA fall less), insulation in mock −0.08…−0.13, mock E1 ≈ 0…−0.06.
* Genes with a big input sit slightly more in A (+0.12 SD per unit of l_sum_cc), lose slightly more E1 (−0.07 SD), are more insulated (+0.15 SD)
  and have slightly more viral contact (+0.06 SD). The effects are small, so they do not account for l_sum_cc.
* Interactions: l_sum_cc × ΔE1 **+0.04…+0.12** (significant in HS68, tot72, TT72), that is, the penalty is stronger where the compartment weakens.
  l_sum_cc × viral contact **+0.02…+0.13** (significant in 4 of 5; the VER flag behaves the same way), that is, the penalty is weaker next to the virus. l_sum_cc × mock E1 −0.02…−0.04.
* The change in Hi-C contact on a gene's links (dH_gene, contact-weighted) predicts the response at 72 h (+0.13…+0.16) but not at 96 h,
  and in the full model it is absorbed by HiChIP dC_gene and the Hi-C features. It does not change the penalty either (−0.120 → −0.129).

## 7. Read-through (TT-seq, 0–50 kb past the end of the gene; `report_readthrough.txt`)

7 153 genes have a "clean" window of ≥ 10 kb, and 3 143 of them are expressed (body > 0.5 in every TT sample).
RT = log2(past the gene / body). ΔRT (inf − mock): TT72 median **+0.40** (71% of genes above 0), TT96 **+0.72** (80%); the effect is weaker in total RNA (−0.07 / +0.34).
**Infection clearly increases transcription past the ends of genes.** But ΔRT is related neither to ΔIns (ρ = 0.03) nor to l_sum_cc (ρ = 0.04–0.08; the partial slope is ≈ 0).
Adding ΔRT to the model does not change the penalty (TT72 −0.153 → −0.158). ΔRT itself does track the fall of the gene (−0.12…−0.20), but that is partly
mechanical: RT = past/body, so a falling body raises RT.

## Conclusion

1. **Channel A (architectural) is confirmed by independent data.** On the active E–P links, NHDF Hi-C reproduces the drop of contact
   with distance (−0.26…−0.43 log2 per 10×, r = 0.38 with HiChIP). The global P(s) meanwhile barely changes between 50 kb and 1 Mb,
   and the peak of the derivative does not shift. This is not a general loss of cohesin across the genome but a loss of long-range contacts at the active
   E–P links specifically, against a background of weakening compartments (saddle −35%, loss of contacts beyond 1 Mb).
2. **Hi-C does not explain the penalty for input size.** The compartment, its change, insulation, viral contact, the change of Hi-C contact on the links
   and read-through together move l_sum_cc by −4 to +6%. This agrees with the result of test 1 and with hypothesis **D** (resource / enhancer output).
3. Hi-C modulates the penalty rather than creating it: it is stronger where the A compartment is lost and weaker next to viral DNA (probably near the
   replication compartments, where Pol II and coactivators gather). That too looks more like a resource picture than a geometric one.

## Limitations

* Different cells and times: HiChIP and RNA are HS68 at 48 h, Hi-C is NHDF at 72/96 h. There is no matching mock for 96 h.
* SCALE normalisation (no KR available). inf96 r1 is shallow (2.3×10⁷ cis contacts).
* Elements were placed in hg38 by their offset from the TSS, without a real liftOver (errors are possible in rearranged regions).
* ΔIns is noisy (replicate r = 0.51). The bigWigs are unstranded, with only one replicate per time point (siControl-A/B used as a pair).

## What has not been done

* 120 h (mock and MOI5) and the siRNA Hi-C were not downloaded (≈43 GB). They can be read remotely through hic-straw by URL if needed.
* GC was not used to orient E1 (the orientation comes from gene density).
