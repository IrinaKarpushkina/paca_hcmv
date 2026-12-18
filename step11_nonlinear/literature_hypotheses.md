# Papers → our results → hypotheses to test (4 Nov 2026)

Source of the papers: PubMed (DOIs below). **Important:** I read **abstracts only**, not the full texts. Everything said here about
methodological detail has to be checked against the papers themselves before it is cited in the report.

Hypotheses are labelled **H** followed by the number of the paper they come from (H1.1, H1.2, H2.1, ...); the same labels are used in
`results_hyp_batch1.md` and `results_hyp_batch2.md`.

Labels of our own results:

* **R1** — penalty for the size of the distal input (step 7: −0.225 per log(1+n); steps 10–11: in reality this is total baseline contact + the number of enhancers nearby);
* **R2** — the composition of the input (TEAD1 share, motifs) does not matter (steps 7, 11);
* **R3** — change in a gene's own elements (dAct) barely predicts the gene (step 9 V3);
* **R4** — change in contact strongly predicts ΔRNA (step 9, +0.30);
* **R5** — CpG-rich promoters fall less (CpG o/e β ≈ +0.96);
* **R6** — induced genes carry no penalty (step 7);
* **R7** — H3K27ac falls at distal elements (−0.91), not at promoters; accessibility shifts towards promoters (step 8);
* **R8** — super-enhancers and shared elements pay *less*; the penalty is paid by independent "private" inputs (step 10);
* **R9** — the penalty is convex: it is concentrated in the top quartile of input size (step 11).

---

## 1. Bergman et al. 2022, Nature — compatibility rules for enhancers and promoters

[doi:10.1038/s41586-022-04877-w](https://doi.org/10.1038/s41586-022-04877-w)

**What they did.** ExP STARR-seq: 1,000 enhancers × 1,000 promoters in K562, every combination in a reporter.

**Key conclusions.**

* Most enhancers activate all promoters to roughly the same degree: there is almost no "this enhancer for that promoter" specificity.
* Enhancer and promoter activities **multiply** (R = 0.82 for the final RNA).
* Housekeeping promoters carry their own activating motifs (GABPA, YY1) and **respond more weakly** to distal enhancers.
  Promoters of variably expressed genes lack those motifs and respond more strongly.

**How it relates to us.**

* Explains **R2**: if enhancers are interchangeable, which TF sits on them is irrelevant for the gene. What matters is how much enhancer signal reaches it.
* Explains **R5**: CpG/housekeeping promoters are self-sufficient, so the loss of enhancers hits them less.
* Gives a quantitative model for **R1**: if infection multiplies the output of *all* enhancers by a common factor k < 1, then
  ΔRNA ≈ log[(P + k·E)/(P + E)], where P is the promoter's own contribution and E the total enhancer input.
  The larger the fraction E/(P+E), the bigger the drop. At a small fraction there is almost no drop; at a large one it approaches log k.
  This is exactly the **convexity of R9**: the function is nearly flat at small E and falls steeply at large E.
* Limitations: K562, a reporter outside chromatin, no infection. Multiplicativity in an endogenous context is not guaranteed.

**Hypotheses.**

* **H1.1 (promoter class modulates the penalty).** An "input size × promoter class" interaction: CpG-rich and housekeeping promoters
  (and promoters carrying GABPA/YY1 motifs) have a shallower penalty slope.
  *Test:* model 2 + `ln_win × prom_CpG_oe` and `l_sum_cc × prom_CpG_oe`; separately by the HRT list and by promoter motifs (HOMER/FIMO).
  *Data:* available. *Refutation:* the slope is the same in every class.
* **H1.2 (functional form).** The dependence of ΔRNA on the input E is described better by a saturating form log[(P + kE)/(P + E)] with a single
  global k than by a linear form or by log(1+n).
  *Test:* nonlinear least squares with P approximated by the promoter's baseline activity, comparison of AIC; check k in HS68 and NHDF.
  *Refutation:* a GAM or linear model has a better AIC, or k differs strongly between genes for no visible reason.
* **H1.3 (k is global).** If k is estimated separately by group (with TEAD1 / without, E-box / AP-1), the estimates agree.
  This is the formal version of R2: "one tax for all".

---

## 2. Ball et al. 2022, Viruses — global changes in host transcription under HCMV (PRO-seq)

[doi:10.3390/v14040779](https://doi.org/10.3390/v14040779)

**What they did.** PRO-seq (nascent RNA at nucleotide resolution) in HFF across lytic infection; DFF-ChIP.

**Key conclusions.**

* Rapid induction of innate immunity genes, with different kinetics in different subgroups.
* **Pol II initiation barely changes**, but from 24 h onwards the release of Pol II from pausing into elongation increases, strongly by late times.
* The effects depend in part on viral genome replication.
* Pol I activity increases; Pol III transcription (tRNAs) is strongly rewired.

**How it relates to us.**

* Important for interpreting **R7**: if initiation at promoters barely changes while elongation control does, then the main target is
  the stage that enhancers regulate via pausing and release from it (P-TEFb, BRD4, Mediator). This is compatible with an "enhancer tax".
* **R6**: the induction of immune genes runs by its own, promoter-driven route.
* The dependence on viral replication is a direct bridge to **scRNA**: the effect should grow with viral load.
* Caution: "increased release from pausing" is a global trend; which genes it happens on, and how it relates to enhancers, is not visible from the abstract.

**Hypotheses.**

* **H2.1 (enhancer-dependent genes lose elongation, not initiation).** Under HCMV, genes with a large input lose Pol II density in the gene body
  relative to the promoter pause (the pausing index rises), while genes with a small input do not.
  *Test:* their PRO-seq (GEO accession given in the paper) → per-gene pausing index → relation to our `l_sum_cc`/`ln_win`. Assemblies (hg19/hg38) and cell type (HFF vs HS68) have to be matched.
* **H2.2 (dependence on replication).** When viral DNA replication is blocked (if the data contain a PAA/ganciclovir condition), the penalty for input size
  weakens. *Data:* check whether such conditions exist in their GEO submission.
* **H2.3 (growth over time).** In their time course, the penalty for input size grows from early to late time points.
  This is the same question as the scRNA one, but on bulk data with several time points.

---

## 3. Lee et al. 2019, mBio — siRNA screen of host factors for HCMV

[doi:10.1128/mBio.01651-19](https://doi.org/10.1128/mBio.01651-19)

**What they did.** A screen of 6,881 siRNAs: 47 proviral and 68 antiviral factors. Among the proviral ones are the **Mediator complex**, the proteasome and splicing.

**How it relates to us.** It shows that the virus **needs** Mediator. That is a necessary condition for the coactivator-competition hypothesis,
but not proof: dependence ≠ taking it away from the host.

**Hypothesis.**

* **H3.1 (the virus occupies Mediator).** In infected cells the share of Mediator (MED1/MED12/MED26) on viral genomes rises, while on host distal
  enhancers it falls more than at promoters.
  *Data:* we have none. A public Mediator ChIP/CUT&RUN under HCMV is needed. A separate GEO search; if nothing turns up, this becomes a "what needs to be measured" item.

## 4. Obergfäll et al. 2024, Pharmaceutics — CDK8 and HCMV replication

[doi:10.3390/pharmaceutics16091238](https://doi.org/10.3390/pharmaceutics16091238)

**What they did.** CDK8 inhibitors (the kinase module of Mediator) and siRNA. HCMV replication drops at nanomolar doses, most strongly at the late stage.

**How it relates to us.** The same as point 3: the virus depends heavily on the Mediator kinase, especially late, when viral genomes are abundant.
This is compatible with the virus's demand for coactivators peaking by 48 h.

**Hypothesis.**

* **H4.1 (genes sensitive to CDK8/Mediator coincide with our "vulnerable" genes).** Genes that fall under CDK8/Mediator inhibitors in uninfected fibroblasts
  (public datasets with CDK8i or MED degradation, if any can be found) overlap with genes that have a large distal input and a large ΔRNA under HCMV.
  *Test:* enrichment / rank correlation. The data still have to be found.

## 5. Groves et al. 2021, PNAS — bromodomain proteins (BRD4) in HCMV latency and reactivation

[doi:10.1073/pnas.2023025118](https://doi.org/10.1073/pnas.2023025118)

**Key conclusions.** In latency, P-TEFb (CDK9/CycT1) is held in repressive complexes through its interaction with BRD4. BET inhibitors release
P-TEFb and switch on the lytic genes.

**How it relates to us.** This is **myeloid latency**, not lytic infection of fibroblasts, so direct applicability is low.
Its value is in showing that the distribution of P-TEFb/BRD4 is a lever the virus–host system genuinely uses.
BRD4 is the classic bridge from enhancer to Pol II pausing, so if the virus pulls P-TEFb towards itself in lytic infection, enhancer-dependent host genes should suffer first.

**Hypothesis.**

* **H5.1 (BET sensitivity ≈ vulnerability to HCMV).** The genes that fall under JQ1/I-BET in uninfected fibroblasts (public datasets) are the genes with a large
  distal input, and they are the same genes that fall under HCMV. Expectation: a positive relation between "drop under JQ1" and ΔRNA_HCMV, partly explaining R1.
  Importantly, by step 10 (**R8**) the effect should not be concentrated in super-enhancers. If it is, that is a contradiction that has to be sorted out.

---

## 6. Rosencrance & Walsh 2025, Nat Commun — Hi-C, TT-seq and CUT&RUN under HCMV (the source of our NHDF data)

[doi:10.1038/s41467-025-62921-5](https://doi.org/10.1038/s41467-025-62921-5)

**What they did.** Hi-C (large- and small-scale organisation), nascent transcriptomics (TT-seq — the data we already use), CUT&RUN.
They studied the role of microtubule-generated forces on the nucleus (mechanotransduction), with RNAi of two effectors.

**Key conclusions (from the abstract).**

* HCMV strongly changes chromosome organisation at both large and small scales.
* Transcriptional changes correlate with the reorganisation of the genome.
* A "neuronal" gene signature is induced in fibroblasts.
* **Viral genomes preferentially localise to highly euchromatic compartments and further disrupt host gene transcription.**
* Microtubule mechanotransduction affects compartment-level contacts and virus–host contacts differently.

**How it relates to us.**

* The most direct link to **R1/R9**: genes with a large distal input live in the most active euchromatin (the A compartment, dense enhancer regions),
  which is exactly where the virus lands. Local coactivator depletion or physical displacement explains why those genes pay the most.
* It may also explain **R4**: a change in contact reflects the reorganisation of the gene's surroundings, not only of the loop itself.
* Mechanotransduction connects to YAP/TAZ–TEAD (YAP is a mechanosensitive cofactor). This is a possible common origin for both the TEAD1 loss and the nuclear reorganisation.
* This is the same experiment (NHDF, siControl) from which we took the TT-seq. The Hi-C/CUT&RUN are most likely from the same cells, which removes the problem of transferring between cell lines.

**Hypotheses.**

* **H6.1 (proximity to the virus).** Genes with a large distal input have more Hi-C contacts with the viral genome (normalised for coverage and compartment),
  and viral contact partly mediates the penalty (R1 weakens once contact with the virus is added to the model).
  *Data:* their Hi-C (accession to be confirmed). **This is a task for a separate thread.**
* **H6.2 (compartment shift).** Genes with a large input shift more in compartment score (A → weaker A) and lose more TT-seq signal.
* **H6.3 (mechanics ↔ TEAD1).** In their siRNA conditions for microtubule effectors, the response of YAP/TEAD targets changes. If it does, that links the TEAD1 loss to nuclear mechanics.
  *Data:* their TT-seq for the siRNA conditions (we currently have siControl only).
* **H6.4 (transferability of our features).** Our HS68 landscape predicts their NHDF Hi-C changes (promoter–enhancer contacts), i.e. "input size" is
  a property of the locus, not of the cell line.

---

## 7. Zanconato et al. 2015, Nat Cell Biol — YAP/TAZ/TEAD and AP-1 at shared enhancers

[doi:10.1038/ncb3216](https://doi.org/10.1038/ncb3216)

**Key conclusions.** The YAP/TAZ transcriptional response runs mainly through **composite elements** where TEAD and AP-1 sit together;
YAP/TAZ/TEAD and AP-1 form a complex and activate genes synergistically (breast cancer cells).

**How it relates to us.**

* Explains part of **R2**: splitting elements into "TEAD1 / non-TEAD1" by ChIP peak cuts a single programme in half. Many "non-TEAD1" elements are AP-1 elements of the same programme.
* An interesting discrepancy: in our data **AP-1 elements are resistant** (step 4), and the AP-1 share of the input is mildly protective (step 7: +0.10). A possible reason:
  during infection AP-1 is itself activated by stress, so AP-1 elements hold on through AP-1 even as they lose TEAD1.

**Hypotheses.**

* **H7.1 (composite elements behave like TEAD1 elements).** Elements carrying both a TEAD and an AP-1 motif but no TEAD1 peak lose activity like TEAD1 elements,
  while pure AP-1 elements do not. *Data:* available (step 5 motifs, step 4 dAct).
* **H7.2 (a continuous TEAD1 measure instead of a threshold).** If the binary "TEAD1 share" is replaced by the continuous TEAD1 signal (bigWig) across all elements,
  composition either still adds no predictive power (in which case R2 holds) or does add some (in which case R2 was an artefact of the threshold).

## 8. Alexander et al. 2019, eLife — transcription without enhancer proximity (live imaging)

[doi:10.7554/eLife.41769](https://doi.org/10.7554/eLife.41769)

**Key conclusions.** In live ESCs, Sox2 and its obligatory enhancer (SCR) show no increased spatial proximity, and transcriptional bursts are
**not** linked to moments of approach. The enhancer is required, but physical contact at the moment of transcription is not.

**How it relates to us.**

* Explains why a binary "loop kept / loop lost" works poorly: contact ≠ function.
* And yet our continuous Δcontact (**R4**) does work. That is compatible with Δcontact in H3K27ac HiChIP reflecting the general "active environment"
  (acetylation, transcription) and possibly being a consequence of transcription rather than its cause.

**Hypothesis.**

* **H8.1 (direction of the contact ↔ transcription link).** If contact is a consequence, then the change in contact should correlate better with ΔTT-seq
  (1 h of synthesis) of the same gene than with changes at neighbouring non-expressed elements; and the drop in contact should not precede the drop in synthesis in time.
  A full test needs a perturbation or a time course. It can be tested in part on the time-resolved data of Ball 2022 / Rosencrance & Walsh (72 vs 96 h).

## 9. Li et al. 2022, mBio — IE2 both activates and represses initiation (PRO-seq, DFF-ChIP)

[doi:10.1128/mbio.00337-22](https://doi.org/10.1128/mbio.00337-22)

**Key point.** The viral IE2 controls transcription of viral genes in three context-dependent ways: it activates initiation, represses it, and modulates elongation.
**The link to us** is weak (this is about viral promoters). It is useful as a candidate: IE2 could directly activate some of the induced host genes (**R6**).
**H9.1:** promoters of induced host genes are enriched for IE2 motifs/sites (if a public IE2 ChIP under infection exists).

---

## 10. Hypotheses by priority

| Priority | Hypothesis | What it tests | Data | Cost |
|---|---|---|---|---|
| 1 | **H1.1** promoter class modulates the penalty | multiplicative model (Bergman) | available | < 1 h |
| 1 | **H-identity** (from the previous document): the penalty weakens after adjusting for identity/pathway genes | an alternative to all of the mechanisms | public gene sets | ~1 h |
| 1 | **H1.2/H1.3** saturating form with a single global k | quantitative model of R1, R2, R9 | available | 1–2 h |
| 2 | **H7.1, H7.2** composite TEAD+AP-1 elements; continuous TEAD1 | where R2 comes from | available | 1–2 h |
| 2 | **H6.1, H6.2** proximity to the virus / compartment shift | mechanism of R1 through the virus | Hi-C Rosencrance & Walsh | **separate thread** |
| 2 | scRNA: the penalty grows with viral load | generality and dose–response | GSE165291 | half a day |
| 3 | **H2.1–H2.3** elongation vs initiation, time, replication | which stage the infection hits | PRO-seq Ball 2022 | half a day to a day |
| 3 | **H4.1, H5.1** vulnerable genes = Mediator/BET-sensitive | competition for coactivators | public datasets still to be found | unknown |
| 4 | **H3.1** Mediator moves to the virus | direct proof of competition | needs an experiment or a public ChIP | — |
| 4 | **H6.3, H8.1, H9.1** | side lines | partly | — |
