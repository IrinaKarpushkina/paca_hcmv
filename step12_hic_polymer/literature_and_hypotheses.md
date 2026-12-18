# Chromatin remodelling in viral infection: literature and hypotheses for our case

*4 November 2026. Sources found through PubMed. Nothing was run.*

## 0. What "the penalty for a large distal input" means

At an equal loss of TEAD1, genes with more distal enhancers (or with a larger summed HiChIP contact to them in mock) lose more RNA. The number of enhancers and the summed contact cannot be separated linearly, which is why we speak of the size of the distal input rather than the number of enhancers. The dependence is convex: the penalty rises sharply only for the genes with the largest number of private enhancers, that is, enhancers not shared with other genes.

## 1. What we actually know and what we do not

**Observation:** the genes in our group fall, and the fall grows with the size of the distal input. The TEAD1 composition makes no difference.

**The possible explanations come in two classes:**

* **Architectural.** Enhancer–promoter contacts are lost (weaker loop extrusion, weaker A compartments). Genes that depend on many long-range contacts then lose more.
* **Biochemical.** The contacts survive, but each enhancer delivers less: there are not enough coactivators, Pol II, BRD4/Mediator (the virus takes them, or they go to viral genes).

The polymer model tests only the first class. **We do not yet have a hypothesis that the virus strips cohesin, and nobody has tested it directly in HCMV.** Rosencrance & Walsh did not measure cohesin. The cohesin idea comes by analogy with other viruses (section 2).

### What can reasonably be taken from Rosencrance & Walsh 2025 ([DOI](https://doi.org/10.1038/s41467-025-62921-5))

1. Compartments weaken: fewer A–A and B–B contacts, more A–B. Few flips; it is the strength that changes.
2. TAD insulation drops, more so in A. 1799 significantly rearranged TADs, most of them in A1/A2.
3. Repressed genes and closing TEAD1/CTCF peaks (our HS68 data) sit in A2 with rearranged TADs.
4. Transcriptional read-in and read-through (ARTDeco): infection disrupts termination.
5. Viral genomes contact the host in A2/A3 (VER).
6. Changes in expression are weakly related to flips and moderately related to compartment strength.

What the paper does not have: cohesin, Pol II, and contacts at the level of individual enhancers.

## 2. What is known for other viruses

| Virus | What was found | Mechanism | How it relates to us |
|---|---|---|---|
| Influenza A (Heinz et al. 2018, *Cell*, [DOI](https://doi.org/10.1016/j.cell.2018.07.047)) | The NS1 protein blocks termination, and read-through runs for hundreds of kb | Elongating Pol II pushes cohesin off CTCF sites and the locus decondenses. This is shown directly | HCMV also has read-in/read-through (Rosencrance). We can test it on our NHDF TT-seq |
| SARS-CoV-2 (Wang et al. 2023, *Nat Microbiol*, [DOI](https://doi.org/10.1038/s41564-023-01344-8)) | A weakens, A and B mix, fewer contacts inside TADs, less H3K27ac | Cohesin leaves the interiors of TADs, so loop extrusion is disrupted (cohesin ChIP) | Almost the same signature as HCMV. This is the closest analogy |
| SARS-CoV-2, polymer model (Chiariello et al. 2024, *Nat Commun*, [DOI](https://doi.org/10.1038/s41467-024-48370-6); Fontana et al. 2025, *J Chem Phys*, [DOI](https://doi.org/10.1063/5.0243454)) | Hi-C after infection is reproduced by weakening A–A attraction and lowering loop extrusion activity | Gene–enhancer contacts become more variable between cells ("loss of structural specificity") | **A ready template for our step 1.** The same two parameters and the same type of data |
| HSV-1 (González-Almela et al. 2025, *Nat Commun*, [DOI](https://doi.org/10.1038/s41467-025-60534-6)) | Host chromatin condenses strongly, TADs and loops are rearranged, A/B are preserved | The virus takes Pol II and TOP1. Cohesin is bound to viral genomes | A mechanism of resource hijacking. Closer to our model of competition for coactivators |
| EBV in nasopharyngeal carcinoma (2025, *Nat Commun*, [DOI](https://doi.org/10.1038/s41467-025-61597-1)) | Virus–host contacts rearrange loops and compartments | "Enhancer infestation" at the contact sites | A local effect near viral genomes, much like VER in HCMV |

**Conclusion:** the same picture repeats across RNA and DNA viruses: A weakens, contacts inside TADs are lost, and cohesin or Pol II is redistributed. Three mechanisms are on offer: read-through displaces cohesin, the virus hijacks Pol II/TOP1/cohesin, and viral genomes contact the host locally. For HCMV there is only a Hi-C description with no mechanism.

## 3. The hypotheses and how to test each one

| # | Hypothesis | What it predicts for our penalty | Test | Data |
|---|---|---|---|---|
| A | **Weaker loop extrusion** (as in SARS-CoV-2) | The loss of contact grows with enhancer–promoter distance. The penalty depends on **how far away** the enhancers are, not only on how many there are | (1) Is there an effect of distance to the enhancer in HS68 over and above their number? (2) A shift of P(s) between 50 kb and 1 Mb and loss of contacts inside TADs in NHDF Hi-C. (3) Polymer model: lower extrusion and look at E–P contacts | (1) available; (2), (3) GSE284783 |
| B | **Read-through displaces cohesin** (as in influenza) | Genes with read-through next to them or running through them fall more, and the loss of contact is concentrated there | Find read-through in NHDF TT-seq (ARTDeco or windows past the 3' end) and test its relation to the penalty and to Δinsulation | TT-seq available, Hi-C GSE284783 |
| C | **Weaker A–A** (compartments) | Genes in A2 with the largest drop in E1 fall more; a large input coincides with strong A domains | ΔE1 and subcompartment per gene against the penalty, adjusted for input size | GSE284783 (100 kb) |
| D | **The virus hijacks the resource** (Pol II, coactivators; as in HSV-1) | A global drop that does not depend on distance. The penalty is convex because of saturation. Possibly stronger next to viral genomes | Contact with the virus (VER) against the penalty. Independence of the penalty from distance (against hypothesis A). A model of competition for a resource | GSE284783 (viral track); a model without Hi-C |

A and D are separated by a single test that can be done on the data we already have: **does the penalty depend on the distance to the enhancers at an equal number of them?** If it does, that argues for the architectural explanation and for the polymer model. If it does not, architecture is secondary and the polymer model will mostly serve as an illustration.

## 4. Proposed order

1. The distance test (A against D) on the HS68 data we already have. It is cheap and only needs your go-ahead.
2. Features from NHDF Hi-C (C, D, part of A) and read-through from TT-seq (B) as new features in the step 11 benchmark. Only the processed GSE284783 matrices are needed.
3. A polymer model following the Chiariello 2024 template (A–A and extrusion as the two knobs) on 3 to 5 regions, if steps 1 and 2 point to architecture.
