# Glucocorticoid response in human aqueous outflow tissues
**Internal thesis manuscript draft ? B09; descriptive evidence, scientific HOLD**

## Working title
Cross-study concordance and time- and cell-type heterogeneity of a retrospectively defined glucocorticoid-responsive gene panel in human aqueous outflow tissues

## Introduction

Elevated intraocular pressure is an important modifiable risk factor for primary open-angle glaucoma (POAG). The trabecular meshwork (TM) and Schlemm's canal contribute to the regulation of aqueous humor drainage. Glucocorticoid exposure can alter gene expression in the conventional outflow pathway, but cellular responses to an experimental glucocorticoid challenge should not be equated with the molecular changes that characterize established glaucoma.

Recent studies provide complementary evidence. A human TM and Schlemm's canal transcriptional study examined dexamethasone (DEX) responses at multiple exposure times (doi:10.1167/iovs.67.2.13). A subsequent peer-reviewed chromatin study identified promoter targets linked to intraocular pressure and POAG genome-wide association loci (doi:10.1073/pnas.2609070123). Native tissue and cultured-cell comparisons further describe disease-associated remodeling (PMC13321244; PMC13715897, preprint, 28 October 2026). However, an association with steroid exposure is not itself evidence of a causal role in pressure elevation, and differences in experimental system, duration, donor composition and outcome complicate direct comparisons.

We therefore examine directional concordance and heterogeneity of a retrospectively defined, fixed 13-gene panel across available human outflow perturbation studies. All 13 genes occur in the existing Ocular 241-gene panel, and the previously used seven-day data are shared evidence rather than an independent validation set. Our objectives are to describe concordance across source-specific estimators, characterize variation across cell types and exposure times, and distinguish that perturbation evidence from clinical and regulatory evidence. We do not aim to discover new differentially expressed genes, identify steroid-responder mechanisms, establish diagnostic performance or demonstrate genetic causality.

## Methods

### Study design and provenance
This descriptive secondary analysis uses published results and publicly deposited expression tables. The source provenance, accessions, checksums, exact gene identifiers and limitations are recorded in B06?B09 evidence records and Figure 1. The fixed panel comprises ADAMTSL4, ARSI, DMD, KLF15, MAOA, PDK4, PIK3R1, RPS6KA2, SERTAD4, SETBP1, SFRP4, TSC22D3 and TXNRD1. Its retrospective definition and complete overlap with the prior 241-gene panel preclude a prospective validation claim. No donor independence was assumed from distinct repository accession identifiers.

### Human perturbation evidence
We extracted the original author-reported log2 fold changes and adjusted P values from the exact published full-result sheets for TM and Schlemm's canal endothelial cells (SCE) after one hour, six hours and two days of DEX (PMC12882097, PRJNA1243143). Stable Ensembl identifiers and gene symbols were matched without alias substitution. All 78 gene-condition cells were evaluated. Direction was compared with the frozen original human DEX effect sign; author-reported FDR below 0.05 was recorded separately. These six contrasts share a study and may share donors, so neither a combined significance test nor an independence-based calculation was performed.

For seven-day TM data (GSE301517), the public normalized CPM table was verified by SHA256 and read in full. Fourteen treatment/control profiles corresponded to three named strains. We averaged repeated profiles within each strain and treatment arm and calculated log2[(mean DEX CPM+1)/(mean control CPM+1)]. Each strain was weighted equally. We reported the mean sign and the number of strains agreeing with the frozen sign, including a descriptive absolute effect threshold of 0.25. The original 39 strain estimates were reproduced exactly. The source was previously examined in the Ocular project. These ratios are not DESeq2 fold-change estimates and were not pooled with them. No new gene-wise P values were computed.

### Clinical and regulatory evidence
The final published PNAS supplementary target list was compared to the fixed panel using exact stable Ensembl IDs. This was an intersection with a specified 67-gene target set, not genome-wide enrichment or a null test of genetic association. GSE27276 and GSE138125 matrices and platform annotations were audited for sample identity, rectangular numeric values, group metadata, donor identifiers and exact probe links. Collection method was completely confounded with disease in GSE27276. GSE138125 lacked a certified probe-to-gene mapping and donor linkage. No clinical expression model was fitted to either.

For the 2026 cultured-cell glaucoma preprint (PMC13715897), we audited the author's selected 588-gene nominal-P/fold-change list using exact stable identifiers. We retained the author's direction, nominal P and FDR for any matching record. A gene not present in this selected list was classified as not listed, not as a negative or untested result. The native human TM snRNA-seq study (PMC13321244; seven healthy and seven glaucomatous eyes) remains a source-access candidate; no expression estimates from it were extracted.

### Reporting and quality assurance
We report gene-, contrast-, strain- and source-level denominators separately. Original adjusted P values remain source-specific, and the 13-gene selection is retrospective. All files used for numeric summaries were pinned with SHA256; figure source tables and render scripts were retained. Figure 1 documents provenance, Figure 2 shows direction rather than pooled effect magnitude, and Figure 3 displays the published time/cell-type contrasts and original FDR flags. No new participant-level data or clinical prediction models were created. Formal independent clinical confirmation and the causal/IOP analyses remain HOLD.

## References / data identifiers
1. IOVS 2026. doi:10.1167/iovs.67.2.13. PMC12882097; PRJNA1243143.
2. PNAS 2026. doi:10.1073/pnas.2609070123. PMC13778663; GSE301517 / GSE301525.
3. Gene expression profile in human trabecular meshwork from patients with primary open-angle glaucoma. PMID 24003086; GSE27276.
4. GSE138125 (GEO accession; platform GPL21827).
5. Transcriptomic Atlas of Human Trabecular Meshwork Uncovers the Cellular Landscape and Provides Insights into Glaucoma Pathophysiology. PMC13321244.
6. Transcriptomic profiling of normal and glaucomatous trabecular meshwork cells in a tissue-like soft ECM environment. Preprint, 2026-10-28; doi:10.64898/2026.10.26.761819; PMC13715897.
