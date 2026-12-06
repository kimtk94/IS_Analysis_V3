# Donor-paired transcriptional response to dexamethasone in cultured human trabecular meshwork: source-audited reanalysis

Status: manuscript module for internal review, not submission-ready. This module integrates the latest complete 16-library analysis, which is distinct from the earlier incomplete DEE2 five-pair external-panel supplement (PR #335/#440). No new expression fit or independent replication is claimed.

## Research question
How consistently does seven-day dexamethasone exposure alter gene expression in donor-derived human trabecular meshwork cultures across documented glucocorticoid response groups? The responder-by-treatment contrast is an exploratory secondary question; failure to reject it is not evidence of equivalence. ECM-specific validation remains pending and is not part of the title claim.

## Methods (draft)
Public RNA-seq data from PRJNA729873 comprise sixteen libraries representing eight donor-derived cell strains, each exposed to dexamethasone (DEX) and ethanol vehicle (ETH), with four glucocorticoid responders (GC-R) and four nonresponders (GC-NR). The two source publications (doi:10.1038/s41598-022-12443-7 and doi:10.3390/genes13050882) share this accession and were treated as one source cohort. Run-to-strain assignments were cross-checked against supplementary Table S4 and SRA/BioSample metadata. Table S1b lists 18-29 where S4 and the sequencing metadata identify 18-49; the discrepancy was retained rather than silently resolved by equating the two identifiers.

The archived uniform transcript quantification used Kallisto with Ensembl release 113 cDNA and transcript-to-gene integration, yielding a length-scaled estimated-count matrix (41,130 genes by 16 libraries). Estimates were not treated as integer raw counts. The exact historical QL workflow used edgeR 4.4.2, filterByExpr with treatment-by-responder groups (four libraries per group), TMM normalization recalculated after filtering, robust dispersion estimation, and robust quasi-likelihood fitting. The archived design was ~0 + donor + dex + dex:responder_indicator (with the indicator product entered as a numeric column); it had rank 10 and nominal residual degrees of freedom 6. The treatment contrast gave equal weight to the estimated DEX effects in the two responder strata (DEX coefficient plus one-half of the interaction coefficient). The secondary contrast tested the difference in DEX effect between strata. BH FDR <0.05 was retained as the original gene-level threshold, separately for each contrast.

A descriptive within-cohort sensitivity analysis computed library-size CPM from the estimated-count matrix and log2(CPM+c), for c = 0.1, 1, and 10. Within each strain, the ETH expression was subtracted from DEX expression; the two stratum means were weighted equally. Each of eight leave-one-strain-out (LODO) iterations preserved equal stratum weighting. Direction was compared with the archived QL estimate for the original 17,420 tested genes, fixed 1,438 DEX-associated genes, and fixed subset of 572 with absolute QL log2 fold change >=1. No gene was reselected based on sensitivity results. The logCPM analysis did not refit the QL model and did not provide independent replication. Nominal Welch-style intervals from the descriptive logCPM contrasts are unadjusted for discovery selection and multiplicity and are not confirmatory.

## Results (draft)
All sixteen libraries mapped to eight complete paired strains. The archived gene matrix contained 41,130 unique genes, with zero invalid numeric rows or duplicated gene identifiers. The original expression filter retained 17,420 genes (42.35% of matrix rows); independent arithmetic reconstruction and the version-matched archived analysis retained precisely the same set. The equal-stratum DEX contrast identified 1,438 genes at BH FDR <0.05 (8.25% of tested genes), including 572 (39.78% of significant genes) with absolute log2 fold change >=1. No gene met the FDR threshold for the responder-by-treatment interaction.

All 1,438 significant DEX genes, including all 572 large-effect genes, retained the QL direction in every one of the 24 descriptive LODO/pseudocount combinations. In contrast, 12,124 of all 17,420 tested genes (69.60%) met this direction-stability criterion. Both responder-stratum means followed the QL direction under all pseudocounts for 1,436 of 1,438 (99.86%) significant genes; only 863 (60.01%) exhibited concordant direction in all eight individual strains. Thus, aggregate direction was stable under these within-cohort perturbations despite appreciable inter-strain heterogeneity. Effect magnitudes were sensitive to pseudocount choice, supporting retention of the original QL logFC estimates as the main quantitative results.

## Figure-ready aggregate data
Use all three fixed denominators and display absolute counts alongside percentages. Do not label panel A as external validation.

| Set | Tested denominator | All 24 LODO directions match QL | Both strata match across pseudocounts | All 8 individual strains match |
|---|---:|---:|---:|---:|
| All tested | 17420 | 12124 (69.60%) | 11348 (65.14%) | 1432 |
| DEX FDR<0.05 | 1438 | 1438 (100%) | 1436 (99.86%) | 863 (60.01%) |
| DEX FDR<0.05 and abs(logFC)>=1 | 572 | 572 (100%) | 570 (99.65%) | 329 (57.52%) |

| Pseudocount | Median absolute signed-contrast magnitude (1438 set) | Spearman vs QL | Nominal descriptive interval excludes zero in QL direction |
|---:|---:|---:|---:|
| 0.1 | 0.8562708990 | 0.9964396106 | 1377 |
| 1 | 0.6975455245 | 0.9394211406 | 1371 |
| 10 | 0.4507960821 | 0.8137798878 | 1301 |

Suggested figure: A, paired design and filtering counts; B, direction-stability percentages with denominators; C, pseudocount sensitivity of magnitude; D, evidence boundary showing interaction null and external validation HOLD. No volcano plot without the actual gene-level table, no CI bar based on unavailable donor-level effects.

## Discussion and limitations (draft)
The paired analysis supports a broad DEX-associated transcriptional response in this cultured human TM cohort. Directional stability within the selected discovery set cannot establish unbiased out-of-sample reproducibility or gene-level significance under donor exclusion. The eight strains and four-per-stratum allocation limit precision of responder-specific effects. A simplified donor-level pooled t-test design calculation suggests that a very large standardized difference (approximately 2.38) would be required for 80% power at nominal alpha 0.05; this is not a gene-specific QL or BH-adjusted power calculation. Absence of FDR-significant interactions must not be interpreted as equivalence or lack of biological heterogeneity. Estimated counts, unconfirmed library/reference assumptions, and the S1b discrepancy constrain interpretation. The prior five-pair DEE2 panel result (both Holm-adjusted P=0.125) is a partial analysis of the same source cohort, not independent support for the full16 results. The complete eight-pair frozen241/ECM16 scoring remains pending. Bovine unstranded sensitivity results are not a stranded primary model; rat run manifest and replicate design remain unverified. No clinical glaucoma outcome, ECM-specific causal mechanism, or independent replication is demonstrated.

## Evidence-to-claim ledger
- Matrix design: docs/ocular/HUMAN_MATRIX_CROSSWALK_AUDIT_20261206.json, blob 64612dbedf65c67007687c201260980a224f7f8b; runs 47256253756 and 47601663066; artifacts 15804921082 and 15967297727.
- Original filter/model: docs/ocular/HUMAN_FILTER_MEMBERSHIP_PROVENANCE_20261206.json, blob ac07fb2668b44791e3cf3575e01e2d5dd06a632c; original workflow commit 086c2b1687f6c62820cddaa42787cb457eccaaa5; original and version-matched artifacts 15819865143/15928984027.
- LODO sensitivity: docs/ocular/HUMAN_DONOR_SENSITIVITY_20261206.json, blob c29930eae9393a2481678739b54d8b6ae6184fee.
- Design limits: docs/ocular/GLAUCOMA_DESIGN_POWER_SENSITIVITY_20261206.md, blob ca26017a6a922a82095f0132828ac8b51765175d.
- Publication identity and rat source: docs/ocular/HUMAN_DOI_RAT_SOURCE_ADJUDICATION_20261206.md, blob d3b79d01c44533b6856f1da63d91d718d13992ec.
- Prior panel: PR #335; run 45386503377, artifact 14915833786.

Remaining gates: actual fixed-panel eight-pair results, independent eligible validation cohort and design, orthology where applicable, gene-level figure extraction, full manuscript review, separate approval for external submission. Scientific HOLD; keep draft PR #1051 and no main merge. No other worker modification.
