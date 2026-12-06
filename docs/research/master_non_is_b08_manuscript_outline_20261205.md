# Glaucoma / Ocular integrated manuscript outline (B08; draft)

## Working title
Cross-study concordance and time- and cell-type heterogeneity of a retrospectively defined glucocorticoid-responsive gene panel in human aqueous outflow tissues

## Question and scope
Describe consistency and heterogeneity of the frozen 13-gene DEX response panel across published human outflow experiments. The panel is a subset of the existing Ocular 241-gene panel. Treat both tracks as shared evidence, not two independent discoveries. No claim of novel DE genes, glaucoma diagnosis, IOP causality, responder interaction, or independently validated biomarkers. A distinct disease/IOP endpoint and source qualification would be required for stronger claims.

## Evidence and figure structure
1. Figure 1 (planned): provenance and selection-lineage diagram. Separate DEX perturbation, case/control tissue, and regulatory target evidence. Show source overlap, repeated strains and source-specific denominators.
2. Figure 2 (rendered, draft): two-day TM published DESeq2 log2 fold change versus seven-day GSE301517 equal-strain mean log2((DEX mean CPM+1)/(control mean CPM+1)); 13/13 direction agreement. Three named seven-day strains, 14 repeated profiles, all 39 strain estimates match the prior analysis. Do not pool magnitudes or call an independent test.
3. Figure 3 (rendered, draft): six published time/cell contrasts, exact 78/78 gene-condition joins, 68 same-direction and 44 same-direction author FDR<0.05 cells. Asterisks are original within-contrast FDR, not a new correction. TSC22D3 is the only gene same-direction/significant in all six. DMD and TXNRD1 reverse significantly at six hours in SCE. Repeated conditions are not independent studies.
4. Figure 4 (HOLD): regulatory/IOP/POAG link. Final PNAS S2 exact 67 targets, fixed13 overlap zero; no global null or enrichment inference. Do not claim causal mediation.
5. Figure 5 (HOLD): clinically qualified source. GSE27276 collection mechanism entirely confounded with case status; 36 arrays are 28 published people, donor mapping uncertified, 9/13 diagnostic RefSeq mapping. GSE138125 4+4, sequence-only platform, exact gene mapping and donor/source lineage not certified. No expression test conducted. Ocular rat dose/time and independent experimental units unresolved.

## Methods and reporting
- Freeze source accessions, hashes, exact stable IDs, denominator and eligibility before testing. Keep cohort sources distinct; do not count technical repeat arrays or cells as independent people.
- Keep source-specific estimands separate. Do not use CPM as raw count model input. Explicitly describe postselection and prior use; distinguish descriptive agreement from inference. Do not substitute nominal DMD interaction P for adjusted FDR=1.
- Prior #993 used a different 13-symbol mapping diagnostic; B08 uses exactly the B06/B07 fixed13 panel. New official platform-only text route resolves historical compressed-cap access errors; not a fix of original workflow or disease inference.
- Hold any patient-level analysis until participant mapping, specimen collection, clinical confounding, probe specificity and source selection lineage are established.
- CKD: broad MR/coloc and general INHBB fibrosis mechanism are already published. A possible distinct question is cell-state-specific localization and a prespecified association with longitudinal renal outcomes independent of cell mixture and clinical covariates. GSE211785 / KPMP are possible sources, not yet qualified; no new analysis, data access or novelty claim. Do not restart broad scans.

## References and provenance
- IOVS 2026, doi:10.1167/iovs.67.2.13, PMC12882097, PRJNA1243143.
- PNAS final 2026, doi:10.1073/pnas.2609070123, PMC13778663; GSE301517/GSE301525. Final 67-gene set supersedes preprint 78.
- GSE27276 (PMID 24003086), GSE138125 (PMID 34244823): clinical source feasibility only.
- INHBB fibrosis mechanism: PMID 34543458 (2021).
- Kidney spatial atlas: doi:10.1038/s41588-024-01802-x, GSE211785. KPMP: https://atlas.kpmp.org/
- B06/B07 evidence files on this branch. B08 evidence JSON, figure generator and actual SVG/PNG files are draft, not manuscript submission readiness. No new scientific HOLD promotion.
