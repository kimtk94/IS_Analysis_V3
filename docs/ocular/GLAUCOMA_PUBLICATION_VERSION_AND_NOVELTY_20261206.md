# Publication version and novelty adjudication — 2026-12-06
Scope: supplement to HUMAN_DONOR_PAIRED_MANUSCRIPT_MODULE_20261206.md. Literature and accession-level checks only; no new expression analysis.

1. Singh et al. preprint (PMID 41890121) reported 78 prioritized genes. The later PNAS article (PMC13778663; doi:10.1073/pnas.2609070123) reports 67 and deposits data under GSE301525. GSE301517 RNA-seq is a child of GSE301525. Treat these as publication versions of the same study/data family, not new independent replicates. The change in reported totals does not establish the exact membership difference. Retain frozen241/ECM16; do not reselect by the revised results.
Sources: https://pmc.ncbi.nlm.nih.gov/articles/pmid/41890121/ ; https://pmc.ncbi.nlm.nih.gov/articles/PMC13778663/ ; https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE301517

2. Mehrotra et al., IOVS 2026, doi:10.1167/iovs.67.2.13, PMID 41636427, reported 411 shared TM/SCE DEX-responsive genes, including ECM-associated processes. The October 19 erratum identifies PRJNA1243143. This is the existing 46-run source audited in PR #260, not newly discovered data. No sample-level independence certificate or new expression estimates in this batch.
Sources: https://pubmed.ncbi.nlm.nih.gov/41636427/ ; https://pmc.ncbi.nlm.nih.gov/articles/PMC13712379/ ; https://github.com/kimtk94/IS_Analysis_V3/pull/260

3. Biomarker study PMID 42810534 reports FLNA/CCL2/VMO1 with training GSE16643/GSE37474 and validation GSE124114. Prior project PR #350 records the single-donor limitation of GSE124114; sample-level independence is not donor-level generalization. No new gene-level comparison. Source: https://pubmed.ncbi.nlm.nih.gov/42810534/

4. Soft ECM preprint PMC13715897 compares five glaucomatous and five normal primary TM donor strains across three laboratories, with 588 reported DEGs (393 higher, 195 lower in glaucoma) at nominal P<0.05 and absolute fold change >=2. Disease contrast, not DEX perturbation. Supplemental files are listed, but no new matrix verified. Use as disease-context evidence only; no FDR-certified overlap, treatment effect or causal inference.
Source: https://pmc.ncbi.nlm.nih.gov/articles/PMC13715897/

## Manuscript implications
Broad DEX response, ECM remodeling, and glaucoma candidate prioritization are established topics; do not claim first discovery. A narrower potential contribution is explicit source-audited donor-paired analysis with fixed direction sensitivity and negative responder interaction retained, plus independently eligible replication if achieved. Novelty remains HOLD until exact gene-level comparison and independent validation. Existing 1438/572/241/16 sets unchanged.
Source access: some PMC and GEO opens returned CAPTCHA; stopped those accesses. Search excerpts and accessible pages supported only the limited publication-level findings above. No retry of previously blocked remote panel analysis. No raw download, new CI, external submission or main merge.
