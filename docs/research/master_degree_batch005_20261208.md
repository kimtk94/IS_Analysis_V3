# Master Degree Batch 005

64 independently dispatched work packages across seven non-IS research tracks. Max parallel 4, no fail-fast. Batch004: 64 valid receipts, 63 nonblocked completed, one blocked; 20/20 prior failed jobs recovered. GitHub success is not scientific PASS.

## Required evidence correction

Batch004 nested PMC methods for the following ten paper tasks are INVALID: the PMID in the fetched full text does not match the requested PubMed article. Do not cite those methods or advance scientific status. Preserve raw receipts for audit. Standalone PMC and metadata-only results are not adjudicated by this table. The replacement gate uses an independently resolved PMC candidate and direct article-meta PMID and DOI checks. No matching fulltext means metadata-only/HOLD.

| Prior task | Expected PMID | Wrong fulltext PMID |
|---|---|---|
| ckd-allograft-paper | 38994377 | 27098042 |
| ckd-atlas-method | 37468583 | 33579750 |
| ckd-diabetes-paper | 31506348 | 26198319 |
| hcc-singapore-paper | 29117471 | 28262837 |
| metabolic-gnhs-longitudinal | 39805987 | 36216932 |
| metabolic-obesity-phenotypes | 38548792 | 24336805 |
| metabolic-trajectories-paper | 42304453 | 24391874 |
| muscle-exercise-clock-paper | 41449222 | 25826379 |
| ocular-cell-identity-paper | 38746421 | 34226542 |
| oral-dysplasia-paper | 18669583 | 6088586 |

## Execution design

Seven quantitative cohort analyses (four HCC, one oral, one resistance-only, one ocular perturbation); seven cross-source aggregate evaluations; six identity audits; twelve supplementary-file inventories and two publisher artifact audits; thirty exact-PMID article investigations including ten repairs. HCC lipid12 is newly predefined exploratory, not a prespecified pathway enrichment. New HCC GSE39791 has 72 title/tissue-matched pairs; individual overlap remains unverified. Oral BrainArray Entrez_at identifiers are now verified. No MR, no controlled records, no IS analysis edits. All scientific claims HOLD.

| ID | Topic | Kind | Source | Purpose |
|---|---|---|---|---|
| oral-margin-entrez-fix | oral | oral_margin | GSE31056 | Resolve prior target row failure with author Entrez_at identifiers; exactly one tumor and one normal margin per patient. |
| hcc-lipid12-basel | hcc | hcc_pairs | GSE64041 | 60 exact paired profiles; prespecified 12-gene lipid panel all exact probes and Holm. Korean cohort is new; others new extended panel. |
| hcc-lipid12-hbv | hcc | hcc_pairs | GSE121248 | 37 exact paired profiles; prespecified 12-gene lipid panel all exact probes and Holm. Korean cohort is new; others new extended panel. |
| hcc-lipid12-korea | hcc | hcc_pairs | GSE39791 | 72 exact paired profiles; prespecified 12-gene lipid panel all exact probes and Holm. Korean cohort is new; others new extended panel. |
| hcc-lipid12-singapore | hcc | hcc_pairs | GSE76427 | 52 exact paired profiles; prespecified 12-gene lipid panel all exact probes and Holm. Korean cohort is new; others new extended panel. |
| muscle-mayo-resistance-fixed24 | muscle | muscle_counts | GSE97084 | 18 author pre/post resistance-only participant pairs; merge two raw gene count tables with exact ID and full library sums; fixed24 sign tests. |
| ocular-tgf-fixed13-sign-sensitivity | ocular | ocular_tgf | GSE236302 | New sign tests across seven author replicate blocks and three pseudocounts, fixed Holm13; not certified donors. |
| ckd-cross-evidence-v2 | ckd | integrate | ckd | New cross-source aggregate evidence matrix based on exact prior receipts; retain all missing/discordant results. |
| ckd-prior-pmc-identity-audit | ckd | paper_audit | ckd | Invalidate nested methods records from Batch004 if returned fulltext PMID differs; do not delete original receipts. |
| hcc-cross-evidence-v2 | hcc | integrate | hcc | New cross-source aggregate evidence matrix based on exact prior receipts; retain all missing/discordant results. |
| hcc-prior-pmc-identity-audit | hcc | paper_audit | hcc | Invalidate nested methods records from Batch004 if returned fulltext PMID differs; do not delete original receipts. |
| metabolic-cross-evidence-v2 | metabolic | integrate | metabolic | New cross-source aggregate evidence matrix based on exact prior receipts; retain all missing/discordant results. |
| metabolic-prior-pmc-identity-audit | metabolic | paper_audit | metabolic | Invalidate nested methods records from Batch004 if returned fulltext PMID differs; do not delete original receipts. |
| muscle-cross-evidence-v2 | muscle | integrate | muscle | New cross-source aggregate evidence matrix based on exact prior receipts; retain all missing/discordant results. |
| muscle-prior-pmc-identity-audit | muscle | paper_audit | muscle | Invalidate nested methods records from Batch004 if returned fulltext PMID differs; do not delete original receipts. |
| ocular-cross-evidence-v2 | ocular | integrate | ocular | New cross-source aggregate evidence matrix based on exact prior receipts; retain all missing/discordant results. |
| ocular-prior-pmc-identity-audit | ocular | paper_audit | ocular | Invalidate nested methods records from Batch004 if returned fulltext PMID differs; do not delete original receipts. |
| oral-cross-evidence-v2 | oral | integrate | oral | New cross-source aggregate evidence matrix based on exact prior receipts; retain all missing/discordant results. |
| oral-prior-pmc-identity-audit | oral | paper_audit | oral | Invalidate nested methods records from Batch004 if returned fulltext PMID differs; do not delete original receipts. |
| skin-cross-evidence-v2 | skin | integrate | skin | New cross-source aggregate evidence matrix based on exact prior receipts; retain all missing/discordant results. |
| ckd-files-gse131882 | ckd | geo_files | GSE131882 | Official series supplementary-file manifest and exact accession; identify public processed matrices and metadata for next analysis. |
| ckd-files-gse195718 | ckd | geo_files | GSE195718 | Official series supplementary-file manifest and exact accession; identify public processed matrices and metadata for next analysis. |
| ckd-files-gse211785 | ckd | geo_files | GSE211785 | Official series supplementary-file manifest and exact accession; identify public processed matrices and metadata for next analysis. |
| hcc-files-gse25097 | hcc | geo_files | GSE25097 | Official series supplementary-file manifest and exact accession; identify public processed matrices and metadata for next analysis. |
| metabolic-ckb-workbook-schema | metabolic | ckb_workbook | 21503247 | Publisher supplementary workbook sheet and possible header inventory, no individual data or new MR. |
| muscle-files-gse267512 | muscle | geo_files | GSE267512 | Official series supplementary-file manifest and exact accession; identify public processed matrices and metadata for next analysis. |
| muscle-files-gse97084 | muscle | geo_files | GSE97084 | Official series supplementary-file manifest and exact accession; identify public processed matrices and metadata for next analysis. |
| ocular-files-gse263230 | ocular | geo_files | GSE263230 | Official series supplementary-file manifest and exact accession; identify public processed matrices and metadata for next analysis. |
| ocular-files-gse301517 | ocular | geo_files | GSE301517 | Official series supplementary-file manifest and exact accession; identify public processed matrices and metadata for next analysis. |
| ocular-files-gse313736 | ocular | geo_files | GSE313736 | Official series supplementary-file manifest and exact accession; identify public processed matrices and metadata for next analysis. |
| oral-files-gse195655 | oral | geo_files | GSE195655 | Official series supplementary-file manifest and exact accession; identify public processed matrices and metadata for next analysis. |
| oral-files-gse198315 | oral | geo_files | GSE198315 | Official series supplementary-file manifest and exact accession; identify public processed matrices and metadata for next analysis. |
| oral-files-gse322620 | oral | geo_files | GSE322620 | Official series supplementary-file manifest and exact accession; identify public processed matrices and metadata for next analysis. |
| skin-code-static-scope | skin | archive | 21234831 | Published archive checksum and bounded static analysis of identifier/filter terms, never execute code. |
| repair-pmid-31506348 | ckd | article | 31506348 | Correct stale full-text linkage; retrieve exact PMID and independent PMC link, validate article ID/DOI. |
| repair-pmid-37468583 | ckd | article | 37468583 | Correct stale full-text linkage; retrieve exact PMID and independent PMC link, validate article ID/DOI. |
| repair-pmid-38994377 | ckd | article | 38994377 | Correct stale full-text linkage; retrieve exact PMID and independent PMC link, validate article ID/DOI. |
| repair-pmid-29117471 | hcc | article | 29117471 | Correct stale full-text linkage; retrieve exact PMID and independent PMC link, validate article ID/DOI. |
| repair-pmid-38548792 | metabolic | article | 38548792 | Correct stale full-text linkage; retrieve exact PMID and independent PMC link, validate article ID/DOI. |
| repair-pmid-39805987 | metabolic | article | 39805987 | Correct stale full-text linkage; retrieve exact PMID and independent PMC link, validate article ID/DOI. |
| repair-pmid-42304453 | metabolic | article | 42304453 | Correct stale full-text linkage; retrieve exact PMID and independent PMC link, validate article ID/DOI. |
| repair-pmid-41449222 | muscle | article | 41449222 | Correct stale full-text linkage; retrieve exact PMID and independent PMC link, validate article ID/DOI. |
| repair-pmid-38746421 | ocular | article | 38746421 | Correct stale full-text linkage; retrieve exact PMID and independent PMC link, validate article ID/DOI. |
| repair-pmid-18669583 | oral | article | 18669583 | Correct stale full-text linkage; retrieve exact PMID and independent PMC link, validate article ID/DOI. |
| ckd-methods-33176333 | ckd | article | 33176333 | Selected prior research candidate; verify original article identity, actual methods/data availability and limitations; no title-only promotion. |
| ckd-methods-34155061 | ckd | article | 34155061 | Selected prior research candidate; verify original article identity, actual methods/data availability and limitations; no title-only promotion. |
| ckd-methods-34543458 | ckd | article | 34543458 | Selected prior research candidate; verify original article identity, actual methods/data availability and limitations; no title-only promotion. |
| hcc-methods-26910791 | hcc | article | 26910791 | Selected prior research candidate; verify original article identity, actual methods/data availability and limitations; no title-only promotion. |
| hcc-methods-29669855 | hcc | article | 29669855 | Selected prior research candidate; verify original article identity, actual methods/data availability and limitations; no title-only promotion. |
| hcc-methods-30244972 | hcc | article | 30244972 | Selected prior research candidate; verify original article identity, actual methods/data availability and limitations; no title-only promotion. |
| metabolic-methods-38057571 | metabolic | article | 38057571 | Selected prior research candidate; verify original article identity, actual methods/data availability and limitations; no title-only promotion. |
| metabolic-methods-39322770 | metabolic | article | 39322770 | Selected prior research candidate; verify original article identity, actual methods/data availability and limitations; no title-only promotion. |
| muscle-methods-28273480 | muscle | article | 28273480 | Selected prior research candidate; verify original article identity, actual methods/data availability and limitations; no title-only promotion. |
| muscle-methods-33071237 | muscle | article | 33071237 | Selected prior research candidate; verify original article identity, actual methods/data availability and limitations; no title-only promotion. |
| muscle-methods-42455518 | muscle | article | 42455518 | Selected prior research candidate; verify original article identity, actual methods/data availability and limitations; no title-only promotion. |
| ocular-methods-35627267 | ocular | article | 35627267 | Selected prior research candidate; verify original article identity, actual methods/data availability and limitations; no title-only promotion. |
| ocular-methods-35858321 | ocular | article | 35858321 | Selected prior research candidate; verify original article identity, actual methods/data availability and limitations; no title-only promotion. |
| ocular-methods-41636427 | ocular | article | 41636427 | Selected prior research candidate; verify original article identity, actual methods/data availability and limitations; no title-only promotion. |
| oral-methods-29198524 | oral | article | 29198524 | Selected prior research candidate; verify original article identity, actual methods/data availability and limitations; no title-only promotion. |
| oral-methods-36973261 | oral | article | 36973261 | Selected prior research candidate; verify original article identity, actual methods/data availability and limitations; no title-only promotion. |
| oral-methods-39236316 | oral | article | 39236316 | Selected prior research candidate; verify original article identity, actual methods/data availability and limitations; no title-only promotion. |
| oral-methods-39726047 | oral | article | 39726047 | Selected prior research candidate; verify original article identity, actual methods/data availability and limitations; no title-only promotion. |
| skin-methods-29895819 | skin | article | 29895819 | Selected prior research candidate; verify original article identity, actual methods/data availability and limitations; no title-only promotion. |
| skin-methods-42744774 | skin | article | 42744774 | Selected prior research candidate; verify original article identity, actual methods/data availability and limitations; no title-only promotion. |
