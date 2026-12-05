# STROBE/STREGA reporting crosswalk — internal exploratory secondary analysis

Source manuscript: [exact file](https://github.com/kimtk94/IS_Analysis_V3/blob/157e383ce169f009052d4e2ba87e3c03bfe19e39/docs/research/is_exploratory_brief_report_candidate_20261203.md), blob 99c91ba8b9415d524c3dcb704d75480a5b281a3c, commit 157e383ce169f009052d4e2ba87e3c03bfe19e39. Line references below refer to this exact Markdown source, not final page numbers. STROBE https://www.strobe-statement.org/checklists/ and STREGA Little et al. PLoS Med 2009 doi:10.1371/journal.pmed.1000022. Adaptation to secondary aggregate GWAS analysis; not a claim of fully compliant primary case-control or cohort reporting. The following local categories assess presence and transparency of reporting, not scientific validity. Reported = substantive information at stated location; Partial = relevant information plus unresolved applicable details; Author hold = factual declaration awaiting investigator. No numerical quality score or scientific promotion.

| Item | Topic | Local status | Source lines | Evidence / gap |
|---:|---|---|---|---|
| 1 | Title and abstract | Reported | 1–12 | Retrospective design; conditional results and limits. |
| 2 | Rationale | Reported | 16 | Explains alternative interpretations of coefficient contrasts. |
| 3 | Objective | Reported | 16,22 | Fixed retrospective objective; not a prospective hypothesis. |
| 4 | Design | Reported | 16–26 | Secondary aggregate-data sensitivity analysis. |
| 5 | Setting and dates | Partial | 20,127–140 | Accession and source cohorts; cohort recruitment dates unresolved. |
| 6 | Selection | Partial | 22,127–140,175 | Historical marker selection clear; individual eligibility and control membership not certified. |
| 7 | Variables | Partial | 20–26,140 | Traits, betas, SE and EAF; cohort phenotype/covariate equivalence unresolved. |
| 8 | Measurement and laboratory methods | Partial | 114,140,170 | Original source QC, partial platform documentation; no new genotyping, no individual QC. |
| 9 | Bias | Reported | 22,52–56,175–179 | Selection reuse, mixed estimands, overlap, reference LD and missingness explicit. |
| 10 | Study size | Partial | 22,40,127–140 | Fixed marker family and source totals; no independent power calculation or SNP-specific N. |
| 11 | Quantitative variables | Partial | 24,32–40,116 | Reported coefficients, proxy and descriptive thresholds; original covariate handling not fully known. |
| 12 | Statistical methods | Partial | 22–26,114–124,170 | Multiplicity, covariance bound, sensitivity; cohort-level confounding, missingness and relatedness not independently auditable. |
| 13 | Study flow | Partial | 22,32,140 | 30 components to 24 markers; 192 to 158 contrasts; participant recruitment/genotyping flows unavailable. |
| 14 | Descriptive data | Partial | 40,129–140 | Aggregate counts and missing marker cells; participant covariates and SNP-specific data unavailable. |
| 15 | Outcome data | Partial | 32,40,131–138 | Source disease counts reported; variant-specific counts and genotype-stratified outcome data unavailable. |
| 16 | Main estimates | Reported | 32,60,144 | Reported coefficients, uncertainty and conditional adjusted P; no individual risk estimate. |
| 17 | Additional analyses | Reported | 36–48,146–170 | Exploratory and negative analyses retained; not independently validated. |
| 18 | Key results | Reported | 52–56 | Bounded interpretation relative to objective. |
| 19 | Limitations | Reported | 52–56,175–179 | Multiple biases and missing evidence explicitly reported. |
| 20 | Interpretation | Reported | 52–56 | Causal and clinical claims excluded. |
| 21 | Generalisability | Reported | 56,177 | Restricted to selected markers and source populations. |
| 22 | Funding | Author hold | 99 | Actual funding and funder role must be confirmed. |

Counts: 11 reported, 10 partial, 1 author hold; 22 numbered items, not official subitem-complete checklist. Individual participant requirements are explicitly limited by summary-level inputs, not treated as passed or silently N/A.

## Genetic-association reporting topics (local thematic crosswalk, not official subitem numbering)

| Topic | Source lines | Boundary |
|---|---|---|
| Variant selection | 22,114 | Reported retrospective selection; no independent hypothesis test. |
| Participant selection / relatedness | 20,127–140 | Individual membership and kinship QC not certified. |
| Genotyping and imputation | 114,140 | Source procedures and partial documentation only; no sample-level re-QC. |
| Population stratification | 114,140 | Original study ancestry PCs and partial cohort reporting; no new participant-level adjustment. |
| HWE | 24,114,140 | 2p(1-p) proxy is not HWE test; original threshold documentation partial. |
| Haplotype inference | 24,116 | External dosage LD; no new haplotype disease regression. |
| Treatment effects | 26,46,122,156 | HAEC conditions descriptive; interaction not tested; clinical treatment covariates unavailable. |
| Replication | 48,56,175 | Independent LAS replication not established; reference releases not independent. |
| Data volume and selective reporting | 22,32,60,140 | Fixed denominator includes missing; full original detailed evidence retained. |
| Descriptive genotype and outcome data | 32,40,127–140 | EAF and aggregate counts reported; genotype counts unavailable. |

## Remaining author and release gates

Confirm actual institutional ethics determination, consent/data reuse conditions, author list/order/affiliations/contributions, funding and funder role, conflicts, acknowledgements, final AI disclosure and investigator approval. No inferred exemption or declaration. Final bibliography metadata, keywords and publisher-specific checklist/page numbering pending. Preserve S1 and all missing/negative evidence. No formal coloc or independent LAS replication; Scientific HOLD. No external submission, payment, main merge, or data changes.

## 2026-12-06 synchronization — current split Brief Report and S37

Historical crosswalk above remains unchanged. Use the following local crosswalk for the current internal candidate, not for final journal pagination. Both source files are pinned at commit a224fa40e5ec86ae73d884d51a02e5380563e5b6: [Main](https://github.com/kimtk94/IS_Analysis_V3/blob/a224fa40e5ec86ae73d884d51a02e5380563e5b6/docs/research/is_brief_report_submission_candidate_20261205_main.md), blob 191d3e08112764c4d62f5be5e0bec7a4f6a78183; [Supplement](https://github.com/kimtk94/IS_Analysis_V3/blob/a224fa40e5ec86ae73d884d51a02e5380563e5b6/docs/research/is_brief_report_submission_candidate_20261205_supplement.md), blob c2d2125b048c81328396f2aedca8640296542b66. M and S columns below refer to 1-based Markdown source lines in these exact blobs, not page numbers. Same local reporting categories; no new scientific evidence or official checklist certification.

| Item | Topic | Local status | M lines | S lines | Evidence / gap |
|---:|---|---|---|---|---|
| 1 | Title and abstract | Reported | 1–14 | — | Retrospective scope and conditional findings stated. |
| 2 | Rationale | Reported | 16–18 | 9–10 | Alternative interpretations of reported coefficients. |
| 3 | Objective | Reported | 18,22–24 | 10,13 | Fixed retrospective comparison; not prospective. |
| 4 | Design | Reported | 18,20–28 | 12–23 | Secondary aggregate-data sensitivity analysis. |
| 5 | Setting and dates | Partial | 22 | 25–39,69 | Source accessions and counts; recruitment dates incomplete. |
| 6 | Selection | Partial | 22–24,54 | 13,25–39,74 | Historical outcome-informed marker selection; participant eligibility and overlap unresolved. |
| 7 | Variables | Partial | 22–26,34 | 13,25–39,131 | Traits, coefficients, SE and EAF; estimands and covariates incompletely certified. |
| 8 | Measurement | Partial | 22,28 | 13,17–23,97,131 | Source QC and molecular procedures; no individual-level re-QC, INFO or model certification. |
| 9 | Bias | Reported | 24,42,54–58 | 69,74–78,127–133 | Selection reuse, reference LD mismatch, overlap, mixed models and missingness. |
| 10 | Study size | Partial | 24,34,42 | 26–39,69,119,131 | Fixed family and aggregate counts; no SNP-specific N or independent power certification. |
| 11 | Quantitative variables | Partial | 24–26,34–42 | 15,43–48,127–131 | Coefficients, uncertainty, descriptive precision/LD thresholds; cohort covariate handling unresolved. |
| 12 | Statistical methods | Partial | 24–28 | 13–23,97,119–133 | Multiplicity, bounds and sensitivity; donor LD, model comparability and participant-level QC unresolved. |
| 13 | Study flow | Partial | 24,34 | 26–39,119 | 30 components to 24 representatives; 192 to 158 contrasts; no individual recruitment flow. |
| 14 | Descriptive data | Partial | 34,38,42 | 26–39,119,131 | Aggregate counts and missingness; genotype/covariate distribution unavailable. |
| 15 | Outcome data | Partial | 34,42 | 28–39,69 | Reported disease counts; variant-specific and genotype-stratified counts unavailable. |
| 16 | Main estimates | Reported | 34,62 | 43,81 | Coefficient difference, conditional adjusted P and interval; no independent interaction estimate. |
| 17 | Additional analyses | Reported | 38–50,64 | 46–67,86–135,157–168,170–200 | Exploratory and negative observations retained, including S37, S38 and S39. S38 is an overlapping EUR early-onset sensitivity, not independent replication. S39 separates published molecular–molecular coloc from disease evidence and preserves empty denominators and absent data. S38/S39 lines refer to the [updated supplement](https://github.com/kimtk94/IS_Analysis_V3/blob/48622669a345d45dc70222c64cdd0ef403d085d5/docs/research/is_brief_report_submission_candidate_20261205_supplement.md) (blob 887a2525212a9348ba301b3136e696c8d82905b2), not the historical S37 snapshot above. |
| 18 | Key results | Reported | 54–58 | 74–78,133 | Bounded contribution relative to objective. |
| 19 | Limitations | Reported | 54–58 | 69,74–78,127–133 | Historical selection, estimands, missingness, molecular coverage and LD limitations. |
| 20 | Interpretation | Reported | 54–58 | 74–78,133 | No causal or clinical inference. |
| 21 | Generalisability | Reported | 58 | 76 | Selected markers and source populations only. |
| 22 | Funding | Author hold | 103,107 | — | Actual funding and funder role require author confirmation. |

Counts: 11 reported, 10 partial, 1 author hold. No classification promotion, no project progress calculation.

| Genetic reporting topic | M lines | S lines | Boundary |
|---|---|---|---|
| Variant selection | 24,34 | 13,43,123 | Retrospective selection; post-readout candidate is not a prespecified test. |
| Participant selection / relatedness | 22,42 | 13,25–39,69,131 | Individual membership, overlap and kinship unresolved. |
| Genotyping and imputation | 22 | 13,131 | Source QC reported; no target-specific INFO or individual-level re-QC. |
| Population stratification | 22,54 | 13,74 | Source ancestry covariates; no independent participant-level adjustment. |
| HWE | 26 | 15 | Variance proxy is not an HWE test. |
| Haplotype inference | 26,40 | 15,127–129 | External dosage LD; no haplotype regression or donor LD certification. |
| Treatment effects | 48 | 21,55,125 | HAEC descriptive conditions; no interaction test. |
| Replication | 50,58 | 69,74,133 | No independent LAS or comparable ancestry contrast. |
| Data volume and selective reporting | 24,34,62 | 39,43,81,119–133 | Fixed denominator and negative results preserved; source reuse explicit. |
| Descriptive genotype and outcome data | 34,42 | 26–39,69,131 | EAF and aggregate counts; no genotype-stratified counts. |

Release gates remain open: M101 ethics; M103 author contributions, funding, competing interests and acknowledgments; M105 AI disclosure; M107 release and journal requirements; M60–66 and S80–83 final figures; M76–95 provisional bibliography; S131 target metadata not acquired. No assumed declarations, independent replication, formal coloc, main merge or submission. Fixed192/158/34 and scientific HOLD remain unchanged.
