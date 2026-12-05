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
