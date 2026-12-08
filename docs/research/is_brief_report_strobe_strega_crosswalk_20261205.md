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


## 2026-12-07 synchronization — S40.4 current internal candidate

Historical crosswalks above are preserved. Current exact source commit 12a059f01693afefd87e06e393a561356c9109b4; [Main](https://github.com/kimtk94/IS_Analysis_V3/blob/12a059f01693afefd87e06e393a561356c9109b4/docs/research/is_brief_report_submission_candidate_20261205_main.md) blob 4bdee0afd5c77157f8740cad3d30351c8e9f2e5c, [Supplement](https://github.com/kimtk94/IS_Analysis_V3/blob/12a059f01693afefd87e06e393a561356c9109b4/docs/research/is_brief_report_submission_candidate_20261205_supplement.md) blob 1a7c90d358bb4e5592c22026beee777d45e7bd27. M/S references are 1-based Markdown lines, not journal pagination. Local reporting categories are unchanged; this is not certification of all official STROBE/STREGA subitems.

| Item | Topic | Local status | M lines | S lines | Evidence / gap |
|---:|---|---|---|---|---|
| 1 | Title and abstract | Reported | 1–14 | — | Exploratory retrospective design, conditional result. |
| 2 | Rationale | Reported | 16–18 | 9–10 | Alternative explanations for reported coefficient differences. |
| 3 | Objective | Reported | 18,22–24 | 9–13 | Retrospective objective; no prospective hypothesis. |
| 4 | Design | Reported | 18,20–30 | 12–23 | Aggregate-data sensitivity analysis. |
| 5 | Setting and dates | Partial | 22 | 25–39,69 | Source cohorts/accessions; recruitment dates unresolved. |
| 6 | Selection | Partial | 22–24,60 | 13,25–39,74 | Outcome-informed marker selection, participant overlap unresolved. |
| 7 | Variables | Partial | 22–30,36 | 13,25–39,131,257 | Phenotypes, coefficients, SE, EAF and allele identity; covariate/estimand comparability unresolved. |
| 8 | Measurement | Partial | 22,28–30 | 13,17–23,97,131,257 | Reference allele identity established for selected pairs; individual QC and INFO absent. |
| 9 | Bias | Reported | 24,44,60–64 | 69,74–78,127–133,257 | Selection, mixed models, overlap, LD mismatch and missingness. |
| 10 | Study size | Partial | 24,36,44 | 26–39,69,119,273 | Fixed family and counts; hypothetical power is not observed replication or per-SNP N. |
| 11 | Quantitative variables | Partial | 24–30,36–44 | 15,43–48,127–131,257 | Reported coefficients and precision/allele coding; source covariates unresolved. |
| 12 | Statistical methods | Partial | 24–30 | 13–23,97,119–133,257–271 | Multiplicity, covariance bound, descriptive molecular sensitivity; donor LD and estimand unresolved. |
| 13 | Study flow | Partial | 24,36 | 26–39,119,257 | 30 components, 24 markers, 192 contrasts, 158 evaluable; individual recruitment unavailable. |
| 14 | Descriptive data | Partial | 36,40–44 | 26–39,119,131,257 | Aggregate counts and missingness; genotype/covariate distributions unavailable. |
| 15 | Outcome data | Partial | 36,44 | 28–39,69,131 | Disease counts but variant-specific counts unavailable. |
| 16 | Main estimates | Reported | 36,68 | 43,81,257 | Conditional adjusted P and CI; no independent interaction. |
| 17 | Additional analyses | Reported | 40–56,68–70 | 86–275 | S37–S40.4 retain selected/negative evidence, molecular SMR distinct from disease MR. |
| 18 | Key results | Reported | 60–64 | 74–78,257–273 | Bounded interpretation relative to objective. |
| 19 | Limitations | Reported | 60–64 | 69,74–78,127–133,257–273 | Selection, comparability, missingness and molecular limits. |
| 20 | Interpretation | Reported | 60–64 | 74–78,259–273 | No causal or clinical inference. |
| 21 | Generalisability | Reported | 64 | 76,273 | Selected markers and source populations only. |
| 22 | Funding | Author hold | 111,115 | — | Funding and funder role require author confirmation. |

Counts: 11 reported, 10 partial, 1 author hold. No scientific promotion or project-progress recalculation.

| Genetic reporting topic | M lines | S lines | Boundary |
|---|---|---|---|
| Variant selection | 24,36 | 13,43,123,257 | Historical outcome-informed selection; no new hypothesis family. |
| Participant selection / relatedness | 22,44 | 13,25–39,69,131 | Membership, overlap, kinship unresolved. |
| Genotyping and imputation | 22,30 | 13,131,257 | Pair identity is not individual genotype or INFO certification. |
| Population stratification | 22,60 | 13,74 | No participant-level adjustment. |
| HWE | 26 | 15 | Variance proxy, not HWE test. |
| Haplotype inference | 26,42 | 15,127–129 | External dosage LD; no donor LD or haplotype regression. |
| Treatment effects | 50 | 21,55,125 | HAEC treatment comparisons descriptive; no interaction test. |
| Replication | 56,64 | 69,74,133,273 | No eligible independent LAS or direct subtype estimate. |
| Data volume and selective reporting | 24,36,56,68 | 39,43,81,119–133,255–275 | Frozen denominator, negative data and unavailable observations preserved. |
| Descriptive genotype and outcome data | 36,44 | 26–39,69,131,257 | EAF and aggregate counts; multiallelic EAF coding conditional. |

**Figure reference synchronization (text only).** M68 retains four threshold crossings and S1 (192/158/34); M70 retains five common reference candidates and 0/20 own-coefficient checks, S22. S80–83 retains the historical figure plan. Existing [figure crosscheck](https://github.com/kimtk94/IS_Analysis_V3/blob/12a059f01693afefd87e06e393a561356c9109b4/docs/research/is_v13_main_figure_crosscheck_20261203.md) blob dfde8c3bb127ced65d969bfec624463906d6ae17 records previous source-artifact and plot-table checks. The present editorial check does not download or render images, certify final panel appearance or update the historical figure plan. S40.4 is a supplemental text section, not a new numbered figure.

**Remaining gates.** M109 institutional ethics; M111 actual authors/funding/conflicts/acknowledgments; M113 final AI disclosure; M115 investigator approval, journal instructions, provenance and durable archive; M66–72 final figure selection/rendering; M82–103 provisional bibliography. S40.4 is at S255–275. No declaration inferred. No independent replication, qualified disease MR/coloc, final submission, main merge or new scientific inference. Scientific HOLD.


## 2026-12-07 journal-fit decision (internal only)

Exact candidate source: commit 532a48bf00a1812e311db8dca066b3f586ab2eb9, Main blob 53397cfd9927959e7cb5bbe4aba31b972ee906ac, Supplement blob e095d86ab462e263849385b13074952d8fb995d3. The M/S line anchors in the preceding S40.4 crosswalk remain valid (one same-line Discussion correction and append-only source citation note). The Discussion now explicitly distinguishes observed nominal coronary high-LD rows from qualified shared disease evidence. No change to results, family or abstract.

Measured Markdown whitespace-token counts (exclude standalone markup; not publisher-certified final word counts): title 11, abstract 187, Introduction 77, Methods 356, Results 782, Discussion 274, body 1489, full internal Main 3266, Supplement 9494, 16 numbered working references in Main; two planned figures, zero body tables. Full internal counts include provenance and declarations, not a final submission-formatted file.

| Candidate | Verified policy | Internal fit decision |
|---|---|---|
| PLOS One / Research Article | [Publication criteria](https://journals.plos.org/plosone/s/criteria-for-publication), [submission guidelines](https://journals.plos.org/plosone/s/submission-guidelines): negative/null studies considered, no fixed word/figure cap; rigorous methods, adequate rationale for derivative work, justified conclusions and reproducibility required. | First exploratory fallback for investigator review; not acceptance prediction. Demonstrate incremental methodological contribution, resolve data/code access and explicitly distinguish conditional inference from selection-adjusted inference. |
| Frontiers in Genetics / Genetics of Common and Rare Diseases / Brief Research Report | [Article type](https://www.frontiersin.org/journals/genetics/sections/genetics-of-common-and-rare-diseases/for-authors/article-types): 4,000 body words, four combined figures/tables, supplement permitted; [scope](https://www.frontiersin.org/journals/genetics/sections/genetics-of-common-and-rare-diseases/about) requires adequate power and public-data analyses with methodological development and/or functional validation; [fees](https://www.frontiersin.org/journals/genetics/sections/genetics-of-common-and-rare-diseases/for-authors/publishing-fees) B type CHF 2,500 at review date. | Format fits preliminary counts; scientific scope HOLD until contribution and power limitations are adequately justified. No fee authorization. |
| European Stroke Journal / Original Research | [Guidelines](https://academic.oup.com/esj/pages/author-guidelines): 4,500 words, structured abstract 250 words, six combined figures/tables, specified headings and visual abstract at revision; Letter to Editor is not an appropriate substitute for this original analysis. | Conditional clinical option; current abstract needs heading/abbreviation changes, conclusion section and clinical relevance justification. Scientific HOLD. |
| Stroke / Brief Report | [Article types](https://www.ahajournals.org/str/article-types) identifies preliminary but novel and impactful research; [preparation](https://www.ahajournals.org/str/manuscript-preparation) limits Brief Reports to three combined figures/tables. Full article-type page could not be retrieved directly during this review; exact total word limit not certified. | High editorial-risk stretch option, defer pending independent evidence and complete format verification. |

Journal order is a provisional editorial judgment, not user authorization or prediction of acceptance. No journal submission, external message, fee payment, inferred ethics declaration, or claim promotion. The same candidate can be assessed as exploratory rather than confirmatory, but the existing Scientific HOLD and SUBMISSION_READY gate remain. Before release: investigator acceptance of narrowed scope, exact public source and analysis code/data provenance, verified figure files and declarations, and appropriate journal formatting. No additional analysis of the same fixed marker statistics unless new qualifying evidence appears.
