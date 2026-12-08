# Manuscript v10 reviewer and submission scope — internal decision memo
2026-12-01. Scientific HOLD. Not actual peer review or investigator approval. Preserve v10 (#994), v8 reviewer matrix (#976, blob d84db2394d164c5bd7ecf12576d99bf039beffa7), novelty comparison (#939, blob 4e4d68bbfb81178bf1c292cd241ee8c130c888aa), and the newer #997/#999 gates. No new association or posterior.

## Claim-to-evidence boundary
GIGASTROKE and GBMI already study stroke genetics and heterogeneity; SuSiEx, SuShiE, ANCHOR and other methods already address ancestry-aware inference. The defensible incremental contribution is a transparent retrospective regional coefficient-sensitivity analysis with explicit covariance bounds, retrospective outcome reuse, cohort-estimand nonidentifiability, external LD checks, and a documented molecular input boundary. No first-ever, novel locus, method superiority, ancestry-specific causal effect, gene mechanism, or clinical prediction claim. No systematic priority search is implied.
New evidence since the v8 matrix: #986 cohort identifiability and CKB/Hangzhou qualification; #994 v10 includes four-anchor HGDP AF/LD checks (13/24 comparable LD cells, missingness retained), immutable evidence package run 46656993565; #997 five additional cohort candidates, zero eligible target estimates; #999 source-supported QTL L1 index (run 46658784593, artifact 15493721763), exact source execution revision unverified; QTL-only overlap pre-screen does not establish reciprocal overlap or formal coloc.

## All 18 reviewer items retained
| ID | Current status | Bounded response and remaining requirement |
|---|---|---|
| R01 | PARTIAL | Incremental application, not priority or novel method; compare existing studies and obtain investigator scope approval. |
| R02 | HOLD | Historical EAS LAS outcome reuse; no prospective selection or selective correction; new independent validation needed. |
| R03 | HOLD | v9 hypothetical subgroup example shows nonidentifiability, not actual bias; cohort-specific comparable estimates/model/weights needed. |
| R04 | ANSWER | Fixed192/158/34 and four conditional survivors; normal approximation and comparable estimands required. |
| R05 | PARTIAL | rs2767060 delta .3672, conditional simultaneous interval .01042–.72398, adjusted P .03283; independent confirmation absent. |
| R06 | ANSWER | rs994544 remains post hoc outside fixed family, not independent evidence. |
| R07 | PARTIAL | HGDP extends descriptive AF/LD comparison; no causal attribution or fraction explained. |
| R08 | HOLD | HGDP-only membership strengthens reference sensitivity at four anchors but does not certify discovery independence or regional cohort LD; UKB panel misses rs2767060. |
| R09 | PARTIAL | Restricted H4 sensitivity and QTL L1 mapping supported; no causal gene assignment or exclusion; CCNY-AS1 lead indel absent. |
| R10 | HOLD | QTL-side LBF and convention supported; GWAS-side signal LBF, reciprocal overlap, portability and formal coloc remain unresolved. |
| R11 | PARTIAL | Synthetic method comparison is not observed LAS inference; no superiority claim. |
| R12 | ANSWER | Report recovery jointly with localization, including large unions in synthetic comparator. |
| R13 | HOLD | No qualified observed fine-mapping method/input; avoid same-draw retuning. |
| R14 | HOLD | #997 0/5 additional eligible sources; stop unchanged search; independent EAS association differs from replicated ancestry contrast. |
| R15 | ANSWER | No clinical actionability, risk score validation or therapeutic target. |
| R16 | ANSWER | v10 package and private Drive backup documented by #994; archive-level reproducibility only, not end-to-end original GWAS replay or redistribution permission. |
| R17 | HOLD | Investigator and institution determine ethics/consent/data terms/authorship/conflicts/funding; no exemption presumed. |
| R18 | ANSWER | Internal manuscript and supplement exist; specific venue limits and bibliography still need final review. |

Counts: ANSWER 6, PARTIAL 5, HOLD 7; unchanged. ANSWER is a bounded response, not scientific confirmation.

## Targeted STREGA reporting crosswalk
Little et al., PLoS Med 2009;6:e1000022, DOI 10.1371/journal.pmed.1000022. Source: https://journals.plos.org/plosmedicine/article?id=10.1371/journal.pmed.1000022 . This is a tailored reporting-domain crosswalk, not a completed official 22-item checklist. STREGA enhances reporting transparency, not validation.
| Domain | v10 evidence | Gap/action |
|---|---|---|
| Design, rationale, marker selection | retrospective six-GWAS selection, Fixed24 | explicitly avoid preregistration and discovery claims |
| Participants and comparability | S12/S17–S19 cohort crosswalk | incomplete phenotype, model, recruitment and variant-level weights |
| Genotyping and QC | source harmonization, regional checks | source-specific platform, imputation/call/error/HWE data not fully available; no invented values |
| Stratification and relatedness | source ancestry labels, partial covariates, external reference membership | source PCs/model/relatedness incomplete; distinguish population descriptors from individual identities |
| LD and haplotypes | Phase3/30x/HGDP sensitivity | no source-cohort LD; phased vs dosage correlation distinguished |
| Statistical methods and multiple testing | covariance bound, fixed family denominator, full missingness | no selection-adjusted inference; assumptions and estimand ambiguity explicit |
| Reporting outcome data | component beta/SE/P/EAF; conditional contrasts | no pooling of incompatible estimates; exact per-variant N unverified |
| Replication | #997 stop and reopen rule | explicitly unreplicated; no external data request |
| Interpretation and accessibility | no causal inference, archived evidence | validate redistribution and repository access terms; no ethics exemption claim |

## Venue scope screen (publisher guidelines checked 2026-12-01)
| Venue/article type | Scope rationale | Decision |
|---|---|---|
| Stroke, Brief Report / Research Letter | genetic/cerebrovascular work; preliminary/negative data types exist but impact still required | ambitious, not current submission target |
| Cerebrovascular Diseases, Brief Report | stroke molecular genetics/epidemiology; indicative 3000 words, up to three tables/figures; secondary data identifiers requested | conditional candidate after internal approval and trimming |
| Frontiers in Stroke, Genetics and Omics of Stroke, Brief Research Report | explicit genetics/omics section and brief research format | conditional candidate; fee and full policy review pending |

Sources: https://www.ahajournals.org/str/author-instructions ; https://www.ahajournals.org/str/article-types ; https://academic.oup.com/cdi/pages/author-guidelines ; https://www.frontiersin.org/journals/stroke/sections/genetics-and-omics-of-stroke/for-authors/article-types . Scope fit is not acceptance or quality prediction. No APC amounts, impact factors or claims of editorial interest. No submission or contact.

## Decision
Track A (confirmatory ancestry interaction/mechanism): NO-GO until independent eligible evidence and compatible estimands. Track B (explicitly exploratory secondary analysis): conditional internal candidate; investigator and journal-specific review required. Formal coloc is not intrinsically mandatory for Track B, but cannot be claimed. The absence of replication remains a serious limitation, not removed by a shorter format. Prefer a focused main article containing the fixed-family result, selection and estimand limits, external LD and molecular eligibility summary; preserve all tables and negative findings in supplementary evidence. Use a descriptive title (Reported cross-ancestry and stroke-subtype coefficient contrasts in ischemic stroke: a retrospective summary-statistic sensitivity analysis).
Next: assess actual v10 main text against a conditional 3000-word/three-display format and produce an independent internal condensed manuscript only if it can retain selection, estimand and replication caveats. Do not change frozen v10 or repeatedly package unchanged evidence. No new CI, Drive upload, main merge, other-worker edit, external submission or schedule change. Scientific HOLD.
