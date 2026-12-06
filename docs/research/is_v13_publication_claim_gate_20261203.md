# IS v13 publication scope and claim gate — 2026-12-03

Internal editorial assessment, not submission authorization. Scientific HOLD. Based on immutable v13 blob a4139ae7a08e3ff3c512ba6af978fa4cd3e05bef and vascular addendum blob a597f4afca09399ddaf9ae4627b48f91871b9dca at commit 69c11ebb5b31c1224e7eee3d75f2d7f2822b0dd2, S23 correction, and recent #1044 comments. This is a new editorial claim audit, not a new statistical analysis, task registry or journal acceptance assessment.

## Claim ledger (12 editorial claims, not task IDs)

| Claim | Classification | Evidence or boundary |
|---|---|---|
| Fixed 192 contrasts, 158 evaluable, 34 unavailable | Descriptive supported | Original v13; 24 historical markers, outcome-informed selection |
| Four conservative conditional numerical crossings | Conditional supported | Fixed Bonferroni denominator 192; no selection correction |
| rs2767060 reported EAS minus EUR LAS contrast | Conditional supported | delta 0.3672, adjusted P 0.03282684, simultaneous interval 0.010420–0.723980; comparable estimands required |
| Ancestry-specific causal risk difference | Unsupported | Discovery reuse, model mixing, missing independent outcome estimates |
| AF and precision differences | Descriptive supported | 962/1099 larger EAS SE; corrected S23 residual dominance 922, frequency dominance 176, tie 1; not causal decomposition or effective N |
| Shared-effect tagging model excluded | Unsupported | Five initial candidates pass held-out bands, zero pass added own-coefficient checks; restricted model only |
| Ancestry-specific two-anchor model better predicts same-input correlated nonanchors | Descriptive supported | More parameters, saturated anchors; no calibrated model selection or independent validation |
| Qualified LAS causal fine-mapping | HOLD | Synthetic screening insufficient; observed eligible inputs absent |
| CCNY/CCNY-AS1/FZD8 shared causal signal or mediation | HOLD | Restricted ABF and selected QTL data, missing qualified multi-signal coloc |
| CCNY relative endothelial localization | Descriptive supported | Two human references, 4254/6813 and 18285/24982, four within-Yang depth models; participant nonoverlap not certified |
| Arterial specificity / generalized CCNY-AS1 age nonexpression | Not supported | Opposite arterial pattern in Yang; AL117336.3 detected in older Yang control nuclei |
| Independent EAS LAS or independent EAS-EUR contrast replication | HOLD | Zero qualified independent target estimates in bounded review; stop gate #912 |

Classification counts: descriptive 4, conditional 2, unsupported/not supported 3, HOLD 3. Counts are editorial claims, not completion metrics.

## Format decision

Full Article framed as confirmatory ancestry-specific causal genetics: HOLD. Exploratory secondary-analysis Brief Report: internal candidate only, not submission-ready. A longer exploratory article is not ruled out by article format alone; choice requires investigator review and journal-specific scope/limits. Retain only conditional contrast, precision/LD model limitations and descriptive localization. Molecular hypotheses, alternate model diagnostics, synthetic benchmarking and all negative results in appropriately labeled supplements. No first discovery, causal gene, therapeutic target, ancestry biology or clinical implication claim. Do not imply that shorter format waives selection bias or estimand comparability.

## Candidate replacement abstract (not applied to immutable original)

Background: Cross-ancestry differences in reported stroke associations may reflect tagging, precision, study design or effect heterogeneity.

Methods: We retrospectively compared 24 outcome-informed historical regional markers across eight GIGASTROKE ancestry–phenotype datasets, using covariance-bounded tests in a fixed family of 192 contrasts. We examined regional precision, external LD, cohort comparability, restricted molecular QTL sensitivity and descriptive human cerebrovascular expression.

Results: Of 158 evaluable contrasts, four met the conditional maximum-variance Bonferroni threshold. The only cross-ancestry contrast was rs2767060 in large-artery stroke (EAS minus EUR coefficient difference 0.3672; adjusted P=0.03283; simultaneous interval 0.01042–0.72398). This marker was selected using the same EAS LAS association. Five shared-effect tagging candidates passed initial descriptive bands, but none passed additional own-coefficient checks across both reference releases. Cohort regression linkage remained unresolved for 1,331/1,735 EAS and 1,890/6,399 EUR LAS cases. Restricted QTL analyses did not establish qualified colocalization. CCNY detection was relatively high in endothelial cells/nuclei in two reference studies, including within-study depth stratification; arterial specificity was not reproduced.

Conclusions: The selected reported coefficient contrast is exploratory and conditional on comparable estimands. These data do not establish a new locus, causal ancestry difference, molecular mediation or independent LAS replication.

## Next release gates

1. Investigator-approved editorial scope and integrated abstract/results/discussion, including S23 correction 922/176/1 and S29 candidate; keep original v13 intact. 
2. Assemble executable raw-source extraction plus summary artifact reproduction, pinned data accessions, manifests, explicit failures, provenance and final figures. Verify original tables and all cited summaries without upgrading historical claims. 
3. Complete journal-specific instructions, reference accuracy, funding/conflict/ethics/data/code statements and author approval; no assumed authorship or exemption.
4. Stronger scientific gate: new eligible nonoverlapping LAS estimates with comparable allele/phenotype/estimand, selection-independent validation, suitable ancestry-aware LD and full regional QTL signal model. Reopen only on new accession, authorized aggregate statistics or documented source change, not repeated failed access.
5. Drive backup/readback outstanding. No external submission, main merge or schedule changes.

## Evidence
- [v13 original](https://github.com/kimtk94/IS_Analysis_V3/blob/69c11ebb5b31c1224e7eee3d75f2d7f2822b0dd2/docs/research/is_unified_review_manuscript_v13_20261202.md)
- [S23 correction](https://github.com/kimtk94/IS_Analysis_V3/blob/69c11ebb5b31c1224e7eee3d75f2d7f2822b0dd2/docs/research/is_unified_review_manuscript_v13_s23_correction_20261202.md)
- [vascular companion](https://github.com/kimtk94/IS_Analysis_V3/blob/69c11ebb5b31c1224e7eee3d75f2d7f2822b0dd2/docs/research/is_unified_review_manuscript_v13_vascular_addendum_20261203.md)
- [independent LAS stop gate update](https://github.com/kimtk94/IS_Analysis_V3/pull/1044#issuecomment-7376298349)
- [QTL eligibility limitations](https://github.com/kimtk94/IS_Analysis_V3/pull/1044#issuecomment-7376710210)
- [vascular depth evidence](https://github.com/kimtk94/IS_Analysis_V3/pull/969#issuecomment-7380390999)
- [figure package](https://github.com/kimtk94/IS_Analysis_V3/pull/1047)

Fixed192/158/34 and original association results preserved. No scientific promotion.


## 2026-12-04 editorial addendum — S30–S32

Original 12-claim ledger and its counts are retained as a dated snapshot, not recomputed task progress. Three additional descriptive observations, with explicit limits:

| Added claim | Classification | Evidence or boundary |
|---|---|---|
| CCNY-region M3 residual gain is not confined to the 50 highest-gain nonanchors | Descriptive supported | 30x top-50 share of positive gains EAS 52.44%, EUR 26.53%; positive net gain after removal without refitting; correlated observations and saturated anchor fits |
| HTRA1-region ancestry-specific reference LD expansion improves molecular coverage | Descriptive supported | EAS 1021, EUR 1121; 439 unilateral retained; ARMS2 strong QTL records 15/59 frozen to 43/59 EUR; not full cis or QTL donor LD |
| HTRA1-region EUR high-LD Z discrepancy persists under reporting-precision scenarios | Descriptive supported | 280/286 originally flagged pairs remain D>5 with ±0.00005 beta/SE and 237/286 with ±0.0005; conditional assumptions, not calibrated testing or proof of a cause |

No promotion of causal ancestry difference, molecular mediation, formal fine-mapping/colocalization or independent LAS replication. CCNY and HTRA1 are separate loci. The updated Brief Report incorporates S30–S32 in Methods, Results, Discussion and supplement plan while preserving its abstract and fixed association statements. Full Article confirmatory gate and exploratory Brief Report submission gate remain HOLD; investigator approval and reproducible supplementary package are outstanding.

Evidence: [S30–S32 companion](https://github.com/kimtk94/IS_Analysis_V3/blob/424c97cb04a6902f2ce41a82d15a16f9300591ff/docs/research/is_unified_review_manuscript_v13_ld_qtl_addendum_20261204.md), [updated Brief Report](https://github.com/kimtk94/IS_Analysis_V3/blob/d5f891aea1f74efb175005e102d5031407f1bf67/docs/research/is_exploratory_brief_report_candidate_20261203.md). Reopen same-input diagnostics only with new source evidence; prioritize complete regional QTL inputs, qualified independent LAS estimates and supplement packaging. No external submission, main merge or Drive readback.


## 2026-12-04 editorial addendum — S33–S35 and independent validation stop gate

The original 12-claim ledger and the three S30–S32 observations are retained. The following six incremental claims are explicitly classified; not task completion counts.

| Claim | Classification | Evidence boundary |
|---|---|---|
| CCNY/FZD8 condition-dependent patterns of source eQTL significance | Descriptive supported | 4559/4345 matched keys, CCNY 0/545 and FZD8 5/7 significant rows (control/IL-1β); correlated variants, not independent signals |
| Fixed LAS anchors nominally associated with CCNY or FZD8 expression | Not supported in observed data | 0/12 nominal P<0.05, no global causal exclusion |
| Strong LD between selected inflammatory CCNY eQTL rows and fixed LAS anchors | Not supported in observed data | 99 selected overlapping rows, maximum observed r² .01052659; 990/1188 cells, 198 missing |
| Significant CCNY treatment differential splicing | Not supported in observed data | 0/5 reported rows pass both source thresholds; two clusters; not a genetic sQTL null |
| Genotype-by-treatment interaction or causal mediation | HOLD | No paired interaction test, effect-allele/SE or full regional sQTL qualification |
| Independent LAS replication from HAEC or Singapore targeted AIS panel | HOLD | Same HAEC lines; Singapore paper 911 AIS cases/393 controls, 29 selected SNPs, not qualified independent LAS estimate; already reviewed in PR #713 |

Incremental classifications: descriptive 1, not supported in observed scope 3, HOLD 2. Cumulative dated editorial inventory: 21 claims/observations, descriptive 8, conditional 2, unsupported/not supported 6, HOLD 5. Do not infer project completion percentage from these counts. The Singapore study (DOI 10.1038/s41598-026-62350-4; 2026-07-15) was already inventoried in PR #713, so no duplicate extraction initiated. No new eligible LAS source identified in bounded literature search. GIGASTROKE itself acknowledges that its external biobank follow-up lacks suitable subtype analyses (DOI 10.1038/s41586-022-05165-3). These are bounded source qualifications, not proof that no independent dataset exists.

Updated Brief Report incorporates S33–S35 in methods/results/discussion and figure plan, preserving original abstract. Evidence: [Brief Report](https://github.com/kimtk94/IS_Analysis_V3/blob/6d090b9532ca73c59a299d824109131840aaa2db/docs/research/is_exploratory_brief_report_candidate_20261203.md), [HAEC companion](https://github.com/kimtk94/IS_Analysis_V3/blob/98f006ec8c6152a286c18b11d163bfa61d7bb913/docs/research/is_unified_review_manuscript_v13_haec_addendum_20261204.md), [figure manifest](https://github.com/kimtk94/IS_Analysis_V3/blob/9b5352d938e39b816f8589c81dfd7584090fe370/docs/research/is_v13_haec_s33_s35_figure_manifest_20261204.md). No fresh statistical analysis, formal coloc, independent replication, journal approval, submission, main merge or verified Drive backup. Scientific HOLD.
