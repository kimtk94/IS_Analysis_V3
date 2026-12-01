# Regional cross-ancestry and stroke-subtype effect heterogeneity in ischemic stroke: a retrospective summary-statistic sensitivity analysis

**Internal review draft v9 — 2026-12-01. Scientific HOLD; not submission-ready.**
Companion: immutable [v8 supplementary evidence](https://github.com/kimtk94/IS_Analysis_V3/blob/4059d8b33582e7a54e379168673e03a446f9fc44/docs/research/is_manuscript_v8_supplement_20261201.md) and v9 addendum below. Retrospective, exploratory regional reanalysis; no new discovery or clinical claim.

## Abstract
Background: Differences in marginal genetic associations across ancestries may reflect genetic tagging, precision, study design or causal effects.

Methods: We retrospectively compared 24 historical regional representatives selected from an outcome-informed six-GWAS BBJ/East Asian (EAS) screen across eight GIGASTROKE ancestry–phenotype datasets. We assessed 192 covariance-bounded Bonferroni contrasts, external linkage disequilibrium (LD), coronary splicing QTL evidence and cohort comparability.

Results: The historical LAS screen already included rs2767060 (P=1.38e-7). Among 158 evaluable contrasts, four passed the conditional maximum-variance numerical threshold. Of these four, only rs2767060 was a cross-ancestry comparison: the EAS-minus-European (EUR) large-artery stroke (LAS) coefficient difference was 0.3672 (adjusted P=0.03283; simultaneous interval 0.01042–0.72398). A hypothetical adverse shift of 0.01042 would remove interval exclusion of zero. Of 1,099 regional variants, 962 had larger EAS standard errors. Five candidates were compatible with a simplified shared-effect tagging model in both reference releases. On 2,480 common variants, restricted CCNY colocalization sensitivity yielded maximum conditional H4 of 0.03168 and 0.13757 in EAS and EUR. Cohort-level regression linkage remained unresolved for 1,331/1,735 EAS and 1,890/6,399 EUR LAS cases. No matching regional GWAS credible set was returned in a derivative public inventory.

Conclusions: The reported coefficient contrast reuses discovery data and is exploratory, conditional on comparable estimands and not selection-adjusted. Available evidence neither establishes nor excludes LD or frequency as explanations, and does not establish a causal variant, molecular mechanism or independent LAS replication.

## Introduction

Ischemic stroke is heterogeneous in etiology and genetic architecture. Large multiancestry studies, including MEGASTROKE and GIGASTROKE, and subsequent biobank and fine-mapping studies have already characterized ancestry differences and molecular associations [1,2,7,8,10–15]. Marginal association differences may arise from LD, allele frequency, statistical precision, recruitment, covariate adjustment, or biological effect heterogeneity [3–5,9]. They cannot, without further assumptions, identify causal differences. We examine a limited, historically selected regional marker set rather than claiming a new genome-wide locus, statistical method or ancestry-specific causal mechanism. The objective is to quantify reported coefficient contrasts under covariance uncertainty, evaluate their compatibility with a simplified tagging model, and assess molecular and cohort-level evidence required for interpretation.

## Methods

### Data and retrospective marker selection
GIGASTROKE publicly deposited harmonized GRCh38 summary statistics were used [2]: EUR AIS/CES/LAS/SVS (GCST90104540–GCST90104543) and EAS counterparts (GCST90104545–GCST90104548). The historical GRCh37 screen combined BBJ IS and five GIGASTROKE EAS stroke outcomes (AS/AIS/CES/LAS/SVS). Original code retained autosomal variants with 0<P<=1e-6, valid positions, MAF>=.01 and INFO>=.7 when available; missing frequency/INFO values were allowed. Within dataset, phenotype and chromosome, adjacent retained SNPs separated by >1 Mb defined cluster breaks. Overlapping closed cluster intervals were merged across sources, and the minimum-P source lead represented each component. Historical documentation reports 45 source clusters and 30 merged components; the archived 180-row table confirms 30 components but the original full GWAS run was not replayed. The subsequent +/-500 kb coverage audit was distinct from selection. Of 30 historical representatives, 24 nonpalindromic variants with recoverable EAS AIS statistics were retained, four palindromic variants withheld and two absent. Thus this outcome-informed panel is not an independent or prospectively selected sample of loci. The LAS outcome used in selection was reused in subsequent comparisons; conditional inference is not selection-adjusted (Supplementary Table S13). Source alleles were aligned using the archived strict harmonization rules; ambiguous or unmatched records were retained as HOLD. Source ancestry labels are population descriptors, not individual classifications. Detailed variant, accession and alignment rules appear in the companion supplement.

### Conditional coefficient contrasts
For each marker we retained eight comparisons (four cross-ancestry, four within-ancestry subtype comparisons) in a fixed family of 192. For reported coefficients b1,b2 with standard errors s1,s2, the contrast is d=b1−b2. Under valid reported marginal variances and comparable estimands, Cauchy–Schwarz bounds Var(d) by (s1+s2)^2 regardless of unknown covariance. Two-sided normal tests using this bound were Bonferroni-adjusted with denominator 192, including unavailable comparisons; simultaneous intervals used the corresponding familywise normal critical value. Zero-covariance calculations were descriptive sensitivity results. These conditional calculations do not correct retrospective selection, noncomparable models, population structure or phenotype misclassification. Within-ancestry subtype contrasts are not direct case-case estimates.

### Cohort and estimand comparability
We joined the archived GIGASTROKE Supplementary Tables 1 and 2 using unique within-ancestry literal study identifiers, allowing only trailing-asterisk normalization. The 22 study rows with positive LAS counts were cross-tabulated by recruitment design and linked regression label. Unresolved links were retained. Covariate fields and broader control counts were inventoried separately. The original study describes additive association analyses using logistic or Cox regression, study-specific covariates and ancestry-specific inverse-variance meta-analysis [2]. Candidate BBJ and METASTROKE labels were examined against a recovered publisher DOCX and exact source table rows; lexical and count-token matches were not accepted as proof of exact study identity or model correspondence. Counts represent published study rows, not variant-level membership or weights. Full crosswalk: Supplementary Table S12.

### Regional tagging and molecular sensitivity
Regional LAS summary coefficients, frequencies and SEs were compared for 1,099 matched variants. A descriptive algebraic decomposition separated the allele-frequency component of relative precision from a residual factor; the latter is not an effective sample-size estimate. Phase3 and 30x external reference releases were used to assess regularized Z–LD compatibility and a simplified one-causal-variant shared-effect tagging model calibrated to EAS rs2767060, with remaining anchor coefficients as descriptive checks. These reference releases share individuals, are not independent replication and are not GWAS cohort-matched.

We assessed event-specific GTEx coronary LeafCutter QTL data (QTD000140), published SuSiE credible sets, regional GWAS/QTL variant coverage and anchor LD. For the CCNY event we evaluated a restricted single-causal-variant approximate-Bayes-factor model over 54 hypothetical prior/scale scenarios with both ancestry-specific and identical strict common-variant sets. Coloc 6.0.3 numerical parity supports implementation, not the required biological and statistical assumptions. Formal multi-signal colocalization was not performed. We additionally queried exact LAS study identifiers in the Open Targets Platform public GraphQL API for returned credible sets overlapping the prespecified GRCh38 chr10:34317740–36567620 interval, retaining raw responses and explicit release-metadata uncertainty. Source-level and algorithmic details are in Supplementary Methods and Tables S3/S8/S9.

### Synthetic eligibility screening and independent validation
Two simulation benchmarks used actual external reference LD, a fixed 60-variant subset, and synthetic Z statistics only. The first evaluated RSparsePro (6,400 fits); the second used 3,200 new draws, two reference fits and two methods (12,800 method-fits). The illustrative exhaustive comparator enumerated up to two causal variants and was not official FINEMAP. The predefined screening considered null reporting, convergence/validity and strong-signal recovery; a post hoc diagnostic examined recovery jointly with candidate-set size. Model priors, reporting rules and reference singularity restrict interpretation. Detailed settings and paired results appear in Supplementary Tables S10–S11. Independent validation requires nonoverlapping LAS case-control estimates, allele and scale alignment, and compatible phenotype definitions. A proposed protocol separates EAS association replication from independent replication of the EAS–EUR contrast; it is not an executed or investigator-approved protocol. Hypothetical sequential-design power was computed for jointly normal EAS and EUR estimators using numerical integration of the joint event that both directional 95% intervals exclude zero. A 720-scenario grid varied EAS effect retention, both SEs, estimator correlation and known-covariance versus conservative SE-sum rules; EUR mean was assumed zero. This is planning, not an empirical sample-size or bias estimate (S15).

## Results

### Conditional coefficient contrasts
170/192 marker-study cells observed; 158/192 comparisons evaluable; 34 not evaluable. Selection was retrospective and outcome-informed. All 28 recovered historical keys matched the source representative; 12/24 retained markers matched the EAS AIS contextual minimum-P variant and only 1/24 was genome-wide significant in EAS AIS. G0014 (rs2767060) had the historical LAS label; EAS LAS P=1.38e-7 equalled the contextual minimum and the subsequent estimate's reported P, while historical EAS AIS P=.1193. Twelve LAS contextual variants had P<1e-6; none reached P<5e-8. The other five contexts had no P<1e-6. These are historical data, not new tests. The original correction denominator remains 192. Under unknown correlation, Var(b1-b2) <= (SE1+SE2)^2 conditional on comparable reported scales and valid SEs. The ordinary and simultaneous intervals below differ. For the latter use z=3.651792105371016 = Phi^-1(1-0.05/(2*192)), with SE bound recovered from exact archived ordinary intervals divided by 2*1.959964. Simultaneous coverage is conditional on fixed-family normal approximation and is not selection-adjusted.

| Marker | Contrast | Delta beta | Ordinary 95% CI | Bonferroni simultaneous interval | Adjusted P |
|---|---|---:|---|---|---:|
| rs2129981 | EUR SVS−CES | -0.2983 | [-0.402178,-0.194422] | [-0.491845,-0.104755] | 3.494253e-6 |
| rs2129981 | EAS SVS−CES | -0.3118 | [-0.444882,-0.178718] | [-0.559757,-0.063843] | 8.427249e-4 |
| rs2767060 | EAS−EUR LAS | 0.3672 | [0.175712,0.558688] | [0.010420,0.723980] | 0.03282684 |
| rs7203740 | EAS SVS−CES | -0.2945 | [-0.451101,-0.137899] | [-0.586278,-0.002722] | 0.04376333 |

These are reported coefficient contrasts, not direct case-case odds ratios, confirmatory ancestry interactions or a new genome-wide discovery. For rs2767060 T/C, EAS beta/SE/EAF=0.3582/0.0680/0.0596; EUR=-0.0090/0.0297/0.1603. Frequency and precision differ; neither demonstrates causal explanation. The four contrasts passing the conditional numerical threshold comprise one cross-ancestry contrast and three within-ancestry contrasts. The component table was verified and expanded in #938; external source raw coefficients remain in #909.

### Cohort design and unresolved model linkage

| Population | LAS cases | Clinic-based | Population incident | Logistic label | Cox label | Unresolved link |
|---|---:|---:|---:|---:|---:|---:|
| EAS | 1735 | 1735 | 0 | 404 | 0 | 1331 |
| EUR | 6399 | 5973 | 426 | 4240 | 269 | 1890 |

The EAS BBJ row accounts for 1,331/1,735 (76.71%) reported LAS cases. In the publisher supplement, the fixed BBJ paragraph contains the AIS count 17,651 and subtype counts 1,331/758/4,915; the subsequent paragraph contains the control count 159,610 and a TOAST token. Table 2 includes a candidate BBJ_1 row specifying approximate Firth logistic regression, age, sex and PC1–10, and two PGS-related rows without a regression label. The evidence does not certify the precise BBJ_1 linkage or complete subtype diagnostic criteria. The EUR METASTROKE aggregate contains 1,817 reported LAS cases, while ten candidate Table 2 sub-study rows all specify logistic regression. Their exact correspondence remains unresolved; the limited DOCX paragraph scope did not reproduce the frozen count tokens. Strict counts therefore remain unchanged. Explicit nonempty covariate fields cover 404 EAS and 4,442 EUR reported LAS cases. Neither absence of a covariate token nor broad control-count totals identify actual adjustment or LAS-specific denominators. The full 22-row inventory and source locations are in S12.

### Robustness, precision and tagging
For rs2767060 the hypothetical adverse contrast-bias margin was 0.01042. Of 1,099 regional LAS variants, 962 had larger EAS reported SEs; 558 of 695 variants with an allele-frequency precision factor at most one nevertheless had larger EAS SEs. This decomposition does not quantify causal contributions. At the established PITX2-region marker rs2129981, CES coefficients were 0.3100 (EAS) and 0.3280 (EUR); the exploratory cross-ancestry subtype contrasts were imprecise. Five candidates met all three descriptive held-out coefficient bands in both reference releases under the simplified shared-effect model. All lacked nominal LAS association in either ancestry. These are compatibility checks, not causal candidates established by fine-mapping. The regional post hoc rs994544 contrast (nominal P=0.18618) remains outside the fixed family; neither displayed LAS lead reached 5e−8.

### Molecular evidence
For two coronary splicing events, common strict variants retained 36/44 and 9/11 unique credible-set variants. Among 180 observed anchor–credible-set LD comparisons the maximum r² was 0.012684; 40 comparisons were unavailable. No matching published chromosome 10 LAS credible-set entry was identified. On 1 December 2026, the derivative Open Targets API returned zero EAS LAS sets (GCST90104547) and one EUR LAS set (GCST90104542), on chromosome 7 (7_19009765_G_A; SuSiE-inf with out-of-sample LD). Neither returned inventory contained a set overlapping the fixed chr10 interval. Both study requests returned HTTP 200; release metadata request failed (HTTP 400). Absence in returned output does not exclude an association or shared causal signal (S14). In the restricted CCNY analysis on ancestry-specific sets, baseline H4 was 0.0005835 (EAS) and 0.0159483 (EUR). On identical 2,480-variant sets maximum conditional H4 across the prior grid was 0.03168 and 0.13757, respectively. No scenario supported H4≥0.8. These results are not qualified formal colocalization; they neither establish nor exclude CCNY, CCNY-AS1 or FZD8 as causal genes. Coverage, assumed scale and priors, signal multiplicity and QTL portability remain unresolved.

### Fine-mapping and replication eligibility
In the first benchmark RSparsePro failed the predefined strong-signal recovery gate. In the second, the exhaustive comparator met its synthetic screening criteria and recovered both causal variants in 1,578/1,600 two-signal fits versus 1,256/1,600 for RSparsePro. However, strong single-signal reported union size was 47 versus 6 (median, out of 60 candidates), and the comparator never achieved both recovery and a union of at most ten variants in that condition. Exact comparator MAP configuration identification was only 209/1,600 in two-signal fits. These are simulated results; neither method has been qualified for observed LAS fitting. No eligible independent EAS LAS replication estimates were identified in the bounded review. Historical FSR overlap risk, Spanish LAA scale and EOSC harmonization limitations remain unresolved. The Yixing and Hangzhou studies are potential future targeted-genotyping collaborations only; neither reports the fixed target estimate. A Chinese prospective clinical cohort reported 2,395 evident/probable large artery atherosclerosis cases, but genotype linkage and nonoverlap with discovery participants are unverified. Its public phenotype inventory lacks descriptive labels in the retrieved TSV, and complete summary-statistic files require authorized access [24–26]. These sources do not supply eligible independent LAS effect estimates (S16 and v9 addendum). Under 50% EAS effect retention, EUR mean zero, EAS/EUR SE=.08/.04 and estimator correlation zero, the hypothetical power for EAS association alone was .60980, versus .48145 for both sequential endpoints with known covariance and .26359 with the conservative rule. Only one of 30 SE combinations reached .80 joint power under that conservative scenario; this is not an observed replication result (S15).

## Discussion

The rs2767060 contrast is the only cross-ancestry comparison among four contrasts passing the conditional maximum-variance Bonferroni numerical threshold. Its uncertainty interval barely excludes zero at the familywise level, under assumptions about valid SEs and comparable coefficients. The other three contrasts passing that threshold are within-ancestry subtype comparisons. The six-outcome discovery screen and minimum-P source representative selection directly reused the EAS LAS outcome. The EUR estimates were not included in the documented initial screen, but the selected EAS coefficient enters the contrast. Consequently the results do not provide confirmatory ancestry-interaction evidence; upstream selection bias, winner's curse and later reporting selection remain uncorrected [16–18]. A simple single-threshold correction would not account for the full multi-outcome spatial selection process. A large coefficient difference should not be interpreted as a causal difference.

The cohort crosswalk adds a concrete interpretive limitation. Recruitment designs differ and published regression labels include both logistic and Cox models. The log-odds and log-hazard parameters, covariate sets and ascertainment mechanisms cannot be assumed equivalent. Candidate linkage for the largest unresolved studies improves provenance but does not certify their variant-specific inclusion, model, or weights. The available case counts cannot substitute for cohort-specific estimates or be used to calculate effective N, reweight the meta-analysis, or infer sample overlap. A constructive identifiability example (v9 addendum) preserves both reported pooled coefficients and standard errors while allowing opposite, zero or positive contrasts in a hypothetical common-model subgroup. It does not estimate the actual model-mixing bias. We therefore retain conditional reported-coefficient comparisons rather than claiming an ancestry-specific effect on a common causal scale.

The precision and tagging analyses show that the available summaries are compatible with multiple explanations. The external LD diagnostic neither establishes nor excludes LD or frequency as explanations for the contrast. Both reference releases share individuals and lack cohort matching. The simplified tagging model is not a causal decomposition. Molecular coverage and restricted ABF sensitivity likewise do not establish a shared variant or exclude a mechanism; the lack of qualified GWAS-side signal inputs and incomplete QTL coverage prevent formal multi-signal colocalization. Experimental studies implicate cyclin Y in context-dependent Wnt receptor signaling and FZD8 in endothelial progenitor differentiation in a rodent vascular repair model [19–22]. Neither establishes a regulatory effect of the investigated alleles or a mechanism specific to human LAS. The CCNY-AS1 event remains a separate transcript-level hypothesis, not proof of CCNY regulation. Synthetic recovery alone is insufficient when candidate unions remain broad. The different methods, priors, reporting rules and fixed subset limit method comparisons. Further tuning on the same synthetic design is not a substitute for suitable observed inputs.

This work is an incremental regional application of established statistical concepts [3,4,9–15], not a novelty-priority or method-superiority claim. Confirmation requires independent comparable LAS cohorts, clinically defined phenotypes, variant-specific estimates and justified effect-scale comparability. A proposed sequential design distinguishes independent EAS association from independently reproduced EAS–EUR differences; the latter requires new eligible estimates in both ancestries. Hypothetical joint power is sensitive to attenuation and precision; no feasible cohort or required sample count is established. Molecular interpretation requires suitable ancestry-aware QTL and GWAS signals, LD and variant coverage. No clinical prediction, treatment recommendation or therapeutic target is supported.

## Conclusions
A retrospectively selected regional marker shows a reported cross-ancestry LAS coefficient contrast under conservative conditional inference. Heterogeneous study designs, unresolved estimand comparability, incomplete molecular evidence and lack of independent replication prevent a confirmatory or causal interpretation.

### Table 1. Component coefficients

All coefficients and EAF refer to historical ALT in the GIGASTROKE harmonised source. The original family is 192, 158 evaluable, 170 matched marker-study cells. Four contrasts passed the conditional maximum-variance Bonferroni numerical threshold. The selection of 24 regional markers was historical and outcome-informed across six BBJ/EAS outcomes; contrasts remain conditional and exploratory, not confirmatory ancestry interactions.

| SNP | ALT/REF | Study | Accession | Beta | SE | P | ALT EAF |
|---|---|---|---|---:|---:|---:|---:|
| rs2129981 | T/G | EUR SVS | GCST90104543 | 0.0297 | 0.0302 | 0.3258 | 0.1226 |
| rs2129981 | T/G | EUR CES | GCST90104541 | 0.3280 | 0.0228 | 5.286e-47 | 0.1256 |
| rs2129981 | T/G | EAS SVS | GCST90104548 | -0.0018 | 0.0204 | 0.9304 | 0.4499 |
| rs2129981 | T/G | EAS CES | GCST90104546 | 0.3100 | 0.0475 | 6.963e-11 | 0.4505 |
| rs2767060 | T/C | EAS LAS | GCST90104547 | 0.3582 | 0.0680 | 1.38e-7 | 0.0596 |
| rs2767060 | T/C | EUR LAS | GCST90104542 | -0.0090 | 0.0297 | 0.7604 | 0.1603 |
| rs7203740 | T/C | EAS SVS | GCST90104548 | -0.0173 | 0.0234 | 0.4587 | 0.5594 |
| rs7203740 | T/C | EAS CES | GCST90104546 | 0.2772 | 0.0565 | 9.198e-7 | 0.5622 |

rs2767060 EAS LAS minus EUR LAS: delta 0.3672, ordinary maximum-variance 95% CI [0.1757115172, 0.5586884828], Bonferroni P 0.0328268438176387. ALT EAF differs by -0.1007 (EAS minus EUR), while reported EAS SE is larger; frequency and precision differ, but neither demonstrates a causal explanation for the contrast.

**Table 1B. Exploratory regional lead, not part of Fixed192.**

| SNP | ALT/REF | Study | Accession | Beta | SE | P | ALT EAF |
|---|---|---|---|---:|---:|---:|---:|
| rs994544 | G/A | EAS LAS | GCST90104547 | 0.0082 | 0.0363 | 0.8206 | 0.5164 |
| rs994544 | G/A | EUR LAS | GCST90104542 | -0.0731 | 0.0252 | 0.003692 | 0.7458 |

## Figure legends

**Figure 1.** Four contrasts passing the maximal-variance Bonferroni threshold. Ordinary and Bonferroni simultaneous intervals are conditional on reported SEs and comparable estimands. The selected display is not the whole family; all 192 comparisons including 34 HOLDs are retained in Supplementary Table S1. No selection-adjusted confidence coverage is asserted.

**Figure 2.** Regional LAS associations in 1,099 matched variants, descriptive shared-effect compatibility counts in two external LD releases, and maximum standardized discrepancies for rs2767060 and five common compatible candidates. All five have nominal P >= 0.495 in EAS and >= 0.07278 in EUR. Bands are not calibrated confidence intervals. CI run 46575628742, artifact 15452666108.

**Figure 3.** Coronary splicing credible-set retention, observed anchor-LD maxima, FZD8 arterial eQTL lead associations and unresolved molecular gates. Marginal PIP sums are not signal mass. Missing variants remain unresolved. CI run 46576120208, artifact 15452438957.

**Supplementary Figure S4:** conditional H4 sensitivity over the hypothetical prior grid with ancestry-specific retained sets, incomplete-coverage caveat and separate internal/public-wrapper parity controls. CI run 46586332562, artifact 15456024332, PNG 2100 x 1500 pixels. Not formal colocalization.

## Supplementary material
The v8 companion retains the immutable v7 supplement by reference and provides S13 historical selection, S14 derivative GWAS credible-set inventory, S15 hypothetical sequential power, S16 molecular and cohort context, and updated review gates. The v7 evidence package (#965, artifact 15469583035) and prior v5 archive (#954) remain preserved. The subsequent v8 preservation record (#974; run 46621156298, artifact 15473106419) reports successful packaging and byte-identical private Drive backup. The archived v8 main and companion are immutable; this v9 text is a separate successor. In S13A, zeros for qualifying counts in the two missing historical representatives are missing-data bookkeeping, not observed P-values or evidence of no association; unavailable lead-P counts remain NA.

## Declarations — pending investigator review
Public aggregate data only in the present secondary analysis; ethics determination, author contributions, conflicts, funding and journal-specific data/code statements are not established by this draft. No submission authorized.

## References (public source identity)
[1] https://doi.org/10.1038/s41588-018-0058-3
[2] https://doi.org/10.1038/s41586-022-05165-3
[3] https://pmc.ncbi.nlm.nih.gov/articles/PMC6939869/
[4] https://pmc.ncbi.nlm.nih.gov/articles/PMC8283210/
[5] https://www.sciencedirect.com/science/article/pii/S2667325824002115
[6] https://doi.org/10.3389/fneur.2026.1664594
[7] https://doi.org/10.1093/braincomms/fcaf457
[8] https://doi.org/10.1038/s43856-026-01734-z
[9] https://pmc.ncbi.nlm.nih.gov/articles/PMC10257009/
[10] https://doi.org/10.1016/j.xgen.2023.100345
[11] https://doi.org/10.1038/s41588-024-01870-z
[12] https://pmc.ncbi.nlm.nih.gov/articles/PMC11065034/
[13] https://doi.org/10.1038/s41588-024-02035-8
[14] https://doi.org/10.1093/bib/bbag574
[15] https://doi.org/10.1038/s41588-026-02780-y
[16] https://doi.org/10.1371/journal.pgen.1006916
[17] https://doi.org/10.1093/g3journal/jkac261
[18] https://doi.org/10.1371/journal.pgen.1010546
[19] https://doi.org/10.1016/j.devcel.2009.11.006
[20] https://pubmed.ncbi.nlm.nih.gov/24794231/
[21] https://doi.org/10.3390/cells10092330
[22] https://doi.org/10.3389/fcell.2020.606989
[23] https://doi.org/10.1186/s12872-026-05537-x
[24] https://doi.org/10.3389/fgene.2021.783074
[25] https://doi.org/10.1177/17474930231162265
[26] https://pheweb.ckbiobank.org/about

Search scope: targeted public searches for stroke ancestry/subtype heterogeneity, LD tagging and shared effects, molecular QTL integration and Japanese cohort risk. Evidence based on publisher/PMC abstracts and indexed text. Full-text eligibility and systematic search completeness not established for all papers. PMC full-text read for [5] failed in this session; indexed abstract/snippet and publisher listing used. No negative novelty certification or absence-of-prior-work claim.

## Internal review status
v9 incorporates the bounded editorial review #976, identifiability example #977, and source gates #978 and #985 without changing v8 observed numerical results. The historical joint-power grid and subgroup construction are hypothetical, not new GWAS, observed fine-mapping, formal colocalization or independent replication. The source literature and prior archives are retained through the supplement; no new systematic literature search was performed for this integration. Source provenance, exact commits and verification are in the companion supplement. Journal-specific formatting, full bibliography, ethics and authorship require investigator review.

## v9 addendum: interpretation and independent validation gates

Source scope: public aggregate results only; no new observed association tests. Fixed 192/158/34 and all existing component and cohort tables are retained. The v8 evidence ZIP and source manifest remain unchanged.

### S17. Why like-for-like model effects are not identified
From #977, suppose independent compatible fixed-effect subgroup summaries, equal hypothetical precision fractions of 0.5, and total reported EAS/EUR SE 0.0680/0.0297. Each hypothetical subgroup SE is therefore the corresponding pooled SE divided by sqrt(0.5). Let L be a common-model subset and R be the remainder; these are not identified actual logistic/Cox cohorts. The following constructions yield exactly the same pooled EAS beta 0.3582 and EUR beta -0.0090 and the same reported pooled SEs.

| Illustrative configuration | EAS L | EAS R | EUR L | EUR R | L-only contrast |
|---|---:|---:|---:|---:|---:|
| Equal | 0.2 | 0.5164 | 0.2 | -0.218 | 0 |
| Reversed | 0 | 0.7164 | 0.1 | -0.118 | -0.1 |
| Positive | 0.3582 | 0.3582 | -0.009 | -0.009 | 0.3672 |

These are algebraic counterexamples, not empirical subgroup effects, estimates of bias, or realistic parameter bounds. Case counts cannot determine precision fractions. Historical METASTROKE data identified in #977 cannot establish exact 2022 cohort-level contributions or independence. A common estimand requires actual model/scale, phenotype, allele, beta/SE, variant inclusion and overlap information. R03 remains HOLD.

### S18. Additional external cohort qualification
Hangzhou (#978): 1,112 first-ever TOAST LAA cases and 1,192 nonstroke controls in the reported study [24]; targeted rs1878406, not the fixed chr10 SNP. ENA PRJEB48922 exact project XML was recovered; the bounded public run-metadata query returned zero rows. No inference of global absence, current specimen availability or target association. Run 46623350822; artifact 15474215421. CKB (#985): modified CCS evident/probable LAA n=2,395 of 7,443 classified cases [25]. These clinical counts are not genotype-linked LAS sample sizes. CKB participated in GIGASTROKE stroke analyses; absence as a separate positive-LAS row in the strict crosswalk does not establish case/control nonoverlap. Public PheWeb TSV HTTP 200, 196258 bytes, SHA256 6c026e7f1744bd4c684cc7e760705354dd2d44c79c626726aff929a469f7624e. Two bounded schema checks identified 13 columns but no descriptive phenotype field, so no eligible LAS estimate or absence assertion follows. Full summary statistics are encrypted and require the official authorized access procedure [26]. Runs 46643794135 and 46644327042; artifacts 15487225328 and 15484759143. Do not repeat identical requests without a changed source, authoritative phenotype dictionary or approved access. No contact or application made.

### S19. Submission scope
Retain #976: 6 bounded ANSWER, 5 PARTIAL, 7 HOLD across simulated reviewer questions; technical/editorial answers do not imply scientific completion. No primary confirmatory ancestry interaction, causal locus/gene or therapeutic claim. An exploratory noncausal secondary-analysis article is an internal candidate only; independent replication and formal multi-signal colocalization remain outstanding for the stronger research goals. Declarations, journal formatting and investigator approval remain pending. No new data collection, external submission or main merge authorized.
