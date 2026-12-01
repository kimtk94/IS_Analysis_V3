# Regional cross-ancestry and stroke-subtype effect heterogeneity in ischemic stroke: a retrospective summary-statistic sensitivity analysis

**Internal review draft v13 — 2026-12-02. Scientific HOLD; not submission-ready.**
Companion: immutable [v8 supplementary evidence](https://github.com/kimtk94/IS_Analysis_V3/blob/4059d8b33582e7a54e379168673e03a446f9fc44/docs/research/is_manuscript_v8_supplement_20261201.md) and preserved v9 addendum below. This successor adds the fixed-anchor external reference comparison in S20; v9 is immutable. Retrospective, exploratory regional reanalysis; no new discovery or clinical claim.

## Abstract
Background: Differences in marginal genetic associations across ancestries may reflect genetic tagging, precision, study design or causal effects.

Methods: We retrospectively compared 24 historical regional representatives selected from an outcome-informed six-GWAS BBJ/East Asian (EAS) screen across eight GIGASTROKE ancestry–phenotype datasets. We assessed 192 covariance-bounded Bonferroni contrasts, external linkage disequilibrium (LD), coronary splicing QTL evidence and cohort comparability.

Results: The historical LAS screen already included rs2767060 (P=1.38e-7). Among 158 evaluable contrasts, four passed the conditional maximum-variance numerical threshold. Of these four, only rs2767060 was a cross-ancestry comparison: the EAS-minus-European (EUR) large-artery stroke (LAS) coefficient difference was 0.3672 (adjusted P=0.03283; simultaneous interval 0.01042–0.72398). A hypothetical adverse shift of 0.01042 would remove interval exclusion of zero. Of 1,099 regional variants, 962 had larger EAS standard errors. Five candidates were compatible with a simplified shared-effect tagging model in both reference releases. Additional HGDP-only reference analysis reproduced the direction of rs2767060 T-allele frequency differences and weak dosage correlation with rs994544; 13/24 planned reference comparisons were evaluable. On 2,480 common variants, restricted CCNY colocalization sensitivity yielded maximum conditional H4 of 0.03168 and 0.13757 in EAS and EUR. Cohort-level regression linkage remained unresolved for 1,331/1,735 EAS and 1,890/6,399 EUR LAS cases. No matching regional GWAS credible set was returned in a derivative public inventory.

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

### Post hoc regional model diagnostics (S22)

Four retrospective diagnostics used the same regional GWAS and external Phase3/30x signed dosage LD as the earlier analysis. Regional coefficient contrasts were recomputed at assumed estimator correlations −1, −0.5, 0 and 0.5, using a separate descriptive 1,099-variant Bonferroni denominator; this does not modify the original 192-contrast family. For two fixed anchors, we inverted nominal normal contrast bands under the hypothetical proportional marginal effect model b_EUR = k b_EAS (k >= 0); plug-in power fixes the EAS estimate and EUR SE. For the earlier one-effect tagging candidates we additionally compared predicted and observed coefficients at the candidate itself, using the sum of component SEs as a maximal SD bound. Finally, we used the two fixed anchors rs2767060 and rs994544, common 1,087 variants, GWAS EAF and external signed LD to fit inverse-SE-squared weighted anchor models: zero, one shared effect, two shared effects, two ancestry-specific effects, and EAS-fitted effects transferred to EUR. Nonanchor standardized-residual RMSE is descriptive; it ignores correlated errors and fitted-coefficient uncertainty. Phase3 and 30x share participants. Neither correlated nonanchors nor independently coded replay constitute independent outcome validation. Source #1039; no causal model selection, calibrated likelihood comparison, or new independent association.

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

### Post hoc regional model diagnostics (S22)

The 1,099 regional contrasts yielded 0, 1, 13 and 44 Bonferroni numerical threshold crossings at assumed correlations −1, −0.5, 0 and 0.5, respectively. The nominal nonnegative proportional-effect upper limit for rs2767060 was 0.21879, 0.14625 and 0.12027 at correlations −1, 0 and 0.5. This is not a selection-adjusted biological transfer estimate. For rs994544 no finite upper limit was established under these settings. None of the five previously compatible shared-effect candidates satisfied the additional own-coefficient descriptive checks in both reference releases; neither release retained any eligible candidate passing all checks. Weak calibrations remain unassessed.

In the 30x reference, two-shared-effect nonanchor standardized RMSE was 1.187804 (EAS) and 1.064407 (EUR); ancestry-specific two-effect RMSE was 0.632456 and 1.014341. EAS-fitted two-effect transfer to EUR yielded 2.915149 compared with the zero-effect EUR baseline 1.143669. In EAS the specific-effect RMSE improvement was concentrated in the higher-LD stratum (0.545666 versus zero-effect 1.5079); lower-LD error increased (0.725275 versus 0.6738). The ancestry-specific model uses more parameters and saturates the two anchors in each ancestry. These are descriptive discrepancies for fixed models, not a calibrated test of causal heterogeneity. Independent code replay succeeded (run 46722706510; artifact 15527224635); the 26,262 comparable output rows include 80 summary/fit rows, not independent observations.

### Additional external reference sensitivity

The author-defined unrelated HGDP-only subset comprised 228 EAS and 151 EUR participants with complete diploid calls at four strictly matched biallelic anchors. ALT-oriented dosage correlations were compared descriptively with the previously pinned 1000 Genomes Phase3 and 30x matrices. rs9418151 was excluded under the complete biallelic identity gate because dbSNP reports T/A/C at the site. rs875656 was monomorphic in HGDP EAS; undefined correlations and ineligible or absent reference entries remained NA. No hypothesis tests, confidence intervals or full regional LD reconstruction were performed (S20).

The rs2767060 T frequency was 0.103070 in HGDP EAS and 0.208609 in HGDP EUR, consistent in direction with Phase3 (0.073413/0.167992), 30x (0.073413/0.166998) and the GWAS summary frequencies (0.0596/0.1603). Across the three external references, rs2767060–rs994544 absolute dosage r was at most 0.101892; the EAS sign differed between HGDP and 1000 Genomes. For rs2767060–rs2767061, HGDP r was 0.899378/0.960298 and Phase3 r was 0.962484/0.959243 in EAS/EUR; 30x was unavailable. Twelve of 16 AF and 13 of 24 LD comparison cells were comparable. The maximum absolute HGDP-minus-reference dosage r difference was 0.100813 (EUR rs2767061–rs875656, Phase3). These descriptive comparisons do not identify causal variants or source-cohort LD.

### Exploratory rs480 regional sensitivity (Supplementary S21)

A separate retrospective extension of the historical marker panel assessed rs480 and five reference-LD-ranked proxies within a fixed +/-50 kb window. Phase 3 reference EAS (504 participants) and EUR (503 participants) T allele frequencies were 621/1008 and 582/1006, respectively; LAS summary frequencies were 0.5720 and 0.5801. The 2,812 eligible anchor–variant pairs included 246 with defined phased LD in both groups. Four of these had r² >= 0.8 in both groups, one only in EAS and five only in EUR. These are pooled external reference statistics, not cohort-matched LD. In the same GIGASTROKE release, exact GRCh38 allele-matched LAS data were recovered for 10/12 planned marker-study cells; the two rs488 C/G cells remained HOLD. The rs480 T-oriented coefficients were -0.1806 (SE 0.0362) and -0.0157 (SE 0.0216) in EAS and EUR. The original maximum-variance Bonferroni-adjusted P for the contrast was 0.831679; it did not pass the fixed family threshold. Three correlated proxies (rs484, rs490, rs494) had similar marginal coefficient patterns, not independent findings.

An exploratory single-proxy tagging diagnostic fixed phased reference r and used GWAS ALT frequencies in an HWE genotype-variance approximation, k = r sqrt[q(1-q)/{p(1-p)}]. Within ancestry, all eight residual intervals using SE sums included zero. Across ancestry, under the additional hypothetical equal causal coefficient assumption, the conditional residual beta difference was approximately -0.1670 for each of the three correlated proxies and -0.15135 for rs4731310; the latter nominal upper interval endpoint was -0.00152. These intervals fix k and ignore LD/EAF estimation uncertainty, multiple causal signals, retrospective selection and multiplicity. They are neither formal LD-adjusted association tests nor evidence that LD explanations generally fail. Shared reference LD values do not constitute independent checks.

All six selected alleles returned intergenic consequences from Ensembl VEP. The bounded GTEx v8 significant association inventory returned no records for five nonpalindromic variants; a separate Ensembl regulatory query returned no features in the fixed region. Neither inventory establishes biological absence. Three arterial gene-expression QTL sources returned one exact nominal rs4731310-T row each for unversioned ENSG00000224138: aorta beta 0.0728601 (P=0.249599), coronary -0.0232997 (P=0.784186), tibial -0.0184684 (P=0.708446). All nominal intervals include zero; no tissue pooling was performed. Twelve cells returned no exact site, five coronary filtered splicing-source cells remained HOLD (missing indexed interval), and four palindromic cells remained HOLD. GRM8 proximity does not identify a target gene. No formal colocalization, independent replication or new confirmatory association is established. The source QTL run failed overall; partial readback is preserved.

### Molecular evidence
For two coronary splicing events, common strict variants retained 36/44 and 9/11 unique credible-set variants. Among 180 observed anchor–credible-set LD comparisons the maximum r² was 0.012684; 40 comparisons were unavailable. No matching published chromosome 10 LAS credible-set entry was identified. On 1 December 2026, the derivative Open Targets API returned zero EAS LAS sets (GCST90104547) and one EUR LAS set (GCST90104542), on chromosome 7 (7_19009765_G_A; SuSiE-inf with out-of-sample LD). Neither returned inventory contained a set overlapping the fixed chr10 interval. Both study requests returned HTTP 200; release metadata request failed (HTTP 400). Absence in returned output does not exclude an association or shared causal signal (S14). In the restricted CCNY analysis on ancestry-specific sets, baseline H4 was 0.0005835 (EAS) and 0.0159483 (EUR). On identical 2,480-variant sets maximum conditional H4 across the prior grid was 0.03168 and 0.13757, respectively. No scenario supported H4≥0.8. These results are not qualified formal colocalization; they neither establish nor exclude CCNY, CCNY-AS1 or FZD8 as causal genes. Coverage, assumed scale and priors, signal multiplicity and QTL portability remain unresolved.

### Fine-mapping and replication eligibility
In the first benchmark RSparsePro failed the predefined strong-signal recovery gate. In the second, the exhaustive comparator met its synthetic screening criteria and recovered both causal variants in 1,578/1,600 two-signal fits versus 1,256/1,600 for RSparsePro. However, strong single-signal reported union size was 47 versus 6 (median, out of 60 candidates), and the comparator never achieved both recovery and a union of at most ten variants in that condition. Exact comparator MAP configuration identification was only 209/1,600 in two-signal fits. These are simulated results; neither method has been qualified for observed LAS fitting. No eligible independent EAS LAS replication estimates were identified in the bounded review. Historical FSR overlap risk, Spanish LAA scale and EOSC harmonization limitations remain unresolved. The Yixing and Hangzhou studies are potential future targeted-genotyping collaborations only; neither reports the fixed target estimate. A Chinese prospective clinical cohort reported 2,395 evident/probable large artery atherosclerosis cases, but genotype linkage and nonoverlap with discovery participants are unverified. Its public phenotype inventory lacks descriptive labels in the retrieved TSV, and complete summary-statistic files require authorized access [24–26]. These sources do not supply eligible independent LAS effect estimates (S16 and v9 addendum). Under 50% EAS effect retention, EUR mean zero, EAS/EUR SE=.08/.04 and estimator correlation zero, the hypothetical power for EAS association alone was .60980, versus .48145 for both sequential endpoints with known covariance and .26359 with the conservative rule. Only one of 30 SE combinations reached .80 joint power under that conservative scenario; this is not an observed replication result (S15).

## Discussion

The rs2767060 contrast is the only cross-ancestry comparison among four contrasts passing the conditional maximum-variance Bonferroni numerical threshold. Its uncertainty interval barely excludes zero at the familywise level, under assumptions about valid SEs and comparable coefficients. The other three contrasts passing that threshold are within-ancestry subtype comparisons. The six-outcome discovery screen and minimum-P source representative selection directly reused the EAS LAS outcome. The EUR estimates were not included in the documented initial screen, but the selected EAS coefficient enters the contrast. Consequently the results do not provide confirmatory ancestry-interaction evidence; upstream selection bias, winner's curse and later reporting selection remain uncorrected [16–18]. A simple single-threshold correction would not account for the full multi-outcome spatial selection process. A large coefficient difference should not be interpreted as a causal difference.

The cohort crosswalk adds a concrete interpretive limitation. Recruitment designs differ and published regression labels include both logistic and Cox models. The log-odds and log-hazard parameters, covariate sets and ascertainment mechanisms cannot be assumed equivalent. Candidate linkage for the largest unresolved studies improves provenance but does not certify their variant-specific inclusion, model, or weights. The available case counts cannot substitute for cohort-specific estimates or be used to calculate effective N, reweight the meta-analysis, or infer sample overlap. A constructive identifiability example (v9 addendum) preserves both reported pooled coefficients and standard errors while allowing opposite, zero or positive contrasts in a hypothetical common-model subgroup. It does not estimate the actual model-mixing bias. We therefore retain conditional reported-coefficient comparisons rather than claiming an ancestry-specific effect on a common causal scale.

The precision and tagging analyses show that the available summaries are compatible with multiple explanations. The external LD diagnostic neither establishes nor excludes LD or frequency as explanations for the contrast. The original two 1000 Genomes releases share individuals and lack cohort matching. The additional HGDP-only membership is author-defined, not proof of independence from discovery; phasing used a combined project resource. The four-anchor comparison extends reference sensitivity, not outcome replication or a causal explanation. The simplified tagging model is not a causal decomposition. Molecular coverage and restricted ABF sensitivity likewise do not establish a shared variant or exclude a mechanism; the lack of qualified GWAS-side signal inputs and incomplete QTL coverage prevent formal multi-signal colocalization. Experimental studies implicate cyclin Y in context-dependent Wnt receptor signaling and FZD8 in endothelial progenitor differentiation in a rodent vascular repair model [19–22]. Neither establishes a regulatory effect of the investigated alleles or a mechanism specific to human LAS. The CCNY-AS1 event remains a separate transcript-level hypothesis, not proof of CCNY regulation. Synthetic recovery alone is insufficient when candidate unions remain broad. The different methods, priors, reporting rules and fixed subset limit method comparisons. Further tuning on the same synthetic design is not a substitute for suitable observed inputs.

The post hoc S22 diagnostics narrow the compatibility of particular shared-effect models, but do not exclude unmeasured variants, other multi-signal models, LD estimation error, selection, model mixing, or phenotype differences. The proportional-effect bound requires comparable marginal estimands; it does not quantify causal attenuation. Lower nonanchor prediction error in the more flexible ancestry-specific model is neither a likelihood-based model comparison nor independent validation, especially because correlated markers carry the anchor signal. The fixed historical family and its interpretation are unchanged.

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

**Supplementary Figure S21 (provisional).** Reported LAS coefficients and nominal 95% intervals for the six fixed rs480-region markers in the same GIGASTROKE release; rs488 remains HOLD. Correlated markers are not independent replication. Tables S21A–D contain 12 GWAS cells, 10 within-ancestry tagging cells, five between-ancestry tagging cells and 24 arterial QTL cells. Source [PR #1020](https://github.com/kimtk94/IS_Analysis_V3/pull/1020), [run 46684966531](https://github.com/kimtk94/IS_Analysis_V3/actions/runs/46684966531), [artifact 15507462838](https://github.com/kimtk94/IS_Analysis_V3/actions/runs/46684966531/artifacts/15507462838). Inner ZIP SHA256 83f98a49168b303bb8487d5137d2ad89a8b7e71fb8dbbe8f6efc4d4630540dbb; eight manifest members and private Drive readback verified. Aggregate replay, not full source re-extraction.

**Supplementary Figure S22 (provisional).** Separate regional covariance sensitivity, nominal proportional-effect upper limits, own-coefficient compatibility counts and nonanchor standardized RMSE by fixed model. All panels are retrospective diagnostics from the same GWAS, not independent replication or simultaneous selection-adjusted inference. Source [PR #1039](https://github.com/kimtk94/IS_Analysis_V3/pull/1039), [run 46722706510](https://github.com/kimtk94/IS_Analysis_V3/actions/runs/46722706510), [artifact 15527224635](https://github.com/kimtk94/IS_Analysis_V3/actions/runs/46722706510/artifacts/15527224635). Figure rendering and package validation are separate technical gates.

## Supplementary material
The v8 companion retains the immutable v7 supplement by reference and provides S13 historical selection, S14 derivative GWAS credible-set inventory, S15 hypothetical sequential power, S16 molecular and cohort context, and updated review gates. The v7 evidence package (#965, artifact 15469583035) and prior v5 archive (#954) remain preserved. The subsequent v8 preservation record (#974; run 46621156298, artifact 15473106419) reports successful packaging and byte-identical private Drive backup. The archived v8 main and companion are immutable; this v9 text is a separate successor. In S13A, zeros for qualifying counts in the two missing historical representatives are missing-data bookkeeping, not observed P-values or evidence of no association; unavailable lead-P counts remain NA.

The S20 addendum below records the additional HGDP comparison, including all unavailable cells.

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


## Supplementary Table S20 — fixed-anchor external reference sensitivity (v10)

Source: [PR #990](https://github.com/kimtk94/IS_Analysis_V3/pull/990), [run 46654038582](https://github.com/kimtk94/IS_Analysis_V3/actions/runs/46654038582), [artifact 15491856916](https://github.com/kimtk94/IS_Analysis_V3/actions/runs/46654038582/artifacts/15491856916); ZIP SHA256 `58b5ead3aecde9e20516e4228aae13f7283e3c22999e56dbf3b416cfc9aa95a7`. Tables generated from the job-emitted aggregate JSON; full precision remains in the artifact. No additional observed associations.

S20A. ALT frequency (HGDP minus reference)

 | Ancestry | Reference | SNP | ALT | HGDP AF | Reference AF | Delta | Status |
|---|---|---|---|---|---|---|---|
| EAS | phase3 | rs2767060 | T | 0.103070 | 0.073413 | 0.029657 | MATCHED |
| EAS | phase3 | rs994544 | G | 0.425439 | 0.433532 | -0.008093 | MATCHED |
| EAS | phase3 | rs2767061 | G | 0.118421 | 0.076389 | 0.042032 | MATCHED |
| EAS | phase3 | rs875656 | T | 0.000000 | NA | NA | REFERENCE_NOT_ELIGIBLE_OR_ABSENT |
| EAS | 30x | rs2767060 | T | 0.103070 | 0.073413 | 0.029657 | MATCHED |
| EAS | 30x | rs994544 | G | 0.425439 | 0.432540 | -0.007101 | MATCHED |
| EAS | 30x | rs2767061 | G | 0.118421 | NA | NA | REFERENCE_NOT_ELIGIBLE_OR_ABSENT |
| EAS | 30x | rs875656 | T | 0.000000 | NA | NA | REFERENCE_NOT_ELIGIBLE_OR_ABSENT |
| EUR | phase3 | rs2767060 | T | 0.208609 | 0.167992 | 0.040617 | MATCHED |
| EUR | phase3 | rs994544 | G | 0.688742 | 0.746521 | -0.057779 | MATCHED |
| EUR | phase3 | rs2767061 | G | 0.215232 | 0.179920 | 0.035311 | MATCHED |
| EUR | phase3 | rs875656 | T | 0.089404 | 0.056660 | 0.032744 | MATCHED |
| EUR | 30x | rs2767060 | T | 0.208609 | 0.166998 | 0.041611 | MATCHED |
| EUR | 30x | rs994544 | G | 0.688742 | 0.746521 | -0.057779 | MATCHED |
| EUR | 30x | rs2767061 | G | 0.215232 | NA | NA | REFERENCE_NOT_ELIGIBLE_OR_ABSENT |
| EUR | 30x | rs875656 | T | 0.089404 | 0.057654 | 0.031750 | MATCHED |

S20B. ALT-oriented dosage correlation (HGDP minus reference)

 | Ancestry | Reference | SNP1 | SNP2 | HGDP dosage r | Reference dosage r | Delta | HGDP phased r (context only) | Status |
|---|---|---|---|---|---|---|---|---|
| EAS | phase3 | rs2767060 | rs994544 | 0.029410 | -0.039818 | 0.069228 | 0.029240 | COMPARABLE |
| EAS | phase3 | rs2767060 | rs2767061 | 0.899378 | 0.962484 | -0.063106 | 0.902596 | COMPARABLE |
| EAS | phase3 | rs2767060 | rs875656 | NA | NA | NA | NA | HOLD_MISSING_OR_MONOMORPHIC |
| EAS | phase3 | rs994544 | rs2767061 | 0.042722 | -0.036164 | 0.078886 | 0.041545 | COMPARABLE |
| EAS | phase3 | rs994544 | rs875656 | NA | NA | NA | NA | HOLD_MISSING_OR_MONOMORPHIC |
| EAS | phase3 | rs2767061 | rs875656 | NA | NA | NA | NA | HOLD_MISSING_OR_MONOMORPHIC |
| EAS | 30x | rs2767060 | rs994544 | 0.029410 | -0.038631 | 0.068041 | 0.029240 | COMPARABLE |
| EAS | 30x | rs2767060 | rs2767061 | 0.899378 | NA | NA | 0.902596 | HOLD_MISSING_OR_MONOMORPHIC |
| EAS | 30x | rs2767060 | rs875656 | NA | NA | NA | NA | HOLD_MISSING_OR_MONOMORPHIC |
| EAS | 30x | rs994544 | rs2767061 | 0.042722 | NA | NA | 0.041545 | HOLD_MISSING_OR_MONOMORPHIC |
| EAS | 30x | rs994544 | rs875656 | NA | NA | NA | NA | HOLD_MISSING_OR_MONOMORPHIC |
| EAS | 30x | rs2767061 | rs875656 | NA | NA | NA | NA | HOLD_MISSING_OR_MONOMORPHIC |
| EUR | phase3 | rs2767060 | rs994544 | -0.101891 | -0.038773 | -0.063118 | -0.059681 | COMPARABLE |
| EUR | phase3 | rs2767060 | rs2767061 | 0.960298 | 0.959243 | 0.001056 | 0.960538 | COMPARABLE |
| EUR | phase3 | rs2767060 | rs875656 | 0.306605 | 0.238407 | 0.068197 | 0.381805 | COMPARABLE |
| EUR | phase3 | rs994544 | rs2767061 | -0.063394 | -0.019479 | -0.043915 | -0.048170 | COMPARABLE |
| EUR | phase3 | rs994544 | rs875656 | -0.030430 | -0.099321 | 0.068891 | -0.014939 | COMPARABLE |
| EUR | phase3 | rs2767061 | rs875656 | 0.330523 | 0.229710 | 0.100813 | 0.400656 | COMPARABLE |
| EUR | 30x | rs2767060 | rs994544 | -0.101891 | -0.041931 | -0.059961 | -0.059681 | COMPARABLE |
| EUR | 30x | rs2767060 | rs2767061 | 0.960298 | NA | NA | 0.960538 | HOLD_MISSING_OR_MONOMORPHIC |
| EUR | 30x | rs2767060 | rs875656 | 0.306605 | 0.234510 | 0.072095 | 0.381805 | COMPARABLE |
| EUR | 30x | rs994544 | rs2767061 | -0.063394 | NA | NA | -0.048170 | HOLD_MISSING_OR_MONOMORPHIC |
| EUR | 30x | rs994544 | rs875656 | -0.030430 | -0.093678 | 0.063247 | -0.014939 | COMPARABLE |
| EUR | 30x | rs2767061 | rs875656 | 0.330523 | NA | NA | 0.400656 | HOLD_MISSING_OR_MONOMORPHIC |

NA indicates unavailable or undefined, never zero. Numeric zero AF for rs875656 in HGDP EAS is observed monomorphism in this sample, not absence from the ancestry. Dosage and phased correlations are not interchanged. No new inferential test, regional PIP/LBF, formal colocalization, selection-adjusted inference or independent LAS replication. Scientific HOLD.

## S22 — post hoc regional diagnostics (v12)

Source archive SHA256 `926460e489147b266ea13e1a6fa23603c5b59d2a73188fad76423c1c00c7b720` (573436 bytes). Six CSV hashes and ZIP CRC checked. See #1039 comment 7322311672 for shared-field row parity: 4396 covariance, 36 transfer, 1010 self-check (two repeated comparisons), 21740 predictions, 60 summary and 20 fits. Max absolute difference 7.11e-15. Local-only fields were not compared. Retain all original tables and S21; fixed192/158/34 unchanged. The abstract remains unchanged pending editorial review. New analyses are retrospective and use the same discovery data. No causal, replication, formal coloc, or submission-ready claim. See #1038 for bounded novelty review. Scientific HOLD.

<!-- V13_APPEND_ONLY_EVIDENCE_BEGIN -->
## v13 evidence addendum — 2026-12-02

Internal investigator review only. Scientific HOLD. This append-only successor preserves the immutable v12 body, abstract, tables, conclusions and S1–S22 chain, except for the version header. It is not an externally submitted paper. The following are candidate Methods, Results and Discussion additions and supplementary evidence tables, not confirmatory claims. The historical fixed family remains 192 planned, 158 evaluable and 34 unresolved contrasts; 170 marker–study cells observed. No new inferential family or selection adjustment is introduced. The 18-variant exploratory EAS LAS credible set is not a qualified causal set. Independent LAS replication and qualified formal colocalization remain unestablished.

### S23. Regional frequency and precision (Methods and Results)

Using the digest-pinned regional archive of 1,099 unique SNPs, define H=2p(1-p), F=sqrt(H_EUR/H_EAS), and R=(SE_EAS/SE_EUR)/F. We compared absolute log F and log R, empirical within-region ranks, and genotype-standardized reported coefficients beta*sqrt(H). These are algebraic summaries of reported values under a Hardy–Weinberg variance proxy; R is not effective sample size, imputation INFO, or a causal adjustment. Correlated SNPs are not independent observations.

| HWE proxy stratum | SNPs | SE_EAS > SE_EUR | R > 1 | Median SE ratio | Median R |
|---|---:|---:|---:|---:|---:|
| F > 1 | 404 | 404 | 404 | 1.860180 | 1.674534 |
| F < 1 | 695 | 558 | 693 | 1.375405 | 1.687242 |
| Total | 1099 | 962 | 1097 | 1.613734 | 1.684679 |

Absolute log R exceeded absolute log F for 923/1099 SNPs; absolute log F exceeded absolute log R for 176/1099. The factors reinforced one another in 406 rows and opposed one another in 693. The descriptive log-factor correlation was 0.08098.

| SNP | EAS beta*sqrt(H) | EUR beta*sqrt(H) | Difference |
|---|---:|---:|---:|
| rs2767060 | 0.119928 | -0.004670 | 0.124598 |
| rs2767061 | 0.108762 | 0.004469 | 0.104293 |
| rs994544 | 0.005795 | -0.045012 | 0.050807 |

For rs2767060, SE ratio 2.289562 = F 1.549706 × R 1.477417. Log-ratio shares were 52.88% and 47.12%, respectively. These shares describe relative precision, not the fraction of LAS risk or effect contrast explained. Lower EAS heterozygosity and lower precision attenuate detection under the same marginal effect, but do not identify why the reported marginal coefficients differ. The regional data are selected retrospectively; no calibrated sampling inference is derived from the row counts.

Evidence: [PR #924 actual ZIP/readback and follow-up](https://github.com/kimtk94/IS_Analysis_V3/pull/924#issuecomment-7325143848), [artifact 15453024391](https://github.com/kimtk94/IS_Analysis_V3/actions/runs/46578739278/artifacts/15453024391), SHA256 980efc75fbe4dbfe33e1b58e71e5ed076cae03b4449805e95608e093f368e22b, 119795 bytes, local CRC and digest verified.

### S24. Fixed-anchor external LD models (Methods and Results)

We used the archived two-anchor model predictions (rs2767060 and rs994544), excluded the fitted anchors, and compared standardized residuals (observed minus predicted coefficient divided by reported SE) across 1,085 nonanchor markers per model, ancestry and reference release. The original models use signed external dosage LD and HWE variance scaling. The 21,740 unique prediction rows include anchors; 60 summary rows and 20 fit rows were archived. Relative residual SSE reduction is 1-SSE_model/SSE_M0. M3 has four parameters for four anchor observations. This is a retrospective descriptive comparison, not cross-validation in independent cohorts, a calibrated likelihood-ratio test, heritability, or exhaustive rejection of shared causal effects.

| Model | Phase3 EAS RMSE | Phase3 EUR RMSE | 30x EAS RMSE | 30x EUR RMSE |
|---|---:|---:|---:|---:|
| M0 zero | 1.207767 | 1.143669 | 1.207767 | 1.143669 |
| M1 one shared | 1.082140 | 1.197896 | 1.081643 | 1.198229 |
| M2 two shared | 1.189537 | 1.063914 | 1.187804 | 1.064407 |
| M3 two ancestry-specific | 0.633086 | 1.014307 | 0.632456 | 1.014341 |
| EAS coefficient transfer | 0.633086 | 2.924666 | 0.632456 | 2.915149 |

| 30x stratum | n | M0 RMSE | M2 RMSE | M3 RMSE | M3 vs M2 SSE reduction (%) |
|---|---:|---:|---:|---:|---:|
| EAS low LD | 486 | 0.673757 | 0.672776 | 0.725275 | -16.22 |
| EAS higher LD | 599 | 1.507949 | 1.479310 | 0.545666 | 86.39 |
| EUR low LD | 523 | 1.044074 | 1.087336 | 1.011705 | 13.43 |
| EUR higher LD | 562 | 1.229125 | 1.042617 | 1.016789 | 4.89 |

Low LD means absolute r <0.1 to both anchors. Compared with M0, M3 reduced 30x SSE by 72.58% in EAS and 21.34% in EUR, with EAS improvement concentrated near higher-LD markers. EAS transfer increased EUR SSE by 549.71%. M2 predicted rs2767060 EAS/EUR coefficients 0.051532/0.050066 versus reported 0.3582/-0.0090. The M3 fit reproduces the four anchor values by construction. The Phase3/30x panels share participants. Better fit at correlated markers does not identify causal differences or exclude other shared architectures.

Evidence: [PR #1039 follow-up](https://github.com/kimtk94/IS_Analysis_V3/pull/1039#issuecomment-7325200340), [artifact 15527224635](https://github.com/kimtk94/IS_Analysis_V3/actions/runs/46722706510/artifacts/15527224635), SHA256 926460e489147b266ea13e1a6fa23603c5b59d2a73188fad76423c1c00c7b720, 573436 bytes, local CRC and six CSV hashes verified.

### S25. Molecular evidence and immune-cell candidate qualification

AIDA (DOI 10.1038/s41588-024-02019-8; Zenodo 10.5281/zenodo.8343365) provides threshold-filtered immune-cell cis-sQTL data from 474 healthy mixed Asian donors. Existing push-run logs report 19 cell types, 7,239,643 filtered rows and zero direct hits in the fixed 361 cell/key tests. Seven selected nominal CCNY sQTL rows were found for IGHM-low memory B cells, event chr10:35501535:35525964:clu_4032_+ (GRCh38 exon-boundary convention). The event-specific published FDR status, full regional statistics, effect allele, SE and N were not qualified. The source code reference N=435 is not approved event-specific N. Nominal rows do not constitute seven independent significant signals.

| AIDA candidate key | Nominal P | EAS LAS Z | EUR LAS Z |
|---|---:|---:|---:|
| rs2804845 | 6.28291e-5 | 3.365854 | 0.234848 |
| rs1626249 | 6.76292e-5 | 3.405350 | -0.080153 |
| rs1953597 | 8.14062e-5 | 3.611881 | 0.380952 |
| rs680636 | 4.95185e-5 | 4.061489 | 0.052830 |
| chr10:35859041 C/G | 1.19883e-5 | NA | NA |
| rs11010319 | 6.85974e-5 | 3.553892 | NA |
| rs2804848 | 3.57487e-5 | 4.003231 | 0.501792 |

These are selected, correlated markers and raw reported GWAS Z values; no harmonized sQTL slope direction or ancestry-specific mechanism inferred. NA is unavailable, not zero. AIDA LD audit: 376/504 planned reference pair cells observed, EAS 108/126 per release, maximum r² 0.789800 with exploratory EAS LAS CS and 0.623459 with rs2767060. EUR reference maximum 0.886608/0.886790 tags the EAS set, not EUR fine-mapping. Other screened molecular sources included ImmuNexUT, DICE, TenK10K, Hatton and CAS. ImmuNexUT maximum EAS tagging r² was 0.020218 (CCNY) and 0.094857 (ENSG00000271335, source symbol AL117336.3); DICE naive B filtered data did not return the same event, not a negative result for memory B cells. Hatton selected whole-IS SMR rs7989823 is published evidence, not LAS replication. CAS source incomplete. No qualified formal PP.H4. Coronary QTD000140 coverage and incomplete weighted LD support do not rule out shared causal variants. Missing-pair descriptive weighted bounds depend on fixed CS pairs and weights, not posterior probabilities.

Evidence: [molecular integration #1041](https://github.com/kimtk94/IS_Analysis_V3/pull/1041#issuecomment-7324689846), [AIDA source qualification #1031](https://github.com/kimtk94/IS_Analysis_V3/pull/1031#issuecomment-7324772648), [AIDA run](https://github.com/kimtk94/IS_Analysis_V3/actions/runs/46703159144), [AIDA LD artifact](https://github.com/kimtk94/IS_Analysis_V3/actions/runs/46703706833/artifacts/15516103652), [coronary missing-pair bounds #1030](https://github.com/kimtk94/IS_Analysis_V3/pull/1030#issuecomment-7324576657), [Hatton #1043](https://github.com/kimtk94/IS_Analysis_V3/pull/1043). AIDA evidence is actual log and metadata readback, not new ZIP-byte validation in this addendum.

### S26. Transcript-specific consequences (annotation, not experimental mechanism)

The NCBI CCDS7189.1 canonical 1,026 nt CDS translates to 341 aa plus stop; hypothetical removal of the 101 nt coding segment chr10:35516523–35516623 changes the frame, H89C, and yields stop codon 112 (111 aa before stop). Under retained downstream junctions, distance from stop end to last junction is 472 nt, compatible with NMD. The Ensembl GRCh38 gene response ENSG00000108100.20 contained 42 transcripts, four with the exact AIDA exon-boundary pair. This comparison used actual public reference annotations and protein sequences, not observed translation or NMD activity.

| Transcript | Stable versioned identifier | Biotype | Annotated translation length |
|---|---|---|---:|
| CCNY-203 | ENST00000374704.8 | protein_coding | 341 |
| CCNY-216 | ENST00000944714.2 | protein_coding | 288 |
| CCNY-221 | ENST00000983689.1 | nonsense_mediated_decay | 111 |
| CCNY-228 | ENST00001011978.1 | nonsense_mediated_decay | 86 |
| CCNY-230 | ENST00001011980.1 | nonsense_mediated_decay | 111 |

CCNY-221/230 share an identical annotated 111-aa sequence and H89C relative to canonical; CCNY-216 additionally skips 58 nt (chr10:35529973–35530030), totaling 159 nt removed and restoring the downstream frame. None of the four complete exon structures equals the simple canonical deletion exactly (terminal boundaries and/or additional exon changes). A single junction cannot identify NMD versus a frame-restored isoform. Among 42 annotated transcripts, the intersection of carriers of the two skipping junctions contains only CCNY-216, not proof of co-occurrence in a molecule.

Evidence: [conditional translation #1031](https://github.com/kimtk94/IS_Analysis_V3/pull/1031#issuecomment-7324866777), [Ensembl annotation/sequence #1031](https://github.com/kimtk94/IS_Analysis_V3/pull/1031#issuecomment-7324965834). Ensembl gene-response SHA256 373a21be0b3d663cd770144d8fef8d4d3b53848adc76ef8719b93b030ff953e0; canonical protein SHA256 5a6857e86fc5b9ce1cdfa7d03fa21e17f4dc9bff4945364b82efa75d98065681. Current annotation release number not separately pinned; GENCODE v32 parity not established. NMD annotation does not measure decay or protein production.

### S27. GTEx expression and junction identifiability

GTEx v8 (GENCODE v26 ENSG00000108100.17) and v10 (v39 ENSG00000108100.18) each returned 540 transcript medians (10×54 tissues) and 1,296 junction medians (24×54). All four focal alternative transcript IDs and direct AIDA skipping junction were absent from these returned inventories; absence is not zero expression. The 101 nt and 58 nt inclusion junctions had positive medians in 54/54 tissues in both releases. The second skipping junction had positive median read count in 4/54 tissues, maximum 2; whole blood and spleen median 1 in each release.

| GRCh38 intron, 1-based inclusive | Interpretation | Ensembl carrier count | GTEx v8/v10 inventory |
|---|---|---:|---|
| chr10:35501536–35525963 | AIDA 101 nt skip | 4 | absent |
| chr10:35526000–35530123 | second 58 nt skip | 3 | present |
| chr10:35501536–35516522 | first inclusion left | 20 | present |
| chr10:35516624–35525963 | first inclusion right | 19 | present |

| GTEx v10 tissue | 101 nt inclusion L median reads | 101 nt inclusion R | 58 nt skip |
|---|---:|---:|---:|
| Whole blood | 86.5 | 75 | 1 |
| Spleen | 75 | 66 | 1 |
| EBV-transformed lymphocytes | 188.5 | 151 | 0 |
| Aorta | 105 | 90 | 0 |
| Coronary artery | 112 | 95 | 0 |
| Tibial artery | 125.5 | 108 | 0 |
| Cortex | 173 | 146 | 0 |

GTEx aggregates are bulk tissue, not IGHM-low memory B cells; median ratios are not PSI and do not show co-occurrence. Releases overlap and are not independent. Canonical transcript versions and quantification models differ; absolute TPM changes are not biological time trends. Snaptron requests failed TLS verification, and Expression Atlas route returned 404; no bypass.

Evidence: [GTEx and junction audit #1031](https://github.com/kimtk94/IS_Analysis_V3/pull/1031#issuecomment-7325053937). Repeated response SHA256 parity: v8 transcript 0dfaf5beb1e7d1d6f7aabf2b0e9699ea97a7481c4a3830a0d1cbcb09cd0e2db1, v10 transcript 671226eabb9eb6efb1996083e145eade30e8fe0acc5984d49e668067f26c8d35; v8 junction f64d8185652d3bdc7b19a159b9dc90db49f0886f90be7922c2383d030617b25b, v10 junction 0d2814c21eae679b5355696e04c5515e7e5b771667c4d9161b6c8c02a910e85c.

### S28. Claim boundary, cohort selection and novelty (Discussion)

The historical EAS LAS selection reused the reported association; fixed-family multiplicity and maximum-variance sensitivity do not adjust that selection. Cohort regression linkage is unresolved for 1331/1735 EAS and 1890/6399 EUR LAS cases. Counts are not inverse-variance weights. Model-specific effects cannot be identified from pooled coefficients and SEs alone. GIGASTROKE includes logistic and Cox models; exact variant-specific contributors, estimands, membership and overlap remain unverified. The 2026 BBJ case-only GRS study (10.3389/fneur.2026.1664594) does not provide independent target-SNP LAS case-control statistics. The Korean registry report (10.3346/jkms.2024.39.e278) provides context about phenotype classification differences, not a genetic bias estimate. No valid winner's-curse adjustment is available for the documented six-outcome spatial and minimum-P selection. See [#961](https://github.com/kimtk94/IS_Analysis_V3/pull/961#issuecomment-7325290848), [#971](https://github.com/kimtk94/IS_Analysis_V3/pull/971) and [#923](https://github.com/kimtk94/IS_Analysis_V3/pull/923).

| Candidate contribution | Permitted interpretation | Remaining evidence gate |
|---|---|---|
| rs2767060 reported EAS–EUR LAS contrast | Exploratory selected-family comparison | Disjoint eligible replication, compatible estimands and selection-independent validation |
| Frequency/precision and LD model diagnostics | Retrospective comparison of fixed models | Cohort-specific LD, model/variant information and independent validation |
| AIDA CCNY memory B cell event | Nominal selected-row and reference-tagging hypothesis | FDR, alleles, SE, full regional coverage and qualified signal model |
| CCNY transcript-specific annotation | Known annotated isoforms compatible with NMD or restored frame | Molecule-level co-occurrence, cell-specific abundance and functional validation |

GIGASTROKE (10.1038/s41586-022-05165-3), GBMI (10.1016/j.xgen.2023.100345), Jiang et al. (10.1016/j.fmre.2024.05.004; online 2024, issue 2026), and AIDA already establish broad ancestry, stroke subtype or immune-cell splicing research. Taiwan early-onset IS (10.1212/WNL.0000000000218126) and TIA preprint (10.64898/2026.07.10.26357754) did not provide qualified independent target LAS estimates in the bounded review; full text/supplements were not completely retrieved. No first-report priority, new statistical method, new locus, new isoform, ancestry-specific causal effect, therapeutic target or experimental mechanism is claimed. See [#1038 novelty refresh](https://github.com/kimtk94/IS_Analysis_V3/pull/1038#issuecomment-7325360883). Existing v12 abstract remains unchanged pending editorial review.

Provisional figure plan (not rendered in v13): frequency/precision decomposition, model residual strata, selected molecular evidence and annotation-based alternative transcript branches. Figures must retain conditional language, missingness, provenance and same-input dependence. Independent LAS replication, qualified colocalization, complete source package/Drive backup, manuscript figure checks and investigator review remain outstanding. Scientific HOLD.
