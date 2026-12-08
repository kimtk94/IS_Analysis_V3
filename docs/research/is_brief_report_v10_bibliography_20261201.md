# Reported cross-ancestry and stroke-subtype coefficient contrasts in ischemic stroke: a retrospective summary-statistic sensitivity analysis

Internal Brief Report candidate, 1 December 2026. Scientific HOLD; not submission-ready.

## Abstract
**Background:** Marginal genetic associations may differ across ancestries because of linkage disequilibrium (LD), frequency, precision, study design or biological effects. We assessed interpretive limitations in a historically selected ischemic stroke marker panel.

**Methods:** We compared 24 regional representatives from an outcome-informed six-GWAS screen across eight GIGASTROKE ancestry–phenotype datasets. A fixed family of 192 coefficient contrasts used conservative covariance bounds and Bonferroni adjustment. External LD, regional precision, cohort definitions and coronary splicing QTL evidence were examined.

**Results:** Of 158 evaluable contrasts, four passed the conditional numerical threshold. Only one of these compared ancestries: rs2767060 for large-artery stroke (LAS), East Asian minus European coefficient difference 0.3672 (adjusted P=0.03283; simultaneous interval 0.01042–0.72398). The same East Asian LAS outcome informed historical selection. Of 1,099 regional variants, 962 had larger East Asian standard errors. External references consistently showed lower rs2767060 T-allele frequency in East Asian samples. Regression-model linkage remained unresolved for 1,331/1,735 East Asian and 1,890/6,399 European LAS cases. Restricted molecular analyses did not establish a shared causal signal.

**Conclusions:** The contrast is exploratory, conditional on comparable estimands and not selection-adjusted. Neither causal effect heterogeneity nor its molecular basis is identified; independent LAS replication is unavailable.

## Introduction
Multiancestry studies have established ischemic stroke genetic heterogeneity [1–3]. A marginal genetic coefficient can vary through LD, allele frequency, statistical precision, ascertainment and modeling, without implying different causal effects. We examine a historically selected regional panel to quantify reported coefficient contrasts under covariance uncertainty and assess their interpretability. The contribution is a transparent secondary sensitivity analysis rather than a new locus or fine-mapping method.

## Methods
### Data and marker selection
Eight harmonized GRCh38 GIGASTROKE summary-statistic datasets were used [2]: European (EUR) AIS/CES/LAS/SVS (GCST90104540–GCST90104543) and East Asian (EAS) counterparts (GCST90104545–GCST90104548). AIS denotes all ischemic stroke, CES cardioembolic stroke, LAS large-artery stroke, and SVS small-vessel stroke.

The earlier GRCh37 screen used BBJ ischemic stroke and five GIGASTROKE EAS stroke outcomes, retaining autosomal variants with 0<P≤1e-6 and valid positions; MAF≥0.01 and INFO≥0.7 applied where reported. Consecutive retained SNPs separated by more than 1 Mb defined cluster breaks. Overlapping cluster intervals were merged, with the minimum-P source lead as representative. Of 30 historical representatives, 24 nonpalindromic markers with recoverable EAS AIS data were retained; four palindromic markers were withheld and two were missing. The archived historical table was examined, but the original full selection pipeline was not replayed. The EAS LAS outcome was used for selection and subsequent comparison. Allele alignment followed archived strict rules; unmatched or ambiguous entries remained unavailable.

### Statistical analysis
Eight comparisons per marker (four ancestry and four within-ancestry subtype contrasts) formed a fixed family of 192. For reported coefficients b1 and b2 and valid marginal standard errors s1 and s2, the contrast d=b1−b2 has variance bounded above by (s1+s2)^2 under any admissible covariance. Two-sided normal tests based on this bound used the full Bonferroni denominator of 192, including unavailable comparisons. Simultaneous intervals used the corresponding familywise critical value. Zero-covariance results were descriptive sensitivity checks. Inference is conditional on comparable reported estimands and the fixed family; it is not adjusted for outcome-informed selection. Subtype contrasts are not direct case-case effects.

We linked GIGASTROKE supplementary cohort tables by unique within-ancestry literal study identifiers, permitting only trailing-asterisk normalization, and reviewed recruitment and regression labels for 22 positive-LAS study rows. Candidate lexical and count matches were not accepted as certified study linkage. Reported counts are not variant-level sample sizes or precision weights.

### Reference and molecular sensitivity
We compared frequency, coefficients and precision across 1,099 matched regional variants. A descriptive decomposition separates an allele-frequency precision factor from residual variation; the residual is not effective sample size. We assessed compatibility with a simplified shared-effect tagging model using two external 1000 Genomes releases [4,5]. Four strictly aligned anchors were additionally evaluated in author-defined unrelated HGDP-only samples (EAS 228; EUR 151) [6]. Correlations were ALT-oriented genotype dosage r; unavailable or monomorphic comparisons were not zero-filled. Phase3 and 30x share participants, and none of these reference analyses constitutes outcome replication.

Coronary splicing QTL data (QTD000140) were evaluated using exact molecular events, official credible sets and component LBFs [7,8]. Restricted single-causal-variant approximate-Bayes-factor sensitivity [9] for CCNY used 54 hypothetical prior/scale scenarios; 2,480 strict common variants were used for the matched-universe comparison. Formal multi-signal colocalization [10] was not performed. Derivative GWAS credible-set inventories, synthetic method screening and independent-cohort eligibility were documented separately in the supplement. Simulations used synthetic Z statistics, not observed LAS associations.

## Results
### Conditional contrasts
We recovered 170/192 marker-study cells and evaluated 158/192 contrasts; 34 remained unavailable. Four comparisons passed the conditional conservative numerical threshold (Table 1). Of these, only rs2767060 was a cross-ancestry contrast. For this marker the historical EAS LAS P=1.38e-7 was reused, while EAS AIS P=.1193. The simultaneous interval lower limit was only 0.01042; a hypothetical adverse coefficient shift of that magnitude would eliminate interval exclusion of zero. This is not an estimated bias.

### Cohort comparability
Among 1,735 reported EAS LAS cases, 404 were linked to logistic regression labels and 1,331 were unresolved; among 6,399 EUR cases, 4,240 were linked to logistic, 269 to Cox and 1,890 were unresolved. EAS cases were clinic-based; 426 EUR cases were population-incident. The largest unresolved groups were BBJ and METASTROKE. Model scales, covariates and variant contributions cannot be assumed identical. An illustrative subgroup construction retaining the pooled coefficients and SEs admits negative, zero or positive common-model contrasts; this establishes nonidentifiability under the illustrated assumptions, not the magnitude of actual model-mixing bias.

### Regional reference sensitivity
Of 1,099 regional variants, 962 had larger EAS SEs; among 695 with an allele-frequency precision factor at most one, 558 still had larger EAS SEs. Five candidates met the simplified shared-effect model's descriptive held-out coefficient bands in both original reference releases; none had nominal LAS association in either ancestry.

rs2767060 T frequency was lower in EAS than EUR in the GWAS and all three reference sources (Table 2). Its dosage correlation with rs994544 was weak throughout, although EAS signs differed by reference. rs2767060 and rs2767061 were strongly correlated in evaluable panels. In HGDP, rs875656 was monomorphic in EAS and rs9418151 was excluded under a multiallelic identity gate. Across four anchors, 12/16 AF and 13/24 LD reference comparisons were evaluable. The post hoc rs994544 LAS coefficient contrast had nominal P=0.18618 and was outside the fixed family.

### Molecular and independent-validation eligibility
Two coronary splicing credible sets retained 36/44 and 9/11 strict common variants. The maximum observed anchor–credible-set r² was 0.012684 across 180 evaluable comparisons; 40 were unavailable. The official qtlmap source convention and exact archived CS labels support L1 to lbf_variable1 correspondence for both events (44/44 and 11/11 reconstructed); the exact file execution revision is unverified.

In the restricted CCNY analysis on 2,480 common variants, maximum conditional H4 was 0.03168 in EAS and 0.13757 in EUR across the 54 scenarios; none reached 0.8. These are not qualified formal colocalization results. The derivative Open Targets inventory returned no credible set overlapping the target chromosome 10 interval in either ancestry; release metadata was unverified. No eligible GWAS signal-specific LBF input or reciprocal signal coverage was established. CCNY-AS1's highest-LBF indel was absent from both strict LAS sets.

No eligible independent EAS LAS target estimates were obtained in the bounded source review. Additional review of five candidate studies did not resolve this gap. The absence of eligible estimates in the retrieved sources does not establish global nonavailability. The synthetic method benchmarks showed a tradeoff between recovery and localization; no observed fine-mapping model was qualified.

## Discussion
The central result is one reported cross-ancestry LAS coefficient difference among four contrasts passing a conditional numerical procedure. The selected EAS coefficient was already used in historical discovery. Bonferroni adjustment of the later fixed family cannot correct the earlier six-outcome spatial selection or winner's curse. The small simultaneous-interval margin and unresolved cohort model linkage further restrict interpretation. The reported coefficient contrast is not a confirmed ancestry interaction.

Consistent directional differences in rs2767060 allele frequency and weak LD with rs994544 across reference sources strengthen descriptive reproducibility at selected markers. They neither quantify how much of the observed effect difference is explained by tagging nor establish different causal effects. Reference samples are not matched to GWAS cohorts; HGDP-only membership does not certify independence from discovery, and combined-panel phasing is a further dependency. Strong correlation with rs2767061 does not distinguish causal variants.

The available QTL evidence supports event-specific interpretation and an LBF index convention, not a causal gene. Incomplete shared variant coverage, uncertain ancestry portability and absent GWAS signal inputs limit molecular inference. Neither low restricted H4 nor a missing derivative credible set excludes CCNY, CCNY-AS1 or FZD8. Future signal-level colocalization requires suitable GWAS signals, reciprocal coverage and justified assumptions. Synthetic method performance cannot substitute for those inputs.

Our incremental contribution is the explicit linkage of conditional statistical contrasts to ascertainment, selection, reference and molecular eligibility limits. Independent comparable LAS data are needed to validate the EAS association. Replication of the ancestry contrast additionally requires eligible new EUR data. This study supports no clinical prediction, therapeutic target, or intervention. A bounded literature comparison does not establish novelty priority.

## Conclusion
A retrospectively selected marker shows an exploratory difference in reported LAS coefficients. Selection, estimand and replication limitations preclude confirmatory or causal interpretation.

## Table 1. Conditional contrasts and anchor components
| Marker | Contrast | Delta beta | Simultaneous interval | Adjusted P |
|---|---|---:|---|---:|
| rs2129981 | EUR SVS−CES | -0.2983 | [-0.491845,-0.104755] | 3.494253e-6 |
| rs2129981 | EAS SVS−CES | -0.3118 | [-0.559757,-0.063843] | 8.427249e-4 |
| rs2767060 | EAS−EUR LAS | 0.3672 | [0.010420,0.723980] | 0.03282684 |
| rs7203740 | EAS SVS−CES | -0.2945 | [-0.586278,-0.002722] | 0.04376333 |

rs2767060 T/C: EAS beta/SE/P/ALT EAF=0.3582/0.0680/1.38e-7/0.0596; EUR=-0.0090/0.0297/0.7604/0.1603. Conditional intervals are not selection-adjusted. Full components and all 192 contrasts including 34 unavailable are in the supplement.

## Table 2. Fixed-anchor reference sensitivity
| Source | rs2767060 T AF EAS/EUR | rs2767060–rs994544 dosage r EAS/EUR | rs2767060–rs2767061 dosage r EAS/EUR |
|---|---|---|---|
| GIGASTROKE | 0.0596/0.1603 | NA | NA |
| Phase3 | 0.073413/0.167992 | -0.039818/-0.038773 | 0.962484/0.959243 |
| 30x | 0.073413/0.166998 | -0.038631/-0.041931 | NA/NA |
| HGDP | 0.103070/0.208609 | 0.029410/-0.101891 | 0.899378/0.960298 |

NA means unavailable, not zero. Descriptive external LD only; complete S20 and exclusions retained in supplementary evidence.

## Figure 1. Regional LAS association and reference-tagging sensitivity
Use existing Figure 2 from the immutable evidence package (run 46575628742, artifact 15452666108). Four panels show regional associations, compatibility counts and standardized discrepancies. Bands are descriptive, not calibrated confidence intervals. The original figure is retained unchanged; the proposed main display is subject to author and journal review.

## Declarations and availability
Secondary public aggregate analysis. Reporting was assessed against selected STREGA domains [11]; the full checklist remains pending. Ethics determination, authorship, funding, conflicts, distribution rights and formal submission approval remain pending investigator review. The source identities, complete supplementary analyses and exact provenance are retained in the v10 immutable internal package (#994, artifact 15491384270); #997/#999 are subsequent evidence. No independent replication or formal coloc is claimed.

## References
1. Malik R, et al. Multiancestry genome-wide association study of 520,000 subjects identifies 32 loci associated with stroke and stroke subtypes. Nat Genet. 2018;50:524–537. https://doi.org/10.1038/s41588-018-0058-3
2. Mishra A, et al. Stroke genetics informs drug discovery and risk prediction across ancestries. Nature. 2022;611:115–123. https://doi.org/10.1038/s41586-022-05165-3
3. Surakka I, et al. Multi-ancestry meta-analysis identifies 5 novel loci for ischemic stroke and reveals heterogeneity of effects between sexes and ancestries. Cell Genom. 2023;3(8):100345. https://doi.org/10.1016/j.xgen.2023.100345
4. 1000 Genomes Project Consortium. A global reference for human genetic variation. Nature. 2015;526:68–74. https://doi.org/10.1038/nature15393
5. Byrska-Bishop M, et al. High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios. Cell. 2022;185(18):3426–3440.e19. https://doi.org/10.1016/j.cell.2022.08.004
6. Koenig Z, et al. A harmonized public resource of deeply sequenced diverse human genomes. Genome Res. 2024;34(5):796–809. https://doi.org/10.1101/gr.278378.123
7. GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. Science. 2020;369(6509):1318–1330. https://doi.org/10.1126/science.aaz1776
8. Kerimov N, et al. eQTL Catalogue 2023: New datasets, X chromosome QTLs, and improved detection and visualisation of transcript-level QTLs. PLoS Genet. 2023;19(9):e1010932. https://doi.org/10.1371/journal.pgen.1010932
9. Giambartolomei C, et al. Bayesian test for colocalisation between pairs of genetic association studies using summary statistics. PLoS Genet. 2014;10(5):e1004383. https://doi.org/10.1371/journal.pgen.1004383
10. Wallace C. A more accurate method for colocalisation analysis allowing for multiple causal variants. PLoS Genet. 2021;17(9):e1009440. https://doi.org/10.1371/journal.pgen.1009440
11. Little J, et al. STrengthening the REporting of Genetic Association Studies (STREGA)—An Extension of the STROBE Statement. PLoS Med. 2009;6(2):e1000022. https://doi.org/10.1371/journal.pmed.1000022

Internal bibliographic draft: first-author abbreviation and journal-specific formatting require final review. Original v10 evidence and full supplementary source identities retained. Scientific HOLD.
