# Regional cross-ancestry and stroke-subtype effect heterogeneity in ischemic stroke: a retrospective summary-statistic sensitivity analysis

**Internal review draft v6 — 2026-12-01. Exploratory secondary analysis; not submission-ready. Scientific HOLD.**

Integrates immutable v5 (#952, packaged in #954) with #955 paired new-seed synthetic calibration and #957 post hoc localization diagnostics. Original drafts, fixed family and scientific gates remain unchanged.

## Abstract
Background: Ancestry and subtype differences in marginal GWAS coefficients do not necessarily imply different causal biology.
Methods: We retrospectively compared 24 historically EAS-selected regional markers using eight ancestry/subtype summary datasets and a fixed 192-contrast family. We bounded contrast variance using reported SEs, assessed shared-effect tagging compatibility across two external LD reference releases, and reviewed regional molecular QTL and published fine-mapping evidence.
Results: 158 contrasts were evaluable; 11 passed Bonferroni under zero covariance and four under the maximum-variance bound, of which only one directly compared ancestries. At the known PITX2-region marker rs2129981, CES coefficients were 0.3100 (EAS) and 0.3280 (EUR). The reported rs2767060 LAS coefficient differed by 0.3672 (EAS minus EUR; adjusted P=0.03283), with a hypothetical adverse bias tipping margin of 0.01042. Of 1,099 regional LAS variants, 962 had larger EAS standard errors. Five regional candidate variants met three descriptive held-out coefficient bands in both reference releases under a simplified shared-effect model. Neither evaluated coronary splicing credible set supported a strong observed anchor LD relationship. No matching published chromosome 10 LAS credible-set entry was identified. A restricted, single-causal-variant sensitivity analysis for the CCNY coronary splicing event yielded conditional H4 probabilities of 0.0005835 (EAS) and 0.0159483 (EUR) at the specified baseline priors; none of 54 hypothetical scenarios reached 0.8. Numerical parity for 54 scenarios was established using coloc 6.0.3 internals, with 18 matching public-wrapper default-effect-prior controls. On identical 2,480-variant sets, maximum conditional H4 remained 0.03168 (EAS) and 0.13757 (EUR). Reference-LD synthetic calibration (6,400 fits) failed the prospective strong-signal recovery gate; among 1,600 two-signal fits, union coverage was 78.31% and distinct-set inclusion was 77.19%. In a second synthetic benchmark (3,200 independent random draws, each fitted under two reference releases by two methods), an illustrative exhaustive configuration comparator increased two-signal union recovery (98.63% vs 78.50%) but not localization precision. At strong single signals, median reported union size was 47 vs 6 of 60 variants. These are not formal colocalization or observed GWAS fine-mapping results.
Conclusions: The results motivate testing ancestry-dependent tagging and effect heterogeneity, but do not establish causal differences, a causal gene, or independent LAS replication.

## Introduction
Ischemic stroke comprises etiologically distinct subtypes, and genetic associations may differ according to both phenotype and ancestry. MEGASTROKE and GIGASTROKE established large-scale multiancestry analyses of stroke and its subtypes, while GIGASTROKE also evaluated cross-ancestry effect correlations, heterogeneity and fine mapping [1,2]. However, a difference in marginal GWAS coefficients does not by itself distinguish causal effect heterogeneity from differences in linkage disequilibrium, allele frequency, ascertainment or statistical precision [3,4]. Recent stroke studies have also examined cross-ancestry genetic correlations, molecular targets and the transferability of genetic risk to Japanese patients [5–8]. Thus neither multiancestry comparison nor molecular integration is intrinsically novel. GBMI has already investigated ancestry and sex effect heterogeneity [10]; SuSiEx, SuShiE and ANCHOR provide distinct multiancestry approaches to fine mapping or effect sharing [11–13]. Our contribution is a bounded regional secondary analysis rather than a new method.

We conducted a retrospective secondary analysis of a historically EAS-selected set of 24 regional representatives across eight ancestry–phenotype summary datasets. The aims were to characterize reported coefficient contrasts under explicit covariance bounds, evaluate a simplified shared-effect tagging model using two external LD reference releases, and determine whether available molecular QTL and published fine-mapping evidence could support further mechanistic analysis. Independent replication and causal inference were separate eligibility gates rather than assumed properties of the analysis.

## Methods
### Study design and data
We used the publicly deposited GIGASTROKE harmonised GRCh38 summary statistics (Mishra et al., Nature 2022, DOI 10.1038/s41586-022-05165-3). EUR AIS/CES/LAS/SVS accessions GCST90104540–GCST90104543; EAS counterparts GCST90104545–GCST90104548. Ancestry and outcome definitions follow the source metadata rather than inferred individual identities. The original study-level published LAS case totals (EAS 1735, EUR 6399; #851) are not SNP-level sample sizes or effective N. Source cohort regression/ascertainment differences and overlap remain unresolved. No new patient recruitment or individual-level analysis was performed; institutional ethics determination for the secondary study remains to be confirmed.

### Marker selection and harmonisation
The historical 180-row EAS regional source table (blob b34b4ae84ea4e5b0c72e3982d530a048cc9be5ca) yielded 24 nonpalindromic regional representatives; four palindromic candidates were withheld and two archived leads absent. This selection was EAS-based and retrospective, not genome-wide independent or LD-pruned. Unique positive-strand hg19-to-hg38 conversion used the pinned UCSC chain SHA256 5c0598e500ceb5a78c73086929e8ef993aec309bcafb595139b53d440b125a1d. Metadata checked accession, phenotype, ancestry and assembly; exact coordinate, unordered allele pair, unique rsID and historical EAS AIS ALT-oriented beta/P/EAF parity were required. Other sources were oriented to historical ALT (reverse beta and EAF when necessary; retain SE/P). Indexed BGZF reads retained header/index/range hashes; they do not constitute independent whole-file checksum or reference-FASTA validation. Missing records stayed HOLD, not zero.

### Fixed comparison family and statistical inference
Eight contrasts per marker: EAS minus EUR for each of AIS, CES, LAS, SVS; within each ancestry SVS minus CES and SVS minus LAS. Full family 24 x 8 = 192; 170 observed marker-study cells (EAS 24 each; EUR AIS 20, each subtype 18); 158 evaluable contrasts. Let d=b1-b2 and s1,s2 be reported SEs. Conditional on a common estimand and valid sampling variances, Var(d)=s1^2+s2^2-2 rho s1 s2. Zero covariance uses sqrt(s1^2+s2^2); worst-case standard error s1+s2 follows Cauchy-Schwarz at rho=-1. Two-sided normal P=erfc(|d|/(sqrt(2)*SE)). Adjust P by min(1,192P), including missing contrasts in denominator. Ordinary conservative 95% interval d ± 1.959964(s1+s2); family-wise Bonferroni interval d ± 3.651792105371016(s1+s2). No assumption of independent contrasts is needed for Bonferroni conditional coverage; retrospective selection, model noncomparability, ascertainment and winner's curse remain uncorrected. The subtype coefficient difference is not a direct case-case OR. No project-wide multiplicity control claim.

### Additional descriptive sensitivity analyses
After the historical fixed-family analysis, we evaluated a hypothetical adverse additive contrast bias B=k(s1+s2), k in {0,.05,.10,.25,.50,1}. A simultaneous interval continued to exclude zero if abs(d)-B > 3.651792105371016(s1+s2). This is a deterministic sensitivity exercise, not an estimate of actual bias or a selection correction.
For each matched regional LAS variant, H_a=2 f_a(1-f_a) using the reported ALT EAF. Decompose s_EAS/s_EUR into F=sqrt(H_EUR/H_EAS) and R=(s_EAS/s_EUR)/F. R is a residual algebraic precision factor, not an estimate of effective sample size or INFO. Count s_EAS/s_EUR>1 by F<=1 versus F>1. For each variant, z_EAS-z_EUR equals (b_EAS-b_EUR)(1/s_EAS+1/s_EUR)/2 + (b_EAS+b_EUR)(1/s_EAS-1/s_EUR)/2. The terms are descriptive effect and precision components, not causal contributions.
For known-locus context at rs2129981, compare D=(b_EAS,S-b_EAS,CES)-(b_EUR,S-b_EUR,CES) for S=SVS or LAS. Conditional on valid SEs and comparable estimands, the SD of D is bounded above by the sum of the four SEs via the triangle inequality. Report nominal normal intervals using that bound. These two post hoc contrasts are outside the original 192 family; no additional confirmatory inference, equivalence test or case-case association is claimed.

### Regional LD and descriptive compatibility
For 1099 matched LAS regional variants, effect-aligned signed dosage LD from Phase3 and phased 30x reference archives yielded common 1087 variants (#911); shared samples mean releases are sensitivity references, not independent cohorts. For two coronary QTL event-specific sets, common nonpalindromic GWAS/QTL variants were matched to signed ALT-coded dosage LD (#886/#888/#894); 2281 and 2470 retained. For each event, ancestry GWAS and each ancestry LD matrix R, and lambda in {0.05,0.10,0.20}, let A=(1-lambda)R+lambda I, Omega=A^{-1}; report residual e_i=(Omega z)_i/sqrt(Omega_ii) with z_i=beta_i/SE_i. Eigenvalues with small numerical negative values truncated only after PSD tolerance check. RMS and |e_i|>=4 counts are descriptive; no calibrated outlier inference, automatic allele flip or removal.

For candidate c and tag t in population a, approximate loading L(a,t,c)=r(a,t,c)*sqrt[2 f(a,c)(1-f(a,c))/ (2 f(a,t)(1-f(a,t)))], with reported GWAS EAF f and external signed dosage r. Calibrate a single common per-allele effect gamma=b(EAS,rs2767060)/L(EAS,rs2767060,c); retain candidates with absolute calibration r>=0.1. For EUR rs2767060 and EAS/EUR rs994544, predicted beta=k*b(EAS,rs2767060), where k=L(target)/L(calibration). Gap scale is target SE+|k|*calibration SE. Count abs(gap)/scale<=1.96 as descriptive compatibility only; not a confidence interval or calibrated test because LD/EAF uncertainty, selection, model and ascertainment are not incorporated. Linear approximation is not exact for logistic marginal effects. Sweep all 1087 candidates per release; rs2767061 Phase3-only comparison reported separately. No causal ranking or attribution fraction.

### Molecular evidence
Official eQTL Catalogue GTEx coronary LeafCutter QTD000140 nominal and SuSiE files were evaluated for exact event IDs with fixed source variants; allele-resolved regional intersection and missingness were retained. Report unique CS coverage, ratio of retained to full within-CS marginal PIP sums (not signal posterior mass), and maximum observed r-squared for two fixed anchors in ancestry external reference LD. Reconstruct 95% sets using normalized exp(LBF-max LBF) in each of ten LBF columns and compare membership to official CS; empirical LBF1 correspondence does not prove exporter index mapping. FZD8 arterial subset-selected eQTL leads and exact UKB-PPP assay tokens were reviewed; significant-list absence cannot establish a null nominal pQTL. Published GIGASTROKE Tables 17–19 were inventoried using numeric chromosome/position rows. Formal multi-signal coloc not run: no matching published chr10 LAS signal LBF/CS, no qualified cohort-matched GWAS LD, incomplete coverage. No qualified formal PP.H4 was established; the restricted post hoc sensitivity is described separately. Single-causal sensitivity would require separately justified inputs and assumptions.

### Restricted single-variant ABF sensitivity (post hoc)
Following the nominal event retrieval (#931), we separately retained strict coordinate/allele-matched SNPs for EAS and EUR rather than requiring cross-ancestry intersection. We restricted the Bayesian sensitivity analysis to CCNY-associated event 10:35566185:35569054:clu_22991_+ (ENSG00000108100) because its leading nominal QTL variant was retained in both ancestries. The other event lacked its leading indel and was not subjected to posterior calculation. The selection was based on observed coverage, not a prespecified confirmatory test.
For reported beta b and standard error s, V=s^2 and W is the hypothetical effect-prior variance. The log ABF is 0.5*[log(V/(V+W))+(W/(V+W))*(b/s)^2]. Conditional on a single causal variant per trait in the retained set and independent study likelihoods, let A_i and B_i denote the two trait ABFs. Unnormalized hypothesis weights are 1, p1 sum(A), p2 sum(B), p1*p2 [sum(A)sum(B)-sum(A_i B_i)], and p12 sum(A_i B_i), respectively for H0–H4; normalize across five hypotheses. The direct Python implementation was checked against a synthetic enumeration and reproduced in CI #934. The direct implementation was additionally compared against unmodified coloc 6.0.3 internal functions (R 4.4.3, pinned upstream commit 27776b1bb14e19d1542798ac7477fa378fc2fc0d) in all 54 custom-prior scenarios. The public wrapper was compared separately for 18 matching default-effect-prior scenarios; the remaining 36 custom-prior scenarios are not public-wrapper parity claims. This is implementation parity, not qualification of a formal coloc analysis.
GWAS effects were conditionally treated as log odds; GWAS prior SDs 0.1,0.2,0.3; QTL effect prior SD 0.15 times assumed phenotype SD 0.7,0.829831914852037,1.0; p1=p2=1e-4; p12=1e-6,1e-5,5e-5. This gives 27 scenarios per ancestry (54 total). Baseline: GWAS prior SD 0.2, assumed QTL SD 0.829831914852037, p12=1e-5. The middle QTL SD is a conditional scale proxy from an AN=426 and MAF>=0.05 subset assuming N=213 and HWE dosage variance, not measured phenotype SD. The scenario grid is illustrative, not a validated prior distribution; incomplete regional coverage, signal multiplicity, sample overlap and QTL transportability remain unresolved. H4 is a conditional model probability, not an established causal-gene result. Method background: Giambartolomei et al., https://doi.org/10.1371/journal.pgen.1004383.

### Common-variant sensitivity and synthetic fine-mapping calibration (post hoc)
We repeated the 27 restricted CCNY prior/scale scenarios per ancestry on the identical strict intersection of 2,480 coordinate/allele keys, using the same nominal QTL source, reported GWAS beta/SE and hypothetical priors. We partitioned both event-specific LBF variant sets into common, EAS-only, EUR-only and neither, and tabulated descriptive normalized exp(LBF1) weight and unique credible-set coverage; these weights are not calibrated posterior probabilities. The prior grid was not changed after inspecting results (#951).
Separately, a pinned RSparsePro implementation was evaluated using wholly simulated Z statistics and actual external Phase3/30x reference LD, with 60 anchor-centered variants per ancestry, null/one4/one8/two6 scenarios, 200 replicates per population × data-generating reference × fitting reference × scenario cell (32 cells, 6,400 fits). Matched and substituted reference fits shared the simulated replicate and causal indices. The original prospective screening criteria were null false-set rate Wilson upper bound <=0.10, convergence Wilson lower bound >=0.90 and strong-signal full-coverage Wilson lower bound >=0.85 in each applicable cell. For the two-signal scenario, a post hoc stricter descriptive endpoint required the two simulated causal indices to be present in different reported sets (not proof that the two signals were correctly assigned). We tabulated fallback and paired changes in union coverage and order-invariant set membership; exact McNemar P is descriptive and not an equivalence test. No observed LAS Z fitting was performed. The two reference releases share individuals; neither is GWAS cohort matched (#948/#949).

### Paired alternative fine-mapping benchmark
A second synthetic benchmark (#955) used the same fixed 60-key anchor-centered reference design as #948 but a distinct random seed (20261203) and 200 draws per population × data-generating reference × scenario cell. Each of 3,200 generated Z vectors was fitted with each reference release by both RSparsePro (unchanged settings) and a custom exhaustive configuration comparator (12,800 total method-fits). The comparator enumerated 1,831 configurations (null, 60 singletons and 1,770 pairs), assigned total prior masses 0.8/0.15/0.05 to model sizes 0/1/2 uniformly within size, and assumed standardized effect prior variance W=16. For configuration S under the working Gaussian summary model z~N(Rb,R), the marginal likelihood ratio is |I+WR_SS|^(-1/2) exp[W z_S^T(I+WR_SS)^(-1) z_S/2]. This expression applies to matched singular R on its support; for substituted R, observations may lie outside that support and the values are treated as working scores, not calibrated posterior probabilities. A direct full-density toy check gave maximum log-BF difference 1.82e-13. Report a nonnull configuration set only when nonnull probability/score >=0.95; include configurations up to cumulative 0.95 with ties at the cutoff, then take the union of their variants. The maximum model size coincides with the simulated maximum, an advantage not justified for actual GWAS. This comparator is not an official FINEMAP implementation.
The predefined screening criteria retained validity, null false-report Wilson upper bound <=0.10, convergence/validity lower bound >=0.90 and strong-signal union-coverage lower bound >=0.85 in each applicable cell; the comparator additionally required a true-configuration inclusion lower bound >=0.85. Post hoc localization (#957) assessed full recovery with reported union size <=5, <=10 or <=20; these were descriptive thresholds not new screening gates. Compare reported set sizes conditional on reporting and paired sizes conditional on both recovering the true variants. MAP exact configuration is available only for the enumerator; no cross-method MAP comparison. Count false PIP>=0.95 calls relative to all such calls, not estimated real-data FDR. The paired reference fits share draws; no pooled independent-sample inference. Reporting rules, priors and set definitions differ between methods.

### External validation and reporting
Require clinical LAS/LAA case-control phenotype, ancestry, exact variant and effect allele, comparable beta/SE/estimand, ascertainment and overlap audit before independent replication. Spanish LAA linear-regression estimates and EOSC candidate rows are descriptive external evidence, not pooled or independent EAS replication. No proxy AIS, ICAD/ICAS, case-case or multi-ancestry substitution. No new eligible source identified (#912/#929/#937). A proposed future fixed-sequence protocol (#950), not approved or executed, distinguishes independent positive per-allele EAS LAS association at rs2767060 T/C from independent positive EAS-minus-EUR LAS coefficient contrast. The latter requires new eligible nonoverlapping EAS and EUR estimates, comparable estimands and documented covariance or its conservative variance bound. Both endpoints would require a directional two-sided 95% interval wholly above zero, with the second assessed only after the first passes. No external data request was sent.

STREGA (PMID 19189221, 2009) informs reporting rather than certifying study validity. Report source selection and retrospective variant selection, missing cells, multiplicity, external LD assumptions and replication status. Participant flow/genotyping call rates, per-variant INFO/N, HWE, relatedness and source-specific stratification controls are not independently observable from the extracted summary rows; cite original study and label residual gaps rather than inventing values. Ethics determination and final data/code availability statement require investigator review.

## Results
### fixed effect contrasts
170/192 marker-study cells observed; 158/192 comparisons evaluable; 34 not evaluable. Selection was retrospective and EAS-based. The original correction denominator remains 192. Under unknown correlation, Var(b1-b2) <= (SE1+SE2)^2 conditional on comparable reported scales and valid SEs. The ordinary and simultaneous intervals below differ. For the latter use z=3.651792105371016 = Phi^-1(1-0.05/(2*192)), with SE bound recovered from exact archived ordinary intervals divided by 2*1.959964. Simultaneous coverage is conditional on fixed-family normal approximation and is not selection-adjusted.

| Marker | Contrast | Delta beta | Ordinary 95% CI | Bonferroni simultaneous interval | Adjusted P |
|---|---|---:|---|---|---:|
| rs2129981 | EUR SVS−CES | -0.2983 | [-0.402178,-0.194422] | [-0.491845,-0.104755] | 3.494253e-6 |
| rs2129981 | EAS SVS−CES | -0.3118 | [-0.444882,-0.178718] | [-0.559757,-0.063843] | 8.427249e-4 |
| rs2767060 | EAS−EUR LAS | 0.3672 | [0.175712,0.558688] | [0.010420,0.723980] | 0.03282684 |
| rs7203740 | EAS SVS−CES | -0.2945 | [-0.451101,-0.137899] | [-0.586278,-0.002722] | 0.04376333 |

These are reported coefficient contrasts, not direct case-case odds ratios, confirmatory ancestry interactions or a new genome-wide discovery. For rs2767060 T/C, EAS beta/SE/EAF=0.3582/0.0680/0.0596; EUR=-0.0090/0.0297/0.1603. Frequency and precision differ; neither demonstrates causal explanation. The four survivors comprise one cross-ancestry contrast and three within-ancestry contrasts. The component table was verified and expanded in #938; external source raw coefficients remain in #909.

### Post hoc regional lead comparison (outside fixed family)
rs994544 G/A is not one of the 24 fixed markers. EAS LAS beta/SE/P/EAF=0.0082/0.0363/0.8206/0.5164; EUR=-0.0731/0.0252/0.003692/0.7458. The descriptive delta is 0.0813; nominal maximum-variance P=0.186184395 and ordinary 95% CI [-0.039237786,0.201837786]. No fixed-family adjusted P or simultaneous interval is assigned. External Phase3 haplotype r2 between rs2767060 T and rs994544 G is 0.0009813692 (504 EAS) and 0.0055260609 (503 EUR); signed D' is -0.127218752 and -0.096400066 respectively. Low reference LD does not prove independent causal signals. Neither displayed regional LAS lead reaches the conventional genome-wide 5e-8 threshold. Sources #367/#938.

### Known-locus subtype benchmark and robustness
At rs2129981 (historical ALT T, REF G), EAS and EUR CES coefficients were 0.3100 (SE 0.0475, ALT EAF 0.4505) and 0.3280 (SE 0.0228, ALT EAF 0.1256), respectively. For the exploratory cross-ancestry SVS-minus-CES contrast, D=-0.0135, conservative nominal 95% interval [-0.250460,0.223460]; for LAS-minus-CES, D=-0.0452, interval [-0.318027,0.227627]. These intervals span zero but do not establish equivalence or absence of heterogeneity. The previously reported PITX2-region marker is a known-locus comparison benchmark, not a new locus discovery (#365/#366/#415).
At hypothetical adverse bias k=0,.05,.10,.25,.50,1, the numbers of simultaneous intervals remaining exclusive of zero were 4,3,3,2,2,1. Tipping margins in beta units were 0.104755 (rs2129981 EUR SVS−CES), 0.063843 (EAS SVS−CES), 0.010420 (rs2767060 EAS−EUR LAS), and 0.002722 (rs7203740 EAS SVS−CES). The last two correspond to 2.84% and 0.92% of absolute observed contrasts. This does not estimate realized bias.

### Regional frequency and precision decomposition
Among 1,099 matched regional LAS variants, 962 (87.53%) had larger EAS reported SEs. Of 695 variants with F<=1, 558 (80.29%) still had larger EAS SEs; all 404 with F>1 did so. R exceeded one in 1,097 variants. For rs2767060 the SE ratio was 2.289562=1.549706×1.477417 (rounded). Its signed Z gap was 5.570677=8.881818−3.311141. Maximum algebraic closure error in the full regional archive was 1.78e-15. These are descriptive decompositions of correlated variants, not independent observations, effective sample sizes, calibrated power or causal attribution.

### LD compatibility
In the two prespecified coronary event regions, ancestry-matched external LD reduced residual RMS in 12/12 comparisons (33.905–42.033%; 2281/2470 variants). Under one approximate equal per-allele effect calibrated to EAS rs2767060, 1087 candidate variants per release yielded 253 stable calibrations each (252 shared), 71/69 EUR anchor band matches and 7/5 all-three descriptive band matches. Five shared all-three matches: rs10827532, rs12251391, rs34796844, rs4534521, rs606623. This is not a ranking, posterior, calibrated test or independent validation. rs2767060 and Phase3-only rs2767061 failed EUR-anchor compatibility; rs994544 weak calibration HOLD. Both reference releases share samples and are not independent replications.

### molecular evidence and formal coloc
QTD000140: 55 distinct event-specific CS variants, 45 retained in common LD. Event clu_48285_- (ENSG00000271335): 36/44 retained, marginal PIP-sum fraction 0.704496, highest PIP variant missing. Event clu_22991_+ (ENSG00000108100): 9/11 retained, fraction 0.925303, highest PIP retained. Across 180 observed anchor–CS comparisons (40 missing), max r2 0.012684. Neither fixed lead rs2767060 nor rs994544 is a member. In both events normalized exp(LBF1) 95% sets exactly match published sets (44/44 and 11/11), unlike the nine other columns. This is an empirical correspondence, not authoritative export index or PIP/PP.H4 reconstruction.
FZD8 direct rs2767060 eQTL P>=0.05 in five observed tissues; two subset-selected eQTL leads have LAS P>=0.1528 and reference r2<=0.006649 to anchors. UKB-PPP FZD8 assay identified, no exact significant-list signal or qualified instrument; nominal pQTL unavailable. No causal exclusion.
Published GIGASTROKE Tables 17/18 comprise 1510 EUR and 364 EAS variant entries; LAS entries 25/0, all EUR ABO chr9. No chr10 LAS entry or three frozen anchor rsIDs in these tables. Full regional GWAS-side signal LBF, suitable cohort LD and coverage not established; no formal PP.H4.

### Nominal coverage and restricted CCNY sensitivity
Full-window retrieval returned 12,118 unique event-variant rows (5,899 for clu_48285_-; 6,219 for clu_22991_+) and exact prior nominal parity for 2,157 records. All 11,695 strict ancestry-event matched rows had nominal beta/SE. The strict matched counts were 2,586/3,076 (EAS/EUR) for clu_48285_- and 2,802/3,231 for clu_22991_+. These are not complete regional variant coverage. EUR rs875656 (LAS P=0.0004853) was absent from the EAS/EUR common set, whose EUR leading observed SNP was rs994544 (P=0.003692). EAS leading rs2767060 was retained. The largest observed QTL signal in clu_48285_- was chr10_35328722_A_AG (rs397845076/rs9336989 aliases; P=1.05969e-8), absent in both strict GWAS subsets. The leading CCNY sQTL rs2013188 (P=1.10746e-22) had LAS P=0.6708 in EAS and 0.3503 in EUR.
Descriptive normalized exp(LBF1) retained weight was 70.17%/70.13% (EAS/EUR) for clu_48285_- and 90.19%/90.16% for clu_22991_+. Even hypothetically including every currently observed literal-key candidate without harmonisation would yield 79.47%/79.43% and 92.83%/92.80%, respectively. These are not posteriors, a global bound or harmonization success. No omitted variant was promoted. Of the nominal rows, 141 had AN !=426; the conditional scale diagnostics were 0.97368678 and 0.82983191, not verified sdY.
| Study | Retained SNPs | Baseline H2 | Baseline H3 | Baseline H4 | H4 range (27 scenarios) |
|---|---:|---:|---:|---:|---:|
| EAS LAS | 2802 | 0.0293077192 | 0.9701087878 | 0.0005834930 | 0.00002969495–0.03100439185 |
| EUR LAS | 3231 | 0.8531898966 | 0.1308618297 | 0.0159482737 | 0.00112293272–0.12733685371 |

H0 and H1 were negligible at baseline. No scenario (0/54) reached H4>=0.8. These are conditional probabilities under a restricted post hoc model and assumed priors, not calibrated evidence that the causal variants differ or that sharing is absent. The subsequent successful #935 run established internal-function parity in 54/54 scenarios (270 hypothesis probabilities; maximum absolute difference 6.8833827526759706e-15) and public-wrapper default-control parity in 18/18 scenarios. The actual installed package version was 6.0.3, not 6.0.1 in the original PR title. Warnings and incomplete-input limitations are retained. Formal coloc and independent EAS LAS replication remain HOLD.

### Common-variant molecular sensitivity
Strict common sets contained 2,289/5,899 variants for CCNY-AS1 and 2,480/6,219 for CCNY, retaining 36/44 and 9/11 unique credible-set variants. Descriptive normalized exp(LBF1) weight retained was 0.701164985 and 0.901549086, respectively. Ten missing event-specific credible-set variants remained absent from both strict sets. The three anchors rs2767060, rs2767061 and rs994544 were outside both credible sets. Recomputed 54 ancestry-specific H4 values agreed with the archived results within 4.44e-16 absolute error. On identical 2,480-variant sets the EAS and EUR baseline H4 values were 0.0005937568 and 0.0170497697; maxima were 0.0316817227 and 0.1375657529, with 0/54 scenarios reaching 0.8. This is a post hoc conditional ABF sensitivity result, not formal colocalization or exclusion of a causal mechanism. See Supplementary Tables S9A–B.

### Reference-LD synthetic calibration and failure decomposition
The 6,400 simulated fits converged, but the prospective strong-signal coverage criterion failed in 12/16 applicable cells. Across 1,600 two-signal fits, 1,253 (78.3125%) included both causal indices in the union of reported sets; 1,235 (77.1875%) included them in distinct sets; 18 included both only in the same set. Among 304 fallback fits, union coverage was 18/304 (5.92%); among 1,296 nonfallback fits it was 1,235/1,296 (95.29%). Of 347 two-signal union-coverage failures, 286 involved fallback. These are descriptive associations with an endogenous algorithmic state, not causal effects of fallback. Matched and substituted references recovered both indices in 625/800 and 628/800 paired fits; five pairs lost and eight gained coverage (exact McNemar P=0.5810546875), while set membership changed in 109/800. Failure to detect a coverage difference is not LD equivalence. Real-data multi-signal inference remains HOLD. See Supplementary Table S10.

### Alternative synthetic benchmark: coverage versus localization
All 12,800 method-fits were valid and converged. Across the 16 strong-signal cells the exhaustive comparator met its predefined screening criteria, while RSparsePro failed the union-coverage criterion in 10 cells. Null reports were 0/1,600 versus 14/1,600. For one4, one8 and two6, full union recovery was respectively 744/1,600, 1,600/1,600 and 1,578/1,600 for the comparator, versus 922/1,600, 1,464/1,600 and 1,256/1,600 for RSparsePro. True-configuration inclusion for the comparator was 1,598/1,600 (one8) and 1,553/1,600 (two6), but exact MAP configuration identification was only 678/1,600 and 209/1,600. Median true-configuration scores were 0.13087 and 0.02928 respectively, including mismatched fits for which the values are not calibrated probabilities.
Among reported strong single-signal fits, median union size was 47/60 vs 6/60. The comparator never achieved simultaneous full recovery and union size <=10 in one8, compared with 963/1,600 for RSparsePro. Across the 3,348 paired nonnull fits where both recovered all true variants, comparator union size was larger in 2,897, equal in 451 and smaller in none. This conditional comparison is not a randomized estimate of method superiority. Maximum off-support norm was 3.68e-7 in matched fits versus 0.57560 in substituted fits. The prospective synthetic screening PASS of the comparator does not qualify it for real LAS fine-mapping. See Supplementary Tables S11A–C.

### external evidence
Spanish EUR LAA: 521 cases/5588 controls, 3/3 exact anchor keys, reported raw P 0.430869–0.777401, linear-regression scale, independence unresolved. EOSC six coordinate candidates not harmonized due to source scale/allele/overlap gaps. Public source review did not identify an eligible independent EAS LAS dataset. Historical Hisayama-FSR contributed 1,113 AIS cases (370 LAS in MEGASTROKE); the existing GIGASTROKE discovery workbook also reports 1,113 HISAYAMA AIS cases. This establishes cohort-level overlap risk, not a participant-level match. Later FSR enrollment remains HOLD; RNF213 AIS/TIA vascular phenotype studies do not supply independent anchor LAS susceptibility estimates (#937). No pooled effect, no claim of replication failure from nonsignificance, no AIS/ICAS/ICAD or proxy promotion.

## Discussion
Four of 192 fixed comparisons survived the maximum-variance Bonferroni analysis, conditional on reported SE validity and comparable estimands. The EAS-minus-EUR LAS coefficient difference at rs2767060 was 0.3672 (adjusted P=0.03283). The historical EAS-based selection and uncertain ascertainment prevent interpreting this as a confirmatory ancestry interaction. The CES–SVS contrasts are differences between reported disease-versus-control coefficients, not directly estimated case-case effects.

The known-locus rs2129981 provides a contrast to the rs2767060 LAS pattern: large CES coefficients in both ancestries coexist with different reported ALT frequencies. The post hoc cross-ancestry subtype contrasts are imprecise and do not establish equivalent effects. Its previously reported CES/PITX2 context (#365) limits novelty; it is used as a descriptive benchmark rather than a newly discovered gene. For rs2767060, the simultaneous interval would include zero under a hypothetical adverse contrast bias of about 0.01042, underscoring sensitivity to unresolved selection and model differences without estimating their magnitude. At the regional level, the heterozygosity proxy alone does not account for observed SE differences: 558 of 695 variants with a frequency factor at most one still had larger EAS SEs. The residual factor cannot identify contributions of sample size, imputation, ascertainment or other cohort characteristics. These descriptive sensitivity results do not establish a causal ancestry interaction.

In the shared-effect diagnostic, five candidates met all three descriptive held-out coefficient bands in both reference releases. All five lacked nominal LAS association in either ancestry. This establishes compatibility of a restricted model with selected observations, not evidence for those variants as causal or an estimate of the fraction of heterogeneity explained by LD. The diagnostic is related to established approaches to distinguishing marginal tagging effects from causal effects [3,4,9]; it does not introduce a general statistical method. The same-reference residual RMS improvement does not identify causal sharing. The reference releases are not independent and neither is cohort-matched.

The two evaluated coronary splicing events showed limited observed LD with the fixed anchors, with 40 of 220 comparisons unavailable. Incomplete credible-set coverage and absence of a matching published chr10 LAS signal prevented qualified multi-signal colocalization. The FZD8 eQTL and assay results do not establish an absence of molecular regulation or a causal mechanism. Prior proteogenomic and cell-type studies already integrate molecular QTL evidence for stroke [7,8]; our limited negative/hold evidence is not a discovery claim.

Restricted CCNY model results further delimit the molecular hypothesis: low conditional H4 across the specified prior grid does not strongly support sharing within the retained subset under those assumptions. In EAS H3 dominated at baseline, while in EUR H2 dominated; these probabilities must not be compared as a formal ancestry interaction because the variant sets and precision differ, and the same coronary QTL source is used. Restricting to identical strict variant sets yielded similarly low conditional H4 across the unchanged hypothetical grid; different retained variant sets alone do not account for this pattern under the model. This does not remove other sources of noncomparability or resolve missing variants. Missing variants, multiple signals, assumed scale and ancestry transferability prevent exclusion of a shared biological mechanism. The highest-ranked indel for the other event was unavailable, so no equivalent posterior was attempted. Numerical R agreement reduces concern about implementation error but cannot resolve model misspecification or incomplete inputs. The new analysis is exploratory and does not establish CCNY, CCNY-AS1 or FZD8 as a causal gene.

External evidence did not establish independent EAS LAS replication. Broad AIS, early-onset IS, case-only risk score studies and mixed-ancestry results are not interchangeable with clinically adjudicated LAS case-control replication. Spanish LAA coefficient scale and EOSC harmonisation/overlap remain unresolved. An independent EAS association would not itself replicate the cross-ancestry contrast. The proposed prospective protocol separates these endpoints and requires new eligible EAS and EUR data for the second. Future analyses require independent comparable summary data and qualified regional GWAS signal information. No clinical risk prediction, drug target or ancestry-specific treatment recommendation is supported.

The targeted novelty assessment (#939) adds GBMI and modern multiancestry methods [10–15]. Neither ancestry heterogeneity, molecular integration nor LD sensitivity is new by itself. The specific contribution is a transparent regional application of covariance bounds, precision decomposition and qualified molecular evidence. No claim of priority or superiority is made; RSparsePro was screened only on synthetic Z statistics with external reference LD; convergence did not ensure multi-signal recovery. Its prospective screening gate failed even under matched reference conditions. Post hoc fallback associations and paired release substitution do not isolate the cause of failure, and distinct-set inclusion is not proof of correct signal assignment. A second synthetic benchmark showed that a comparator restricted to at most two causal variants could recover true variants at high rates while reporting broad candidate unions and rarely identifying the exact two-variant configuration. These results demonstrate a coverage–localization tradeoff in this specific design, not a validated alternative for observed GWAS. Different priors, reporting rules, restricted model sizes, correlated reference releases and synthetic effect distributions prevent a general method ranking. Reference substitution can produce observations outside the singular reference covariance support, so conditional model scores are not uniformly calibrated posteriors. Neither observed LAS fine-mapping nor qualified SuSiEx analysis has been performed. No method superiority or causal inference is claimed. Additional algorithmic tuning on the same design should not substitute for independent replication or better-matched source inputs.

### Table 1. Component coefficients

All coefficients and EAF refer to historical ALT in the GIGASTROKE harmonised source. The original family is 192, 158 evaluable, 170 matched marker-study cells. Four contrasts passed Bonferroni at maximum covariance variance. The selection of 24 regional markers was historical EAS-based; contrasts remain conditional and exploratory, not confirmatory ancestry interactions.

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
S1: 192 contrast rows, including 158 evaluable and 34 HOLD; S2: full tagging candidate sweep (2,174 candidate/reference groups); S3: event-specific QTL coverage and LBF reconstruction; S4: external source raw coefficients and published fine-mapping inventory; S5: fixed-family hypothetical bias sensitivity (192 rows); S6: regional precision decomposition (1,099 rows); S7: known-locus eight component estimates and two exploratory cross-ancestry contrasts; S8: nominal event coverage, literal-key sensitivity, 54 restricted ABF scenarios and 54 R parity rows (18 matching public-default controls). S1 component-expanded version was preserved in the successful #942 v4 package (24 source archives, 71 files). S9A: common-variant event coverage; S9B: matched-set conditional H4 sensitivity summary; S10: synthetic calibration and post hoc failure decomposition. See tables below and immutable artifact index. S9/S10 machine-readable tables and the v5 archive were assembled in successful #954; v6 adds S11A (recovery and candidate-set size), S11B (paired localization) and S11C (high-PIP error counts). A new v6 full archive is not yet assembled.

### Supplementary Table S9A. Strict common-variant coverage
| Event | Total LBF variants | Common | EAS only | EUR only | Neither | Common CS / total | Descriptive LBF1 weight retained |
|---|---:|---:|---:|---:|---:|---:|---:|
| CCNY-AS1 | 5899 | 2289 | 297 | 787 | 2526 | 36/44 | 0.701164985 |
| CCNY | 6219 | 2480 | 322 | 751 | 2666 | 9/11 | 0.901549086 |

### Supplementary Table S9B. CCNY conditional H4 sensitivity
| Ancestry | Original N | Common N | Original baseline H4 | Common baseline H4 | Original maximum H4 | Common maximum H4 | Common H4 >=0.8 |
|---|---:|---:|---:|---:|---:|---:|---:|
| EAS | 2802 | 2480 | 0.0005834930 | 0.0005937568 | 0.0310043919 | 0.0316817227 | 0/27 |
| EUR | 3231 | 2480 | 0.0159482737 | 0.0170497697 | 0.1273368537 | 0.1375657529 | 0/27 |

### Supplementary Table S10. Synthetic two-signal fits
| Fit state | Fits | Both indices in union | Both indices in distinct sets | Union failures |
|---|---:|---:|---:|---:|
| No fallback | 1296 | 1235 | 1235 | 61 |
| Fallback | 304 | 18 | 0 | 286 |
| Total | 1600 | 1253 | 1235 | 347 |
Paired matched versus substituted reference: 625/800 versus 628/800 union coverage; five losses/eight gains; 109/800 order-invariant membership changes. These simulations contain no observed GWAS Z statistics.

### Supplementary Table S11A. Joint recovery and localization (post hoc)
Each method/scenario has 1,600 fits; median union size is conditional on reporting. Recovery and size thresholds are joint counts out of all 1,600.

| Scenario | Method | Reported | Full recovery | Median reported union | Full and <=5 | Full and <=10 | Full and <=20 |
|---|---|---:|---:|---:|---:|---:|---:|
| one4 | Enumerated | 744 | 744 | 60 | 0 | 0 | 2 |
| one4 | RSparsePro | 950 | 922 | 13 | 238 | 364 | 906 |
| one8 | Enumerated | 1600 | 1600 | 47 | 0 | 0 | 8 |
| one8 | RSparsePro | 1510 | 1464 | 6 | 702 | 963 | 1462 |
| two6 | Enumerated | 1600 | 1578 | 19 | 104 | 264 | 860 |
| two6 | RSparsePro | 1505 | 1256 | 15 | 129 | 287 | 865 |

### Supplementary Table S11B. Paired localization conditional on both recovering
| Scenario | Both recover | Enumerated only | RSparsePro only | Enumerator smaller | Equal | Larger |
|---|---:|---:|---:|---:|---:|---:|
| one4 | 628 | 116 | 294 | 0 | 0 | 628 |
| one8 | 1464 | 136 | 0 | 0 | 0 | 1464 |
| two6 | 1256 | 322 | 0 | 0 | 451 | 805 |

### Supplementary Table S11C. Simulated false high-PIP calls / all high-PIP calls
| Scenario | Enumerated | RSparsePro |
|---|---:|---:|
| null | 0/0 (undefined fraction) | 2/2 |
| one4 | 0/60 | 0/114 |
| one8 | 2/360 | 4/384 |
| two6 | 0/496 | 3/525 |
No real-data FDR interpretation. No method superiority or candidate causality claim.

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

Search scope: targeted public searches for stroke ancestry/subtype heterogeneity, LD tagging and shared effects, molecular QTL integration and Japanese cohort risk. Evidence based on publisher/PMC abstracts and indexed text. Full-text eligibility and systematic search completeness not established for all papers. PMC full-text read for [5] failed in this session; indexed abstract/snippet and publisher listing used. No negative novelty certification or absence-of-prior-work claim.

## Evidence register
#349 / run 45534891070 / artifact 14987743346; #894 / 46554938758 / 15443575310; #895 / 46556314935 / 15442219036; #896 / 46557033582 / 15443672805; #900 / 46558273637 / 15443599949; #908 / 46562981543 / 15447021083; #911 / 46564668656 / 15446743953; #913 / 46573638004 / 15451576496; #914 / 46574212096 / 15452386124. First, LD RMS, coverage, tagging, LBF reconstruction and published fine-map archives re-read locally in this turn; other results retained from #902/#909 readback. See earlier addenda for hashes and source qualifications.

## Source and verification record

Compiled from immutable #916/#920/#921/#909 commits. Seven local archive SHA256/CRC checks and 192-row comparison against original #349 data were performed in this turn; 158 evaluable, 34 HOLD, maximum component-level comparison error 1.11e-16. Figure 2/3 successful CI bundles retained; Figure 1 was local only at v1 creation (superseded by #927 successful CI). No new association, causal inference, external submission, main merge or schedule change. Targeted reference list requires final bibliography verification.

## v2 evidence and verification record
- #922 base immutable commit 933712409e17a1f865dca04747f0ca0ec2150728; original source verification statements above refer to v1, not new analyses performed for v2.
- #349 artifact 14987743346 SHA256 41fc1002cf10b3ac7ab94c7af945822b73dbdd4072b04e549a28eba156f09690.
- #923 run 46578358690 artifact 15453353277 SHA256 1ced116d2e7d8e17e3d775f28c92ca661663669a3278e7c8fae2222ad6543bd6.
- #924 run 46578739278 artifact 15453024391 SHA256 980efc75fbe4dbfe33e1b58e71e5ed076cae03b4449805e95608e093f368e22b.
- #925 immutable commit e04abd64cea645c0910d11307f185b07fadc2866. Local v2 checks: three actual ZIP SHA256 and CRC verified; frequency strata counted directly from regional TSV (695/558 and 404/404); eight rs2129981 rows read from contrasts.json and both cross-ancestry contrasts recomputed. Bias thresholds read from audit JSON. No new association test beyond documented exploratory comparisons. No new CI run asserted, no independent cohort, formal coloc, main merge, external submission, or schedule changes. Supplementary artifact files remain in original source bundles; v2 manuscript is an internal draft, not a assembled submission package. Scientific HOLD.

## v3 evidence and verification record
- #926 immutable base 17beba11d8f59b5037f9a8765766f459b8feba00. #927 Figure 1 CI 46581271953 artifact 15455550989; #928 internal package CI 46581758669 artifact 15454424244. Figures 1–3 verified; v3 not yet included in package.
- #929 additional CNSR-III/STROMICS and Korean cohort qualification: no eligible independent EAS LAS source.
- #931 run 46583249562 artifact 15456086574 SHA256 004bbd5c2c6781c81727e7edc4ca4aa7b213f9c177fbb1fa236ce3d301329998.
- #932 run 46583698586 artifact 15455414496 SHA256 5cfd44e24b061ba857bfd094c5a9d7dd2e968a4128885f8541b5646e4f97a02c.
- #933 run 46584181300 artifact 15456057898 SHA256 6e9e6cfba20ebf5c7273039fce98e7ebd19d98c02364f3648a6bbe11194313ca.
- #934 run 46584681780 artifact 15457220497 SHA256 4c3412b99c48c6bb4780c7b086f845367dd8e90228eec688abba14533f9a1388. All four local archives SHA256/CRC and audit readback verified for v3.
- #935 official R parity attempts 46585110386 and 46585421164 failed before statistical analysis; source checkout/local installation recovery commit 43011e3707a6a50b60c8b1da77bb183f345bf2e5 is not yet verified. No R parity or new figure completion asserted. No main merge, schedules, external submission or new independent replication. Scientific HOLD.


## v4 evidence and verification record
- Immutable v3 commit b079acc14af59f41520ea873ac6a5b4f99f4e938; historical v3 pending and failed-run statements above describe v3 at creation, not current status.
- #935 successful run 46586332562, artifact 15456024332 SHA256 770402d3d1c766029e268ed4bee21afcca29676c0592e6819dec93ea94cecd9c; local ZIP CRC and hash rechecked; audit identifies 54 internal scenarios, 18 public default controls and actual coloc 6.0.3. Earlier run 46585738534 was also a failed parity attempt. No formal coloc.
- #937 immutable commit fe44501254db41d03ac805c4a1227358fe397175; indexed historical cohort evidence, direct PDF download/screenshot unavailable.
- #938 immutable commit 10b9a8654428fda43768bab569cd07aa73c7dce0; previous six ZIP readbacks and 158 component recomputations (max error 1.7763568394002505e-15), 34 HOLD retained. Regional source digest locally calculated, not API matched. Local main table and audit read again this turn.
- #939 immutable commit 36a89d899477fc00ef0f8ea2ad2d1d2f773d4742; targeted six additional literature identities, not systematic review or priority proof.
- Current v4 is a manuscript integration, not a new association or new CI analysis. Full v4 package, Drive backup and final bibliography/ethics/author review pending. No main merge, workflow changes, other-worker changes or external submission. Scientific HOLD.


## v5 evidence and verification record
- Immutable v4 source commit fdb74e2fdea9c963706353b4f488fe9354905b2f; #942 run 46591206718 artifact 15459755922 SHA256 9d14f787c9a6615b2c1b71bb505d562f08b16027c73e8b819c534928edfd97d1. Outer ZIP and inner 71-member archive CRC rechecked locally in v5; prior package preserved.
- #948 run 46603511033 artifact 15465705380 SHA256 9af3e0567029ceb7d91ae33cec643dadc4ab8766f48a553c838d1aa32e81d24b. #949 immutable commit b49499c48f46934839724bfeffce205426ffbecf. Local 6,400-row coverage reconstruction, 1,600 two-signal fallback/union/distinct-set counts and 800 paired outcomes recomputed for v5.
- #950 immutable commit 7c499e55c9c83edd2265d52ddd93aea9fc2e8620, proposed protocol only, no request sent or independent data acquired.
- #951 immutable commit fac465c12da6f22cdf6bc24c0ba237fadca1b368. #885/#913/#931/#933/#935 source ZIP hashes and CRC rechecked; common-key counts/weights and 54 H4 scenarios recomputed from nominal and parity TSVs; maximum ancestry-specific replay error 4.44e-16 (rounded). See #951 for pinned artifact digests. v5 is a manuscript update, not a new GWAS association, formal coloc, or independent replication. Historical evidence statements above refer to prior versions, not newly executed analyses. No main merge, new workflow, external submission or schedule change. Ethics/bibliography/author review, new package and Drive preservation pending. Scientific HOLD.


## v6 evidence and verification record
- Immutable v5 commit e304041300630205ab0c8e51424d0a2cb424c9c2, blob 8b3c8b19b11e93b63ffacbdb6ed0d9368daa087e; #954 run 46607686686 artifact 15466167621, SHA256 4376ed5785ea28e098647088c948fffb4ddddbe4ef7387a3ac4d1e977d7a3310. v6 local readback verified outer CRC, inner 19-member CRC, all 18 manifest file hashes and v5 manuscript blob. v5 remains intact.
- #955 run 46608557037 artifact 15467387092 SHA256 de3535ea56505e5cb003e109f8f8676b98bd1ae179c122a38d8d61d2465b7f74; #957 immutable commit 754f0a3bcccc07446c9ed8fde890ea08041134af. Actual local ZIP hash/CRC verified; 12,800 unique method-fit rows; scenario recovery, localization thresholds, median reported union size, paired counts, false high-PIP calls, exact MAP, configuration inclusion, off-support maxima and ten failed RSparsePro strong cells recomputed or directly read from verified archive. No new simulation or observed GWAS fit. Fixed192/158/34 unchanged; earlier verification statements refer to their original versions. No main merge, schedules, external submission, or new CI; v6 archive, Drive backup and investigator review pending. Scientific HOLD.
