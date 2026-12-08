# Integrated manuscript Results and evidence register (2026-12-01)

Status: exploratory secondary analysis; independent LAS replication and formal colocalization HOLD. Supersedes no data or previous drafts. Integrates #902, #909, #911–#915 with actual archived result readback. Fixed family 192, evaluable 158.

## Proposed title
Reported genetic effect heterogeneity across ischemic stroke subtypes and ancestries: a retrospective regional analysis of linkage disequilibrium compatibility and molecular QTL evidence

## Abstract (provisional)
Background: Ancestry and subtype differences in marginal GWAS coefficients do not necessarily imply different causal biology.
Methods: We retrospectively compared 24 historically EAS-selected regional markers using eight ancestry/subtype summary datasets and a fixed 192-contrast family. We bounded contrast variance using reported SEs, assessed shared-effect tagging compatibility across two external LD reference releases, and reviewed regional molecular QTL and published fine-mapping evidence.
Results: 158 contrasts were evaluable; 11 passed Bonferroni under zero covariance and four under the maximum-variance bound. The reported rs2767060 LAS coefficient differed by 0.3672 (EAS minus EUR; adjusted P=0.03283). Five regional candidate variants met three descriptive held-out coefficient bands in both reference releases under a simplified shared-effect model. Neither evaluated coronary splicing credible set supported a strong observed anchor LD relationship. No matching published chromosome 10 LAS credible-set entry was identified.
Conclusions: The results motivate testing ancestry-dependent tagging and effect heterogeneity, but do not establish causal differences, a causal gene, or independent LAS replication.

## Results 1: fixed effect contrasts
170/192 marker-study cells observed; 158/192 comparisons evaluable; 34 not evaluable. Selection was retrospective and EAS-based. The original correction denominator remains 192. Under unknown correlation, Var(b1-b2) <= (SE1+SE2)^2 conditional on comparable reported scales and valid SEs. The ordinary and simultaneous intervals below differ. For the latter use z=3.651792105371016 = Phi^-1(1-0.05/(2*192)), with SE bound recovered from exact archived ordinary intervals divided by 2*1.959964. Simultaneous coverage is conditional on fixed-family normal approximation and is not selection-adjusted.

| Marker | Contrast | Delta beta | Ordinary 95% CI | Bonferroni simultaneous interval | Adjusted P |
|---|---|---:|---|---|---:|
| rs2129981 | EUR SVS−CES | -0.2983 | [-0.402178,-0.194422] | [-0.491845,-0.104755] | 3.494253e-6 |
| rs2129981 | EAS SVS−CES | -0.3118 | [-0.444882,-0.178718] | [-0.559757,-0.063843] | 8.427249e-4 |
| rs2767060 | EAS−EUR LAS | 0.3672 | [0.175712,0.558688] | [0.010420,0.723980] | 0.03282684 |
| rs7203740 | EAS SVS−CES | -0.2945 | [-0.451101,-0.137899] | [-0.586278,-0.002722] | 0.04376333 |

These are reported coefficient contrasts, not direct case-case odds ratios, confirmatory ancestry interactions or a new genome-wide discovery. For rs2767060 T/C, EAS beta/SE/EAF=0.3582/0.0680/0.0596; EUR=-0.0090/0.0297/0.1603. Frequency and precision differ; neither demonstrates causal explanation. Component table and external source raw coefficients remain in #909.

## Results 2: LD compatibility
In the two prespecified coronary event regions, ancestry-matched external LD reduced residual RMS in 12/12 comparisons (33.905–42.033%; 2281/2470 variants). Under one approximate equal per-allele effect calibrated to EAS rs2767060, 1087 candidate variants per release yielded 253 stable calibrations each (252 shared), 71/69 EUR anchor band matches and 7/5 all-three descriptive band matches. Five shared all-three matches: rs10827532, rs12251391, rs34796844, rs4534521, rs606623. This is not a ranking, posterior, calibrated test or independent validation. rs2767060 and Phase3-only rs2767061 failed EUR-anchor compatibility; rs994544 weak calibration HOLD. Both reference releases share samples and are not independent replications.

## Results 3: molecular evidence and formal coloc
QTD000140: 55 distinct event-specific CS variants, 45 retained in common LD. Event clu_48285_- (ENSG00000271335): 36/44 retained, marginal PIP-sum fraction 0.704496, highest PIP variant missing. Event clu_22991_+ (ENSG00000108100): 9/11 retained, fraction 0.925303, highest PIP retained. Across 180 observed anchor–CS comparisons (40 missing), max r2 0.012684. Neither fixed lead rs2767060 nor rs994544 is a member. In both events normalized exp(LBF1) 95% sets exactly match published sets (44/44 and 11/11), unlike the nine other columns. This is an empirical correspondence, not authoritative export index or PIP/PP.H4 reconstruction.
FZD8 direct rs2767060 eQTL P>=0.05 in five observed tissues; two subset-selected eQTL leads have LAS P>=0.1528 and reference r2<=0.006649 to anchors. UKB-PPP FZD8 assay identified, no exact significant-list signal or qualified instrument; nominal pQTL unavailable. No causal exclusion.
Published GIGASTROKE Tables 17/18 comprise 1510 EUR and 364 EAS variant entries; LAS entries 25/0, all EUR ABO chr9. No chr10 LAS entry or three frozen anchor rsIDs in these tables. Full regional GWAS-side signal LBF, suitable cohort LD and coverage not established; no formal PP.H4.

## Results 4: external evidence
Spanish EUR LAA: 521 cases/5588 controls, 3/3 exact anchor keys, reported raw P 0.430869–0.777401, linear-regression scale, independence unresolved. EOSC six coordinate candidates not harmonized due to source scale/allele/overlap gaps. Public source review did not identify an eligible independent EAS LAS dataset. No pooled effect, no claim of replication failure from nonsignificance, no AIS/ICAS/ICAD or proxy promotion.

## Figure/table plan
Main Fig 1: all four conservative contrast estimates with ordinary and Bonferroni simultaneous intervals; explicitly selected display from the fixed family, full 192 rows in supplement. Main Fig 2: regional association/reference LD, then shared-effect compatibility counts and retained common candidates. Main Table 1: eight component coefficients and EAF (#909). Main Table 2: event-specific evidence and explicit HOLDs. Supplement: full contrast family incl. missing, Z-LD 12 comparisons, 20 LBF-column comparisons, external raw rows and published fine-map inventory. Do not imply five candidates are causal.

## Reviewer question matrix
| Question | Evidence-bound response | Remaining limitation |
|---|---|---|
| Is the LAS contrast significant after multiple testing? | Adjusted P=.03283, simultaneous interval [0.010420,0.723980] conditional on model | EAS-based selection and estimand heterogeneity |
| Why not infer an ancestry interaction? | Retrospective reported-effect contrasts, covariance bound | Comparable ascertainment, design and selection-adjusted independent data |
| Does LD explain the difference? | Five shared compatible candidates; 12/12 lower RMS | External reference uncertainty, no causal fraction or inference |
| Why no formal coloc? | QTL LBF empirical match but GWAS chr10 LAS published signal absent | Regional signal LBF and cohort LD, missing CS coverage |
| Why not call FZD8 causal? | Assay/eQTL evidence limited, no qualifying instrument | Full nominal data, independent assay |
| Is the result replicated? | External raw rows and cohort eligibility review | No independent EAS LAS summary statistics |
| What is novel? | Conditional frozen-marker contrast and cross-release tagging diagnostics | Systematic competitor review not completed; no first-ever claim |

## Evidence register
#349 / run 45534891070 / artifact 14987743346; #894 / 46554938758 / 15443575310; #895 / 46556314935 / 15442219036; #896 / 46557033582 / 15443672805; #900 / 46558273637 / 15443599949; #908 / 46562981543 / 15447021083; #911 / 46564668656 / 15446743953; #913 / 46573638004 / 15451576496; #914 / 46574212096 / 15452386124. First, LD RMS, coverage, tagging, LBF reconstruction and published fine-map archives re-read locally in this turn; other results retained from #902/#909 readback. See earlier addenda for hashes and source qualifications.

No new association tests, new GWAS, causal claims, external submission, main merge or schedule change. Stop repeated retrieval unless new eligible data emerge.
