# Evidence-bound Results and Discussion addendum — 2026-12-01

Status: exploratory; no causal gene, formal colocalization or independent replication established. Preserve Fixed192/158. This is a new addendum, not a replacement of earlier manuscript drafts.

## Results

Of 192 planned reported-effect contrasts across 24 historically EAS-selected regional representatives, 158 were evaluable (170/192 marker-study cells observed). Eleven contrasts survived Bonferroni correction under zero covariance and four survived the maximal-variance covariance bound. The four contrasts are listed below. These are conditional comparisons of reported coefficients, not confirmatory ancestry interactions or independent subtype association tests.

| Marker | Contrast | Delta beta | Ordinary 95% CI, maximal variance | Bonferroni P, maximal variance |
|---|---|---:|---|---:|
| rs2129981 | EUR SVS minus CES | -0.2983 | -0.402178 to -0.194422 | 3.494253e-6 |
| rs2129981 | EAS SVS minus CES | -0.3118 | -0.444882 to -0.178718 | 8.427249e-4 |
| rs2767060 | EAS LAS minus EUR LAS | 0.3672 | 0.175712 to 0.558688 | 0.03282684 |
| rs7203740 | EAS SVS minus CES | -0.2945 | -0.451101 to -0.137899 | 0.04376333 |

Across two fixed coronary artery splicing QTL regions, ancestry-matched external LD reference matrices reduced regularized Z–LD residual RMS in all 12 paired comparisons (2,281 and 2,470 eligible variants; reductions 33.9–42.0% across three fixed regularization values). This is a descriptive compatibility finding, not proof that LD explains cross-ancestry differences.

Of 55 distinct event-specific credible-set variants, 45 were eligible for common-reference LD. Across 180 observed anchor–credible-set comparisons (40 missing), maximum r² was 0.012684. Neither rs2767060 nor rs994544 was a member of the two reported credible sets. The data do not support a strong LD proxy relationship with the evaluated coronary splicing signals. Missing CS variants and other signals remain unresolved.

Five observed direct FZD8 eQTL coefficients for rs2767060 had source P ≥ 0.05 (0.150742, 0.98125, 0.398933, 0.591122, 0.917158). Two previously reported FZD8 common-subset arterial eQTL leads, rs315576 and rs141966476, had LAS P ≥ 0.1528 in both ancestry summaries; all eight reference-LD comparisons to the two fixed anchors had r² ≤ 0.006649. These leads were selected from the available subset and are not necessarily full-cis leads.

The UKB-PPP supplementary workbook (DOI 10.1038/s41586-023-06592-6) contains exact assay FZD8:Q9H461:OID30818:v1. The complete 30-table exact-cell inventory identified the assay in ST3 (assay metadata), ST5 and ST7 (non-genetic association tables); none in ST9–11 (published significant pQTL lists, P < 1.7e-11) or ST16 (reported independent signals/credible sets). ST3 reports 68.778529% below LOD, median CV 8.04619%, and 0% data failing QC. No absence of nominal genetic effects, non-measurement or proof of an assay-specific detection failure is inferred. No qualified pQTL instrument was recovered from these tables.

## Discussion and claim boundaries

The principal result is a conditional, exploratory cross-ancestry and subtype effect-contrast analysis. The study is not an independent replication of GIGASTROKE. The maximal covariance variance bound is valid for the contrast conditional on the reported SEs and comparable scales; it does not solve selection bias, phenotype/ascertainment differences, unequal power, LD dependence or model/estimand heterogeneity. Ordinary CIs above are not simultaneous Bonferroni CIs.

Molecular findings should be reported as limited support for the evaluated candidate mechanisms, not as biological exclusion of CCNY, CCNY-AS1 or FZD8. The two coronary source PIP sums retained on common LD are 0.879429/0.950424 (CCNY) and 0.714339/1.013972 (historical RP11-324I22.4 / CCNY-AS1 candidate); marginal PIP sums are not normalized signal mass. Do not identify the causal gene, infer signal-index mapping, or report PP.H4 before the appropriate allele, coverage, LD and model gates are met. Five FZD8 eQTL coefficients are not independent cohorts; no meta-analysis was performed. UKB-PPP significant-list absence is not a null association test; full nominal summary data and independent pQTL assays remain unqualified.

## Evidence index

| Claim | PR / run / artifact |
|---|---|
| Fixed192/158 and four contrasts | #349 / 45534891070 / 14987743346; job 138952626268 |
| Expanded LD compatibility | #894 / 46554938758 / 15443575310 |
| Exact CS coverage | #895 / 46556314935 / 15442219036 |
| Anchor-CS LD | #896 / 46557033582 / 15443672805 |
| FZD8 direct eQTL | #711 / 46348610861 / 15344843146; #803 / 46377252477 / 15357420248 |
| FZD8 arterial lead | #898 / 46557406777 / 15443408746 |
| FZD8 assay exact-cell inventory | #900 / 46558273637 / 15443599949; archive SHA256 fa6fd94942002b207842b8c0f93ee76a82273c6d23da8821936ceb15c568f082 |

## Next decision

Pause repeated FZD8 significant-list lookups. Reopen only on a qualified new nominal pQTL source or independent assay. Prioritize independent clinical LAS case-control replication, with exact effect allele and ancestry, phenotype, estimand and overlap evidence; proxy ICAD, AIS and case-case studies must be labeled separately. No external contact, submission, main merge or schedule modification.
