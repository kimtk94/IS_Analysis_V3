# External LAA comparison: evidence-bound Results addendum (2026-12-01)

Scientific status: exploratory; independent EAS LAS replication HOLD. This supplements #902, not a replacement. Fixed192/158 unchanged. No new association tests.

## Table 1. Component coefficients of the four conservative Fixed192 contrasts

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

## Table 2. Spanish EUR both-sex TOAST LAA: exact-key source rows

Cárcel-Márquez et al., DOI 10.1161/STROKEAHA.124.047833. 521 cases, 5588 controls. GRCh37; reported A1 effect allele, linear regression coefficient (not log-OR). Full member scan 6,948,822 rows; 3/3 frozen rsID/coordinate/allele-pair matches. Cohort independence not established.

| SNP | GRCh37 pos | A1/A2 | AF1 | Raw beta | Raw SE | Raw P |
|---|---:|---|---:|---:|---:|---:|
| rs2767061 | 36121912 | G/A | 0.162793 | 0.00155581 | 0.00550327 | 0.777401 |
| rs2767060 | 36122291 | T/C | 0.161238 | 0.00206547 | 0.00552782 | 0.708665 |
| rs994544 | 36399664 | A/G | 0.261172 | -0.00365047 | 0.00463431 | 0.430869 |

For rs2767060, the reported T-allele frequency in Spanish EUR (0.161238) is close to GIGASTROKE EUR LAS (0.1603); no comparable effect-size estimate can be constructed without a justified common estimand. Source P values are descriptive; absence of nominal significance does not establish an absent effect or replication failure in an equivalence-testing sense.

## Table 3. EOSC LAA source coordinate candidates (not harmonised)

Jaworek et al., DOI 10.1212/WNL.0000000000201006. Build and effect-allele definition remain unconfirmed. EUR full coordinate scan; trans-ancestry scan incomplete; mixed ancestry is not EAS. Reported OR_se not assumed to be log-OR SE. No CI/Z-implied SE substitution.

| Ancestry | Candidate rsID | Reported ref/other | Raw OR | Raw OR_se | Raw P | Pair match |
|---|---|---|---:|---:|---:|---|
| EUR | rs2767061 | G/A | 0.982293 | 0.080363 | 0.841189 | yes |
| EUR | rs2767060 | T/C | 0.946518 | 0.07916 | 0.547359 | yes |
| EUR | rs994544 | A/A | 1.097460 | 0.073819 | 0.197265 | no |
| trans-ancestry | rs2767061 | G/A | 1.068278 | 0.068191 | 0.332766 | yes |
| trans-ancestry | rs2767060 | T/C | 1.071798 | 0.069008 | 0.313709 | yes |
| trans-ancestry | rs994544 | G/A | 0.982299 | 0.053374 | 0.755910 | yes |

## Manuscript-ready Results (exploratory)

The T allele at rs2767060 showed a larger reported LAS coefficient in the EAS than in the EUR GIGASTROKE summary data (0.3582 versus -0.0090; conservative Bonferroni-adjusted contrast P=0.03283). Reported T-allele frequencies were 0.0596 and 0.1603, respectively. A Spanish EUR LAA dataset contained all three prespecified chromosome 10 anchors, none of which showed nominal association (reported P=0.430869–0.777401). The Spanish source used linear regression, and independence from discovery was not established. EOSC coordinate candidates were additionally recovered but were not eligible for harmonised replication due to unresolved effect orientation, source scale, and overlap. These observations do not establish ancestry-specific causality, equivalent null effects, or independent EAS replication.

## Evidence and reproducibility

Three actual downloaded archives inspected locally with ZIP CRC test and JSON readback (not synthetic):
- #349 run 45534891070 artifact 14987743346; ZIP SHA256 41fc1002cf10b3ac7ab94c7af945822b73dbdd4072b04e549a28eba156f09690.
- #906 run 46560445231 artifact 15444992893; ZIP SHA256 c84224de92fcdc8badd37e8aded1e60a3b476b2a0d9f99e276708c6296c89d53.
- #908 run 46562981543 artifact 15447021083; ZIP SHA256 d3a5cc5967a3116ea2e2a1696515010124f47280b8f3f95ae6594998409e6436.

Prioritize an independent EAS clinically adjudicated LAS/LAA case-control GWAS with compatible estimand, exact variant key, effect allele, and overlap audit. No additional EUR source search without new information. No pooled effect, formal coloc, independent replication, main merge or schedule changes.
