# Supplementary evidence table — historical outcome reuse and fixed ancestry contrasts

Internal manuscript-ready evidence; retrospective descriptive comparison, not selective inference or independent replication. Fixed192/158/34 preserved.

## Source and methods

Historical six-outcome archive: commit 0bf646fd6f29322d17da878253f37def24c01c74, blob b34b4ae84ea4e5b0c72e3982d530a048cc9be5ca. Fixed profile: commit a83bb816a7a83e3adb1d6399a87941d2acf55a08, blob b1e62274f9b8ddea72784bee06f0215e056f9d61. Crosswalk: commit 01b6ac301a174a31aeefe4219c47ea139a2cb732, blob 2493dca19e2910b16df00f70d7e148bb5b8a1633. Original selection reconstruction PR #971. Historical source labels are component-level and not an authenticated full variant-level selection history.

The 24 retained historical representatives were crossed with four reported outcomes (96 ancestry contrasts). The archived EAS phenotype-specific P-value was numerically identical for all 74 evaluable contrasts; 22 HOLD were retained. Class counts use the existing descriptive nominal threshold. No new tests or thresholds. The source-label inclusion indicator, archive anchor P <= 1e-6 indicator, and positive archived context suggestive count agree in 96/96 rows; they are not independent evidence.

## Table A. Phenotype-stratified outcome reuse

| Phenotype / source label | Total | Evaluable | HOLD | EAS-only nominal | EUR-only nominal | Both nominal | Neither nominal | Existing maximum-variance Bonferroni P < 0.05 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| AIS / included | 10 | 7 | 3 | 4 | 0 | 3 | 0 | 0 |
| AIS / not included | 14 | 13 | 1 | 4 | 1 | 7 | 1 | 0 |
| LAS / included | 2 | 2 | 0 | 2 | 0 | 0 | 0 | 1 |
| LAS / not included | 22 | 16 | 6 | 5 | 0 | 3 | 8 | 0 |
| CES / included | 3 | 1 | 2 | 0 | 0 | 1 | 0 | 0 |
| CES / not included | 21 | 17 | 4 | 1 | 3 | 1 | 12 | 0 |
| SVS / included | 2 | 1 | 1 | 1 | 0 | 0 | 0 | 0 |
| SVS / not included | 22 | 17 | 5 | 6 | 0 | 5 | 6 | 0 |
| All / included | 17 | 11 | 6 | 7 | 0 | 4 | 0 | 1 |
| All / not included | 79 | 63 | 16 | 16 | 4 | 16 | 27 | 0 |

## Table B. Fixed rs2767060 across outcomes

| Phenotype | Historical label | Label includes outcome | EAS P | EUR P | Existing maximum-variance Bonferroni P |
|---|---|---|---:|---:|---:|
| AIS | LAS | No | 0.1193 | 0.9231 | 1 |
| CES | LAS | No | 0.2873 | 0.6706 | 1 |
| LAS | LAS | Yes | 1.38e-7 | 0.7604 | 0.0328268438176387 |
| SVS | LAS | No | 0.1361 | 0.5541 | 1 |

## Results text

Among 74 evaluable ancestry contrasts, 11 were labelled with the same phenotype in the historical selection archive and 63 were not. EAS-only nominal associations occurred in 7/11 (63.6%) and 16/63 (25.4%), respectively. The only ancestry contrast meeting the existing maximum-variance Bonferroni criterion, rs2767060 for LAS (adjusted P=0.03283), belonged to the historical outcome-included group. These are descriptive counts from overlapping, outcome-informed data; no between-stratum significance test was performed.

## Discussion text

The original BBJ/GIGASTROKE EAS six-outcome positional screen and subsequent reuse of discovery statistics limit confirmatory interpretation. The result for rs2767060 remains an exploratory conditional coefficient contrast. Neither the 192-comparison correction nor the covariance bound adjusts upstream selection. Absence of a phenotype from the historical source label does not establish independence because correlated outcomes and subsequent selection may contribute. Independent frozen LAS validation and qualified molecular colocalization remain required.

No new association, independent replication, formal coloc, manuscript submission, or scientific status promotion.
