# Manuscript v13 S23 correction and source-pinned figure status — 2026-12-02

Scientific HOLD; internal investigator review only. This is an append-only companion correction to immutable v13 blob `a4139ae7a08e3ff3c512ba6af978fa4cd3e05bef` (commit `f8e50b7ae3e7382d232a4bc5c4c72605dfce1f42`). It supersedes only the S23 dominance-count sentence; it does not change the abstract, fixed192/158/34 family, effect estimates, scientific interpretation, or original manuscript bytes.

## Corrected S23 sentence

Absolute log R exceeded absolute log F for 922/1099 SNPs; absolute log F exceeded absolute log R for 176/1099; one SNP (rs708434) was tied. A tie is defined as an absolute difference between the two absolute log factors of at most 1e-12. The tied SNP has exactly equal reported EAS/EUR SE, F=0.6505037791703221 and R=1.5372700851568288. The earlier 923/176 count classified a floating-point boundary as residual dominance. No change to the directional conclusion or other reported summary metrics is warranted by this correction.

## Evidence

- [Actual local recomputation and package verification](https://github.com/kimtk94/IS_Analysis_V3/pull/1044#issuecomment-7325918800).
- [Regional precision archive](https://github.com/kimtk94/IS_Analysis_V3/actions/runs/46578739278/artifacts/15453024391), SHA256 980efc75fbe4dbfe33e1b58e71e5ed076cae03b4449805e95608e093f368e22b.
- S24: 21,740 unique predictions, 20 groups, maximum RMSE difference 4.44e-16; S25: 7 selected rows, 5 paired Z scores, 376/504 LD cells. Source-derived, not raw discovery GWAS or independent cohorts.
- Local package SHA256 60231b16a75d6bde4bd1db7563156f15ec27ddae2e8dbcc15427878c88bcf044 (482,273 bytes), local CRC and manifest verified. GitHub/Drive storage of that package not established.

S26/S27: original annotation and GTEx response bytes not independently verified in this correction. No new association, formal colocalization, independent replication, manuscript promotion or external submission.
