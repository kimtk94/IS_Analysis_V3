# IS fixed 192 contrasts: multiplicity headroom audit (2026-11-29)

Status: VERIFIED_AGGREGATE_READBACK_ONLY; scientific validation remains HOLD_EXTERNAL_SUBTYPE_DATA. Original discovery family remains 192; no change to hypothesis definitions or alpha. This retrospective diagnostic is not an alternative significance rule, a new analysis family, or a replication. No main merge or changes to existing PRs/schedules.

## Evidence verified in this audit
- Original Actions run 45534891070, job 138952626268: actual aggregate JSON stdout read directly.
- Frozen archive commit dea5733170cebab70946721e4d599ddff91c13bd, docs/publication/evidence/is_fixed24_subtype_contrasts_20261125.json, Git blob e505329c7325c9778088ad426a635a57c4748c3b.
- Parsed the single complete stdout JSON object and recursively compared all keys, arrays and values against the archive result. Exact aggregate parity PASS (not raw source or full artifact parity).
- 192 planned comparisons, 170 matched marker-study cells, 158 evaluable comparisons, 34 missing; 11 hits at zero covariance and four at maximum variance. Missingness retained in original denominator.

## Retrospective Bonferroni sensitivity
For each previously significant result, max family size is ceil(0.05 / unadjusted p)-1, using strict adjusted p < 0.05. Counts at enlarged family sizes only describe survival of already reported hits; because the enlarged family is hypothetical, no assertion is made about other tests. The 192 family remains unchanged.

|Hypothetical family size|Original zero-covariance hits surviving|Original maximum-variance hits surviving|
|---:|---:|---:|
|192|11|4|
|240|10|3|
|288|10|3|
|384|10|2|
|768|8|2|
|1920|7|2|

|Marker|Comparison|Maximum-variance nominal p|Largest hypothetical family retaining adjusted p < 0.05|
|---|---|---:|---:|
|rs2129981|EUR_SVS vs EUR_CES|1.819923688586763e-8|2747367|
|rs2129981|EAS_SVS vs EAS_CES|4.389192157025493e-6|11391|
|rs2767060|EAS_LAS vs EUR_LAS|0.0001709731448835349|292|
|rs7203740|EAS_SVS vs EAS_CES|0.00022793402916176673|219|

## Interpretation and next gates
- rs2767060 is the ancestry-specific LAS replication priority, but is sensitive to broader multiplicity. rs2129981 is a stronger numerical subtype contrast in both ancestries, not an independent replication or a direct case-case estimate. rs7203740 is borderline.
- Historical EAS selection, shared controls, comparability of reported effect scales and project-wide multiplicity remain unresolved; variance bound cannot repair these. No post-hoc family reduction or effect threshold change.
- External LAS response contract run 46140883293 job 140966320327 stdout confirmed zero eligible of 48 cells, zero paired markers, 13 synthetic contract checks. No external cohort evidence or new gene causal claim.
- Existing independent 192 reconstruction workflow is a separate gate; its completion not established by this audit. Preserve #362/#363 and existing frozen family. Obtain governance-approved external LAS aggregate data, document ancestry/cohort overlap and TOAST definitions, and test frozen family only under the reviewed protocol.
