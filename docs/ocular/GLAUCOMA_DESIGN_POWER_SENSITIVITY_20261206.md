# Glaucoma design sensitivity — 2026-12-06

Scope: theoretical operating characteristics, not observed expression, independent replication, edgeR QL power or a revised significance threshold.

Exact two-sided sign test with independent non-tied donor signs and hypothetical concordance probability 0.8. Alpha 0.025 is a conservative sufficient per-panel threshold for the two-test Holm family, not the exact joint family power.

| n | minimum positive concordance | power |
|---:|---:|---:|
|5|unattainable|0|
|8|8|0.1677747200000001|
|12|11|0.2748781076480002|
|16|13|0.5981345734000642|
|24|18|0.8110710651463476|
|40|28|0.9567583776351546|

First n attaining 80% power at hypothetical concordance probabilities .7/.8/.9: 58/24/13 respectively. Exact power is discrete and not monotone at every n. No actual concordance probability estimated.

Interaction approximation: independent normally distributed donor-level treatment differences, common variance, two-sided pooled t test at nominal alpha .05. Required standardized difference for 80% power, group sizes 4/6/8/12/16/20: 2.380754/1.795541/1.506634/1.196812/1.023664/0.909129. Calculated by integrating conditional normal rejection probability over chi-square variance distribution. This is not edgeR power, BH-adjusted power or evidence of equivalence.

Local executed JSON SHA256: 0ae9458b16ba6634288c00f4d244a10c35142230399ed3c9903dba88a5ac23c5.
Local Python SHA256: 19ad16d5cb7d95c054171ee4275b63f6a89e5c69ab781c5a76225ce309d847de.
Only this summary is being committed; local code/JSON hashes do not certify a Git copy of those files.

Rat PRJNA1416612: ENA filereport retrieval unavailable; no run count or matrix. PMC13019496 supplement inventory lists one PDF and two ZIPs of cytometry and immunoblot files, not a dedicated count-matrix archive. RNA-seq replicate design unresolved. Do not automatically repeat failed retrieval, change fixed panels, infer independent replication, or promote scientific status.

Scientific HOLD retained. No main merge.
