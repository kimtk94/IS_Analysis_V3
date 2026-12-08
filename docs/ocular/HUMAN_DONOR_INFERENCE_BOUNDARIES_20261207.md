# Human donor inference boundaries — 2026-12-07
Scope: newly executed arithmetic on archived aggregates and theoretical exact-test resolution, not an expression refit, new gene selection, or independent replication.

Source: HUMAN_DONOR_SENSITIVITY_20261206.json at commit 2b91fa2ca65fc93bc56b7a071b6e1f6f491c441b, blob c29930eae9393a2481678739b54d8b6ae6184fee. Fixed lists and pseudocounts unchanged.

## Simultaneous descriptive interval robustness
For three sets of sizes a,b,c within fixed universe N, max(0,a+b+c-2N) <= intersection size <= min(a,b,c). This gives bounds, not exact membership, on nominal descriptive intervals excluding zero in the QL direction under all three pseudocounts.

| Set | N | c=.1 | c=1 | c=10 | Intersection lower | Upper |
|---|---:|---:|---:|---:|---:|---:|
| fixed1438 | 1438 | 1377 | 1371 | 1301 | 1173 | 1301 |
| fixed572 | 572 | 520 | 514 | 455 | 345 | 455 |

All genes in these two sets already retain direction in all 24 descriptive LODO combinations; that does not imply all intervals exclude zero. Interval bounds are not adjusted for selection or multiplicity; no per-gene claim or new 105-gene identity.

## Exact-test resolution, theoretical
Eight paired donor differences: 2^8=256 sign-flip assignments, minimum conventional two-sided absolute-statistic p=2/256 under a symmetric null and no ties at the extreme. Four versus four donor-label assignments: choose(8,4)=70; minimum p=2/70 for a symmetric absolute contrast under exchangeability, not a randomized responder allocation. Ties can raise these floors. Neither test has been run on expression data.

At BH q=.05 and a family size m, any step-up rejection requires some rank k >= ceil(m*p_min/.05), a necessary condition only, not sufficient. 
| m | sign-flip | label permutation |
|---:|---:|---:|
|17420|2722|9955|
|1438|225|822|
|572|90|327|
|241|38|138|
|82|13|47|
|21|4|12|
|16|3|10|

Do not replace original edgeR QL inference, change thresholds, or construct new families after examining results. A prospectively defined donor-level panel score is more appropriate for a targeted sensitivity check than genome-wide exact-test significance at n=8. Responder labels are observational; exchangeability may be violated. Keep negative interaction finding, Scientific HOLD, Draft PR #1051, no merge.
