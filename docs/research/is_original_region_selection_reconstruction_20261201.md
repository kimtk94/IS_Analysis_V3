# Original 30-region selection algorithm and outcome reuse
2026-12-01 | Follow #970 and manuscript v7 (#964/#965); Scientific HOLD. No alteration of Fixed192/158/34.

## Source evidence read directly
Immutable commit 0bf646fd6f29322d17da878253f37def24c01c74:
- scripts/is/build_broad_discovery_v1.py blob 3b6ddbd40ac1242aa2d52f3da88b7fd5c79c7eb7.
- scripts/is/merge_broad_intervals.py blob 6efc2fe89c9bc14fc4e660d94cf70dd57da02515.
- docs/IS_BROAD_DISCOVERY_EVIDENCE_GATES.md blob fde48c1953f99bbbe0da0e88e8a1a21ba31951b3.
- scripts/is/audit_is_30_eas_regions_six_gwas_sources.py blob 5f605e764248a439701f852ad097096ce9a01e25.
- docs/data/is/IS_30_REGIONS_SIX_OUTCOMES_GWAS_CONTEXT_500KB.tsv blob b34b4ae84ea4e5b0c72e3982d530a048cc9be5ca. Git history reports introduction at 647a710224f60173f89ecfd342995ababc0aa0e5, 2026-10-10T18:55:31Z.
Tree returned nontruncated. The intermediate BROAD_IS_PROVISIONAL_REGIONS.tsv, CROSS_DATASET_INTERVAL_GROUPS.tsv, execution manifest and source scan manifest were not identified in that tree. No server access or original full GWAS replay. Historical documentation reports 6 scanned sources, 45 clusters (15 GWS), 30 components (7 GWS). 30/7 counts independently reproduced by grouping the archived 180 rows. 45/15 and actual historical run input file set remain historical reports rather than fresh execution.

## Algorithm recovered from code
1. Read BBJ IS canonical GRCh37 plus glob of GIGASTROKE EAS canonical GRCh37 inputs (historical record identifies AS/AIS/CES/LAS/SVS). Require valid positive P <=1 and position, EAF in (0,1) if present. Exclude INFO <.7 and MAF <.01 when available; missing INFO/EAF are allowed. No assurance of observed variant-level QC when absent. Retain autosomal P<=1e-6, classify P<=5e-8 as GWS.
2. Within dataset, phenotype, chromosome, sort positions; split when adjacent retained SNPs are separated by >1,000,000 bp. Each cluster's lead is minimum P. Distance chains can exceed 1 Mb; not LD-independent.
3. Across sources, merge overlapping closed coordinate intervals per chromosome (not 1 Mb gap merge or flanked windows). Select the minimum source-lead P in each component; assign IDs in chromosome/start order. has_gws denotes any member source cluster classified GWS.
4. Separately audit each component with +/-500 kb context across six source GWAS, retaining exact coordinate/unordered-allele source representative and separately computed contextual best P. The flank does not define the initial selection.
5. Of 30 historical source representatives, 28 recovered in EAS AIS; 4 palindromic withheld, 2 missing, 24 nonpalindromic retained (#970). 28/28 recovered keys match original source representative. Fixed24 extension 192 comparisons; 158 evaluable, 34 HOLD. Not LD-pruned or independent.

## Actual G0014 outcome reuse
All six archived rows share source representative GRCh37 10:36122291:C:T, original phenotype LAS, component_has_GWS=0. Reported EAS LAS P=1.38e-7 equals contextual minimum; 12 valid contextual P<1e-6 and 0 P<5e-8. Other five archived contexts have zero P<1e-6. Exact source lead P: BBJ IS .624664955982498; EAS AS .1264; AIS .1193; CES .2873; SVS .1361. These are existing data, not six new tests. Thus outcome-informed discovery directly includes LAS and the anchor's same-release LAS association. No claim that new comparison is independent of selection; EUR was not part of the documented original six-source screen, but the selected EAS component enters the contrast and later research selection history remains relevant. Bonferroni across 192 and a covariance bound do not adjust the upstream selection event. No valid selective P-value or winner's curse correction computed.

## Manuscript amendment
Replace generic 'historically EAS-selected' with 'historical source-region representatives derived from an outcome-informed BBJ/GIGASTROKE EAS six-outcome positional screen, with recoverable EAS AIS statistics'. State missing QC, 1 Mb adjacency rule, overlap merge, minimum-P lead, 45/30 historical counts, 24/4/2 filter and same-release reuse; distinguish historical records from current reproduction. The rs2767060 EAS–EUR LAS conditional coefficient contrast is an exploratory retrospective sensitivity result, not independent discovery, confirmatory interaction or selection-adjusted inference.

## Decision / next
No repeated full GWAS scan merely to recreate historical counts; obtain authoritative intermediate artifacts only if needed to resolve membership and exact input hashes. Do not attempt a simplistic truncated-normal correction from a single AIS or LAS threshold: selection involved six outcomes, spatial clustering, lead ranking, missingness and later reporting; joint covariance unavailable. A new independent frozen selection/validation design would be materially more valuable; retain #950 independent association vs contrast distinction. Candidate sources #967 and molecular blockers #968/#969 remain HOLD. Next integrate #967–970 and this result into v8 (preserve v7) and revise reviewer answer on selection. No new association, formal coloc, replication, CI, Drive backup, main merge, schedule change, external contact or other worker path edits.
