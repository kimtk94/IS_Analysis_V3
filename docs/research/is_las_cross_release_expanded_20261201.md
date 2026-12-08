# Expanded ancestry-specific LAS reference LD: cross-release readback
2026-12-01. Fixed192/158/34 HOLD unchanged; no new association or model fitting.

## Verified sources and execution
- #944 run 46592803534 / artifact 15460741507 / SHA256 07ff69b1de7fdd4737d72c4501f9870402b89c92f1b0ef7c8b0bb29184c098ef.
- #945 recovery commit 2eb2ba61920a58d430b5d687957fb0fe47b536f2 / run 46600128140 / artifact 15462953783 / SHA256 b1f3ed7d1442256cda432b3cef8a429f45befdc944db5424f19df7560725dd49. Prior run 46599823482 failed before analysis due to reserved-keyword module import; recovery succeeded.
- Actual local two ZIP SHA256/CRC, internal order and matrix hashes, finite symmetric unit-diagonal matrices and identical GWAS statistics/alleles for common keys checked. Phase3 unique positive chain mapping 4426/4426; historical 1094 submatrix parity max errors 2.043e-14 EAS, 2.265e-14 EUR (CI). Reference sample counts 504/503; rank 503/502, not cohort GWAS N.
- Phase3 archive uploaded to existing research Drive folder and file size/parent metadata readback verified; Drive byte hash not rechecked.

## Coverage
| Population | Strict GWAS | Phase3 | 30x | Common | Phase3 only | 30x only | Either |
|---|---:|---:|---:|---:|---:|---:|---:|
| EAS | 3528 | 3515 | 3513 | 3500 | 15 | 13 | 3528 |
| EUR | 3602 | 3575 | 3585 | 3560 | 15 | 25 | 3600 |
Either means availability in at least one separate matrix, not a merged LD matrix. Phase3 top10 retained 10/10 EAS, 9/10 EUR; rs962836 EUR P=.005559 absent from Phase3, retained in 30x. 30x top10 retained 10/10 both. Phase3 EAS rs2767061 P=2.4e-6 recovered, signed r with rs2767060 .9624835524; rs9418151 P=3.169e-6 30x only, r .8302647464. EUR lead rs875656 retained in both; signed r with rs2767060 .2384074151/.2345095482, with rs994544 -.0993214568/-.0936776771. EAS anchor/rs994544 r -.0398181873/-.0386310173. All LD oriented to GWAS effects, not a causal test.

## Actual local common-key pair comparison
| Population | Unique off-diagonal pairs | Median abs delta r | 95th percentile abs delta r | RMS delta r | Max abs delta r | abs delta r>.1 | r2>=.8 classification discordant |
|---|---:|---:|---:|---:|---:|---:|---:|
| EAS | 6123250 | 0 | .01128229162 | .00579170665 | .28744268614 | 563 | 619 |
| EUR | 6335020 | 0 | .00791832352 | .00430912841 | .50160643710 | 480 | 661 |
High-r2 pair counts Phase3/30x: EAS 91208/90963, EUR 92188/91973. Largest differences EAS rs149522006/rs137964801 r .7125573/1.0; EUR rs11009749/rs12765938 r .3397843/-.1618221. These are correlated pairwise descriptive statistics, not independent significance tests. No individual genotypes exported.

## Decision and next
Technical input progress: reference coverage no longer the main obstacle for strict SNP set. Both references use overlapping 1000G people, neither cohort-matched. No pooled or spliced matrix, no guarantee all causal variants present, no posterior or calibrated fine-mapping claim. Preregister a prospective computational sensitivity protocol (not retrospective selection correction) for RSparsePro using pinned official revision, synthetic null and spike simulations with fixed seeds/parameters, separate full eligible sets and matched common-key matrices, and distinct convergence/coverage gates before interpreting real outputs. Keep original Fixed192 and scientific HOLD, no new association, formal coloc or replication. No main merge, schedules or external submission. Local pair comparison only; no new CI run for this document.