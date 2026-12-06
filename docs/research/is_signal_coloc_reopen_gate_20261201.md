# Signal-level colocalization: asymmetric input eligibility and stop rule
2026-12-01. Scientific HOLD. Follow #999 (run 46658784593, artifact 15493721763), #932/#933, #941/#946/#955, #968/#988/#990. No new posterior or observed model fit.

## New source-level interpretation of the overlap gate
The official coloc source pinned at commit 27776b1bb14e19d1542798ac7477fa378fc2fc0d, R/susie.R blob 142458c5582f27c72e295ce5acdbe9773aab0c64, lines 16–41 and 259–299, defines the overlap of named SNPs and evaluates the fraction of non-null signal support covered on EACH side, default overlap.min=0.5. Under scalar equal SNP priors the conditional non-null fraction is the normalized exp(LBF) fraction. The default is a software screening threshold, not proof of sufficient regional coverage or validity.
Source https://github.com/chr1swallace/coloc/blob/27776b1bb14e19d1542798ac7477fa378fc2fc0d/R/susie.R and https://chr1swallace.github.io/coloc/reference/coloc.bf_bf.html

## Actual archived QTL-only pre-screen
Local readback of artifact 15437253593, 449429 bytes, SHA256 4cca8489e90ae46dc893e16cd001712a6ac3553e9e49c47bffb25cf24196e5a0, ZIP CRC PASS, 24236 event-study rows. Strict coordinate/allele matched rows only, no literal candidates added. The following fractions were recomputed using stable normalized exp(LBF1) over the full archived event universe. This reuses the earlier descriptive coverage metric for a new source-defined threshold interpretation; it does not execute coloc.
| Event | GWAS | Strict matched | Event variants | QTL-side conditional support fraction | QTL-side 0.5 pre-screen | Top LBF variant present |
|---|---|---:|---:|---:|---|---|
| CCNY-AS1 | EAS LAS | 2586 | 5899 | 0.7017454197 | PASS | No |
| CCNY-AS1 | EUR LAS | 3076 | 5899 | 0.7013082254 | PASS | No |
| CCNY | EAS LAS | 2802 | 6219 | 0.9018763466 | PASS | Yes |
| CCNY | EUR LAS | 3231 | 6219 | 0.9015500774 | PASS | Yes |

4/4 satisfy the QTL-only default numerical pre-screen on the archived strict GWAS-matched universe; 0/4 have qualified GWAS signal-LBF inputs or verified reciprocal overlap. A future fine-mapping variant intersection may be smaller and must be recalculated using the actual named signal LBF inputs. CCNY-AS1 top indel chr10_35328722_A_AG is absent in both archived strict GWAS sets; it is not rescued by 0.5 overlap. CCNY top chr10_35580043_T_C is retained. No imputation or proxy substitution. Do not label the fractions PP.H4.

## Decision and stop conditions
* #968 derivative inventory: no returned chr10 LAS credible sets; no proof of global absence.
* #946 Phase3/30x overlap 3500/3560 variants; external LD not source-cohort LD. #988 UKB HapMap3+ lacks rs2767060. #990 HGDP four anchors, not regional matrix.
* #941 RSparsePro technical input compatibility does not qualify inference; SuSiEx sample size/coverage HOLD. #955 synthetic comparator coverage vs localization tradeoff and RSparsePro recovery failure; no observed LAS fitting. Do not repeatedly tune the same simulation.
* Prefer newly released original LAS signal-specific named LBFs with variant universe, allele/build, signal definition and model provenance. Alternatively, require defensible ancestry/source-compatible regional LD, model-appropriate GWAS N/estimand and prospectively qualified method before observed fitting. No inferred N.
* On reopening calculate actual reciprocal support, coverage of lead and credible-set variants, missingness sensitivity, prior grid and report failed pairs as NA. Do not disable trimming or pre-intersect before evaluating support.
* Current result: QTL source-index convention supported; QTL-side numerical overlap pre-screen supported; GWAS signal availability, actual two-sided overlap, formal PP.H4, selection-adjusted inference and independent replication remain HOLD. Fixed192/158/34 and v10 immutable. No new association, source request, external submission, main merge or schedule change.
