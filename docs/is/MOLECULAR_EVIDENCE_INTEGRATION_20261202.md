# IS-03/04 molecular evidence integration — 2026-12-02
Scientific HOLD. Evidence audit of existing executed job logs and artifact metadata, not a new biological association, raw artifact byte readback or formal coloc. Preserve manuscript v12 (#1040), fixed192/158/34 and previous evidence. No new manuscript version on this audit.

## Exploratory GWAS fine-mapping and coronary sQTL
#1025 run 46693171023: EAS 3500, EUR 3560 SNPs; both releases converged without fallback. EAS 1 CS of 18 SNPs, rs2767060 exploratory PIP 0.273726508; EUR zero CS, rs2767060 PIP ~0.002545. #1028 run 46697154003: 8 additional EUR fits, all converged, zero CS; this is not biological absence. GWAS N omitted, external LD and comparable estimands unresolved.
#1027 run 46695498250 artifact 15514790094: EAS normalized exp(LBF) support retained 0.983593/0.701722 GWAS/QTL for CCNY-AS1 (2571 overlap, 17/18 GWAS CS, 36/44 QTL CS, QTL lead absent); 0.983572/0.901876 for CCNY (2785 overlap, 17/18 GWAS CS, 9/11 QTL CS, QTL lead retained). Both CS intersections zero. Not PP.H4.
#1030 run 46697662801 artifact 15513458826: two releases, two ancestries, 3960 planned pairs; 3060 observed, 900 missing, observed r2>=.2 zero. 30x EAS maxima CCNY-AS1 0.0021375152415508223 and CCNY 0.0010603196922284426; EUR tags EAS CS, not an EUR fine-mapped set. No causal exclusion.

## Selected immune-cell evidence
#1032 run 46710926384 artifact 15522941201: 2 files, 26572 rows, 0 fixed-target matches. #1033 run 46711912086 artifact 15523646476: 49 files, 363097 rows, 3 matches. Combined 51 selected files, 389669 rows, 3 matches, no full nominal coverage or independent tests. #1034 run 46713129395 artifact 15522197796: all 3 matches failed published nominal significance thresholds and q<0.05; cCRE overlap is positional annotation only.
| SNP | cell | nominal P | q |
|---|---|---:|---:|
| rs2767060 | NK | 0.0015964971841846798 | 0.9999697614085149 |
| rs994544 | NK | 0.006757629483794644 | 0.9999697614085149 |
| rs994544 | Plasmablast | 0.0006815405351241789 | 0.9989576336794989 |

#1035 run 46714789014 artifact 15522049191: actual selected molecular SMR table (81550 rows), NOT H4; no exact token for any of three peaks, H4 source HOLD_SOURCE_NOT_IN_FROZEN_INVENTORY. Three gene/cell entries with HEIDI>=.01 are not GWAS colocalization. Predominantly European source; no EAS molecular inference.

## Non-overlapping recovery of instrument-reference cells
#1036 run 46715308634 artifact 15521604651: original grid 216 cells, 68 observed, 148 HOLD. #1037 run 46716803339 artifact 15524816044: two previously missing instruments in 30x only, 72 planned cells all previously missing in #1036, 70 recovered, 2 HOLD. Union on original 216-cell design is 138 observed and 78 HOLD (not 138/288; repeated attempts are not distinct cells). 30x 104/108, Phase3 34/108. Counts refer to available unsigned r2, not independent observations. #1036 dosage-matrix r2 and #1037 direct-genotype r2 are retained with method labels; no signed effect alignment.
| Instrument | ancestry | 30x observed / planned | max observed r2 | method |
|---|---|---:|---:|---|
| CREM B naive 10:35218125:A:T | EAS | 18/18 | 0.002379828195442932 | direct genotype |
| CREM B naive | EUR | 17/18 | 0.007727084081400302 | direct genotype |
| CCNY-AS1 CD4 naive 10:35434176:A:T | EAS | 18/18 | 0.000959157346435005 | direct genotype |
| CCNY-AS1 CD4 naive | EUR | 17/18 | 0.008845475236242602 | direct genotype |
| CCNY-AS1 CD4 TCM 10:35412932:T:C | EAS | 18/18 | 0.0009591573464349921 | dosage matrix |
| CCNY-AS1 CD4 TCM | EUR | 16/18 | 0.010664895830785595 | dosage matrix |

All 138 observed cells across both releases have r2<0.02; EAS maxima <0.003. 30x EAS 54/54, EUR 50/54. Two direct-screen EUR HOLD cells involve rs12569879 monomorphism. No inference that other missing cells are monomorphic. No causal exclusion, mediation, or independent replication. Reference releases share samples. No causal gene promotion.

## Pending
#1031 AIDA public archive: no PR-triggered run visible from connector; push execution not adjudicated. No result credit. Formal coloc requires calibrated compatible GWAS/QTL signal inputs, coverage and cohort-compatible LD; independent LAS replication remains missing. Figure 3/S23 can use this evidence as a descriptive limitation panel after byte-level artifact verification and figure review, not a pathway diagram asserting causality. No main merge, schedule changes, external contact or submission.
