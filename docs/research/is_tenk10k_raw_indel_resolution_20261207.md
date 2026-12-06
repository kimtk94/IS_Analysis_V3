# TenK10K indel coverage resolution — internal evidence, 2026-12-07

Scientific HOLD. This is a source-coverage result, not an independently replicated LAS association or qualified colocalization. Fixed 192/158/34 and the historical 1,099-marker regional panel are unchanged.

## Actual execution
Run [47698704494](https://github.com/kimtk94/IS_Analysis_V3/actions/runs/47698704494), source commit `436e1733c920581126da8f571cbfc80c86915bfa`: all three jobs completed successfully. The official pinned UCSC hg19/hg38 chr10 FASTAs and hg19-to-hg38 chain verified 66/66 distinct length-changing QTL variants in contiguous identical ±100 bp reference contexts. Local readback verified each reference sequence digest, REF, edited sequence, context coordinates, both scan context hashes, and the exact same 66 markers in each scan. All target reference coordinates mapped by the observed +288928 shift (GRCh38 to GRCh37); this is a target-specific observation, not a universal chr10 transform.

| Dataset | Original rows scanned | Target contexts | Contexts with nearby source rows | Equivalent association |
|---|---:|---:|---:|---:|
| EAS GCST90104547 | 5,993,005 | 66 | 17 | 0 |
| EUR GCST90104542 | 5,784,788 | 66 | 18 | 0 |

| Gene / population | Indels | Contexts with nearby rows | Nearby row observations | Nonliteral rows | Unique equivalents |
|---|---:|---:|---:|---:|---:|
| CCNY EAS | 31 | 10 | 12 | 0 | 0 |
| CCNY EUR | 31 | 11 | 12 | 0 | 0 |
| CCNY-AS1 EAS | 35 | 7 | 9 | 0 | 0 |
| CCNY-AS1 EUR | 35 | 7 | 8 | 0 | 0 |

Nearby row observations may repeat across overlapping contexts. No matching edit was recovered, even allowing effect/other-allele reversal within the pinned local reference. Do not infer universal variant absence, cohort genotype absence, or zero effects. No arbitrary D/I recoding or repeated full-source scans. Strict median PIP coverage is unchanged (CCNY EAS 0.1986556296, EUR 0.7063046366; CCNY-AS1 EAS/EUR 0.7101224081). For CCNY-AS1, six of 18 sets per population reach 80% strict coverage. PIP coverage is not a colocalization posterior.

## Evidence pins
| Artifact | SHA256 |
|---|---|
| 16008117019 contexts | 23cd809de3c5f7864b402d4065935e35a7f8e6cd253efad280d28f496100b2d7 |
| 16007883223 EAS raw scan | 8568426e5d92dcad68b69fd43066be82cc88a786539e945a9c8d9ae2eec686d8 |
| 16008496883 EUR raw scan | 4307e2c85637414acd66d5853abd0d56d3cd205263e5bb8f3a52006916d23371 |

Local ZIP CRC and SHA256: 3/3 pass; prior indel gate JSON SHA256 `8d4b8b828082089ecd0b8cd5153f5f6d013ea601ce96889ce11eaef9ac27ed32`. Derived local review JSON `IS_TenK10K_raw_indel_review_20261207.json` (39,151 bytes), SHA256 `862fe7447d938e8c193a4930de676619086f167009bb4c3e8cb9a3cb23dd2f11`; 132 target-by-population rows. Reference context JSON SHA256 `ca9045386ffb94584608f1e8c1687a1fc8ce6ac2e8f589335ece4d9660e5a2b9`.

## Next evidence gate
Reopen raw indel recovery only with a new source release or genuinely new allele-representation evidence. Independent EAS LAS replication and eligible full nominal QTL statistics remain the primary unmet scientific requirements. No manuscript claim promotion, external submission, main merge, schedule change, or Drive write.
