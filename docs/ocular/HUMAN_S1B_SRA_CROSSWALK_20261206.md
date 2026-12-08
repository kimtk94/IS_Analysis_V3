# Human PRJNA729873 — SRA donor/treatment crosswalk and supplement adjudication (2026-12-06)

## Evidence basis
- Paper: DOI 10.3390/genes13050882, PMC9140469, Supplementary Tables S1a, S1b, S3 and S4.
- S1b lists four GC responders (OCHD18-39, OCHD18-53, OCHD19-03, OCHD19-04) and four GC non-responders (OCHD18-29, OCHD18-52, OCHD18-56, OCHD19-02); both ETH (0.1%) and DEX (100 nM) are marked RNA-seq = Yes for each.
- S4 is explicitly titled "Alignment Statistics of RNA Sequencing Data". It lists four responder RNA-seq aliases 18-39, 18-53, 19-03, 19-04 and four non-responder aliases 18-49, 18-52, 18-56, 19-02, each with ETH and DEX read statistics.
- S3 lists both OCHD18-29 and OCHD18-49 among non-responders. S1a also lists both codes among donor eyes. Thus the S1b/S4 difference is a real cross-table code discrepancy, not a numeric-prefix normalization.
- NCBI BioProject PRJNA729873 has 16 SRA experiments and 16 BioSamples. NCBI Eutils returned 16 experiment packages, 16 run accessions and 16 BioSample external IDs.
- NCBI submitter aliases/library names encode the exact short donor suffix plus treatment (e.g. 18-49DEX). SRA isolate metadata and experiment title encode GC-Responder/GC-nonResponder.

## Eight SRA donor aliases and exact treatment pairs
| SRA alias | SRA group | S4 RNA-seq code | S1b code | DEX run | ETH run | S1b adjudication |
|---|---|---|---|---|---|---|
| 18-39 | R | 18-39 | OCHD18-39 | SRR14535091 | SRR14535092 | Match |
| 18-53 | R | 18-53 | OCHD18-53 | SRR14535083 | SRR14535084 | Match |
| 19-03 | R | 19-03 | OCHD19-03 | SRR14535081 | SRR14535082 | Match |
| 19-04 | R | 19-04 | OCHD19-04 | SRR14535079 | SRR14535080 | Match |
| 18-49 | NR | 18-49 | OCHD18-29 | SRR14535077 | SRR14535078 | Conflict |
| 18-52 | NR | 18-52 | OCHD18-52 | SRR14535089 | SRR14535090 | Match |
| 18-56 | NR | 18-56 | OCHD18-56 | SRR14535087 | SRR14535088 | Match |
| 19-02 | NR | 19-02 | OCHD19-02 | SRR14535085 | SRR14535086 | Match |

## Verified counts
- 16/16 run-to-experiment records and 16/16 run-to-BioSample external IDs.
- Eight unique SRA donor aliases; each has exactly one DEX and one ETH run.
- SRA group counts: 4 R and 4 NR.
- S4-to-SRA exact donor code, group and treatment crosswalk: 8/8 donors, 16/16 runs.
- S1b-to-SRA exact code match: 7/8 donors, 14/16 runs.
- The only conflict is S1b's OCHD18-29 versus S4/SRA's 18-49. S3 and S1a list both 18-29 and 18-49 as NR donor codes; S4 and the SRA alias/library metadata identify 18-49 as the RNA-seq sample.
- Do not silently rewrite S1b or equate OCHD18-29 with OCHD18-49. For the actual SRA RNA-seq run mapping, S4 + SRA support 18-49; retain the S1b discrepancy in the manuscript's limitations/source note.

## Workflow evidence
- NCBI Eutils S4/S1b crosswalk Actions Run: https://github.com/kimtk94/IS_Analysis_V3/actions/runs/47601663066
- Artifact ID: 15967297727
- Artifact SHA256: 502168d44862779ae0ad79c8e3991c0fc6f8c8a6ff46da06ab5bd4e95e07407b
- The derived artifact contains only run/sample aliases, treatment/group fields, source-code comparisons and aggregate JSON; no donor demographics or raw FASTQ.

## Scientific disposition
- Human RNA-seq donor-to-run, DEX/ETH pairing and GC response-group assignment: PASS at the S4 + SRA metadata level (8/8 donors, 16/16 runs).
- Supplement S1b code consistency: HOLD for one donor row (18-29 vs 18-49). S1a and S3 list both as NR; S4 and SRA identify 18-49 as the RNA-seq sample.
- The exact quantification matrix sample columns still need to be compared against this run crosswalk before certifying that the existing gene-level analysis used the intended 16 runs.
- This metadata audit does not change expression estimates, re-fit DE models, or promote the overall glaucoma project to Scientific PASS.


## Quantification-matrix linkage check
- The accessible Drive folder `GLAU_PRJNA729873_Uniform_Quantification` contains `GLAU_PRJNA729873_3run_transcript_matrix.tsv.gz`, not the historical 16-library gene matrix described in the prior manuscript.
- Direct header/readback of that file: 207,133 transcript rows and three run groups (SRR14535078, SRR14535085, SRR14535088); 11 columns total (target_id, length, and effective length/estimated counts/TPM for each of three runs).
- The exact crosswalk maps these three runs to 18-49 ETH (NR), 19-02 DEX (NR), and 18-56 ETH (NR). This is a three-run exploratory matrix, not a complete paired design and not integer raw counts.
- The historical 41,130-gene × 16-library matrix is described in the current manuscript and prior project baseline, but its underlying matrix file was not located in the accessible quantification folder or targeted Drive searches during this audit. Its 16 sample columns therefore remain unverified against the new crosswalk.
- Do not overwrite the historical 16/16 quantification record based on this search alone; mark the matrix-file provenance/linkage as pending until the exact archived file and checksum are recovered.
