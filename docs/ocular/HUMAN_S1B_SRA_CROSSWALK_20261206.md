# Human PRJNA729873 — Supplementary S1b to SRA crosswalk (2026-12-06)

## Evidence basis
- Paper: DOI 10.3390/genes13050882, PMC9140469, Supplementary Tables S1a/S1b.
- S1b explicitly lists four GC responders (OCHD18-39, OCHD18-53, OCHD19-03, OCHD19-04) and four non-responders (OCHD18-29, OCHD18-52, OCHD18-56, OCHD19-02). Each listed strain has ETH (0.1%) and DEX (100 nM) marked RNA-seq = Yes.
- NCBI BioProject PRJNA729873 lists 16 SRA experiments and 16 BioSamples.
- NCBI Eutils SRA efetch returned 16 experiment packages, 16 run accessions and 16 BioSample external IDs. The NCBI sample aliases/library names encode a short donor suffix plus DEX/ETH; the SRA isolate field and experiment title encode GC-Responder/GC-nonResponder.
- Matching rule: compare the exact numeric suffix in the SRA submitter alias (e.g. 18-39DEX) to the numeric suffix of the full S1b OCHD code. No numeric edits, run-order pairing, or inferred donor links.

## Exact run crosswalk
| Run | BioSample | SRA alias | Treatment | SRA group | S1b donor match |
|---|---|---|---|---|---|
| SRR14535077 | SAMN19184912 | 18-49DEX | DEX | NR | Conflict: not listed in S1b |
| SRR14535078 | SAMN19184911 | 18-49ETH | ETH | NR | Conflict: not listed in S1b |
| SRR14535079 | SAMN19184910 | 19-04DEX | DEX | R | OCHD19-04 |
| SRR14535080 | SAMN19184909 | 19-04ETH | ETH | R | OCHD19-04 |
| SRR14535081 | SAMN19184908 | 19-03DEX | DEX | R | OCHD19-03 |
| SRR14535082 | SAMN19184907 | 19-03ETH | ETH | R | OCHD19-03 |
| SRR14535083 | SAMN19184906 | 18-53DEX | DEX | R | OCHD18-53 |
| SRR14535084 | SAMN19184905 | 18-53ETH | ETH | R | OCHD18-53 |
| SRR14535085 | SAMN19184918 | 19-02DEX | DEX | NR | OCHD19-02 |
| SRR14535086 | SAMN19184917 | 19-02ETH | ETH | NR | OCHD19-02 |
| SRR14535087 | SAMN19184916 | 18-56DEX | DEX | NR | OCHD18-56 |
| SRR14535088 | SAMN19184915 | 18-56ETH | ETH | NR | OCHD18-56 |
| SRR14535089 | SAMN19184914 | 18-52DEX | DEX | NR | OCHD18-52 |
| SRR14535090 | SAMN19184913 | 18-52ETH | ETH | NR | OCHD18-52 |
| SRR14535091 | SAMN19184904 | 18-39DEX | DEX | R | OCHD18-39 |
| SRR14535092 | SAMN19184903 | 18-39ETH | ETH | R | OCHD18-39 |

## Verified counts
- SRA: 16/16 runs, 16/16 BioSample external IDs.
- Eight distinct SRA alias suffixes; each has exactly one DEX and one ETH run.
- SRA group counts: four R and four NR.
- Exact suffix match to S1b: seven of eight donor codes (14/16 runs).
- S1b code OCHD18-29 has no matching SRA alias/run.
- SRA alias 18-49 has DEX/ETH runs and is labeled GC-nonResponder in SRA metadata, but is not listed in S1b. S1a separately lists OCHD18-49 among donor-eye codes. This is an S1a/S1b/SRA cross-table discrepancy; it is not silently corrected or declared a typo.

## Workflow evidence
- NCBI Eutils Actions Run: https://github.com/kimtk94/IS_Analysis_V3/actions/runs/47600820932
- Artifact ID: 15967071906
- Artifact SHA256: 01cbdf7194f9e388cc5333ef07e63c1c3e6fb1ba675a2f9b9b7ed1038d504eac
- The artifact contains only the derived crosswalk and aggregate result JSON; no raw demographic attributes.

## Scientific disposition
- Technical metadata crosswalk: PASS for 16/16 SRA run-to-BioSample links and 8/8 SRA DEX/ETH alias pairs.
- Original-paper donor-code identity: partial PASS (7/8 exact S1b matches); one donor-code conflict remains.
- GC responder/non-responder grouping: SRA metadata reports 4/4; seven exact S1b code matches agree with the S1b group.
- Scientific status remains HOLD until the OCHD18-29 versus SRA 18-49 conflict is authoritatively reconciled and the crosswalk is checked against the exact quantification matrix sample columns.
- No DE model, donor pairing by run order, or scientific claim was changed by this metadata audit.
