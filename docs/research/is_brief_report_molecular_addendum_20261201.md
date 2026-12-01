# Brief Report molecular evidence addendum — 2026-12-01

Internal research addendum to #1004 (921449acae43c64f672538a407162af3f266d185). Frozen v10 and the bibliography draft remain unchanged. Scientific HOLD. This is a synthesis of archived results, not a new association or raw-data rerun.

## Evidence accounting
| Evidence | Observed result | Permitted inference | Boundary |
|---|---|---|---|
| QTD000140 splicing | Strict common CS coverage 36/44 and 9/11; maximum anchor-CS r²=0.012684 over 180 evaluable comparisons; 40 unavailable | Weak observed tagging of the tested credible sets | No causal exclusion; ancestry and missingness remain |
| CCNY restricted ABF | 2,480 strict common variants; 54 prior/scale scenarios; max conditional H4 EAS 0.03168, EUR 0.13757 | No high conditional H4 in the examined scenarios | Not formal signal-level coloc; do not label PP.H4 as validated |
| GSE282557 EC HiChIP | 49,594 loops; 2,388 chr10; zero target-bin overlaps | No returned target-bin overlaps under archived definitions | Detection sensitivity unknown |
| GSE282557 SMC HiChIP | 93,667 loops; 4,401 chr10; zero target-bin overlaps | Same, conditional on supported headerless schema | File-specific header provenance not verified |
| Coronary caQTL | Publisher cookie redirect; GEO inventory not aggregate caQTL; no target estimates | Access/eligibility HOLD | Not a negative association result |
| Independent EAS LAS | No eligible target estimates obtained | Replication remains unestablished | No global absence claim |

The six fixed variants occupy two unique 5 kb bins (GRCh38 0-based 35,830,000 and 35,840,000). The 12 variant-by-cell rows correspond to only four distinct bin-by-cell units; they are not twelve independent biological observations. Both exact-bin and merged-component bounding-span checks yielded zero matches. Across EC and SMC, 143,261 reported loop rows were examined, including 6,789 chr10 rows. These are record counts, not independent samples or a powered null test. No binomial confidence interval or between-cell enrichment test is justified without an appropriate detection/sampling model.

## Proposed Results insertion
In a subsequent bounded coronary chromatin interaction assessment (GSE282557), 49,594 endothelial and 93,667 smooth-muscle loop records were examined. The six frozen variants mapped to two distinct 5-kb bins. No direct anchor-bin or connected-component bounding-span overlap was returned across the 12 variant-by-cell comparisons. The smooth-muscle file's schema was supported by paired-file and tool documentation but its file-specific header provenance was unavailable. These comparisons did not identify a target loop suitable for promoter mapping. The coronary caQTL inventory did not yield qualified target-level effect estimates; the publisher response was an access challenge rather than an interpretable negative result.

## Proposed Discussion insertion
The lack of returned chromatin-loop overlaps under the tested definitions does not establish absence of enhancer activity or gene regulation. The four unique bin-by-cell combinations are descriptive and share genomic locations. Coverage, assay sensitivity, cell state and source-specific resolution are not established as comparable. Together with incomplete splicing-QTL coverage and missing GWAS-side signal inputs, these observations do not identify or exclude CCNY, CCNY-AS1, or FZD8 as causal genes. The caQTL access result must not be pooled with molecular null results. No new gene ranking or mechanistic claim is supported.

## Claim and reopening gates
- Keep the fixed-family result unchanged: 158/192 evaluable, four conditional conservative contrasts, one direct ancestry contrast (rs2767060 LAS delta beta 0.3672, adjusted P 0.03282684). Outcome-informed selection and unresolved estimands remain.
- CCNY: specific restricted sensitivity only; CCNY-AS1: highest-LBF indel missing in strict LAS sets; FZD8: no qualifying locus-to-gene causal chain established. No winner.
- Reopen caQTL only for verified article-registered public aggregate files with exact allele, coordinate, cell-state, effect, SE or compatible statistics and release identity; no repeated cookie-challenge request.
- Reopen signal-level coloc only for eligible GWAS fine-mapping, ancestry-appropriate LD, reciprocal signal coverage, molecular-event identity and prior sensitivity.
- Prioritize independent comparable EAS LAS summary statistics; replicate EAS association separately from the cross-ancestry contrast, which additionally requires eligible new EUR evidence.
- No changes to main, schedules, frozen files, external submissions or other worker paths.

## Provenance and verification level
- #1004: bibliography draft source above.
- #1007: run 46663924504, artifact 15495177785, SHA256 b6645e0e56958c3f1ff1caf585c6f65b085b3ef3e74bf18f533c74f2e15979ba; recorded prior independent bin-set and CRC/hash checks.
- #1010: run 46664658660, artifact 15496013453, SHA256 fff25a5c030d4a9638a4892d5405acef769a29c2a862837a3abb03edeca5a7bc; registration follow-up workflow exists at head 77eded70466fe4f831654250a82c34edc87b841e, result not verified.
- Current session verified both jobs' successful conclusions and live artifact metadata, and compared the actual #1004 text. It did not independently download these artifact bytes or re-run biological analysis. Arithmetic summaries are derived from the recorded counts, not new observations.
- Article DOI recorded by source PR: 10.1038/s41586-026-11275-z; final reference formatting and direct article identity verification remain pending before insertion.

## Registration follow-up — verified 2026-12-01
Run 46665217617 (head 77eded70466fe4f831654250a82c34edc87b841e), job 142705201235 SUCCESS; artifact 15495653646, 1,622 bytes, SHA256 855a079ac5b19f994caef45ce2a9cd87b3b87b396903bd189e1d0b505a31ca89. Live run, artifact metadata and emitted JSON were read directly. This supersedes the earlier pending-registration statement; Subsequent direct artifact ZIP download: 1,622 bytes, SHA256 exactly matches registered digest, ZIP CRC PASS, registration.json parse PASS, six targets and three parsed sources independently verified. Drive transfer attempted twice but rejected connector reference format; no Drive copy claimed.

| Registration | Finding | Eligibility |
|---|---|---|
| Crossref | Exact DOI/title; 3 article links (HTML/PDF, including duplicate PDF application); empty relation field | Article identity only |
| Europe PMC | Exact PMID/DOI; no PMCID; OA=N; hasSuppl=N; subscription required | No qualified aggregate file via this registry |
| DataCite | Two exact DOI-related records, both Cites, review/gap analysis concept/version DOIs 10.5281/zenodo.24565548 and 10.5281/zenodo.24565549 | Not author target-level data |

Three registration responses parsed. Zero qualifying aggregate caQTL sources identified in this bounded inventory. Six fixed target rsIDs retained; zero target effect estimates obtained, not six negative associations. No inference of global nonavailability, biological absence, direction, causal gene or formal coloc. Do not repeat these identical requests without new source evidence. Reopen only with an authoritative data release or permitted file access satisfying the existing allele/statistics/identity gates. Prioritize independent comparable LAS replication and qualified GWAS signal inputs; preserve manuscript statistics. No new CI, schedule, main or external submission.
