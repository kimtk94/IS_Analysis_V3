# Glucocorticoid TM research: claim scope and evidence freeze (2026-12-07)

**Status: Scientific HOLD; research-only evidence note, not an approved manuscript.** No new DE fit, no external submission, no claim of independent biological replication. The six-task registry baseline remains unchanged. This note preserves both favorable and unfavorable results; it does not promote a post-hoc subset to a new primary panel.

## Data and eligibility

- PRJNA729873: 16/16 quantified, 207133 transcripts, 41130 genes. Conditional pairing (8 candidate donors, GC-R4/GC-NR4), rank 10/10, residual df 6, DEX FDR < .05 1438, interaction FDR < .05 zero. Zero discoveries are not proof of equal responder effects.
- PRJNA1243143: 16/16 quantified, complete matrix independently read back. Six label-concordant runs (three 6h strain pairs), eight unsuffixed HOLD, two conflicting time labels. TM135 DEX/CTRL differs in source representation; TM92 and TM96 are same-source sensitivity pairs. No reassignment of ambiguous labels.
- PRJNA781014: archived 16h conditional five-isolate-pair QL, 16052 tested genes, lengthScaledTPM FDR05 1431 and scaledTPM 1295; five LOO outputs retained. The 16h and 7d datasets are from the same 2022 publication (DOI 10.1038/s41598-022-12443-7); separate data accessions do not establish independent studies or donor disjointness.
- IOVS PRJNA1243143 6h raw-derived estimates and 48h published results are from the same study (DOI 10.1167/iovs.67.2.13; accession correction 10.1167/iovs.67.12.34).
- Bovine PRJNA315985: 12/12 unstranded quantification; orientation and biological eligibility unresolved. GSE313736: full barcode linkage remains HOLD; annotation composition/feature coverage is not expression replication.
- Primary three-dataset quantification 44/44 excludes separate 16h pilot/extension; not a scientific completion metric.

## Results: archived conditional contrasts

| Panel | Joint N | 6h vs discovery same | 16h vs discovery same (lengthScaledTPM) | 6h vs 16h same | 16h vs discovery rho |
|---|---:|---:|---:|---:|---:|
| ECM47 | 46 | 29 | 34 | 21 | .630959 |
| Non-ECM discovery DEG | 1259 | 980 | 874 | 781 | .593434 |
| Matched control rows | 230 | 161 | 176 | 145 | .633043 |

All rows are jointly observable on the archived 6h and 16h contrasts; control rows may reuse genes. With scaledTPM, corresponding 16h agreement is 36/46, 870/1259 and 179/230. In ECM47, 15 and 14 genes are FDR05 in the two archived 16h models; 31/46 agree with discovery in the full lengthScaledTPM model and all five isolate-deletion models; 35/46 retain the full model direction across all deletions. No new significance test was performed.

The larger 6h observable set: ECM47 29/47, non-ECM 1059/1382, matched rows 165/235 (187 distinct controls). ECM47 direction agreement is lower than both references at every archived strain/expression-floor combination (16 descriptive settings; not independent experiments). At 16h the ordering is not invariant. These observations concern relative concordance across contexts, not evidence of delayed remodeling in matched cells.

Human cross-context four-contrast agreement: fixed1438 652/1166, fixed241 169/230, ECM16 8/16; same-source sensitivity 599/1166, 160/230 and 8/16. IOVS 6h and 48h are not independent studies. Bovine ECM47 has 47 mapped, 43 jointly testable; four models yield 6h-human/bovine rho .0023/.0125/.0823/.0367 and 15/19/21/18 of 43 direction matches. Same-source human sensitivity remains low (.0204/.0362/.0876/.0368). Four human contrasts plus bovine agree in 11/14/15/12 of 43; all four models retained. Differences cannot be attributed to species alone.

## Claim-to-evidence gate

| Proposed claim | Disposition |
|---|---|
| Conditional general DEX transcriptional concordance | Descriptive support only; preserve all denominators and study clusters |
| ECM47 superior early reproducibility | Not supported in archived 6h comparison |
| ECM47 uniformly inferior across contexts | Not supported; 16h ordering differs |
| Time-dependent biological recovery | Not identifiable from cross-study contrasts |
| Universal cross-species ECM mechanism | Not supported; orientation and design confounding remain |
| GC responder-specific causal mechanism | Not established; interaction FDR zero and donor provenance unresolved |
| Single-cell cell-type expression replication | HOLD full barcode linkage |
| Clinical prediction or causality | Outside scope |

Exact sign-flip resolution is a design calculation, not a test on these data: for n independent exchangeable paired units a two-sided sign-flip test has minimum attainable p=2/2^n (n=2: .5; n=3: .25; n=5: .0625). Actual independence/exchangeability not certified. This highlights the limited resolution of a future nonparametric paired test, not a blanket statement about edgeR or other model-based tests.

## Evidence pins

- 16h bridge: Run 47734205597, Job 146350323504, Artifact 16023151859, 2861225 bytes, SHA256 6314031506583eb036020b4e8db4dd7099e6cd2d351aff75c7b39213c2b4f285; TSV 01cb71f2fa564fb6a0c8ccbb7cc6429f8c415a30aa11666704d0ea28b9a2d0d2.
- 6h background: Run 47733312706, Artifact 16021918825, SHA256 ef9612be9ee8e475adba6a959dc5d28119311aaa565590dace0d4c2166291749.
- Archived 16h QL: Run 47658858999, Artifact 15992206058, SHA256 50011750b8a8956f332597b975ac3e86b2745b7c878965761a7e8395f45b9e1b.
- Human cross-context: Run 47731575859, Artifact 16021947045, SHA256 05f15ca3fc3b023afe670a1320915d3352d258611e28e4e1e54ccb397f0e8d48.
- Cross-species: Run 47732415203, Artifact 16022795378, SHA256 bd4e444727fc2a360a566ef262a82ed670d10132db331b2a9dda2c7fd48fe363.
- Complete TM16: Artifact 16021079946, SHA256 760d76925641355080de9fb830f423c96e51c44f70bb8f7d5e2af57459087bb4; independent readback Artifact 16022182774.
- Published designs: https://doi.org/10.1038/s41598-022-12443-7 ; https://doi.org/10.1167/iovs.67.2.13 ; https://doi.org/10.1167/iovs.67.12.34 ; GC responder classification article https://pubmed.ncbi.nlm.nih.gov/35627267/ . Study-level classification is not a run-level crosswalk. Public indexing confirms paper/accession scope; full text access was not completed in this session.

## Stop/go rule

Freeze exploratory contrast proliferation. Next scientific work must close an eligibility gap: official run-to-donor/condition crosswalk, Bovine orientation evidence, or GSE313736 barcode linkage. No inferred label assignment from expression, threshold adjustment, new primary panel, or additional quantification of successful runs. If those gates cannot be resolved, narrow to a transparent conditional reanalysis or reconsider the existing alternate research candidates. Novelty relative to original reports remains to be established. No automatic Vercel deployment or outside communication. Long-term Drive storage remains pending legitimate service availability.
