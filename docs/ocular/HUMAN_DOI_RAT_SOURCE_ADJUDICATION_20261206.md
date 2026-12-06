# Human DOI and rat source adjudication — 2026-12-06

## Human source identity: PASS (publication-level)
- Scientific Reports DOI 10.1038/s41598-022-12443-7, https://pmc.ncbi.nlm.nih.gov/articles/PMC9117214/ : Data availability explicitly maps PRJNA781014 to 16 h and PRJNA729873 to 7 d.
- Genes DOI 10.3390/genes13050882, https://www.mdpi.com/2073-4425/13/5/882 : Data availability explicitly names PRJNA729873. Use this publication for responder phenotype and supplementary-table provenance.
- Both papers legitimately reference PRJNA729873; not two independent cohorts. PRJNA781014 is a time-arm comparator, not automatically independent. Preserve S1b discrepancy and prior negative interaction.
- Original author pipeline URL https://github.com/SenthilKumariLab/mRNA-seq-Analysis-Pipeline.git is documented by Genes; not replayed here.

## Rat candidate: source PASS, run/analysis HOLD
- iScience DOI 10.1016/j.isci.2026.115247, https://pmc.ncbi.nlm.nih.gov/articles/PMC13019496/ : article published 2026-03-05, RNA-seq PRJNA1416612 and proteomics OMIX014836.
- Published methods: primary male Wistar TM cells, passage 6, 100 nM DEX in cell experiments; PE150 NovaSeq X Plus, poly(A), Rnor_6.0 alignment. Exact sequenced exposure time, replicate unit, treatment arms and run-level metadata require verification.
- Methods describe FDR criterion whereas the limitations explicitly acknowledge nominal-P initial omics screening. Do not use published DEG membership as FDR-certified evidence. Recompute from eligible counts if source becomes available.
- BioProject page retrieval unsuccessful. No run count, FASTQ, matrix, orthology mapping or effect estimates verified. No independent replication PASS.
- Next gate: manifest and exact independent biological replicate design, library protocol, fixed one-to-one ortholog mapping; preserve fixed Human 1438/241/16 sets and denominators.
- Prior remote panel analysis blocked; not retried. No new expression computation, CI, or main merge in this source-only task.
