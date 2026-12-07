# Source resolution packet — 2026-12-07

Scientific HOLD. This is an internal, unsent clarification package and a bounded remediation queue, not a new analysis or an author response. No raw clinical records, donor identifiers, or barcode strings are included. Existing quantitative results and frozen panels are unchanged.

## Gate 1 — discovery PRJNA729873
Archived exact-text audit Run 47516445332, Artifact 15931111533, SHA256 dee598eb4242eaebd7933a7eed2de62780f83d1b6187181149eb421363758203: eight candidate aliases in supplement, zero exact fixed run IDs, no certified join. Request a deidentified table with SRA run, BioSample, stable study-local donor key, treatment, duration, GC response classification and operational definition, replicate kind, and any exclusions. Confirm whether any donors recur in PRJNA781014; do not infer disjointness. Acceptance: every eligible run maps uniquely, exactly one appropriate arm per certified pair, response classification documented independently, conflicts explicitly resolved. No imputation from expression or alias order.

## Gate 2 — validation PRJNA1243143
Existing explicit-value audit Run 47336028238, Artifact 15841672737, SHA256 84565d76813541f411efcb646eb9d59ff227cc8bf04f4fc3e525bc38fa0fafdf: 46 archived XML records audited; replicate label reuse is not donor identity. Complete TM16 Matrix Artifact 16021079946 and independent readback Artifact 16022182774 retained. Six label-concordant runs form three conditional 6h pairs, eight unsuffixed and two conflicting time labels remain HOLD. Request a corrected run-to-isolate/donor/time/arm crosswalk including whether unsuffixed libraries are 1h, 6h, or 48h, and clarification of TM151 conflict. Confirm biological vs technical replicate and whether paired wells share a donor. No reassignment before authoritative evidence. DOI 10.1167/iovs.67.2.13 and correction 10.1167/iovs.67.12.34.

## Gate 3 — bovine PRJNA315985
Existing disjoint-subset diagnostic for SRR5126233 Run 47380618233, Artifact 15865950192, SHA256 76d5671751adc236da0e4f99cee6957aa1a22fa9965bd47f6dc6e8384df13c58: RF directional fraction 0.507175, dominant fraction 0.506855, below archived RF gate 0.9. Request original library-prep chemistry, strand convention and sequencing read layout, run-to-animal/pair/treatment manifest, and explanation of heterogeneous orientations. Retain unstranded results as conditional, do not promote a favorable model.

## Gate 4 — GSE313736
Source: Git commit b983d6dd96c46abf60e427f5fb66ce6aa28a323f, docs/ocular/glau_sc_barcode_gate_20261207/barcode_gate.json and barcode_missingness.json. 169398 processed metadata cells, 166323 exact matches, 3075 absent; 183848 matrix-only barcodes cannot be assigned to donors. Ordered feature content identical across 18 libraries. Missing base-barcode unique candidates zero. No count matrix validation in this gate.

New deterministic arithmetic of archived per-library missing counts:
| Public library | Missing / metadata | Missing fraction | Cumulative share of all missing |
|---|---:|---:|---:|
| GSM9373291 dexG | 1010/10594 | 9.534% | 32.846% |
| GSM9373277 B | 411/10131 | 4.057% | 46.211% |
| GSM9373290 dexF | 274/8388 | 3.267% | 55.122% |
| GSM9373292 dexH | 246/7444 | 3.305% | 63.122% |
| GSM9373293 dexI | 245/5996 | 4.086% | 71.089% |

No-dex libraries: 1168/80495 missing (1.451%); dex libraries: 1907/88903 (2.145%). Top five account for 2186/3075 missing. This is triage by absolute loss, not evidence of random missingness or a test of treatment effects. Request authoritative matching matrix version, exact library-scoped barcode key and normalization convention, filtering/demultiplexing stage, and whether metadata contains cells removed from the posted count matrices. Prior G/H audit Run 47508115738 Artifact 15927756660 SHA256 a814b09bc3df1461abf59990458044204ed6029aa9239e433c77707fea7569a6 did not justify reassignment. Require corrected linkage or independently justified, prespecified subset eligibility before expression inference. Do not exclude entire libraries just because of this ranking.

## Parallel alternative already in portfolio — Oral Cancer
Existing PR event runs, not new executions:
- GSE181919 Run 46420643284, Artifact 15379990202 SHA256 11a2ee9e891b9889631b93765a0fce7784bdfb677b0adc5b16824cec943edbba: exact unique barcode bijection 54239/54239 after strict observed dot-to-dash suffix conversion, 10 donor-held-out folds, internal accuracy .949817, macro donor .944685, coverage .983691, unknown-label rejection .193510. Same-subset marker baseline .706471 vs centroid .966056, 8190 cells. No independent external validation, no metastasis effect certification.
- GSE198315 Run 46306344726, Artifact 15327179677 SHA256 8a2f05088f066a7651f0902263c08dd921383221b8ab3118cd918c509b31fa21: 36 samples, 10 donor labels, complete tumor-core/metastasis 10 pairs, full design rank13/13 df23; paired design rank11/11 df9. Metadata-only; raw counts, cell-type coverage and donor-to-cell mapping remain unresolved.
- GSE198315 supplement Run 46303857289 Artifact 15327212204: six workbook tables searched, zero complete candidate donor mapping tables.
- GSE188737 Run 46286698381 Artifact 15319813663: conditional author-code coverage, OSCC subsite and raw count pseudobulk HOLD.

Keep Oral Cancer as the existing alternative, not a new candidate. Prioritize an eligible donor-level expression contrast only if count and cell mapping gates pass. No external contact or submission made. No new DE or workflow reruns. Full scientific task registry and long-term Drive archive remain unavailable. 
