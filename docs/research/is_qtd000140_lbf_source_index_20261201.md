# QTD000140: source-level credible-set/LBF index qualification
2026-12-01; Scientific HOLD. Follow #885/#913/#933/#994. No new QTL download or association.

## Source semantics
The eQTL Catalogue 2023 paper (DOI 10.1371/journal.pgen.1010932; PMC10538656) describes using qtlmap v22.04.01 exported LBFs for signal-level coloc. Official public qtlmap tag v22.04.01 resolves to 48318a7824dd2b0b3fd93c9ccb0305cf59a09efc. In bin/run_susie.R blob f49e5971d65e09d955741fa9f6cf48605e371336, lines 169–179 take cs_index from the SuSiE object and label the variant set L{index}; lines 211–212 transpose lbf_variable and name columns by component index; lines 460–461 construct the phenotype-specific CS ID. bin/susie_merge_cs.R blob 5de25fb7d169beee188810a4d58ee3d590d90905 lines 50–53 preserve cs_id in the merged published-format table.
Source: https://github.com/eQTL-Catalogue/qtlmap/blob/48318a7824dd2b0b3fd93c9ccb0305cf59a09efc/bin/run_susie.R
This qualifies the index convention in the published workflow implementation. The exact execution revision for the archived QTD000140 file is not independently established by file-specific provenance metadata.

## Exact archived evidence
Artifact 15435379921 SHA256 9b17c635bdbd54e3791ae513d69e6f1d2a6ca0fb35503a4becaf585eb6142063; artifact 15451576496 SHA256 2e11c28c2e1bfab8ad6df602b5139b6c2991d43a2fcdcf91220c8b496d39b3bd. Both downloaded, CRC and SHA256 verified.
| Event | Gene ID | CS suffix | CS unique variants | LBF rows | Exact reconstruction column | Normalized CS weight |
|---|---|---|---:|---:|---|---:|
| 10:35316409:35335928:clu_48285_- | ENSG00000271335 | L1 | 44 | 5899 | lbf_variable1 | 0.9563774907860534 |
| 10:35566185:35569054:clu_22991_+ | ENSG00000108100 | L1 | 11 | 6219 | lbf_variable1 | 0.9500221589246416 |

64 CS alias rows represent 55 unique variants; 12118 LBF rows; both exact CS IDs match event + "_L1". Prior empirical normalized-exp(LBF) diagnostic reproduced 2/2 sets; only column 1 in each event. This supports the source-defined component correspondence, not a claim of exact run provenance, posterior PIP equality or shared causal signal.

## Scientific decision
QTL-side L1 component identity supported by official code and archive; no need to repeat download or reconstruct the same sets. Formal signal-level coloc remains HOLD because GWAS-side signal-specific LBF/credible sets, sufficient harmonized variant universe and appropriate LD/estimand assumptions remain unqualified. The QTL sample ancestry/portability question also remains. Preserve Fixed192/158/34, v10 and prior partial-coverage warnings. No new posterior, association, independent LAS replication, external request, main merge or other-worker edits.
