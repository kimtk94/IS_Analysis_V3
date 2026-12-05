# v13 companion — endothelial molecular evidence at the CCNY-region LAS locus

Internal editorial integration, 2026-12-04. Scientific HOLD; not submission-ready. Proposed S33–S35 numbering is provisional. Preserve v13 original blob a4139ae7a08e3ff3c512ba6af978fa4cd3e05bef, prior S23 correction, S1–S32 and Fixed192/158/34. The HTRA1 locus is separate. No new association test is performed by this integration.

## S33. Endothelial expression QTL in unstimulated and inflammatory conditions

Public HAEC RNA-seq aggregate eQTL files (Figshare 17303804 v1; original study PMID 32442411; reported 53 lines) were previously scanned in full after publisher MD5 verification. Explicit RefSeq stems and six frozen rsIDs were selected without extending the hypothesis family. Control contained 75,325,654 rows and IL-1β 74,115,985 rows, with 8,917 selected rows and no ragged rows per condition. Counts are table rows, not independent subjects or variants across all genes.

| Gene (RefSeq) | Matched variant-gene-allele keys | Control FDR<0.05 | IL-1β FDR<0.05 |
|---|---:|---:|---:|
| CCNY (NM_145012) | 4559 | 0 | 545 |
| FZD8 (NM_031866) | 4345 | 5 | 7 |

The five significant FZD8 keys in control were also significant in IL-1β. CCNY-AS1 was not recovered by mapped aliases; historical annotation completeness is unqualified. All twelve comparisons involving rs2767060, rs2767061 and rs994544, two genes and two conditions had nominal P>0.05. For rs2767060, CCNY raw beta was 0.074325/0.281449 (control/IL-1β; P=0.740714/0.266502) and FZD8 -0.925713/-0.779265 (P=0.539180/0.410329). Raw beta effect-allele coding is not certified. No genotype-by-treatment interaction or difference test was performed. Conditioning comparisons on IL-1β significance introduces selection and winner's curse; rows are correlated. SE and variant-specific N are unavailable.

The separate seven chromatin/binding aggregate QTL files contained 1,148,103 rows. No exact rsID hits for the five frozen chr10 anchors; two rs2129981 H3K27ac rows had Q=0.447212211385733 (control) and 0.982780387829562 (IL-1β). Non-significance and absence of exact hits in these files do not imply absence of regulation.

## S34. Bounded compatibility with LAS regional association and reference LD

The archived 1,099-marker LAS regional table shared 1,025 nonpalindromic rsID/unordered-allele keys per gene and condition. Of those variants, 567 had explicit HAEC coordinates and all matched previously chain-verified GRCh37 positions and REF/ALT; 458 lacked explicit coordinate evidence. No blanket coordinate offset was applied. These checks do not certify beta effect-allele coding.

Among 99 significant IL-1β CCNY eQTL rows in the overlap, minimum LAS P was 0.4005 (EAS) and 0.1155 (EUR). All 99 were present in the two archived reference LD matrices. Maximum dosage r² against the three fixed LAS markers:

| Anchor | Reference | EAS | EUR |
|---|---|---:|---:|
| rs2767060 | Phase3 | 0.00890088 | 0.01015161 |
| rs2767060 | 30x | 0.00890088 | 0.01052659 |
| rs994544 | Phase3 | 0.00386424 | 0.00332459 |
| rs994544 | 30x | 0.00372217 | 0.00332459 |
| rs2767061 | Phase3 | 0.00764986 | 0.00704322 |
| rs2767061 | 30x | NA | NA |

990/1188 LD comparison cells were observed; 198 were unavailable, not zero. No observed r² reached 0.1. Reference releases have overlapping participants and do not represent independent replication or matched HAEC donor LD. The 99 rows are a selected subset, not exhaustive cis signal coverage. This diagnostic neither establishes shared causality nor excludes a causal role for CCNY. No H4 or fine-mapping probability is reported.

## S35. Inflammation-associated splicing and source eligibility

The published Golebiewski et al. HAEC splicing atlas (DOI 10.1016/j.ajhg.2026.01.010) uses the same 53 lines, not independent donors. Its public supplementary workbook was scanned in full (9 worksheets, 42,016 rows including headers). Five exact CCNY differential-splicing rows represent two clusters (three rows with FDR 0.142977272 and two with FDR 0.772558323); maximum absolute reported delta PSI was 0.027342464. None met FDR<0.05 and absolute delta PSI>0.05. The reported delta PSI convention was preserved. No exact FZD8, CCNY-AS1 or six fixed rsIDs were recovered. These are treatment splicing results, not a genetic sQTL null. The selected supplementary tables are not full HAEC nominal sQTL data. The author code inventory does not include those statistics; the public 100 kb cis script differs from the manuscript's stated 1 Mb, leaving final regional coverage unresolved. No controlled genotypes were obtained.

## Proposed Brief Report insert (internal, not final)

In public endothelial molecular data, CCNY showed condition-dependent patterns of eQTL significance, but the fixed LAS markers were not nominally associated with CCNY or FZD8 expression in either condition. The 99 overlapping significant inflammatory-condition CCNY eQTL rows exhibited low LD with the fixed LAS markers in the observed reference comparisons (maximum r²=0.01053). The available CCNY differential-splicing results were nonsignificant. These findings do not establish allele-specific mediation, an inflammatory interaction, or a shared causal variant; ancestry- and phenotype-comparable independent LAS estimates and qualified molecular summary statistics remain necessary.

## Evidence provenance

- PR #1050 [RNA source scan and overlap](https://github.com/kimtk94/IS_Analysis_V3/pull/1050#issuecomment-7406695170), [paired condition comparison](https://github.com/kimtk94/IS_Analysis_V3/pull/1050#issuecomment-7406777654), [coordinate/LD audit](https://github.com/kimtk94/IS_Analysis_V3/pull/1050#issuecomment-7406908580), [splicing audit](https://github.com/kimtk94/IS_Analysis_V3/pull/1050#issuecomment-7406999769).
- [RNA run 47301511787](https://github.com/kimtk94/IS_Analysis_V3/actions/runs/47301511787): control 15824333048 SHA256 6e687424d517108bc804d79e28e6a0a78f2ad2cf0d16c2ee8c2b1ca9b56581e2; IL1B 15825220230 SHA256 5dfdc46b6bb56bbd41fe83f096cf70aefdbf4fab251ec7d1dcf6befc1224d3e4.
- [Chromatin/binding run 47300980888](https://github.com/kimtk94/IS_Analysis_V3/actions/runs/47300980888): 15822419557 SHA256 02074db01c939c92df07872cc1dd2d8a21efbf0e5ed170c9b27c3adf387f0983.
- LAS regional 14998202102 SHA256 6553d594e883a5edc57a8533ff8e6b37432b3df8d6227e7838d22afd90874226; Phase3 15319398363 SHA256 32e50f457f14c8bf8f799c06938d31c56bc0ce2f0378a9d0a41b91452e1d10af; 30x 15360021173 SHA256 445f956298faed0ba2a3267b12e876ea64152f0a815201134b7d1fa771cb9b83.
- [Splicing run 47304200264](https://github.com/kimtk94/IS_Analysis_V3/actions/runs/47304200264): 15824892857 SHA256 5f6ac29ce4e18c263fd5364baf1eee0d9045e72a7beafef5911756ff95219a59.
- CKB candidate assay coverage and full nominal QTL remain HOLD. No independent LAS replication, formal coloc, causal exclusion, author approval, main merge, submission, or verified Drive backup. Scientific HOLD.
