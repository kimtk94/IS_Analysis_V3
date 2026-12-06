# IS-04 | CIMA and FinnGen source qualification, 2026-12-06

Fixed192/158/34 unchanged. Scientific HOLD.

## Actual public aggregate downloads and first-pass token screen
CIMA (Chinese Immune Multi-Omics Atlas, 428 Chinese adults) official resource page HTTP 200, 78,262 bytes, SHA256 039d6e3c361fa2add420dbdf0e1ab9ff1805d96743e0cccb02362ed0fb1f2f23.
Public source root: https://ftp.cngb.org/pub/SciRAID/trueblood/cima/CIMA_Resource/xQTL/

- CIMA_caQTL_eQTL_SMR.csv: HTTP 200, 3,641,935 bytes, SHA256 21f80ccb917f59ae17cd26636ffa08cbac51686cf28c19074eea933939703a5a, 13,826 nonempty rows. Columns include Expo_ID, Expo_Gene, Outco_ID, Outco_Gene, topSNP, A1/A2, Freq, b/se/p for exposure/outcome, b/se/p SMR, HEIDI, celltype. This is an SMR results table, not a full nominal cis-QTL input.
- CIMA_Ancestry-specific_loci_in_cis-xQTLs.xlsx: HTTP 200, 1,305,474 bytes, SHA256 5b2501f91ea7bac7ec3417f8eb1da5fc73b7122f9e7d90abfce72c7994f4291b, 13,176 rows. Columns ID, REF, ALT, EUR, AFR, TOT, pair, variant_id, CIMA. Selected loci only.
- Initial exact cell-token scan: CCNY, CCNY-AS1, FZD8, rs994544 and rs2129981 each zero in both tables. This is NOT a biological negative result; identifiers may use Ensembl IDs or variant coordinates.
- CIMA_Lead_cis-xQTL.csv exceeded initial 32 MiB cap; no result from first attempt.
- Local JSON readback exact: SHA256 da1c45ce671e7a1d5d9fa31e9da842fe1484e4a25e769b19527959126e5918f8.

## GRCh38 mapping obtained from Ensembl public REST
| Target | Identity | Coordinate |
|---|---|---|
| CCNY | ENSG00000108100 | chr10:35247025-35572669 |
| CCNY-AS1 | ENSG00000271335 | chr10:35219881-35337256 |
| FZD8 | ENSG00000177283 | chr10:35638247-35642296 |
| rs994544 | A/G, forward | chr10:36110736 |
| rs2129981 | G/T, forward | chr4:110783043 |

Mapping is not allele harmonization. Coordinate-only matches cannot establish allele identity. This is a limited two-anchor screen, not a replacement of the full frozen candidate set.

## Access boundary
Full CIMA cis-eQTL and cis-caQTL summary data OMIX009786 are controlled; no access request or attempted bypass. FinnGen CASCADE v1 documents all nominal tested pairs, but official data access requires the documented form/email process. No form submitted. 
https://ngdc.cncb.ac.cn/omix/release/OMIX009786
https://cascade.finngen.fi/data/
https://www.finngen.fi/en/access_results

## Independent functional assay source
Europe PMC full-text XML for PMC10901511 (eLife 85235) HTTP 200, 323,976 bytes, SHA256 fb5b615f5d65eb7e420920da4ae4e51e168ce0265bec895b835433e7eb331971. Public supplementary manifest lists supp4 ASE/cASE and supp5 fine-mapped artery eQTLs with significant ASE/cASE. No assay association rows downloaded yet. These are not LAS GWAS or full nominal QTL. No challenge bypass.

## Scope
No independent LAS replication, MR, fine-mapping, formal coloc, new statistical significance test or change of thresholds. No participant data downloaded. Drive readback pending. 
