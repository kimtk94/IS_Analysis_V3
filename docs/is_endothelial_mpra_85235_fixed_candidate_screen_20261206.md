# IS-04 | Independent endothelial MPRA fixed-candidate source screen

2026-12-06. Boye et al., eLife 13:e85235 (2024), DOI 10.7554/eLife.85235. Publisher version-of-record supplementary links (v2) at https://elifesciences.org/articles/85235/figures. Public files downloaded from the publisher's listed CDN with HTTP 200, bounded reads, SHA256. No donor-level data.

| Supplement | Bytes | Data rows | SHA256 |
|---|---:|---:|---|
| S2 PWMScan | 12057924 | 229205 | 3b803f0f95cdb924ea29e47b82c6e97f47357710f99c644437b955c45dcab64b |
| S4 ASE/cASE | 12446000 | 50914 | 035761c0646cf974847ab35842c6f6a5258dabca1b49cbe2413ba7a9ec50b665 |
| S5 selected fine-mapped artery eQTL | 2032 | 16 | 3646e522d09b3ae7fdfc50d03f4698ec4e45ddd7b78da69d2dc2cdc89f12f5f1 |
| S6 selected INTACT CAD/HTN | 12048 | 12 | 67ce6c73801735265a26ee90611aff03352c348b16ee247e9f1f18d322a50bf3 |

S2 has no header. Initial scanner treated first record as a header, leaving 229204 subsequent records; displayed first record (rs10005641) is not either frozen anchor. Corrected S2 count 229205. Total 280147 records (not independent SNPs; motif/construct/tissue repeats).

Fixed subset only: rs994544 and rs2129981; CCNY (ENSG00000108100), CCNY-AS1 (ENSG00000271335), FZD8 (ENSG00000177283). S4 searches rsID/direction tokens with alphanumeric boundaries; S2/S5/S6 exact tokens plus removal of Ensembl version and _fw/_rv suffix. No matches in any scanned source. S2/S4 lack gene-level assignments; gene absence in those tables is not a meaningful result. S5 and S6 contain selected gene associations and no target symbol or mapped ID. S4 contains 50914 construct-direction result rows, not 50914 independent variants.

S4 columns include meta_estimate, meta_se, replicate counts, DNA proportions, meta_z/p/padj by caffeine/control, case_z/p/padj. No frozen-anchor effect extracted. S2 is motif-selected, not entire design inventory; S4 nonmatch is only nonmatch in reported identifiers, not proof of absence of a variant in a library, no genetic effect, or negative QTL. S5 and S6 are selected outcomes. Source coordinates hg19; no GRCh38 coordinate comparisons, proxy lookup, new significance testing, or allele harmonization attempted. Source paper is an endothelial reporter assay for caffeine, not an independent LAS replication or full nominal molecular QTL. No formal coloc.

Local TH byte-equality readback for two JSON records:
- elife_85235_ase_source.json: 80e97d846f1ac0c626284407481d82b3f5ac7074b5c369a822520853442cb154
- elife_85235_functional_screen.json: b3698b543afa43636958de9b38f5c4201dce89fe08b102f1699d45ad8cb2f05c

Drive readback pending. Prior CIMA identifier scan PID 31924 has not returned a terminal result, do not promote. Fixed192/158/34 unchanged. Scientific HOLD.
