# IS EAS public cis-assay proteome screen (2026-12-09)

Script: `scripts/is/is_eas_proteome_screen.py` · Workflow: `.github/workflows/is-eas-proteome-screen.yml` · Tests: `tests/test_is_eas_proteome_screen.py`

## What it does
- Exposure: pinned CKB public supplement (Wang 2025 Nat Commun, Suppl. Data 4; Olink + SomaScan cis sentinels, GRCh38), strongest-F sentinel per assay frozen before outcome access. Re-uses `ckd_eas_proteome_screen.assay_anchors / mapping / summarize / wald`.
- Outcomes: GIGASTROKE GRCh37 GWAS Catalog files — EAS AIS/CES/LAS/SVS (GCST90104545–48) and EUR AIS (GCST90104540, EAS-instrument consistency check). Publisher YAML MD5 verified; AIS files also checked against `p3a_publisher_md5_gate.SOURCES` pins.
- Harmonisation via `genepi.harmonize_alleles`: palindromes kept only when EAF resolves them; EAS non-palindromic EAF discordance > 0.2 is held.
- Per outcome: Wald ratio, Bonferroni and missing-inclusive BH over the full exposure family, Olink↔SomaScan reagent-pair concordance, Yao 2025 positive-control panel (Olink and mapped SomaScan).
- `combine`: subtype × ancestry matrix for assays with BH q < 0.05 in any EAS outcome.

## Limits (screen, not causal evidence)
- Public sentinels only (no decrypted CKB files); single-SNP Wald; no coloc.
- CKB is part of GIGASTROKE EAS → sample overlap.
- Olink/SomaScan share CKB samples → paired agreement is not replication.
- F11: strong cis-pQTL in CKB (both platforms) and in UKB-PPP EUR raw archives (rs3756011 region); a previously derived UKB-PPP instrument table missed it, so stage 2 reads raw UKB-PPP archives, not derived instrument files. UKB-PPP EAS N≈255 limits EAS coloc power.

## Next stage (not in this PR)
Hits → full cis-region coloc/SuSiE with UKB-PPP EAS/EUR (existing Synapse manifest) and, once keys are granted, CKB full summary statistics; CKB SomaScan 7k atlas (GWAS Catalog GCST90718748–GCST90726343) for Olink HT-only proteins.

## Stage 2: UKB-PPP cis region × GIGASTROKE coloc
- `scripts/is/prepare_is_proteome_coloc.py select` picks Olink assays with BH q < 0.05 in any EAS outcome (optionally Yao 2025 controls) and writes a UKB-PPP EAS+EUR subset manifest for `scripts/download_ckd_stage2_pqtl.py --ancestry BOTH`.
- `prepare` re-uses `prepare_ckd_stage2b_coloc.extract_locus` (±500 kb around the CKB sentinel, GRCh38→37), matches GIGASTROKE with `genepi.harmonize_alleles`; pairing is EAS pQTL↔EAS outcome, EUR pQTL↔EUR outcome.
- `scripts/is/run_is_proteome_coloc.R`: coloc.abf with the stroke outcome as `type="cc"` (CKD stage 2b used `quant` for eGFR), p12 ∈ {1e-6, 5e-6, 1e-5}.
- Server runner: `server/is_run_proteome_stage2.sh` (Synapse auth from `SYNAPSE_ENV_FILE`; `IS_CASE_FRACTIONS` must be set from the GIGASTROKE tables).
- Not yet: SuSiE/LD (CKD stage 2c pattern) for multi-signal loci; UKB-PPP EAS n≈900 limits EAS coloc power.

## Stage 4: FGF5 and blood pressure

`scripts/is/is_proteome_stage4_bp.py` checks whether the FGF5 → EAS AIS signal runs through
blood pressure. SBP source: BBJ SBP from PheWeb.jp (Sakaue 2021, n=145,505, GRCh37,
`https://pheweb.jp/download/SBP`). GWAS Catalog GCST005979 has no summary-statistics folder.
The script stops if fewer than 20% of FGF5-window positions match, which usually means a
build mismatch. Run it from the Colab notebook's stage 4 cell; set `SBP_PATH` for a local file.
