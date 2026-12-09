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
- Olink F11 has weak/absent cis-pQTL (UKB-PPP EUR trans only, EAS none): FXI inference should use SomaScan or measured FXI activity/ELISA.

## Next stage (not in this PR)
Hits → full cis-region coloc/SuSiE with UKB-PPP EAS/EUR (existing Synapse manifest) and, once keys are granted, CKB full summary statistics; CKB SomaScan 7k atlas (GWAS Catalog GCST90718748–GCST90726343) for Olink HT-only proteins.
