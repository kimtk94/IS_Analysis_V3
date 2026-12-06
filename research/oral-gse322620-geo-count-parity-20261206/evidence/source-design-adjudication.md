# GSE322620 source and design adjudication — 2026-12-06

## Purpose
Preserve an aggregate-only eligibility and provenance assessment. This is not an expression analysis or a scientific validation claim.

## Primary sources
- Official GEO series: GSE322620, public 2026-04-30, 10 samples (5 PT, 5 MET), BioProject PRJNA1430742.
- Official GEO Overall Design states that primary and lymph-node metastatic tissues were collected from each patient.
- The GSM extraction protocol text states that ten treatment-naive OSCC patients were recruited, including five primary lesions and five lymph-node metastases. These statements conflict; no reconciliation is made.
- Individual GSM metadata inspected for PT2 reports tissue type and sample label but no donor identifier.
- P2Mdb RDS revision: 41927566e6d32039ad1c68bc5e8eda7a8cd17e15. Its patient_id field is blank for all cells.

## P2Mdb internal source checks
- 83,137 cells; 31,366 genes; 193,212,166 sparse stored values.
- RNA counts layer is nonnegative integer-valued.
- 10 unique sample labels and exact internal sample/lineage count parity.
- Third-party annotation; endpoint exclusion for SPP1/CXCR4 not certified.

## Sample-level descriptive composition
- Primary: T-cell mean 33.98%, median 37.36%; macrophage mean 8.14%, median 7.57%.
- Metastasis: T-cell mean 57.17%, median 66.88%; macrophage mean 1.10%, median 0.60%.
- These are unpaired descriptive summaries because sample-to-donor mapping is unresolved.
- Primary oral tumor versus lymph-node metastasis is a tissue-compartment contrast; differences cannot be attributed to metastasis biology alone.

## Frozen eligibility rule
At least 50 cells per lineage per specimen and at least four eligible specimens per arm:
- T cell: 5/5 Primary and 5/5 Metastasis eligible at thresholds 20, 50, 100, and 200 cells.
- Macrophage: 5/5 Primary and 3/5 Metastasis eligible at 50 cells; fails the four-per-arm feasibility rule. Do not relax the threshold or substitute endpoints post hoc.

## GEO-to-P2Mdb raw count parity
- Official GEO RAW archive: 639,815,680 bytes; SHA256 4e16b9dd7b861805711063a60c0bfa0f789b14ebf838d23e1a45b1d7aae2a50d.
- P2Mdb RDS: 1,095,127,240 bytes; SHA256 a8cefcb0aa66cee154ec8553bf476f1507c05527256f63ecfaaee3a634086614.
- First audit checked all 10 samples but failed to preserve per-sample error details; 0/10 exact parity was confirmed. This is not evidence of 10 count mismatches.
- Follow-up audit adds exact sample-title fallback and per-sample error preservation. Its result must be reviewed before any parity conclusion.

## Scientific disposition
- Cohort-level pairing: unresolved due conflicting official metadata.
- Individual PT-to-MET donor map: unresolved.
- GEO-to-P2Mdb exact count parity: pending diagnostic follow-up.
- T-cell composition: exploratory eligibility and descriptive evidence only.
- Macrophage/SPP1 endpoint: fails frozen sample feasibility gate.
- No paired model, expression test, endpoint claim, or Scientific PASS is authorized by these results.
