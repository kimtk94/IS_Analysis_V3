# GSE322620 source and design adjudication — 2026-12-06

## Purpose
Preserve an aggregate-only eligibility and provenance assessment. This is not an expression analysis or a scientific validation claim.

## Primary-source design and pairing
- Official GEO series: GSE322620, public 2026-04-30, 10 samples (5 PT, 5 MET), BioProject PRJNA1430742.
- GEO Overall Design says primary and lymph-node metastatic tissues were collected from each patient.
- The GEO sample extraction protocol says ten treatment-naive OSCC patients were recruited, including five primary lesions and five lymph-node metastases. The official GEO statements are internally inconsistent.
- The pinned P2Mdb accession-specific `dataset.csv` and `samples.csv` explicitly state: ten patients, five primary and five lymph-node metastases; individual donor identifiers/pairing are not provided; numeric library suffixes are not treated as paired patients. All ten `patient_id` entries are blank.
- P2Mdb sample identity is sourced from the GEO sample record and deposited matrix filename. No PT1–MET1 (or equivalent) donor pairing is asserted.
- Individual GSM metadata inspected for PT2 provides tissue type and sample label, not donor ID.
- P2Mdb README documents source-barcode gaps and unresolved cell identities; absent expression is not imputed.

## P2Mdb internal source checks
- Pinned RDS revision: 41927566e6d32039ad1c68bc5e8eda7a8cd17e15.
- 83,137 cells; 31,366 genes; 193,212,166 sparse stored values.
- RNA counts layer is nonnegative integer-valued.
- 10 unique sample labels and exact internal sample/lineage count parity.
- Third-party SingleR Human Primary Cell Atlas cluster predictions with manual marker review; no author labels are available. Broad lineages only; malignancy is not inferred. Unresolved identities are retained (2,268 cells).
- Endpoint exclusion for SPP1/CXCR4 from annotation is not certified.
- GEO GSM processing description reports CellRanger 3.1.0 and QC thresholds >500 detected genes and <25% mitochondrial reads. P2Mdb processing_parameters records min.features=200, nCount_RNA>200 and percent.mt<15, plus doublet detection and Harmony. The RDS is therefore a further processed object, not an assumed cell-identical copy of the GEO matrices.

## Sample-level descriptive composition
- Primary: T-cell mean 33.98%, median 37.36%; macrophage mean 8.14%, median 7.57%.
- Metastasis: T-cell mean 57.17%, median 66.88%; macrophage mean 1.10%, median 0.60%.
- Descriptive mean difference: T cells +23.19 percentage points; macrophages -7.04 percentage points.
- These are unpaired sample-level summaries, not patient-level inference.
- Primary oral tumor versus lymph-node metastasis is a tissue-compartment contrast; differences cannot be attributed to metastasis biology alone.

## Frozen eligibility rule
At least 50 cells per lineage per specimen and at least four eligible specimens per arm:
- T cell: 5/5 Primary and 5/5 Metastasis eligible at thresholds 20, 50, 100, and 200 cells.
- Macrophage: 5/5 Primary and 3/5 Metastasis eligible at 50 cells; fails the four-per-arm feasibility rule. Do not relax the threshold or substitute endpoints post hoc.

## GEO-to-P2Mdb count-parity audit
- Official GEO RAW archive: 639,815,680 bytes; SHA256 4e16b9dd7b861805711063a60c0bfa0f789b14ebf838d23e1a45b1d7aae2a50d.
- P2Mdb RDS: 1,095,127,240 bytes; SHA256 a8cefcb0aa66cee154ec8553bf476f1507c05527256f63ecfaaee3a634086614.
- Run 47596288479 checked 10 samples but its artifact did not retain per-sample exception details; 0/10 exact parity was confirmed. This is not evidence of 10 count mismatches.
- Follow-up Run 47596882355 preserved per-sample errors: all 10 samples failed exact GEO-barcode-to-P2Mdb-source_barcode matching. Therefore gene-by-cell count comparison was not reached. Do not describe this as count-value mismatch.
- The exact-barcode failure is consistent with the P2Mdb README's documented source-barcode gaps. No suffix stripping, prefix removal, fuzzy join, or barcode normalization was applied.
- Result artifact: 15965585727, SHA256 5b12fb24a98783a0619add4adf014a35bfbbdd491febc27a75a7ae97e6740035.

## Scientific disposition
- Donor pairing: HOLD; the P2Mdb source explicitly does not provide individual donor pairing, despite the contradictory GEO Overall Design sentence.
- Individual PT-to-MET donor map: unavailable; do not pair by numeric sample suffix.
- GEO-to-P2Mdb exact barcode/count parity: HOLD; no exact barcode mapping, so count-value parity is unassessed.
- T-cell composition: exploratory eligibility and descriptive evidence only.
- Macrophage/SPP1 endpoint: fails frozen sample feasibility gate.
- No paired model, expression test, endpoint claim, or Scientific PASS is authorized by these results.
