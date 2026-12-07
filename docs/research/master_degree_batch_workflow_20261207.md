# Master Degree non-IS batch queue

Seven tracks; initial queue, not canonical scientific completion denominator. Metadata and scientific gates separate. No new MR or controlled data.

Roles: source auditor, data engineer, analyst, independent reviewer, scientific writer. Four workers; max 64 public-engine tasks per run. Only dependency-ready work; do not repeat identical blocked jobs.

## Glaucoma / ocular

Singh 2026 human TM DEX perturbation; Tian 2024 cultured versus in situ TM; bovine GC-responder protocol. Separate perturbation from POAG disease and species-level evidence.

PR references: #1061, #1056, #1049, #1058

Public sources: 41890121, 38746421, 10.1371/journal.pone.0169671, GSE301517, GSE263230, GSE236302

- **design / source_auditor**: Freeze Human 16 libraries/8 donors, Fixed82, Selected21, ECM16, 241-gene panel and fixed13; reconcile donor/passage and design against author metadata. Gate: frozen literature methods and design/endpoint receipt.
- **input / data_engineer**: Resolve bovine protocol versus empirical strand orientation and rat fixed82 orthology. Require per-run strand, reference hash, exact paired donor identity and unique orthology; HOLD if absent. Gate: verified data provenance, integrity, eligibility and design.
- **primary / analyst**: Human DEX paired donor-level fixed13 contrast using length/count-aware normalization; full-gene normalization and frozen endpoint. No bovine contrast without passing strand gate. Gate: reproducible effect/uncertainty with frozen denominator and explicit statistical QC.
- **sensitivity / analyst**: Predeclared donor-block and count/length sensitivity; fixed82/Selected21 supportive only; retain all exclusions and effect uncertainty. Gate: all prespecified sensitivity results including exclusions.
- **replicate / independent_reviewer**: Compare independent GSE301517 DEX directions, GSE263230 disease context, and qualified animal data separately; no POAG causality from DEX. Gate: independent compatible cohort and reproducible output or explicit HOLD.
- **write / scientific_writer**: Reproduce figures and methods with source-traced results, novelty comparison, and limitations. Gate: figure/table-to-result trace and independent scientific review.

## CKD

Hirohama 2025 kidney proteogenomics, Sheng 2021 cell-type kidney eQTL, 2024 fibrotic atlas. INHBB mechanism already published; B09 tests a narrower donor-level PT association.

PR references: #1058, #340, #341

Public sources: 40796935, 10.1038/s41588-021-00909-9, 10.1038/s41588-024-01802-x, 34543458, GSE183276, GSE211785

- **design / source_auditor**: Freeze B09 CKD vs Ref, literal PT subclass, INHBB primary and FAP/AGER secondary, 20/50/100 cells; separate 45 metadata IDs from eligible donors; exclude AKI. Gate: frozen literature methods and design/endpoint receipt.
- **input / data_engineer**: Acquire official GSE183276 count RDS; hash, integer nonnegative counts, exact cell/feature joins, full universe, technical aggregation and design rank; require >=10 eligible donors per arm. Gate: verified data provenance, integrity, eligibility and design.
- **primary / analyst**: Aggregate donor-level PT counts, TMM robust edgeR QL with condition and sex if estimable; report effect/CI and Holm for fixed secondary family; no MR or longitudinal inference. Gate: reproducible effect/uncertainty with frozen denominator and explicit statistical QC.
- **sensitivity / analyst**: Run 20/50/100-cell and sex-adjusted/unadjusted sensitivities; report attrition and underpowered fibroblasts rather than substituting endpoints. Gate: all prespecified sensitivity results including exclusions.
- **replicate / independent_reviewer**: Qualify GSE211785 modality-specific counts and donor identity; independent PT test only if exact mapping and adequate sample size; orig_ident is not certified donor. Gate: independent compatible cohort and reproducible output or explicit HOLD.
- **write / scientific_writer**: Create donor flow and primary effect figure/table, distinguish tissue association from published genetic/clinical claims. Gate: figure/table-to-result trace and independent scientific review.

## Oral squamous cell carcinoma

Koh multiregional OSCC; Horny 2023 primary, metastatic and unaffected nodes. Donor and tissue contrasts differ.

PR references: #1060, #987, #1011, #979

Public sources: 41054545, 37076857, GSE198315, GSE195655, GSE322620, GSE176221

- **design / source_auditor**: Freeze SPP1/CXCR4 and T-cell endpoints, explicit paired tissue contrast; resolve GSE322620 GEO/P2Mdb lineage failure without guessing IDs. Gate: frozen literature methods and design/endpoint receipt.
- **input / data_engineer**: Read #987 ten-pair corrected-matrix evidence, qualify exact barcodes, count type, donor identity and GSE195655 author labels; no controlled FASTQ. Gate: verified data provenance, integrity, eligibility and design.
- **primary / analyst**: Apply fixed patient-level T-cell proportion and CXCR4 endpoint, >=8 evaluable pairs for CXCR4; Holm two; no NB on corrected fractional counts. Gate: reproducible effect/uncertainty with frozen denominator and explicit statistical QC.
- **sensitivity / analyst**: Check deterministic QC, cell minimum, annotation and leave-one-donor-out; no cell-level pseudoreplication or post hoc SPP1 claim. Gate: all prespecified sensitivity results including exclusions.
- **replicate / independent_reviewer**: Validate within-donor metastatic vs unaffected node and independent clinical bulk source separately; compare only compatible endpoints. Gate: independent compatible cohort and reproducible output or explicit HOLD.
- **write / scientific_writer**: Produce evidence-bound effect and attrition figure; describe source parity, compositional and novelty limits. Gate: figure/table-to-result trace and independent scientific review.

## Resistance-training trainability

Gu 2026 GWAS of RT-induced lean mass (187 participants); human MoTrPAC acute exercise preprints; acute response is not chronic trainability.

PR references: #1014, #1012, #1009, #1008, #1006

Public sources: 42455518, 41867825, 41867848, GSE277819

- **design / source_auditor**: Freeze RT-response variants, phenotype/ancestry, fixed61/29/24 evidence panels; reconcile reported vs conventional GWAS significance. Gate: frozen literature methods and design/endpoint receipt.
- **input / data_engineer**: Qualify signed GTEx/FUSION sources, MoTrPAC modality/timepoint and GSE277819 responder labels; verify effect/SE, allele and build. Gate: verified data provenance, integrity, eligibility and design.
- **primary / analyst**: Build variant-to-gene and public molecular response evidence table; use only qualifying existing estimates; MR user-owned. Gate: reproducible effect/uncertainty with frozen denominator and explicit statistical QC.
- **sensitivity / analyst**: Compare GTEx/FUSION, timepoint and modality direction, leave-one-source-out; preserve denominator and missing SE. Gate: all prespecified sensitivity results including exclusions.
- **replicate / independent_reviewer**: Qualify independent responder transcriptomics; ALM/grip support separately, not equivalent replication of training response. Gate: independent compatible cohort and reproducible output or explicit HOLD.
- **write / scientific_writer**: Generate locus/perturbation figure and novelty review with small discovery-sample limitations. Gate: figure/table-to-result trace and independent scientific review.

## HCC

Paired tumor/non-tumor microarray cohorts GSE14520 and TIGER-LC; TIGER-LC includes CCA and requires HCC-only classification.

PR references: #581, #611, #575, #468

Public sources: 21159642, 28648284, GSE14520, GSE76297

- **design / source_auditor**: Freeze SQLE/ACACA and HCC-only paired contrast; distinguish historic 70 RNA sample inventory from exact matched pairs. Gate: frozen literature methods and design/endpoint receipt.
- **input / data_engineer**: Qualify GSE14520 author supplement and GSE76297 explicit donor crosswalk, platform and probe map; no order-inferred pairing. Gate: verified data provenance, integrity, eligibility and design.
- **primary / analyst**: Compute fixed two-gene paired normalized-expression effects with CI and Holm only on verified pairs; no DESeq2 on arrays. Gate: reproducible effect/uncertainty with frozen denominator and explicit statistical QC.
- **sensitivity / analyst**: Separate platform, cohort, probe map and exclusion sensitivity; qualify protein crosswalk separately. Gate: all prespecified sensitivity results including exclusions.
- **replicate / independent_reviewer**: Independent HCC-only TIGER-LC replication with comparable endpoints, no overlapping individuals or CCA mixture. Gate: independent compatible cohort and reproducible output or explicit HOLD.
- **write / scientific_writer**: Produce pair-flow and effect plot with source lineage and limitations against published subtype work. Gate: figure/table-to-result trace and independent scientific review.

## Skin pQTL / GCC2

Sun 2026 skin proteogenomics (248 individuals, 5774 proteins). GTEx skin eQTL is not independent skin pQTL replication.

PR references: #585, #606, #447, #646

Public sources: 42744774, 10.1126/science.aaz1776

- **design / source_auditor**: Freeze GCC2, original trait, ancestry, protein/variant identity and assay; do not substitute phenotype. Gate: frozen literature methods and design/endpoint receipt.
- **input / data_engineer**: Qualify primary paper supplement and significant-pair coverage; exact allele/build and distinguish not reported from null. Gate: verified data provenance, integrity, eligibility and design.
- **primary / analyst**: Reconcile published pQTL/eQTL effect/SE/P in fixed table; no new MR or causal inference. Gate: reproducible effect/uncertainty with frozen denominator and explicit statistical QC.
- **sensitivity / analyst**: Assess ancestry, tissue sun exposure and assay differences; separate nominal and adjusted thresholds. Gate: all prespecified sensitivity results including exclusions.
- **replicate / independent_reviewer**: Qualify independent human skin pQTL with exact protein and variant identity; HOLD if unavailable. Gate: independent compatible cohort and reproducible output or explicit HOLD.
- **write / scientific_writer**: Produce evidence matrix and significant-only publication limitations; no mechanism claim without support. Gate: figure/table-to-result trace and independent scientific review.

## Metabolic resilience

2024 cross-population proteomic aging and 2025 genetic determinants; metabolic resilience differs from age prediction.

PR references: #23

Public sources: 39117878, 40287427, 38747160

- **design / source_auditor**: Read PR23 frozen plan/shortlist; fix resilience phenotype, comparator and public versus controlled source boundary. Gate: frozen literature methods and design/endpoint receipt.
- **input / data_engineer**: Inventory actual stage outputs with authorized access; qualify summary sources, fixed panel, hashes and schema. Gate: verified data provenance, integrity, eligibility and design.
- **primary / analyst**: Reproduce eligible public aggregate or summary analysis and shortlist evidence only; MR user-owned; no controlled records. Gate: reproducible effect/uncertainty with frozen denominator and explicit statistical QC.
- **sensitivity / analyst**: Check phenotype, ancestry, assay, overlap and missingness; no discovery data reused as independent validation. Gate: all prespecified sensitivity results including exclusions.
- **replicate / independent_reviewer**: Qualify CKB and KoGES/BBJ public summary evidence separately from approved longitudinal access; controlled-data HOLD. Gate: independent compatible cohort and reproducible output or explicit HOLD.
- **write / scientific_writer**: Prepare evidence table and manuscript novelty against age clocks; no causal or longitudinal claims without results. Gate: figure/table-to-result trace and independent scientific review.

## Execution

Public engine branch: research/public-evidence-batch-20261207-111402 at ee2467d645ee5941673a20896bc45fc579f5ff3b. Explicit new IDs only. Prior results reusable by task hash. Scientific jobs remain waiting_gate until acceptance is independently evidenced.

## Verified queue tooling

Public engine retry: https://github.com/kimtk94/Codex/actions/runs/47808278674 (in progress at recording); first attempt failed fixed-size registry test, corrected without changing registry content. Execute the queue planner with a downloaded public registry and cumulative summary. The planner checks IDs, task SHA256, source, adapter type, checkpoints and evidence tier; it emits only methods/design review packets, not analysis authorization. Each scientific adapter must still be implemented/qualified and independently reviewed. Run offline unit tests before use.
