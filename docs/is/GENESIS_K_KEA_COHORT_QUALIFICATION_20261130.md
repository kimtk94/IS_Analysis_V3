# GENESIS-K / KEA external cohort qualification — proposed, not approved
Date: 2026-11-30 KST. Status: HOLD. No external request sent.

## Scope
Preserve the existing 24 fixed markers, 48 LAS ancestry-by-marker request cells, and separate proposed 48 direct SVS–CES cells (#421). This document adds cohort-level provenance, not another test family. A Korean EAS cohort alone cannot independently replicate a two-ancestry contrast. No individual-level genotypes, phenotypes or identifiers are requested here.

## Source evidence
- KSE102975: protocol reports Asian Screening Array v2.0, platform label GPL28271; KEA to GEO namespace equivalence unknown.
- Exact GEO direct read, run 46294257995, job 141444527257, artifact 15322319874: GPL28271 = Illumina HorvathMammalianMethylChip40 BeadChip; GPL33106 = Infinium Asian Screening Array-24 v1.0 BeadChip.
- Original report's keyword flag was false for MethylChip despite correct title; classifier correction at f4fc0a89a0b9fb23c5c76509da4ee0efa9c444aa, execution unverified at authoring.
- GENESIS-K registration and KEA accession linkage not certified; later recruitment does not demonstrate participant independence.

## Cohort-level evidence required before requesting aggregate results
| Field | Required evidence | Current |
|---|---|---|
| cohort_id / registry_accessions | Signed or published linkage of cohort to registry study/batches; deduplicated cohort definition | HOLD |
| data_governance | Approval and allowed release of non-identifying aggregate results | HOLD |
| recruitment / selection | Dates, site coverage, inclusion/exclusion, recurrent events and ascertainment; selection due to antithrombotic failure | HOLD |
| case_definition | TOAST or documented equivalent; LAS and direct SVS/CES definitions; adjudication and unknown subtype handling | HOLD |
| control_definition | Source, eligibility, sampling, ancestry and ascertainment; no assumption of control availability | HOLD |
| overlap_evidence | Documented non-overlap with discovery cases and controls, or quantified overlap/covariance for separately reviewed design | HOLD |
| platform_identity | Vendor product, version, manifest revision, build and manifest hash; reconcile registry label | HOLD |
| imputation | Pipeline, reference panel/build/version, dosage coding and per-marker INFO; distinguish directly typed from imputed | HOLD |
| model | Covariates, ancestry QC, relatedness, effect scale and exact analysis model; separate LAS case-control from direct SVS=1 CES=0 | HOLD |
| sample_counts | Unique eligible cases and controls (or SVS and CES); marker-specific analyzed counts and missingness | HOLD |

## Aggregate response
Use original LAS template docs/is/external_las/aggregate_response_template.tsv from commit a1e73db8beda7c34e7311d58559c5d9ce304c678 (Git blob 69a1d8d8516dabc215efb8fd74fc272d40cc4a99) and separate direct case-case proposal #421. Preserve fixed allele/build/position and NOT_RECEIVED status for unavailable ancestries. Include returned allele/build/position, per-marker genotyping/imputation classification, INFO, beta, SE, p, EAF, marker counts, model and phenotype IDs and references to cohort-level approval/overlap evidence. No fabricated records. Do not equate an INFO threshold or valid numerical response with scientific replication. Single-ancestry results are supportive association evidence only, not replication of the cross-ancestry difference. Confirm analysis plan and multiplicity before inspecting new outcomes.

## Stop rule
Do not select a substitute manifest, download individual-level data, contact external institutions or start association tests based on this document. If exact assay and eligible independent cohort cannot be certified, retain HOLD and redirect to other available research tasks.
