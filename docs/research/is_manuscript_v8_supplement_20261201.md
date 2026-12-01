# Supplementary evidence update — Manuscript v8
Internal review only, 2026-12-01. Scientific HOLD. This is a delta companion; the immutable v7 supplement remains the complete record of S1–S12. Read together with [v8 main manuscript](is_unified_review_manuscript_v8_20261201.md) and [pinned v7 supplement](https://github.com/kimtk94/IS_Analysis_V3/blob/11c604a9a5a1736c6b455194104a3d47f7f8a005/docs/research/is_manuscript_v7_supplement_20261201.md). The old shorthand “EAS-selected” is superseded by the selection reconstruction below. No numerical association results were changed.

## S13. Historical selection and outcome reuse
Immutable historical source commit 0bf646fd6f29322d17da878253f37def24c01c74; 180-row table blob b34b4ae84ea4e5b0c72e3982d530a048cc9be5ca. Introduction commit 647a710224f60173f89ecfd342995ababc0aa0e5. Discovery code blob 3b6ddbd40ac1242aa2d52f3da88b7fd5c79c7eb7; merge code blob 6efc2fe89c9bc14fc4e660d94cf70dd57da02515; coverage code blob 5f605e764248a439701f852ad097096ce9a01e25.
Historical report: 6 GWAS, 45 phenotype-specific clusters (15 GWS), 30 overlap components. Actual archived table readback confirms 180 unique region-by-source rows, 30 components, 7 with GWS flag. Original intermediate cluster membership, complete historical input manifest and fresh full-GWAS replay unavailable in reviewed tree. Distinguish discovery thresholds <= from archived coverage counts <. Adjacent SNP gap >1 Mb splits source cluster, overlapping closed source intervals merge across studies; source minimum P representative, not AIS minimum P or LD-pruned locus. Missing INFO/EAF permitted; no observed per-variant QC inferred. +/-500 kb context applied afterward.

| Partition | N | Source lead EAS AIS P<5e-8 | P<1e-6 | P<.05 | Component GWS | Same key as contextual best |
|---|---:|---:|---:|---:|---:|---:|
| Retained | 24 | 1 | 10 | 22 | 4 | 12 |
| Palindromic HOLD | 4 | 2 | 2 | 4 | 3 | 2 |
| Missing | 2 | NA | NA | NA | 0 | NA |

All 28 recoverable keys match historical source representative. G0014 label LAS, GRCh37 10:36122291:C:T. Historical source lead and contextual counts:
| Source | Lead P | Contextual P<1e-6 | Contextual P<5e-8 |
|---|---:|---:|---:|
| BBJ IS | .624664955982498 | 0 | 0 |
| EAS AS | .1264 | 0 | 0 |
| EAS AIS | .1193 | 0 | 0 |
| EAS CES | .2873 | 0 | 0 |
| EAS LAS | 1.38e-7 | 12 | 0 |
| EAS SVS | .1361 | 0 | 0 |

G0014 LAS P equals contextual minimum and later reported LAS P. The subsequent EAS–EUR LAS comparison reused the same EAS association. The EUR estimates were not included in the documented original six-source screen, but do not make this selection-independent. No single threshold adequately reconstructs the selection event; no joint covariance or selective-inference correction. Fixed 192/158/34 retained. Bonferroni arithmetic and intervals remain conditional, not selection-adjusted familywise guarantees. Novelty limited to retrospective regional sensitivity application; references [16–18] in main text contextualize selection and winner's curse.

## S14. Derivative public GWAS credible-set inventory
Open Targets public GraphQL query on 2026-12-01, target GRCh38 chr10:34317740–36567620. Both exact study returns identified trait Large artery stroke, HTTP 200, count complete, no duplicate ID. EAS GCST90104547: count 0; EUR GCST90104542: count 1, chr7 lead 7_19009765_G_A, locus bounds 18837860–19199833, SuSiE-inf, out-of-sample LD. Neither returned inventory contains chr10 leads or overlapping loci. Optional release metadata request HTTP 400; no precise release certification. No claim that all possible fine-mapping outputs are absent; no association null or causal exclusion. GWAS-side regional signal LBF remains unavailable. See #968.
Artifact 15471371053, run 46616769658, 1540 bytes SHA256 e31dde2e9f9074da598622dcf65cd7f06a5daf6530241f8c4f7358406b9583c8. Raw study response digests (EUR/EAS): 4399d211b6b55d835ea86c69958b177ed5f04da11b20b90ebee005042aa087e1 / 05ae0c1f04e58eadc0c8401e6cd437d98a99258eeb17dabf6983eda5c762cd4b.

## S15. Hypothetical sequential replication joint power
Protocol proposal #950: A, independent EAS association; B, independent EAS–EUR contrast, tested after A. Both directional two-sided 95% CI lower bounds >0; no target substitution or prior outcome access. For hypothetical bivariate normal estimates X,Y, means muE=.3582*a, muU=0, fixed SE e,u and correlation r, A is X>z*e, B is X-Y>z*t, z=Phi^-1(.975). t=sqrt(e^2+u^2-2*r*e*u) when covariance known, or e+u for conservative bound. With standardized EAS variate q, integrate phi(q)*Phi((muE-muU+(e-r*u)*q-z*t)/(u*sqrt(1-r^2))) from (z*e-muE)/e to infinity. This accounts for the shared EAS estimator. A power is Phi(muE/e-z). B marginal and B conditional on A are also reported; multiplying marginal powers is not valid.
Grid a=.25,.5,.75,1; e=.04,.06,.08,.10,.12,.16; u=.02,.04,.06,.08,.10; r=-.5,0,.5; two rules = 720 rows. Priors not estimated; effects and precision hypothetical, comparable scales assumed. Frechet bounds, conservative ordering and six complete-null scenarios checked in #972; no general empirical calibration claim.

| Effect retention | SE combinations with joint power >=.8 (r=0, known covariance) | Conservative |
|---|---:|---:|
| .25 | 0/30 | 0/30 |
| .50 | 2/30 | 1/30 |
| .75 | 9/30 | 6/30 |
| 1.00 | 18/30 | 10/30 |

At a=.5, e=.08,u=.04,r=0: A=.6097954764, B marginal=.5169239921 and joint=.4814498135 (known covariance); B marginal=.2652743133 and joint=.2635863095 (upper bound). Conditional B given A .7895267055/.4322536321. At e=.04,u=.02 upper-bound joint=.9154158251 under half effect retention and r=0. No achieved sample size, empirical power, cohort eligibility or independent replication claim.
Artifact 15471837328, run 46619551204, 20065 bytes SHA256 2482437070b78e738540e74dfec0971b206b063e948939980d5c73dae32cb228; joint_power.tsv SHA256 a95ee866beb6f0ef5ccd30b6c1d7d83cdd08f20308abb9ee88b889a4262f63e2. Full 720-row grid, not a new association.

## S16. Experimental context and candidate cohort
CCNY: experimental context for CDK14/LRP6 Wnt signaling; tissue-dependent effects and intestinal counterexample. CCNY-AS1: separate transcript-level splicing hypothesis; no verified gene-specific vascular perturbation in bounded review. FZD8: rodent EPC siRNA differentiation/tube formation evidence, distinct from direct in-vivo FZD8 knockout and human LAS susceptibility. No causal ranking or new functional experiment. See #969 and main references [19–22].
Yixing clinical LAA case-control source [23], reported 1005 LAA among 2497 IS cases and 3135 overall stroke-free controls. Extracted genomic DNA and targeted two MEF2A variants only; no rs2767060 estimate. Retained DNA, consent/ethics, exact compatible LAA control set, genetic ancestry and case/control overlap unknown. Candidate for approved future targeted-genotyping collaboration only. No contact or data request. Do not add separate prospective cohort counts. See #967.

## Updated reviewer decision gates
R-selection: code-level reconstruction complete, outcome reuse documented; selective inference remains HOLD.
R-estimand: v7 S12 unresolved model/phenotype linkage remains HOLD.
R-GWAS-signal: derivative API inventory verified, release unknown and no regional signal, formal multi-signal coloc HOLD.
R-molecular: functional context only; allele-to-QTL-to-human-LAS link HOLD.
R-replication: protocol proposal and joint design feasibility complete as planning; no eligible independent estimates; HOLD.
R-novelty: narrow retrospective sensitivity analysis, no method/locus/causal priority claim.
R-transparency: retain original v7 supplement, figures, source archives and evidence register; no v8 final journal formatting or approval.

## Versioned provenance
v7 main and supplement immutable at 11c604a9a5a1736c6b455194104a3d47f7f8a005, blobs c5888e5a155f7eb95aa82368de2d73195c989c42 and e1847c3c76f185e19c760d7c743c7b0a4f3b1748. v7 inner ZIP 8738361 bytes SHA256 12b25b512cd6a840878cf512b82d2e47bf15af058cbfffc8596662321f4ad87a, outer SHA256 05c6f8bae3e86bcb39a6a573f24d838185a82846211809fb9ae0912fbbda5946; existing private Drive backup checksum matches. In this integration the v7 ZIPs and S14/S15 ZIPs were read locally and CRC/SHA256 checked; S15 720 rows and listed counts recalculated, S14 actual JSON checked. New v8 package and Drive backup pending.
PRs: #967 e3de38fb421623b4811c9633f96480e02b99d650; #968 b971118c16cd2af0f73f5560bdeb6f05af82bf19; #969 34e6c162f13aaf20215499e5ff439fabe1aa3eea; #970 1a1a8ffe32476eea9fe7c1cba05dbb4296ce608b; #971 98b713b975626b23c29a419df551905d63ed9748; #972 567340b0d757b927ccc8c6e89e32a784315d69a1. No new association tests, observed fine-mapping, formal coloc, independent replication, external submission, main merge, schedule change or other research modifications.
