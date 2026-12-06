# EAS LAS external replication: source eligibility and manuscript stop gate (2026-12-01)

Status: Scientific HOLD. Documentation of public source review, not a new association or source-byte CI verification. Fixed192/158 unchanged; follows #909–#911, #444, #446, #713, #756, #773, #826, #828, #855, #860.

| Source | Directly observed public evidence | Gate |
|---|---|---|
| Peng et al., Gene 928:148807, PMID 39094715, DOI 10.1016/j.gene.2024.148807 | Northwestern Chinese stroke GWAS abstract: 682 stroke cases, 692 controls; PMDA array; 30 reported genome-wide significant SNPs. Abstract does not establish LAS-only phenotype, exact frozen anchor summary rows or discovery nonoverlap. | HOLD_PHENOTYPE_TARGET_OVERLAP; do not treat absence from abstract as absent genotype. |
| BBJ PheWeb downloads, https://pheweb.jp/downloads | Public inventory reviewed: BBJ ischemic stroke 22,664 cases, 152,022 controls; no matching atherothrombotic entry in the returned listing. This is an AIS phenotype, not a TOAST LAS source. #264 historical BBJ comparison is retained. | NOT_DIRECT_LAS; inventory not proof no subtype data exist elsewhere. |
| Mishra et al., Nature 2022, DOI 10.1038/s41586-022-05165-3 | Original publication reports external follow-up 89,084 stroke cases and 1,013,843 controls, limited to AS/AIS because of subtype ascertainment constraints. | External replication of original GWAS does not replicate this LAS contrast. |
| Taiwan Han Chinese, PMID 27025970 | 444 LAA cases/1,727 controls and 319/1,802 second-stage samples; published chr14 PTCSC3 findings. Prior #444/#446 audits retained. | HOLD exact chr10 target data and nonoverlap with discovery. |
| TOPMed #910 | Last known run 46563982679 failure; original manuscript evidence from prior review not promoted to machine verified. | HOLD; no rerun of failed XML endpoint. |

Sources: https://pubmed.ncbi.nlm.nih.gov/39094715/ ; https://pheweb.jp/downloads ; https://www.nature.com/articles/s41586-022-05165-3 ; https://pubmed.ncbi.nlm.nih.gov/27025970/ .

## Novelty boundary / manuscript discussion

GIGASTROKE already established cross-ancestry stroke genetics, subtype analyses, internal cross-ancestry comparisons and external AS/AIS follow-up. Our contribution is a conditional, retrospective comparison of frozen regional markers across subtype and ancestry with explicit covariance bounds and cross-release LD tagging compatibility (#349, #911), not discovery of a new causal locus or a validated ancestry-specific mechanism. The EAS-based historical selection restricts confirmatory inference.

Suggested Discussion: Independent validation of the LAS-specific ancestry contrast was not possible with the publicly accessible eligible summary data identified in this review. The external follow-up in the original GIGASTROKE report was restricted to all stroke and all ischemic stroke. Public broad-phenotype stroke GWAS data cannot resolve whether the reported LAS contrast reproduces in a separate clinically classified East Asian cohort.

## Stop/reopen rules

Suspend repeated search of the same public datasets unless a new accession/release, author-provided aggregate results (received through authorized channels), or documented independent cohort becomes available. Reopen only if clinically adjudicated LAS/LAA case-control phenotype, ancestry, exact rs2767060 T/C (and fixed rs2767061, rs994544) key and effect allele, beta/SE/P and estimand, sample overlap and ascertainment can be assessed. For confirmatory analysis define protocol before inspecting new effects; preserve prior family and exploratory results. No proxy, ICAS/ICAD, case-case, AIS or multi-ancestry result promoted as direct LAS replication. No external requests made. Continue formal coloc eligibility or manuscript evidence integration while replication remains HOLD.

No new GWAS, file transfer, source-byte checksum, main merge, schedules or other worker changes.
