# Fixed24 historical selection provenance and novelty boundary
2026-12-01 | Scientific HOLD | Follow #939, #964–965, #967–969. No change to fixed192/158/34, statistical results or immutable manuscript v7.

## Actual source readback
Read exact historical table at commit 0bf646fd6f29322d17da878253f37def24c01c74, path docs/data/is/IS_30_REGIONS_SIX_OUTCOMES_GWAS_CONTEXT_500KB.tsv; tree identifies blob b34b4ae84ea4e5b0c72e3982d530a048cc9be5ca, size 51628. Parsed returned TSV directly (180 unique region×dataset rows, six datasets, 30 GWS_EAS_AIS rows). Cross-checked historical audit scripts scripts/is/audit_is_eas30_crossgwas_source_leads.py and scripts/is/audit_gws_eas_24_leads_original.py and #349 extension. No original GWAS downloads, no new association or independent cryptographic recomputation of blob SHA. 
Within the GWS_EAS_AIS rows classify empty group_source_lead_variant as missing, A/T and C/G as palindromic, others as retained. Compare coordinate plus unordered allele pair (no complement rescue) for group_source_lead_variant vs best_variant. Count numeric group_source_lead_p at strict thresholds; thresholds nested. All 30 regions have one identical source_region_lead across their six outcome rows; all 28 present EAS AIS source keys match the historical source lead by unordered pair. Thus the 24 are historical source-region representatives recoverable in EAS AIS, not necessarily the top EAS AIS SNP in each region.

| Group | N | Source lead P<5e-8 | P<1e-6 | P<.05 | component_has_GWS=1 | Same key as EAS AIS best_variant | best_p strictly lower than source lead P |
|---|---:|---:|---:|---:|---:|---:|---:|
| Retained nonpalindromic | 24 | 1 | 10 | 22 | 4 | 12 | 12 |
| Palindromic HOLD | 4 | 2 | 2 | 4 | 3 | 2 | 2 |
| Missing | 2 | NA | NA | NA | 0 | NA | NA |

Retained original_source_phenotypes literal labels: AS 6; AIS 6; AIS;AS;ischemic_stroke 3; CES 3; ischemic_stroke 2; LAS 2; AIS;AS;SVS;ischemic_stroke 1; SVS 1. Two explicit LAS labels: G0011 and G0014. No inference that literal labels establish prospective selection rule or original cohort independence.

## Key result selection context
G0014 historical source lead GRCh37 10:36122291:C:T (project anchor rs2767060; compare #938 and v7). Original source phenotype label LAS. Archived EAS AIS P=.1193; EAS LAS P=1.38e-7, equal to that region's LAS best_p. EAS AS .1264, CES .2873, SVS .1361, BBJ_IS .624664955982498. These are historical table values, not new tests. This is direct evidence the LAS signal was present in the historical source table before the fixed subtype extension. It is not a selection-independent finding; neither a simple AIS P-threshold correction nor a selection-adjusted familywise guarantee is justified. Retain conditional nominal/Bonferroni arithmetic unchanged. Full original region construction and ranking rules/covariance not reconstructed; exact magnitude of selection bias unknown.

## Novelty comparison
Prior #921/#939 already cover MEGASTROKE/GIGASTROKE, GBMI, multi-ancestry fine-mapping and molecular integration; no claim of first ancestry heterogeneity analysis. Additional targeted literature:
- Palmer & Pe'er, 2017, PLoS Genetics, DOI https://doi.org/10.1371/journal.pgen.1006916: discovery effect inflation and locus-specific sample size affect replication expectations.
- Accurate modeling of replication rates in GWAS by accounting for Winner's Curse and study-specific heterogeneity, G3 2022, DOI https://doi.org/10.1093/g3journal/jkac261: joint modeling framework, not a correction validated on our selected panel.
- Review and further developments in statistical corrections for Winner's Curse in genetic association studies, PLoS Genetics 2023, DOI https://doi.org/10.1371/journal.pgen.1010546: ranking and selection bias; no correction applied here.
- GBMI (Surakka et al. 2023, DOI https://doi.org/10.1016/j.xgen.2023.100345) already studies ancestry/sex heterogeneity and discusses phenotyping/ascertainment and winner's curse. GIGASTROKE (DOI https://doi.org/10.1038/s41586-022-05165-3) already reports limited subtype follow-up.
Bounded targeted literature search; no systematic review or priority certification.

## Manuscript v8 proposed amendments (do not overwrite v7)
Methods: We retrospectively evaluated 24 nonpalindromic historical source-region representatives with recoverable EAS AIS summary statistics from a 30-region, six-outcome archive. The historical panel includes source regions labelled by stroke subtypes; it was not selected independently of the available stroke outcomes.
Results: Twelve of the 24 retained representatives matched the lowest-P EAS AIS variant by coordinate and unordered allele pair. Only one retained representative reached EAS AIS genome-wide significance. The G0014 anchor had a historical LAS label and the same EAS LAS P-value as the subsequent extension. These findings characterize selection provenance and do not create new associations.
Discussion: The covariance-bounded Bonferroni contrast is conditional on the reported estimates and fixed comparison family; it cannot remove upstream outcome-informed selection, winner's curse or uncertainty about comparable estimands. The main contribution is a transparent regional sensitivity analysis with explicit selection, LD, molecular and replication limitations, not new locus discovery or a novel statistical method.

## Next gate
Reconstruct original region discovery rules only if a distinct authoritative source exists; otherwise preserve uncertainty and prioritize independently selected/independent LAS evidence. No new formal coloc, causal ranking, confirmation, CI or main merge. No Drive backup in this turn; no external contact, schedule change or other worker edits. This is new provenance interpretation and descriptive calculation on historical data, not a new GWAS result.
