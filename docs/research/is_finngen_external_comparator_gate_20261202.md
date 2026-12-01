# IS-01/02/06 FinnGen external comparator gate — 2026-12-02

Scientific HOLD. No new association or independent LAS replication. Existing v13 and fixed192/158/34 remain unchanged.

## New source qualification

Public Risteys R14 endpoint I9_STR_EMBOLIC (https://risteys.finngen.fi/endpoints/I9_STR_EMBOLIC): hospital discharge/death codes I63.1, ICD9 4341A, ICD8 43400|43499; post-genotype-QC cases 1995, control exclusion I9_CEREBVASC. Not adjudicated TOAST LAS or CES. I9_STR_EMBOLIC_WITH_FLIMMER (https://risteys.finngen.fi/endpoints/I9_STR_EMBOLIC_WITH_FLIMMER): requires I9_AF and includes I9_STR_EMBOLIC, controls exclude I9_AF, 1093 post-QC cases. 1093/1995 = 54.79% descriptive nested endpoint count; not a validated etiologic CES fraction, no independent contrast. R14 phenotype counts not R13 GWAS denominators. Actual HTTPS HTML readbacks 1189698 bytes SHA256 c7b779076b2208ab29478726895d25a0fc1e29861623a63a3ebd996436bc0fac and 1024534 bytes bf62df9ceed4e902c2bee919cb7cbab034e9027826c2834c6168c08c0d1723a6.

## Fixed variant qualification
|rsID|GRCh38 chr:pos|Ensembl forward alleles|Association estimates|
|---|---|---|---|
|rs2129981|4:110783043|G/T|HOLD|
|rs2767060|10:35833363|C/T|HOLD|
|rs994544|10:36110736|A/G|HOLD|

Three actual Ensembl REST variation responses HTTP200, exact GRCh38 forward mapping, SHA256 respectively 9e05b5e17df4829a53f814803766565672bf0c932fef1b40a6e37c5165918d3f, 9befdb6c9173a09c64540708eff438eafc1286bd5109fabef170a3f645073dfd, 99b053544d8a224db459269d8830f50d1a5d8f673cba1a3e9d565d97f9f68f61. Three public results.finngen.fi variant HTML responses HTTP200 but no exact target rsID or requested endpoint tokens; r13.finngen.fi public pages returned identical 1134-byte HTML SHA256 0231584e1a05b1eb6df8e92173050e3eae6d6101e87828e63c9493763de752f4. No qualified beta/SE/P or absence inference; stop identical requests. Official summary-statistics access form not submitted; no bypass.

## New novelty and overlap comparator
GWAS-by-Subtraction Resolves Coronary Artery Disease-Related and Model-Defined Residual Genetic Components of Ischaemic Stroke, Genes 2026 Sep 1, DOI 10.3390/genes17091061, PMID 42792955, PMC13606438. Actual Europe PMC fullTextXML HTTP200 194649 bytes SHA256 ecba53a45ffd4ef35b654444b9bdf123079e381726d108ed2538e4d18a20db2b. Authors explicitly report GIGASTROKE EUR AIS FinnGen contribution 8851 cases and 174426 controls; 14.3%/14.1% of discovery AIS totals and potential R13 overlap up to 24.3%/39.1% under their cohort-count calculation. All 13 F2 leads concordant in R13, described as cross-implementation, not independent replication. These are published AIS-level counts, not LAS or CES overlap estimates, no participant-level certification. This paper establishes CAD-shared/residual genetic component analysis but not the same fixed EAS/EUR LAS contrast. No first-report claim. Prior BBJ/CKB/Taiwan/METASTROKE/EOSC gates remain.

Decision: FinnGen registry endpoints only contextual comparators after qualified effect extraction; not eligible independent LAS validation or exact CES benchmark. Focus on adjudicated subtype cohorts with disjoint membership and public target statistics, or event-specific QTL. No new CI, main merge, external contact, data access application, schedules, manuscript promotion or Drive save.
