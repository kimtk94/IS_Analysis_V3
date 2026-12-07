# Master Degree Batch 004

64 registry work packages: 20 repaired retries and 44 new tasks, 7 non-IS tracks, max parallel 4, no fail-fast. Prior run 47812317316 produced 30 valid receipts: 5 analysis complete, 4 other completed inventories, 1 blocked, 20 failed. Retry 4 malformed TSV readers and 16 network-source errors. New PubMed primary route with bounded fallback and explicit blocked-source status.

New work: 5 actual expression analyses (4 paired cohorts, 1 descriptive OSCC context), 1 author DEG extraction, 4 aggregate comparisons, 2 design/metadata audits, 11 further source and paper qualifications plus targeted literature queries. Exact counts by kind are in the registry. All scientific status HOLD. No new MR, private patient inputs, raw sequences or IS edits. No automatic scientific promotion.

## Tasks

| ID | Topic | Kind | Source or query | Purpose |
|---|---|---|---|---|
| ckd-experiment-nesting | ckd | ckd_meta | GSE183276 | Assess patient-nested experiment versus cross-patient batch and PT donor eligibility; no pseudoreplication |
| hcc-cohort-direction | hcc | synthesis | hcc | Compare Basel and TIGER-LC sign concordance with denominators, no pooling scales |
| hcc-hbv-paired | hcc | paired | GSE121248 | 37 explicit individual-linked HBV HCC pairs; SQLE/ACACA, no demographic interpretation of swapped fields |
| hcc-singapore-paired | hcc | paired | GSE76427 | 52 author-linked tumor/adjacent pairs; SQLE/ACACA and unique platform probes |
| muscle-author-effects | muscle | author_effects | GSE137832 | Extract exact symbol row and author estimates for fixed24; no gene-wise p-value recomputation |
| muscle-derby-paired | muscle | paired | GSE47881 | 44 exact author pre/post pairs, frozen 24-gene panel across unique probes |
| muscle-panel-multiplicity | muscle | synthesis | muscle | Audit fixed24 across three contrasts, filtered denominator and adjustment |
| ocular-native-context | ocular | ocular_design | GSE263230 | Quantify culture versus native tissue by author glaucoma labels and passage metadata |
| ocular-perturbation-direction | ocular | synthesis | ocular | Compare fixed13 DEX vs TGF-beta2 direction without treating distinct perturbations as replication |
| oral-crosscohort-direction | oral | synthesis | oral | Compare GSE176221 bulk and GSE2280 independent primary tissue directions; distinguish cell-lineage endpoints |
| oral-dysplasia-context | oral | context_array | GSE30784 | Fixed SPP1/CXCR4 descriptive cancer-dysplasia-normal context, no metastasis endpoint |
| oral-margin-pair | oral | paired | GSE31056 | Author donor keys, explicit tumor and normal margin; BrainArray Entrez mapping gate |
| ckd-allograft-gate | ckd | geo | GSE195718 | Fibrotic allograft context only; 6 vs 3 author labels, source eligibility |
| retry-ckd-dkd-source | ckd | geo | GSE131882 | Qualify 3+3 nephrectomy diabetic nephropathy nuclei; not equivalent general CKD replication |
| retry-ckd-multimodal-gate | ckd | geo | GSE211785 | GEO assay-by-disease and SoupX evidence; count eligibility and donor fields; no inferred donor |
| hcc-small-pair-gate | hcc | geo | GSE84402 | Qualify independent 14-pair candidate, no inferred ordering |
| retry-hcc-hongkong-design | hcc | geo | GSE25097 | Qualify tumor/adjacent/cirrhotic/healthy and explicit donor fields; never infer pairing |
| metabolic-ckb-aggregate | metabolic | zenodo_record | 21503247 | Public author-derived aggregate source inventory; no new MR |
| ocular-demux-source | ocular | geo | GSE313736 | Confirm official assay structure and supplementary donor assignment availability; no donor genotypes |
| retry-oral-independent-design | oral | geo | GSE3524 | Qualify pathology status, primary vs node, tissue and donor labels |
| skin-author-code-deposit | skin | zenodo_record | 21234831 | Author code archive inventory and access; no execution of untrusted code |
| skin-gcc2-identity | skin | gene | 9648 | Exact human GCC2 GeneID/Ensembl/UniProt identity cross-check |
| skin-summary-deposit | skin | zenodo_record | 19638349 | Publisher file inventory, checksums, summary scope; no missing-as-null |
| ckd-allograft-paper | ckd | paper | 38994377 | Fibrotic allograft study method and data source |
| ckd-atlas-method | ckd | paper | 37468583 | Kidney atlas count processing, public data availability, and source design |
| ckd-diabetes-paper | ckd | paper | 31506348 | Early DKD nephrectomy study, contrast not equivalent to all CKD |
| hcc-singapore-paper | hcc | paper | 29117471 | Primary Singapore HCC study design and open methods availability |
| metabolic-gnhs-longitudinal | metabolic | paper | 39805987 | Longitudinal serum proteome, healthy aging score and source availability |
| metabolic-obesity-phenotypes | metabolic | paper | 38548792 | Metabolically healthy versus unhealthy obesity definitions and follow-up |
| metabolic-trajectories-paper | metabolic | paper | 42304453 | Repeated metabolic trajectories and proteomics, Chinese cohort |
| retry-metabolic-clock-method | metabolic | fulltext | PMC11405266 | Published 204-protein model data/code availability and cohort overlap inventory |
| retry-metabolic-genetic-source | metabolic | fulltext | PMC12033249 | Published proteomic age acceleration GWAS source and access availability; no MR |
| muscle-exercise-clock-paper | muscle | paper | 41449222 | Exercise intervention molecular adaptation and distinction from genotype response |
| muscle-volume-paper | muscle | paper | 40839394 | Training-volume randomized limb design, repeated measures and data availability |
| ocular-cell-identity-paper | ocular | paper | 38746421 | Culture versus native tissue method eligibility |
| ocular-tgf-paper | ocular | paper | 39214330 | TGF-beta perturbation experimental unit and treatment protocol |
| oral-dysplasia-paper | oral | paper | 18669583 | Primary OSCC and dysplasia study design |
| ckd-ambient-correction | ckd | literature | (kidney OR renal) AND (SoupX OR ambient RNA OR corrected counts) AND (single-cell OR single-nucleus) AND (pseudobulk OR differential expression) | Count-type and statistical compatibility |
| ckd-independent-fibrosis | ckd | literature | (kidney fibrosis OR chronic kidney disease) AND (single nucleus RNA sequencing OR single cell RNA sequencing) AND (biopsy OR donor) AND (proximal tubule OR tubular) | Additional public donor-level kidney sources |
| retry-ckd-inhbb-novelty | ckd | literature | (INHBB OR activin B OR FAP OR AGER) AND (kidney fibrosis OR chronic kidney disease) | Separate published mechanism from patient-level association |
| retry-ckd-raw-alternative | ckd | literature | kidney AND (chronic kidney disease OR diabetic nephropathy) AND (single cell OR single nucleus) AND (proximal tubule OR pseudobulk) | Locate public integer-count donor cohort |
| hcc-etiology-confounding | hcc | literature | (hepatocellular carcinoma AND (SQLE OR ACACA)) AND (HBV OR HCV OR cirrhosis OR etiology) | Etiology confounding in fixed lipid targets |
| hcc-lipid-program | hcc | literature | (hepatocellular carcinoma OR cholangiocarcinoma) AND (cholesterol biosynthesis OR fatty acid synthesis) AND (paired OR proteomics OR spatial) | Independent pathway and protein validation design |
| retry-hcc-novelty | hcc | literature | (hepatocellular carcinoma AND cholangiocarcinoma) AND (SQLE OR ACACA OR lipogenesis) | Prior cancer-type specificity and confounding |
| retry-hcc-validation-method | hcc | literature | hepatocellular carcinoma AND (SQLE OR ACACA) AND (paired OR proteomics OR validation) | Find independently sampled tissue and protein validation |
| metabolic-resilience-definition | metabolic | literature | (metabolic health OR metabolic resilience OR metabolically healthy obesity) AND (proteomics OR protein biomarkers) AND (longitudinal OR trajectories) | Persistent versus transient phenotype, distinguish age prediction |
| retry-metabolic-novelty | metabolic | literature | (metabolic resilience OR metabolically healthy obesity OR proteomic aging) AND (proteomics OR proteomic) AND (cohort OR longitudinal) | Differentiate resilience from age prediction and obesity |
| retry-metabolic-replication | metabolic | literature | (KoGES OR China Kadoorie Biobank OR BioBank Japan OR Taiwan Biobank) AND (proteomics OR pQTL) AND (metabolic OR aging) | Find public aggregate and East Asian replication sources |
| muscle-limb-design | muscle | literature | resistance training AND (unilateral OR contralateral OR within-subject) AND (RNA sequencing OR transcriptome OR gene expression) | Paired limb and volume-specific design |
| muscle-phenotype-method | muscle | literature | (resistance training OR resistance exercise) AND (muscle hypertrophy OR lean body mass) AND (transcriptome OR proteome) AND (responders OR individual variation) | True response phenotype and independent cohorts |
| retry-muscle-gwas-novelty | muscle | literature | resistance training AND (genome-wide association OR trainability OR genetic variants) AND (lean mass OR hypertrophy) | Compare true training-response phenotypes |
| retry-muscle-transcript-validation | muscle | literature | skeletal muscle AND resistance training AND (transcriptome OR RNA sequencing) AND (longitudinal OR hypertrophy) | Independent pre/post tissue studies |
| ocular-donor-method | ocular | literature | trabecular meshwork AND (single cell OR single nucleus) AND (demultiplexing OR donor OR pseudobulk) | Author donor linkage and cell-state analysis designs |
| ocular-ecm-mechanics | ocular | literature | trabecular meshwork AND (TGF-beta OR dexamethasone) AND (extracellular matrix OR stiffness) AND (transcriptome OR proteome) | Mechanistic overlap and distinct stimuli |
| retry-ocular-clinical-validation | ocular | literature | glaucoma AND trabecular meshwork AND (single-nucleus OR single-cell) AND (donor OR disease) | Independent clinical cell-specific cohort |
| retry-ocular-dex-novelty | ocular | literature | trabecular meshwork AND (dexamethasone OR glucocorticoid) AND (transcriptomics OR RNA-seq) | Prior perturbation and candidate novelty |
| oral-myeloid-source | oral | literature | oral squamous cell carcinoma AND (SPP1 OR osteopontin) AND (macrophage OR myeloid) AND (spatial OR single cell) | Compartment-specific versus bulk effects |
| oral-node-design | oral | literature | oral squamous cell carcinoma AND (CXCR4 OR CXCL12) AND (lymph node OR metastasis) AND (primary OR paired) | Matched primary/node designs and clinical N stage |
| retry-oral-novelty | oral | literature | oral squamous cell carcinoma AND (SPP1 OR CXCR4) AND (lymph node metastasis OR macrophage) | Assess prior claims and cell composition |
| retry-oral-validation | oral | literature | oral squamous cell carcinoma AND lymph node metastasis AND (single-cell OR transcriptome) AND (paired OR patient) | Identify independent donor-level study |
| retry-skin-gcc2-context | skin | literature | (GCC2 OR GCC185 OR RANBP2L4) AND (skin OR psoriasis OR dermatitis OR leprosy) | Target mechanism/phenotype specificity; no MR |
| retry-skin-pqtl-novelty | skin | literature | skin AND (proteomic quantitative trait loci OR pQTL OR proteogenomics) | Find independent human skin pQTL resources |
| skin-cis-coverage-method | skin | literature | (skin OR dermis) AND (cis-pQTL OR proteomic quantitative trait loci) AND (mass spectrometry OR proteomics) | Ascertainment and complete cis-summary availability |
| skin-protein-context | skin | literature | (GCC2 OR GCC185 OR RANBP2L4) AND (Golgi OR trafficking OR inflammation) | Biological context without substituting disease or protein |

## Method boundaries

GSE76427: exact author patient ID and tissue, 52 pairs, RSN author scale. GSE121248: exact individual ID, 37 pairs, log2 RMA, demographic fields not used. GSE47881: 44 complete pre/post pairs; MAS5 log2(signal+1), fixed24 exact probes. GSE31056: BrainArray alternate CDF, exact Entrez identifiers required; no assumed default-platform mapping. GSE30784: diagnosis context, no metastatic endpoint or patient-level p-values. All probe families adjusted; no cross-platform pooling.
CKD: donor-nesting metadata review only, not retrying invalid fractional counts. Literature inventory is not scientific review. New source content hashed and prior receipts preserved.
