# Master Degree Batch 002 - new analysis adapters
Scope: masters-non-is only. Frozen source/endpoint contracts, not scientific promotion.
- muscle: GSE277819, 27 author-identified triplets, SV2B and ROBO2, full-universe edgeR TMM robust donor-blocked QL; 4-set vs 1-set primary exploratory, two baseline contrasts secondary; Holm 6, genomewide BH. PMID40839394; NCBI Gene 9899/6092. This is a perturbation analysis, not GWAS replication.
- ckd: PR1058 B09, GSE183276 count RDS with exact barcode, integer, donor, feature and design gates. No rounding fractional corrected counts. INHBB primary, FAP/AGER fixed secondary, 20/50/100 PT cells; CKD vs Ref. HOLD if gate fails. Technical confounding must be reviewed; no controlled FASTQ.
- ocular: PR1058 fixed13 and prior GSE301517; NEW leave-one-strain and pseudocount sensitivity 0.1/1/2, equal strain weights. Selected panel is not independent replication; no gene p-values.
- oral: PR979 fixed SPP1/CXCR4 and public source hashes; NEW full-universe TMM edgeR robust QL as sensitivity to prior exact permutation analysis. Nine bulk samples only.
- hcc: PR620 existing HCC 58 pairs, NEW CCA 91-pair comparator. Frozen unique probes, between-disease Welch test of within-donor tumor-normal changes, Holm three; no pooling of diseases or independent HCC claim.
- skin: PR606 significant-pair table 1,765 rows, zero exact GCC2; no full cis source; HOLD, do not repeat identical source.
- metabolic: PR23 static CI passed, controlled longitudinal input not verified; HOLD, no run without authorization or qualifying public aggregate input.
No MR, IS, new controlled data, or main changes. All outputs aggregate only. Jobs use max-parallel 4, independent failures and collected results. The 5 adapters are distinct work packages, not all 42 science tasks.

