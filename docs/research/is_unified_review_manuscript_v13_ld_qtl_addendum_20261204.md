# v13 companion — bounded HTRA1-region QTL coverage and external-LD compatibility

Internal editorial integration, 2026-12-04. Scientific HOLD; not submission-ready. Append-only companion to v13 original blob `a4139ae7a08e3ff3c512ba6af978fa4cd3e05bef`. S23 correction (922/176/1) and vascular companion remain in force. Suggested supplementary sections S30–S32, numbering provisional. No new statistical result is claimed by this editorial integration. Fixed192/158/34, rs2767060 contrast and historical selection rules remain unchanged. The chr10 HTRA1-region analysis and chr10 CCNY-region analysis are separate loci; do not combine their evidence into a molecular chain.

## S30. Methods and results — retrospective two-anchor residual concentration (CCNY region)

For each of two external LD releases (Phase3 and 30x) and each ancestry, we compared fixed predictions of the shared two-anchor model M2 and ancestry-specific two-anchor model M3 on 1,085 nonanchor markers, excluding fitted rs2767060 and rs994544. Gain was squared standardized residual under M2 minus that under M3. We ranked observed gains within stratum, summarized the contribution of the top 10 and 50 markers to the sum of positive gains, and recomputed net gain after excluding the top 50 without refitting. This is a post hoc fixed-prediction diagnostic, not held-out model validation.

| Reference | Ancestry | Top 10 positive gain (%) | Top 50 positive gain (%) | Net gain excluding top 50 |
|---|---|---:|---:|---:|
| Phase3 | EAS | 14.2880 | 52.2215 | 455.746511 |
| Phase3 | EUR | 7.4453 | 26.6623 | 38.034423 |
| 30x | EAS | 14.3478 | 52.4394 | 451.416961 |
| 30x | EUR | 7.3376 | 26.5304 | 39.041181 |

Gain sign agreed across releases for 1,082/1,085 EAS and 1,064/1,085 EUR markers (Spearman 0.998999 and 0.998460). Top-10 sets overlapped 10/10 in both ancestries. EAS gain was concentrated but not confined to the top 50. Shared reference participants, correlated markers, outcome-ranked removal and saturated anchor fits preclude independent validation, calibrated model choice and causal interpretation.

## S31. Methods and results — bounded QTL panel eligibility (HTRA1 region)

Using archived GIGASTROKE harmonized LAS rows (EAS GCST90104547, EUR GCST90104542) and nominal GTEx pituitary gene expression from eQTL Catalogue QTD000301, we evaluated the fixed GRCh38 chr10:122218108–122721234 interval. The three genes ARMS2, HTRA1 and PLEKHA1 had 2,027 exact position–rsID–unordered-allele records each (6,081 total; 1,966 position–allele sites per gene). Exact match, unique valid nonpalindromic GWAS SNP and numerical QTL eligibility were required; effects were aligned to the lexicographically greater allele. Record denominators are not independent variants or complete cis windows. P<=5e-8 is a descriptive signal-coverage cutoff, not an official GTEx discovery criterion.

| Panel | Records per gene | ARMS2 strong records (of 59) | HTRA1 strong records (of 8) |
|---|---:|---:|---:|
| Frozen dual-release LD | 848 | 15 | 3 |
| EAS summary eligible | 1022 | 15 | 4 |
| EUR summary eligible | 1126 | 45 | 3 |
| EAS expanded 30x LD | 1021 | 15 | 4 |
| EUR expanded 30x LD | 1121 | 43 | 3 |

PLEKHA1 had no records meeting the descriptive cutoff; its strong-record coverage is undefined. Shared summary eligibility was 853, with 169 EAS-only and 273 EUR-only and 732 neither, per gene. Of 49 strong omitted gene-QTL records (45 exact keys), no newly shared eligible key was recovered from the bounded harmonized archives; 30 EUR-only and one EAS-only eligible keys were recovered. Palindromic hm_code 5/6 records remained HOLD. No-position status is archive-specific, not absence from the original GRCh37 GWAS or biology.

The expanded reference LD matrices used 504 EAS and 503 EUR individuals from the same pinned 1000 Genomes 30x source, six identical tiles, exact allele pairs, complete valid dosage calls and nonzero variance. EAS retained 169/169 and EUR 270/273 unilateral candidates; old overlapping 850 keys per ancestry had maximum LD difference 0.0. Matrices were singular (rank 420/447; dimensions 1021/1121) with numerical PSD tolerance satisfied. Six population records failed the original allele gate. No individual genotypes were exported. Among unilateral retained markers, maximum r² against the 850 old-overlap keys was >=0.8 in 65/169 EAS and 132/270 EUR; five EUR markers had maximum r²<0.1. This is proxy coverage, not a count of independent signals. EUR ARMS2 strong unilateral markers (n=28) had median maximum r² 0.969215 (minimum 0.365511).

For QTL versus GWAS aligned EAF, median absolute differences on shared keys were 0.119527 EAS and 0.014780 EUR (n=853 each); unilateral medians were 0.101484 EAS (n=169) and 0.012854 EUR (n=273). The descriptive comparison does not establish QTL donor ancestry or matched LD. The expanded reference is GWAS-side public LD only. Full cis coverage, cohort-matched LD and eligible multi-signal molecular models remain unavailable; no formal colocalization or causal exclusion is warranted.

## S32. Methods and results — external LD compatibility and reporting precision (HTRA1 region)

For unordered pairs with r²>=0.8, define D=|Zi-sign(rij)Zj|/sqrt(2(1-|rij|)), with Z=beta/SE. Pairs with |r| within 1e-10 of 1 are treated separately, without dividing by zero. D>5 is a descriptive threshold, not a calibrated test. The same reference was also used with aligned QTL Z solely as a mismatch diagnostic. To assess reporting precision, we independently varied each reported beta and SE by +/-0.00005 (four-decimal rounding assumption) and +/-0.0005 (tenfold stress), bounded Z by its four corner ratios and computed the minimum possible signed difference. This assumes intervals contain the true unrounded values; the source rounding policy was not certified.

| LAS nondegenerate pair category | EAS D>5 / pairs | EUR D>5 / pairs |
|---|---:|---:|
| Old-overlap vs old-overlap | 0/7119 | 199/7744 |
| Old vs added | 4/1300 | 67/2325 |
| Added vs added | 0/1321 | 20/1123 |
| All expanded | 4/9740 | 286/11192 |
| Minimum D>5 under four-decimal scenario | 4/9740 | 280/11192 |
| Minimum D>5 under tenfold stress | 0/9740 | 237/11192 |

Degenerate high-LD pairs numbered 2,727 EAS and 4,526 EUR; signed Z intervals remained nonoverlapping in 2,170 and 4,325 under the four-decimal scenario, and 1,048 and 3,145 under stress. These counts are not independent errors. EUR maximum D was 30.470170 with lower bounds 30.339151 and 29.185414; 280 robust EUR edges involved 245 distinct endpoints, including 104 incident on rs2981745. Median SE ratio was 1.537594 for robust EUR edges versus 1.011858 for observed D<=5; median aligned EAF differences were 0.00895 and 0.0023. QTL D>5 counts for ARMS2/HTRA1/PLEKHA1 were 592/478/188 (EAS, 9740 pairs) and 106/47/38 (EUR, 11192 pairs); different panels preclude a matched ancestry inference.

Expansion did not resolve the EUR GWAS tail. Under the specified scenarios, reporting precision alone cannot account for most flagged EUR pairs. Variant-specific membership, imputation, regression design and cohort LD remain possible explanations. No causal decomposition, calibrated inference, variant deletion, H4, independent association or replication follows. Do not repeat same-input diagnostics without new source evidence.

## Proposed Brief Report integration (editorial candidate only)

Results insert: “In a separate HTRA1-region sensitivity analysis, ancestry-specific external reference panels retained 1,021 EAS and 1,121 EUR variants. Expansion improved molecular signal coverage but did not resolve EUR GWAS–LD incompatibility: 280 of 286 flagged nondegenerate high-LD pairs retained D>5 under a four-decimal reporting-precision scenario. These retrospective diagnostics did not establish a qualified molecular colocalization model.”

Discussion insert: “The restricted molecular analyses remain sensitive to regional variant ascertainment and reference mismatch. Shared-panel coverage should not be conflated with ancestry-specific molecular analysis eligibility. Expanded public LD matrices do not substitute for GWAS cohort or QTL donor LD. Reporting precision was assessed conditionally, not as a certified explanation of the discrepancy. Independent comparable LAS estimates and qualified complete regional molecular inputs remain necessary.”

Keep abstract, association table and original S23 correction unchanged pending investigator review. Detailed S30–S32 results belong in supplementary material; no causal ancestry, HTRA1 mediation or new locus claim.

## Evidence and reproducibility boundaries

- [Residual concentration](https://github.com/kimtk94/IS_Analysis_V3/pull/1039#issuecomment-7399621870), [run 46722706510](https://github.com/kimtk94/IS_Analysis_V3/actions/runs/46722706510), artifact 15527224635.
- [QTL coverage](https://github.com/kimtk94/IS_Analysis_V3/pull/1044#issuecomment-7400096581), [omitted variant trace](https://github.com/kimtk94/IS_Analysis_V3/pull/1044#issuecomment-7400169362), [separate panel coverage](https://github.com/kimtk94/IS_Analysis_V3/pull/1044#issuecomment-7401155038), [AF sensitivity](https://github.com/kimtk94/IS_Analysis_V3/pull/1044#issuecomment-7401264734).
- [Expanded LD readback](https://github.com/kimtk94/IS_Analysis_V3/pull/1044#issuecomment-7401704914), [run 47266739625](https://github.com/kimtk94/IS_Analysis_V3/actions/runs/47266739625), [artifact 15808904274](https://github.com/kimtk94/IS_Analysis_V3/actions/runs/47266739625/artifacts/15808904274), SHA256 5b5b8487210582c0638e4437600ba2f2bc68c8d9fa6fe0897f412bc912d396bb, 8,371,506 bytes. Workflow commit ab1f68477fb77941348bed8acfb2e7346ea23b4e on separate branch; prior indentation failure retained in run 47266706948.
- [Expanded Z–LD diagnostic](https://github.com/kimtk94/IS_Analysis_V3/pull/1044#issuecomment-7401790392), [rounding sensitivity](https://github.com/kimtk94/IS_Analysis_V3/pull/1044#issuecomment-7402084119).
- Inputs: nominal QTL artifact 15713160609, regional GWAS 15543715992, frozen 30x LD 15542528793 and Phase3 LD 15712716639. The comments record prior execution and digest checks; this editorial step does not rerun those analyses or independently reverify all ZIP bytes.

No author approval, journal selection, final figure generation, complete executable supplement packaging or verified Drive backup is implied. No main merge, external submission or scientific promotion. Scientific HOLD.
