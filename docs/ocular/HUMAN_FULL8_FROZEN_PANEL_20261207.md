# Human full-eight-donor frozen panel sensitivity — 2026-12-07

Executed on actual archived expression matrix in Python; all source ZIP CRCs pass. Fixed panel and direction not reselected. Source artifacts 15804921082, 14912728421, 14915833786, 15819865143, 15928984027. Matrix SHA256 c46253d60b6160afe6823e15632dab457fda2e95e6a7973bd084192736001906; frozen panel ZIP SHA256 5ad39d6fb293130492e66c713ff7d155d03d752f31cac84c98f78c42671bd606; metadata SHA256 6d5ae6bdb5bfc053ad226fc2877214d519f002fade6124e1cb107a02b0351496. Source plan ef7d91bca31f8b10885a7908e34ed3e66125f095: docs/OCULAR_PAIRED_PANEL_VALIDATION.md.

Eight paired donors (4 R, 4 NR), 16 libraries, 41130 unique stable gene IDs. Exact stable Ensembl join after removing numeric version suffixes: 230/241 total, 16/16 ECM; no duplicate stable IDs. Eleven unmapped frozen IDs are unavailable, not zero. No remapping or reselection. Length-scaled estimated counts, not DEE2 STAR integer counts; analogous signed mean log2(CPM+1) score on mapped genes. All eight donor differences weighted equally. Holm family of two panel sign tests retained within each setting. Other 214 mapped non-ECM genes, responder subgroup contrasts, archived full-matrix TMM and pseudocount .1/10 are descriptive sensitivity analyses.

| Panel | mapped/frozen | positive | median signed score | raw sign P | Holm P |
|---|---:|---:|---:|---:|---:|
| all |230/241|8/8|0.960400636|0.0078125|0.015625|
| ECM |16/16|8/8|1.046420161|0.0078125|0.015625|

Both panels have R 4/4 and NR 4/4 positive; all 3 previously incomplete NR donors are positive. These are conditional, within-cohort results; not an exact DEE2 replication or a novel independent holdout. Original DEE2 5 pairs and Holm .125 remain unchanged. Full241 completion remains HOLD due to missing genes and quantification differences. All six normalization/pseudocount settings retain 8/8 positive and Holm .015625 within setting; no across-setting multiple-testing claim. Medians range .6322–1.1282 (230 mapped) and .7620–1.1054 (ECM16). Equal-stratum LODO mean range .8740–.9911 and .8353–.9883 at primary setting.

| Panel | R mean | NR mean | R-NR | nominal Welch 95% CI | exploratory label permutation P |
|---|---:|---:|---:|---|---:|
| mapped230 |.945985|.898524|.047461|[-.460030,.554953]|.885714|
| ECM16 |.926512|.831611|.094902|[-.571323,.761126]|.742857|

No responder specificity or equivalence claim; observational labels need exchangeability, and the intervals are not multiplicity-adjusted. At primary setting, ECM-minus-disjoint mapped non-ECM214 mean difference -.04642; 4/8 positive; nominal sign P=1. Across six settings mean difference -.15635 to +.03346, so no robust ECM superiority. No clinical or causal interpretation.

Independent readback comparison of archived original and version-matched edgeR result tables (not fresh model fit): 17420 matched genes, DEX 1438 vs 1438, interaction 0 vs 0, no membership/direction mismatch in either contrast, maximum parsed numeric absolute logFC/FDR difference 0 in both contrasts. This confirms archived output agreement, not fresh R execution or independent replication.

Durable output: [Drive archive](https://drive.google.com/file/d/1qE623YzFKFudEwDAM-fRLckPaUXZOLdt/view?usp=drivesdk), 9109 bytes, SHA256 f860c2667fe45268c3cebd5a6fcb3d59262dc97e8375960e3dd4ef239295c953. Independently redownloaded, byte-identical and ZIP CRC PASS. Python a0c4e0039cb7ac9a282fd2fe65c2e97c7332a6d5617df80ac4ca5e7f18182800; JSON 846beec36c6b8c1237997c3a4d23654f486f371434d78ea6ddc9634d0088b599; coded donor-score TSV 3ba61a046557c60679cc283f2dd2bb8fa4fff8bab6c0253b489e1be6dba691fd. Code and detailed outputs are in archive; this commit preserves summary, not raw expression. No new Actions, no main merge. Keep Draft #1051 and Scientific HOLD. Next: resolve unmapped IDs without changing panel, verify independent donor and selection provenance, assess novelty, update manuscript only with bounded claims.
