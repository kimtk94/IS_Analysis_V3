# Fixed82 cross-species transportability — 2026-12-06
Actual local Python analysis of existing Drive archive glau_fixed82_full_audit_20261206.zip, 22499 bytes, SHA256 665e257bf7338216e76e1ddcc1798c4eac3f16fcb1080a352360029ebf486156, ZIP CRC PASS. Source https://drive.google.com/file/d/1MiobKeJ4PKSIAQdOBM5ZKeYto6oCNRsv/view . Existing membership audit not repeated; verified unique 82 human IDs, 59 unique testable bovine IDs, direction and FDR flags against archived estimates. Three parallel descriptive analysis groups.

## Results
- Fixed82: 68 mapping PASS, 59 testable, 23 untested (9 mapped but untested, 11 no unique one-to-one, 2 missing/mismatched target, 1 absent release113 reference). Both-model concordance 40; both-model same-direction FDR<.05 21. Fractions using denominators 59/68/82: concordance .677966/.588235/.487805; significance criterion .355932/.308824/.256098. Unknown outcomes not failures; hypothetical extreme bounds over 82: 40/82 to 63/82 and 21/82 to 44/82 respectively; not CI or plausible imputation.
- Base same/opposite direction 40/19; adjusted 42/17. Base same/opposite direction FDR-positive 29/8; adjusted 21/4. Both opposite direction 17; both opposite and significant 4 (MAP4K3, DUSP5, TXNRD1, DMD). DMD is a fixed ECM16 member. Retain discordance.
- Human vs bovine signed Spearman base/adjusted: all59 .604909/.599299; selected21 .871429/.866234; other38 .144764/.150016. Absolute Spearman all59 .513618/.520807. Selection conditional, not validation. Bovine base vs adjusted signed Spearman .995149; median absolute estimate change .073044. Interaction FDR-positive zero in each model.
- Mapping provenance groups (total/testable/both concordant/both FDR concordant): archived release116 REST 42/25/16/5; recovered REST 26/20/13/7; prequalified fixed40 subset 14/14/11/9. Source groups not random cohorts; 14 prequalified rely on previous membership rather than raw REST.
- Human up/down strata (total/testable/both concordant/both FDR concordant): 52/38/25/10 and 30/21/15/11. Median abs human logFC tested/untested 1.453579/1.560639, selected21/other38 1.641733/1.313535. No statistical test of gene independence, no claim missing at random.

## Decision
Do not promote selected21 to validated biomarkers or infer universal ECM conservation. Both models are uniform unstranded sensitivity only. No new expression fit, new mapping or independent replication; fixed82/selected21 unchanged. Scientific HOLD. No new CI or main merge.

Local executed outputs: glau_fixed82_transportability.json SHA256 815ceeeb7ddc4a4f034dad923574801d7501a43b3f0e1bb2e162def286c6f06e; glau_fixed82_transportability.py SHA256 1220956bf994b2de8134a4be65e100953989c7b1f678d9f98ebf1ae16ca1fa28. This commit contains the summary only, not the local code/JSON.
