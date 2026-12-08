# Fixed82 interaction sensitivity — 2026-12-06

Actual local Python/NumPy/pandas/SciPy execution, five independent tasks in ThreadPoolExecutor. Source Drive archive glau_fixed82_full_audit_20261206.zip, SHA256 665e257bf7338216e76e1ddcc1798c4eac3f16fcb1080a352360029ebf486156, ZIP CRC PASS; 82 unique human IDs and 59 unique testable bovine targets, selected21 unchanged. Compare two archived uniform unstranded models, no new expression fit.

| Group | n | interaction same sign | signed Spearman | absolute Spearman | median abs interaction delta | median abs average delta | interaction delta > average delta |
|---|---:|---:|---:|---:|---:|---:|---:|
| all |59|41|.5484511981|.2809468147|.3716395284|.0730438100|52|
| selected21 |21|14|.6402597403|.1000000000|.4052657082|.1003733333|18|
| remainder |38|27|.5575008207|.3493817704|.2928304631|.0643244277|34|

Across all59: nominal P<.05 in base10 adjusted9 both3; original FDR<.05 zero both. Minimum original FDR .4845916117/.9332449461. Both nominal only SERTAD4 (-.869775/-.889677, FDR .553008/.978317), UGP2 (.505371/.888720, FDR .565377/.972356), NCKAP5 (-1.165544/-1.624838, FDR .546310/.972356). Do not re-adjust a selected gene subset or claim new significance.
Largest absolute interaction estimate shifts: PRSS35 1.761933, ARSI 1.721292, ACSS1 1.558872, GDF15 1.357112, TSC22D3 1.354124. All except PRSS35 flip sign. Leave-one-gene-out signed Spearman range .5246854717–.5878064536 across 59 deletions (not donor LODO). 
Median interaction delta / median average delta = approximately 5.09; ratio of medians, not median per-gene ratio. Different contrast scales and model degrees of freedom matter; do not ascribe differences to orientation alone. No independent genes as inferential units, no causal claim, no equivalence conclusion. No new interaction validation or threshold change.

Local generated files:
- glau_fixed82_interaction_sensitivity.py SHA256 4d6c910282d82dda515e8ebb81ead4e51d5263f1a2de3e97d88e8dc2cc3bed3c
- glau_fixed82_interaction_sensitivity.json SHA256 be558e1c0986c2308054426e5725d47445767d39c12d10d33ef3341493a4b85e
- glau_fixed82_interaction_sensitivity.tsv SHA256 59128c32ae720b04835cd07734335e3db24ca90ef939c3e380b4a5d8d3fc7088

Source archive https://drive.google.com/file/d/1MiobKeJ4PKSIAQdOBM5ZKeYto6oCNRsv/view . Summary only in this Git commit. Scientific HOLD and primary strandedness HOLD; draft PR #1056, no merge, no new CI.
