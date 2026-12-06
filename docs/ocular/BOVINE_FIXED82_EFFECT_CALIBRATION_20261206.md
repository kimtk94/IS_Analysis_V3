# Fixed82 cross-species effect-size calibration — 2026-12-06

Executed locally with Python, NumPy, pandas, and five concurrent analysis jobs. Input: glau_fixed82_full_audit_20261206.zip, SHA256 665e257bf7338216e76e1ddcc1798c4eac3f16fcb1080a352360029ebf486156, ZIP CRC PASS, 82 unique human IDs, 59 testable unique bovine IDs, 21 selected IDs. Source Drive: https://drive.google.com/file/d/1MiobKeJ4PKSIAQdOBM5ZKeYto6oCNRsv/view . All human and both bovine average effects finite, human effects nonzero. Existing thresholds and lists unchanged.

## Magnitude transport
| Metric | Base | Adjusted |
|---|---:|---:|
| Median absolute bovine/human effect ratio | .457059 | .411053 |
| Median signed ratio | .300587 | .273233 |
| Median absolute ratio among same-direction genes | .544751 | .425091 |
| Median absolute difference (log2FC) | 1.098506 | 1.081399 |
| Same direction, smaller magnitude | 33 | 35 |
| Same direction, at least equal magnitude | 7 | 7 |
| Opposite direction | 19 | 17 |
| Same direction, magnitude >= half human | 21 | 20 |

Both models: 32 same direction and smaller magnitude; 6 same direction and at least equal magnitude; 17 opposite; 4 category changes. Nineteen meet same-direction half-magnitude criterion in both models (19/59 testable; 19/82 fixed total, 23 unobserved). The descriptive ratio criterion is not an FDR gate or new candidate definition.

## Six fixed calibration models, leave-one-gene-out
| Model | Base MAE | Base RMSE | Adjusted MAE | Adjusted RMSE |
|---|---:|---:|---:|---:|
| zero | .897148 | 1.193233 | .889498 | 1.195022 |
| training mean | .921169 | 1.211360 | .910367 | 1.213031 |
| identity | 1.205010 | 1.494499 | 1.217482 | 1.516423 |
| slope only | .754363 | .966772 | .757138 | .982213 |
| intercept+slope | .706848 | .943419 | .722225 | .960095 |
| sign only | .815466 | 1.036806 | .828698 | 1.048874 |

Fifty-nine deletions per model/archived contrast, 708 scalar predictions total. Fit on remaining 58 genes only where relevant. Identity and zero are fixed baselines. Full-set origin slopes .386686/.378047 are descriptive, not external calibration coefficients. Intercept+slope has lowest observed error among these models; not an externally validated model or grounds to modify the panel. Correlated selected genes preclude treating the held-out genes as independent biological replicates. Different species, assay conditions, estimation uncertainty and selection effects preclude claiming biological attenuation or equivalence. No cross-species significance test, no new DE fit, no independent validation.

## Outputs
- Local executable Python SHA256 72d422673dd28b0938c2497764d2912794072bbb711410534d1354cdbf8cafdf (4442 bytes).
- Local JSON SHA256 eba490baf5b60c6c95e3e3c3514bc73fb121652e37f190b1aa8a69ec373ca16e (3673 bytes).
- Local 59-row TSV SHA256 69e26654f441093de3ef86f3d9f091ad40098a2f7e4724efd328544340308ea7 (20526 bytes).
This commit preserves summary only. No claim of Git/Drive readback of local code or data. Scientific HOLD, primary strandedness HOLD, draft PR #1056, no merge, no new CI.
