# Fixed82 bovine stratum transportability — 2026-12-06

Actual local Python analysis of previously preserved glau_fixed82_full_audit_20261206.zip, SHA256 665e257bf7338216e76e1ddcc1798c4eac3f16fcb1080a352360029ebf486156, CRC PASS; 82 unique human IDs, 59 unique testable bovine IDs. ECM16 symbol list from ocular_7d_frozen_directional_readback_20261125.json, commit 1e6dca97b6b352fe307e536234d37186b3ac4542, blob 35321479deb6226e4591d2dfe36e7da4bdae1ff8. No new expression fit or mapping queries.

Archived equal-stratum mean, N and interaction estimates satisfy 2*(avg-N)=interaction in all 59 genes for both models (max absolute residual 1.44e-14 base, 1.98e-14 adjusted). Derive R=N+interaction as point estimate only. Compare each bovine stratum to HUMAN AVERAGE, not matched human stratum. No R-specific FDR or standard error can be inferred without coefficient covariance.

| Direction relative to human average | Base | Adjusted |
|---|---:|---:|
| Both bovine strata match | 35 | 36 |
| Both opposite | 14 | 15 |
| R only matches | 7 | 4 |
| N only matches | 3 | 4 |

Across all four stratum/model combinations: 33/59 consistently concordant, 12/59 consistently opposite, 14/59 mixed. 20/21 selected21 consistently concordant; SEMA3D base both match, adjusted N only. Seven both-average concordant genes not concordant in all four: DERA, CCND3, SEMA3D, ALDH4A1, CERS6, IRAK1, TRNP1. Preserve fixed82 and selected21 membership; no post-readout reselection.

| Gene | Human avg | Base N | Base derived R | Adjusted N | Adjusted derived R |
|---|---:|---:|---:|---:|---:|
| MAP4K3 | .9500 | -.2471 | -.3975 | -.1449 | -.5690 |
| DUSP5 | 1.8838 | -1.0246 | -1.1237 | -.6066 | -1.7058 |
| TXNRD1 | 1.7437 | -.6692 | -1.2307 | -.7042 | -.7293 |
| DMD | .8224 | -.4680 | -1.2656 | -.4170 | -1.4038 |

These four have opposite significant average DEX effects in both archived bovine models, not significant individual stratum effects; all four N contrasts have FDR>.05 in both models. R significance unknown.

ECM16 symbol intersection with fixed82 = COL8A1 and DMD only (2/16). Both are opposite in all four stratum/model combinations. COL8A1 average FDR .035416/.172320; DMD .007160/.041672 (base/adjusted). Remaining 14 absent from fixed82 are NOT evidence of mapping failure or direction disagreement. No ECM-wide inference.

Signed Spearman vs human avg: base N .581707, R .585798; adjusted N .559731, R .584980. Descriptive selected correlated genes, no tests or causal species/response effect. Strandedness and scientific HOLD remain. No CI/main merge.

Local executed code SHA256 12e307c80ae6b3a78ee6da96a370972fb3a298a455e682a26dab882a2d618f24; JSON 5c86dbfed5a373ac28dd63493ce8d2c752a3224574c13c231c3e8974b4948ec8; 59-row TSV 8578844eeb66aa0cabe49e32f4bea501cbc4e16d2cb58541f948b0979533d66f. This commit contains the summary, not those local files.
