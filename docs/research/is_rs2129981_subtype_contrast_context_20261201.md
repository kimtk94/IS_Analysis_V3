# rs2129981: shared subtype pattern and exploratory cross-ancestry contrast
Date: 2026-12-01. Internal manuscript addendum; Scientific HOLD.

## Source
Original fixed family #349, run 45534891070, artifact 14987743346, downloaded ZIP SHA256 41fc1002cf10b3ac7ab94c7af945822b73dbdd4072b04e549a28eba156f09690; ZIP CRC readback passed locally. Source contrasts.json, region IS_XDATA_G0008. Eight exact rs2129981 rows, GRCh38 chr4:110783043, historical ALT T / REF G.

| Study | Beta | SE | P | ALT EAF |
|---|---:|---:|---:|---:|
| EUR AIS | .0841 | .0104 | 7.213e-16 | .1262 |
| EUR CES | .3280 | .0228 | 5.286e-47 | .1256 |
| EUR LAS | .0429 | .0322 | .1834 | .1269 |
| EUR SVS | .0297 | .0302 | .3258 | .1226 |
| EAS AIS | .0306 | .0113 | .006743 | .4522 |
| EAS CES | .3100 | .0475 | 6.963e-11 | .4505 |
| EAS LAS | -.0203 | .0367 | .5799 | .4504 |
| EAS SVS | -.0018 | .0204 | .9304 | .4499 |

## New descriptive contrast
For subtype S in SVS and LAS, D=(b_EAS,S-b_EAS,CES)-(b_EUR,S-b_EUR,CES). With unknown covariance, SD(D) <= sum of four reported SEs by the triangle inequality for centered random variables, conditional on comparable estimands and valid SEs. Report the conservative normal interval D +/- 1.959964*sum(SE) and nominal two-sided erfc(abs(D)/(sqrt(2)*sum(SE))). This post hoc comparison is NOT part of the historical 192 family, and no new multiplicity-controlled claim is made.
- SVS-CES: D=-.0135, SE bound=.1209, interval [-.2504596476,.2234596476], nominal P=.9110909894.
- LAS-CES: D=-.0452, SE bound=.1392, interval [-.3180269888,.2276269888], nominal P=.7453985645.
These data describe a similar CES-dominant pattern, not equivalence, absence of heterogeneity, independently replicated effects, or direct case-case associations.

## Mechanistic context and novelty
Prior repository PR #365 identified exact rs2129981 in published CES/mQTL context; #366 assessed allele-resolved reference LD; #415 addressed conditional case-case power. Do not repeat these tasks or promote to new locus discovery.
External literature: METASTROKE (https://pubmed.ncbi.nlm.nih.gov/26935894/) established PITX2-region CE association; subtype specificity study (https://pmc.ncbi.nlm.nih.gov/articles/PMC7477820/) provides established AF-related context; cross-ancestry AF study (https://doi.org/10.1038/s41588-022-01284-9) reports multiple signals at PITX2-C4orf32, not causal assignment of rs2129981; pathway analysis (https://pmc.ncbi.nlm.nih.gov/articles/PMC12173164/) supports developmental pathway context but includes GIGASTROKE, not independent replication. No exact allele-aligned molecular colocalization, mediation or causal gene established.

## Manuscript insertion
At the established PITX2-region marker rs2129981, reported CES coefficients were positive in EAS (0.3100) and EUR (0.3280), despite differences in effect-allele frequency. Exploratory cross-ancestry differences between reported SVS-minus-CES and LAS-minus-CES coefficient contrasts had conservative nominal intervals spanning zero. These observations support a descriptive shared CES-dominant pattern at a previously reported locus, without establishing equivalence or independent replication. Use as a known-locus comparison benchmark rather than a novel discovery.

Fixed192/158 and 34 HOLD unchanged. No main merge, schedule change, new association search, or external submission. Local computation only; no new CI run asserted.
