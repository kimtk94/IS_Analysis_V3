# Main Table: component-level association and contrast results (2026-12-01)
Retrospective frozen 24-marker family; not independently preregistered. Same release, no replication or causal claim.
Four maximum-variance Bonferroni survivors selected for display, plus one separately labeled regional post hoc row. Full denominator 192 retained; 158 evaluable and 34 HOLD. Eleven survive zero covariance, four maximum variance; only one of four is a cross-ancestry contrast.

| SNP | Effect/other | First / second | beta1 | SE1 | P1 | EAF1 | beta2 | SE2 | P2 | EAF2 | Delta | Bonf192 max | Simultaneous CI |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| rs2129981 | T/G | EUR SVS / EUR CES | .0297 | .0302 | .3258 | .1226 | .3280 | .0228 | 5.286e-47 | .1256 | -.2983 | 3.494253e-6 | [-.491845,-.104755] |
| rs2129981 | T/G | EAS SVS / EAS CES | -.0018 | .0204 | .9304 | .4499 | .3100 | .0475 | 6.963e-11 | .4505 | -.3118 | .000842725 | [-.559757,-.063843] |
| rs2767060 | T/C | EAS LAS / EUR LAS | .3582 | .0680 | 1.38e-7 | .0596 | -.0090 | .0297 | .7604 | .1603 | .3672 | .032826844 | [.010420,.723980] |
| rs7203740 | T/C | EAS SVS / EAS CES | -.0173 | .0234 | .4587 | .5594 | .2772 | .0565 | 9.198e-7 | .5622 | -.2945 | .043763334 | [-.586278,-.002722] |

Post hoc regional rs994544 (not in fixed 24): G/A, EAS LAS beta .0082 SE .0363 P .8206 EAF .5164; EUR LAS beta -.0731 SE .0252 P .003692 EAF .7458; delta .0813, nominal maximum-variance P .186184395, ordinary 95% CI [-.039237786,.201837786]. No fixed-family adjusted P or simultaneous interval assigned. Neither lead reaches conventional 5e-8 within the displayed regional LAS association data.

## External LD context
1000 Genomes Phase3 haplotype r2 between rs2767060 T and rs994544 G: EAS pooled 504 people r2 .0009813692, signed D' -.127218752; EUR pooled 503 people r2 .0055260609, signed D' -.096400066. External reference, not GWAS matched LD. Low pairwise LD does not demonstrate distinct causal signals.

## Actual local validation
Six ZIPs read with CRC and SHA256: 14987743346 (41fc1002cf10b3ac7ab94c7af945822b73dbdd4072b04e549a28eba156f09690), 15455550989 (3c02bd1d6c7c88e849238bfe4be102bfe7419ef893a707e94c4389672ceea604), 14988307356 (d6b2f99ac546e8e6c3ad67cb3712503fd4bd2e5ea3eff926e61bd113d1c6a314), 14988241724 (f7b7e89dda4b62197a91e71349ddac74144b8b879e568f58ff10f5276a8f85d2), 14998202102 (6553d594e883a5edc57a8533ff8e6b37432b3df8d6227e7838d22afd90874226; locally calculated, not compared to API digest), 15313339377 (972202d5a9d4a9eb32178149f38a3ca3549ef6394fa75856bb509913252b0a1e). Other five matched API digests.
Independent recomputation from component beta/SE, max variance SE1+SE2, zero covariance hypot(SE1,SE2), normal two-sided p, Bonferroni 192 and simultaneous CI, all 158 evaluable rows; max absolute error 1.7763568394002505e-15. Both standalone LAS study JSONs exactly equal embedded study records; anchor matches regional table. No new tests of association. Source run 45534891070, Figure1 run 46581271953, reference LD run 46270206230. Existing full S1 and Figure1 unchanged.
## Interpretation
The three within-ancestry subtype contrasts do not establish ancestry-specific subtype effects. rs2767060 is the sole surviving cross-ancestry contrast within this family; selection and scale/ascertainment caveats remain. No formal coloc or independent LAS replication. Scientific HOLD. Local component-expanded S1 TSV, selected table TSV, reference LD TSV and audit JSON generated; this PR documents key results only. No workflow edits, main merge or external submission.
