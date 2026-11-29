# IS publication readiness ledger — 2026-11-30 KST

Scope: the fixed 24-marker, 192-contrast EAS/EUR ischemic stroke subtype study. This snapshot excludes CKD→IS and other research projects, preserves existing analyses, and does not establish project-wide multiplicity control. No main merge, external contact or schedule change.

## Engineering inventory

At snapshot: 36 open PRs whose title starts IS:, 17 draft and 19 non-draft. 34 have an exact-head successful Actions run, two (#349, #363) have previous-commit evidence but no exact-head run found. 34/36 = 94.44% is a run-record metric, not full CI coverage or scientific completeness. A successful diagnostic can explicitly report HOLD. #349 original extraction run 45534891070; #363 numerical reconstruction run 46141055117. Both earlier runs succeeded. Do not merge or close PRs based solely on this inventory. Review dependencies and file conflicts first.

## Proposed acceptance-gate denominator (eight equal-count gates; not an estimate of effort)

| Gate | Acceptance criterion | Status | Evidence / blocker |
|---|---|---|---|
| G1 | Fixed discovery source identities and archived marker/allele QC documented; all unavailable cells retained | PASS_BOUNDED | 24 markers; 8 metadata matches; 170/192 marker-study cells, 158/192 contrasts, 34 missing; #349, #371, 45534891070 |
| G2 | Independent numerical reconstruction from archived extractions including fixed multiplicity | PASS_BOUNDED | 9 SHA256-pinned inputs; delta parity zero, adjusted P max difference 1.78e-15; 11 zero-covariance and 4 max-variance hits; 46141055117 |
| G3 | Common effect estimand, cohort models and overlap qualified for claim | HOLD | 0/8 common estimand and overlap certified in #371; #379 article methods logistic/Cox and IVW verified but comparability not certified |
| G4 | GWAS-matched LD and per-SNP information sufficient for conditional/fine-mapping inference | HOLD | #387/#389/#392/#395/#396/#398/#402/#404/#410/#411 are external-reference diagnostics, not matched LD |
| G5 | Independent LAS primary replication with exact allele, phenotype, non-overlap and usable models | HOLD | 0/48 LAS response cells; #363 earlier contract 46140883293; proposed design only |
| G6 | Independent direct SVS=1 vs CES=0 case-case validation and positive control | HOLD | 0/48 responses, #421 synthetic checks 16/16; #413/#415 planning only |
| G7 | Molecular mechanism claim supported by appropriate independent regional QTL/coloc evidence | HOLD | #363/#408/#412 descriptive, no formal coloc; can be explicitly excluded from a narrower nonmechanistic manuscript |
| G8 | Integrated manuscript, figures and full denominators; visual review, reproducibility and reviewer/PI signoff | HOLD | #418 SVG/TSV generated; no visual signoff or integrated final manuscript; no full repository smoke test |

Gate completion: 2/8 = 25% for the proposed full-scope acceptance checklist, six remaining. This is a newly defined checklist, not a historical project-wide scientific completion estimate. Gates G1/G2 are bounded data/arithmetic verification, not biological replication. No independent replication or validated causal mechanism. A narrower descriptive manuscript may use a different predeclared scope, but cannot silently drop failed gates or call exploratory findings novel causal loci.

## Scientific priorities

1. Obtain cohort-qualified model scale, case/control counts, marker information and overlap documents; resolve aliases and distinguish log OR from log HR. Do not invent N_eff.
2. Secure independent LAS and direct SVS/CES aggregate responses through approved collaborators; preserve the 24-marker request and all missing cells. No external request sent.
3. Obtain matched LD if conditional inference is retained. Otherwise report reference sensitivity descriptively and explicitly limit claims.
4. Freeze manuscript scope with PI. If mechanism is not supportable, remove causal wording rather than force coloc. Full family supplementary table, source/version checks, SVG visual QC and integrated regression required.

P0 rs2767060: exploratory EAS-EUR LAS, delta .3672, adjusted P .0328268438. P1 rs7203740: exploratory EAS SVS-CES, delta -.2945, adjusted P .0437633336. P2 rs2129981: known PITX2 positive control; not new locus. Neither P0 nor P1 genome-wide discovery or independent replication established.

## Evidence trace

- Numerical reconstruction: 46141055117 / artifact 15261284616 / SHA256 09ed9e920a89fd8dd4449449edcba6ff6b47aa7cacf8108c5886574d9d4e7520.
- Effect metadata: 46278673865 / artifact 15317251439 / SHA256 5dc017a470bdd7c8bbb8e4fd84da084945e2bc5ade7f84f5c9485c1b9eea6302.
- Methods inventory: 46282761757 / artifact 15318508553 / SHA256 62a72e8b993811172183a88eed536630136a2eea458ede6959d9264e029c6282.
- Figure: 46289631266 / artifact 15321483009 / SHA256 87b7a883857057d30d80ef85cbd5bbfb65fe1e6f85cd67b23636f84713ca9179.
- Case-case contract: 46289888904 / artifact 15321417654 / SHA256 599594c06eb8aef945ba2dcac669d8e052d47d2fa72e66fc800f28b0bb58dc2f.
- P1/P2 conditional planning: 46289030647 and 46289336148; not observed patient numbers.

Artifact digests above are API-reported, not all independently downloaded in this audit. Exact-head success does not certify all workflows or full integration. 
