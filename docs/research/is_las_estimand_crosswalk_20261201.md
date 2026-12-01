# LAS cohort design, regression and covariate crosswalk (2026-12-01)

Scientific HOLD; follow #959 R03. This is a new joint descriptive crosswalk of previously archived source rows, not a new GWAS, reweighted meta-analysis, or proof of a common estimand. Fixed192/158/34 HOLD unchanged.

## Verified source pins
Actual local SHA256 and ZIP CRC checks passed for three archives:
- #437 / run 46292105451 / artifact 15322791040: 7acc84f34dd2bb464d824f496b197f67a89416bf677befb24f56bcc09cff7dbf. all_subtype_model_coverage.json, including Table 1 study design and counts and Table 2 model linkage.
- #849 / run 46410144960 / artifact 15373074665: fe0d4dd823ad0f1cb2f08c63ab238e4650b8344dc670c362b603576983adcdd2. Official depositor README/YAML sidecars.
- #851 / run 46410718525 / artifact 15373534626: ea4dca5c0b521b751362adc10e3e34173e880c970d3dd7cc7faee40f97ef3180. cohort-fields.tsv (71 x 17 field rows), audit.json.
The prior source workbook SHA256 is 7c688f864c73ec2e9624bde9f53ac48a9880a6a08e59f5e1266690e243618ba4 in #437/#851. This turn read the extracted records, not the original workbook bytes again.
Original publication: https://www.nature.com/articles/s41586-022-05165-3 , Methods, Study design and phenotypes; Genotyping, imputation and GWASs. Direct publisher text confirms additive genotype association using logistic regression or Cox regression in some longitudinal cohorts, study-specific covariates, ancestry-specific fixed-effect inverse-variance meta-analysis in METAL, and variant availability/QC filters. It directs readers to Supplementary Information for individual study phenotype definitions. Direct supplementary DOCX fetch returned cache miss this turn (https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41586-022-05165-3/MediaObjects/41586_2022_5165_MOESM1_ESM.docx); no individual subtype definitions verified from it. Do not infer uniform TOAST classification, identical sampling or subtype-specific controls.
Official sidecars: GCST90104547 EAS LAS 238977 total, GCST90104542 EUR LAS 1241207 total, original GRCh37, beta described as effect size or log(OR), not a per-cohort scale-conversion specification. Harmonized GRCh38 analysis uses the corresponding archived harmonized statistics. Reported total minus published LAS cases = 237242 EAS and 1234808 EUR; not per-variant N or necessarily controls contributed by each LAS-positive study.

## New joint cross-tabulation
Counts are literal combined LAS cases, not meta-analysis weights.
| Ancestry | Table 1 population type | Table 2 regression label | LAS cases |
|---|---|---|---:|
| EAS | Clinic-based case-control | LOGISTIC | 404 |
| EAS | Clinic-based case-control | UNRESOLVED | 1331 |
| EUR | Clinic-based case-control | LOGISTIC | 4112 |
| EUR | Clinic-based case-control | UNRESOLVED | 1861 |
| EUR | Population-based, incident | COX | 269 |
| EUR | Population-based, incident | LOGISTIC | 128 |
| EUR | Population-based, incident | UNRESOLVED | 29 |

EAS 1735/1735 clinic-based (3 positive study rows); EUR 5973/6399 clinic-based and 426/6399 incident (19 positive rows). Study-level model labels EAS logistic 404 (23.2853%), unresolved 1331 (76.7147%); EUR logistic 4240 (66.2604%), Cox 269 (4.2038%), unresolved 1890 (29.5359%). Literal matched rows or trailing-asterisk-only matches are retained as archived, not new alias promotion. An unresolved link is not evidence of missing analysis or an unspecified model in the original study.

## Exact positive LAS study rows
Table 1 and Table 2 row locators retained; covariate field literal or unknown. No study-level clinical diagnostic definition, actual target-SNP contribution, or subtype-specific control overlap is established for any row in this crosswalk.
| Pop | T1 row | Study | LAS cases | T2 row | Model label | Covariates |
|---|---:|---|---:|---:|---|---|
| EAS | 62 | BIOBANK_JAPAN* | 1331 | — | UNRESOLVED | — |
| EAS | 63 | HISAYAMA_FSR | 370 | 81 | LOGISTIC | PC1-2 |
| EAS | 64 | INTERSTROKE_ASN | 34 | 82 | LOGISTIC | PC1-10 |
| EUR | 5 | ARIC_EA* | 41 | 4 | COX | Age, Sex, PC1-2, Field Center |
| EUR | 6 | CHS_EA* | 40 | 5 | COX | Age, sex, clinic/site, PC1-5 |
| EUR | 7 | FHS_EA* | 124 | 6 | COX | Age, sex, PC1-4, family structure |
| EUR | 9 | RS1_EA* | 64 | 8 | COX | Age, Sex |
| EUR | 19 | HABC* | 76 | 18 | LOGISTIC | PC1-10 |
| EUR | 22 | EstBB** | 29 | — | UNRESOLVED (ambiguous) | — |
| EUR | 29 | ASPREE** | 52 | 28 | LOGISTIC | Age, sex, PC1-3 |
| EUR | 30 | METASTROKE | 1817 | — | UNRESOLVED | — |
| EUR | 31 | SIGN | 1253 | 39 | LOGISTIC | PC1-10 |
| EUR | 32 | DECODE | 512 | 40 | LOGISTIC | County of origin |
| EUR | 34 | SIFAP | 184 | 42 | LOGISTIC | PC1-5 |
| EUR | 35 | INTERSTROKE EUR | 188 | 43 | LOGISTIC | PC1-10 |
| EUR | 36 | HVH1 | 62 | 44 | LOGISTIC | Age, sex, hypertension, index year, PC1 |
| EUR | 38 | Glasgow | 72 | 46 | LOGISTIC | PC1-10 |
| EUR | 39 | CADISP | 67 | 47 | LOGISTIC | NA |
| EUR | 43 | Generacion** | 1370 | 51 | LOGISTIC | Age, sex, PC1-2 |
| EUR | 44 | German_Ber_Mun_Wur** | 329 | 52 | LOGISTIC | age, sex, PC1-10 |
| EUR | 45 | NL_EA(Future&PSI&Odyssey§)** | 44 | — | UNRESOLVED | — |
| EUR | 48 | UTARTU-EstBB** | 75 | 56 | LOGISTIC | Age, sex, PC1-PC5 |

## New covariate and control accounting
Explicit nonempty non-NA covariate text: EAS 404 (23.2853%), EUR 4442 (69.4171%). EUR 67 (1.0470%) matched row with NA, plus 1890 unresolved links. EAS 1331 unresolved links.
Literal age/sex/PC-number tokens in explicit fields, not actual model adjustment certification:
| Pop | Age | Sex | PC token | Cases |
|---|---|---|---|---:|
| EAS | no token | no token | yes | 404 |
| EUR | yes | yes | yes | 2093 |
| EUR | yes | yes | no token | 64 |
| EUR | no token | no token | yes | 1773 |
| EUR | no token | no token | no token | 512 |
Do not interpret absence of a token as absence of adjustment; matching or implicit design adjustment may not be described in a field. Source population-stratification field is separate.
Literal combined control counts summed over Table 1 rows with positive LAS counts vs other rows: EAS 161209 + 76033 = 237242, EUR 518427 + 716381 = 1234808. These are source-row broad control counts, not LAS-specific denominators, deduplicated participant counts or evidence that controls in the latter group entered the LAS meta-analysis. Do not derive an alternative case-control ratio or effective N from these sums. No per-SNP inverse-variance weights supplied; case fractions cannot be used for leave-one-cohort-out effect estimates or HR/OR mixture correction.

## Interpretation and remaining gates
Ancestry-specific IVW meta-analyses combine study-specific estimates. A common additive effect coding is not enough to establish a common target estimand: log hazard ratios and log odds ratios, ascertainment, recruitment and covariate distributions may differ. Neither the effect scale of each contributing LAS SNP record nor the actual SNP-level cohort membership/weights is established. Therefore rs2767060 delta 0.3672 and maximum-variance adjusted P 0.03282684 remain conditional numerical comparisons of published coefficients, not a confirmed ancestry interaction. BBJ (76.71% of literal EAS LAS cases) is the highest-priority unresolved linkage; EUR METASTROKE (1817 cases) is the largest unresolved EUR row. Do not infer their models from another BBJ or METASTROKE analysis. Historical Hisayama overlap risk retained #937.
Next: obtain official supplementary study-population descriptions and exact version provenance if accessible through approved public source; extract explicit LAS criteria and controls for fixed 22 study rows without assuming other papers used identical cohorts. Request no controlled data or external contact. To qualify common estimands and actual weighted comparison, require exact variant-specific contributing cohort betas/SEs/model/units and overlap evidence, or an independently justified common-scale design. If unavailable, preserve HOLD and revise the manuscript to report this joint design imbalance and unknowns; do not repeat the same failed fetch.

## Reproduction of joint crosswalk (actual local aggregate calculation)
```python
import csv, json, zipfile, collections, re, hashlib
pins={15322791040:'7acc84f34dd2bb464d824f496b197f67a89416bf677befb24f56bcc09cff7dbf',15373074665:'fe0d4dd823ad0f1cb2f08c63ab238e4650b8344dc670c362b603576983adcdd2',15373534626:'ea4dca5c0b521b751362adc10e3e34173e880c970d3dd7cc7faee40f97ef3180'}
z={}
for i,h in pins.items():
    p=f'github-actions-artifact-{i}.zip'
    assert hashlib.sha256(open(p,'rb').read()).hexdigest()==h
    z[i]=zipfile.ZipFile(p)
    assert z[i].testzip() is None
a=json.loads(z[15322791040].read('all_subtype_model_coverage.json'))
b=list(csv.DictReader(z[15373534626].read('cohort-fields.tsv').decode().splitlines(),delimiter='\t'))
g=collections.defaultdict(dict)
for row in b:g[(row['ancestry'],int(row['table1_row']))][row['header']]=row['value']
assert len(b)==1207 and len(g)==71
for pop,expected in [('EAS',1735),('EUR',6399)]:
    joint=collections.Counter();cov=collections.Counter();tokens=collections.Counter()
    ncase=posctrl=otherctrl=0
    for row in a['rows']:
        if row['ancestry']!=pop:continue
        n=row['combined_cases']['LAS']
        ctrl=row['combined_controls'] or 0
        if not n:otherctrl+=ctrl;continue
        posctrl+=ctrl;ncase+=n
        joint[(row['population_type'],row['model'])]+=n
        v=g[(pop,row['table1_row'])].get('Covariates','')
        cat='UNMATCHED_OR_AMBIGUOUS' if not row['table2_row'] else 'MISSING_OR_NA' if v.strip().upper() in ('','NA','N/A') else 'EXPLICIT'
        cov[cat]+=n
        if cat=='EXPLICIT':
            tokens[tuple(bool(re.search(p,v,re.I)) for p in (r'\bage\b',r'\bsex\b',r'\bPC\s*\d+'))]+=n
    assert ncase==expected==sum(joint.values())==sum(cov.values())
    print(pop,joint,cov,tokens,posctrl,otherctrl)
```

No new association, reweighting, effective N estimation, phenotype certification, causal claim, independent replication, new CI, main merge, schedule change, or external submission. Scientific HOLD.
