# genepi — shared genetics toolkit

`genepi` is the single place for analysis building blocks that every study in this
repository (IS, CKD, MUSCLE, ocular, CKM) reuses. Study scripts under `scripts/`
and workflow YAML should import these modules instead of re-implementing them.
It uses only the Python standard library.

| Module | Provides | Replaces |
| --- | --- | --- |
| `genepi.tsvio` | `read_tsv`/`write_tsv` (gzip aware), `fnum`, `sha256_file`, `checkpoint` | per-script TSV helpers, `workflow/common.py` internals |
| `genepi.download` | `open_bounded`, `MeteredReader`, `iter_gzip_lines`, `finish` (byte/time caps, sha256, redirect and short-transfer checks) | the `Meter` class copied into inline workflows |
| `genepi.columns` | `resolve`, `standardize` with one alias table (UKB-PPP, GIGASTROKE, BBJ, FinnGen, eQTL Catalogue headers) | `ALIASES` dicts in adapters |
| `genepi.harmonize` | `harmonize_alleles` (direct, swapped, strand, palindromic by frequency) | CKD stage1, legacy `workflow/`, audit scripts |
| `genepi.stats` | `p_from_z`, `bh_adjust`, `logsumexp`, `logdiff` | per-script copies |
| `genepi.mr` | `wald_ratio` (first/second order), `ivw_fixed` with Cochran's Q | CKD stage1, legacy `causal_checkpoint_analysis.py` |
| `genepi.coloc` | `log_abf`, `combine_abf`, `coloc_abf` (PP.H0–H4, SNP.PP.H4) | legacy ABF code, inline ABF in workflows |

`genepi.coloc` reproduces `coloc::coloc.abf` for beta/SE input and is tested
against the repository's existing ABF posterior implementation. Production
colocalization and SuSiE still run through the R packages (`coloc`, `susieR`),
as in `scripts/run_ckd_stage2b_coloc.R` and `scripts/run_ckd_stage2c_susie.R`.

## Use from a script

```python
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))  # repo root
from genepi.harmonize import harmonize_alleles
from genepi.mr import ivw_fixed
from genepi.coloc import coloc_abf, PRIOR_SD_CC
```

## Command line

```bash
python3 -m genepi standardize --input raw.tsv --output std.tsv
python3 -m genepi coloc-abf --input pairs.tsv --type1 quant --type2 cc --p12 1e-5
python3 -m genepi mr-ivw --input pairs.tsv
```

`pairs.tsv` has one row per shared SNP with `effect_allele_x`, `other_allele_x`,
`eaf_x`, `beta_x`, `se_x` and the same `_y` columns. Alleles are harmonized
before estimation.

## Rules

- New analysis logic goes into `genepi` (with a test in `tests/test_genepi.py`)
  or into a study script, never inline in workflow YAML.
- Keep `genepi` dependency-free and data-free; study-specific thresholds stay in
  study scripts and are passed as arguments.

## Migration status

- Done: CKD stage1 MR (`scripts/run_ckd_stage1_mr.py`), `workflow/common.py`,
  `workflow/gigastroke_outcome_adapter.py`.
- Next: shared R helpers (`coloc.abf`/`coloc.susie`/`susie_rss` wrappers) from
  the CKD stage2b/2c scripts; inline Python in `is-*`/`ckm-*` workflows moved
  into study scripts that use `genepi.download` and `genepi.coloc`; restore the
  computing versions of the legacy `workflow/` entry points on top of `genepi`.
