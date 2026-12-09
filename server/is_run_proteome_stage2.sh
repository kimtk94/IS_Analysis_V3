#!/usr/bin/env bash
# IS EAS proteome screen stage 2 (UKB-PPP cis region x GIGASTROKE coloc) on the analysis server.
# Inputs: stage 1 artifacts (is-eas-proteome-* from .github/workflows/is-eas-proteome-screen.yml)
# unpacked under IS_PROTEOME_STAGE1, GIGASTROKE GRCh37 files and the hg38ToHg19 chain.
# Synapse auth: ~/.synapseConfig or SYNAPSE_AUTH_TOKEN (sourced from SYNAPSE_ENV_FILE), never committed.
set -euo pipefail
ROOT="${ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
STAGE1="${IS_PROTEOME_STAGE1:-/srv/is-analysis/results/is/proteome_stage1}"
STAGE2="${IS_PROTEOME_STAGE2:-/srv/is-analysis/results/is/proteome_stage2}"
PQTL="${IS_PROTEOME_PQTL_ROOT:-/srv/is-analysis/data/ukb_ppp}"
GWAS="${IS_GIGASTROKE_ROOT:-/srv/is-analysis/data/is/gigastroke}"
CHAIN="${HG38_TO_HG19_CHAIN:-/srv/is-analysis/data/ref/hg38ToHg19.over.chain.gz}"
PYTHON="${IS_PYTHON:-$ROOT/.venv-ckd/bin/python}"
# Published case fractions (cases/(cases+controls)); only used to satisfy coloc check_dataset for cc.
CASE_FRACTIONS="${IS_CASE_FRACTIONS:?set e.g. 'eas_ais=0.. eas_ces=0.. eas_las=0.. eas_svs=0.. eur_ais=0..'}"
cd "$ROOT"
"$PYTHON" -m scripts.is.prepare_is_proteome_coloc select --stage1-root "$STAGE1" \
  --out "$STAGE2" ${IS_INCLUDE_CONTROLS:+--include-positive-controls}
if [[ "${STAGE2_DOWNLOAD:-0}" == "1" ]]; then
  [[ -n "${SYNAPSE_ENV_FILE:-}" && -f "$SYNAPSE_ENV_FILE" ]] && set -a && . "$SYNAPSE_ENV_FILE" && set +a
  export PATH="$(dirname "$PYTHON"):$PATH"
  "$PYTHON" scripts/download_ckd_stage2_pqtl.py --manifest "$STAGE2/ukb_ppp_subset_manifest.tsv" \
    --dest "$PQTL" --ancestry BOTH --progress "$STAGE2/pqtl_download_progress.tsv"
fi
outs=()
for k in eas_ais:GCST90104545 eas_ces:GCST90104546 eas_las:GCST90104547 eas_svs:GCST90104548 eur_ais:GCST90104540; do
  f="$GWAS/${k#*:}_buildGRCh37.tsv.gz"
  [[ -f "$f" ]] && outs+=(--outcome "${k%%:*}=$f")
done
"$PYTHON" -m scripts.is.prepare_is_proteome_coloc prepare --hits "$STAGE2/hits.tsv" --pqtl-root "$PQTL" \
  --chain "$CHAIN" "${outs[@]}" --out "$STAGE2"
# shellcheck disable=SC2086
Rscript scripts/is/run_is_proteome_coloc.R "$STAGE2/coloc_input" "$STAGE2/coloc" $CASE_FRACTIONS
echo "IS_PROTEOME_STAGE2_PASS"
