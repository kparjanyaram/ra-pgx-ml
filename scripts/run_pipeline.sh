#!/usr/bin/env bash
# run_pipeline.sh - rebuild every artifact from public GEO data in order. Each step reads config/pipeline_config.xml.
# Usage (repo root or anywhere): bash scripts/run_pipeline.sh
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
export PYTHONWARNINGS=ignore

step() { echo; echo "=== $1 ($(date +%H:%M:%S))"; }
step "fetch + checksum";        bash scripts/fetch_geo.sh
step "parse GEO XML";           python src/parse_geo_xml.py
step "QC, VST, DE";             python src/qc_de.py
step "pathway features";        python src/features.py
step "nested CV + permutation"; python src/train.py | tee results/train_log.txt
step "external validation + SHAP"; python src/validate_explain.py
step "project report";          python scripts/build_report.py
echo; echo "Done. Results in results/, report in docs/."
