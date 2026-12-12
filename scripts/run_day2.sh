#!/usr/bin/env bash
# run_day2.sh - one command for the Day-2 improvement round (about 40-60 min on this laptop):
# fetch + checksum all 4 cohorts, parse, QC gene filter, features, E1-E4 experiments, rebuild the Word report.
# Usage: bash scripts/run_day2.sh          (QUICK=1 bash scripts/run_day2.sh for a ~2 min wiring check)
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
export PYTHONWARNINGS=ignore PYTHONIOENCODING=utf-8
mkdir -p results

step() { echo; echo "=== $1 ($(date +%H:%M:%S))"; }
step "fetch + checksum";     bash scripts/fetch_geo.sh
step "parse 4 cohorts";      python src/parse_geo_xml.py
step "QC + gene filter";     python src/qc_de.py
step "features (shared universe)"; python src/features.py
step "E1-E4 experiments";    python src/improve.py | tee results/improve_log.txt
step "H1-H3 hypothesis tests"; python src/hypotheses.py | tee results/hypotheses_log.txt
step "Word report";          python scripts/build_report.py
cp docs/RA-PGx-ML_Project_Report.docx ../ 2>/dev/null || true   # copy next to the repo for easy opening
echo; echo "Done $(date +%H:%M). Results: results/improve_*.csv, log: results/improve_log.txt"
