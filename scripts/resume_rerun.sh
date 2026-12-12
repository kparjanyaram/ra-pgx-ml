#!/usr/bin/env bash
# resume_rerun.sh - finish the interrupted full rerun: reuse finished CV, redo permutation, then validation + report.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
export PYTHONWARNINGS=ignore PYTHONIOENCODING=utf-8
step() { echo; echo "=== $1 ($(date +%H:%M:%S))"; }
step "permutation (reusing CV)";   RESUME=1 python src/train.py | tee results/train_log.txt
step "external validation + SHAP"; python src/validate_explain.py
step "project report";             python scripts/build_report.py
cp docs/RA-PGx-ML_Project_Report.docx ..
step "commit + push"
git add -A && git commit -q -m "Day-1 results rerun on 4-cohort gene universe" && git push -q || echo "(nothing to commit or push failed)"
echo; echo "Done $(date +%H:%M). You can close this window."
