# Do blood transcriptomic predictors of anti-TNF response survive honest testing?

**For:** translational bioinformatics and biomarker teams in pharma/CROs; academic RA immunology groups.

## The problem
30-40% of RA patients fail anti-TNF therapy, and drug choice is still trial and error. Several published blood
transcriptomic models report 76-86% accuracy, yet none is in clinical use. Before anyone builds on them, the question
is whether those numbers hold up.

## What I did
An end-to-end, reproducible pipeline (Bash + XML config + Python) over 4 public cohorts, 2 tissues (PBMC, whole
blood) and 2 platforms (RNA-seq, microarray):
- leakage-free repeated nested cross-validation with permutation nulls;
- paired comparison of serostatus vs immune-cell composition vs pathway activity;
- tissue and platform transfer tests, including leave-one-cohort-out;
- pre-specified, training-free tests of a neutrophil-to-lymphocyte proxy and a published 39-gene signature;
- calibration and decision-curve analysis.

## What I found
- A published ~86% accuracy re-tests at chance (AUC 0.48, permutation p = 0.58).
- Pathway scores add nothing beyond cell composition in any setting.
- A PBMC-trained model reverses direction in whole blood (AUC 0.33), and PBMC training data harms whole-blood prediction.
- The best within-cohort "transcriptomic" signal collapses to anti-CCP serostatus, which itself does not replicate.
- A 2026 39-gene interferon signature scores 0.62 on a clean whole-blood cohort and 0.49 on clean PBMC, and does not beat
  random gene sets of the same size (p = 0.15).
- Power analysis: showing an AUC of 0.65 needs about 120 patients; the discovery cohort had 63.

## Why it matters
Blood biomarker programs for TNF-inhibitor response need matched-tissue, matched-platform validation and
serostatus-adjusted analyses from the start. This pipeline is a ready-made, checksum-pinned stress test for any new
candidate signature: drop in a gene list, get clean-cohort AUCs and a random-gene-set null in a few minutes.

## Ask
I am looking to discuss this work, apply the stress test to in-house or consortium cohorts, or contribute to a
biomarker team. Code and report: github.com/kparjanyaram/ra-antitnf-stress-test
