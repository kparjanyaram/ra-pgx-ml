# RA anti-TNF response: a leakage-free stress test of blood transcriptomic predictors

**Question.** 30-40% of rheumatoid arthritis (RA) patients do not respond to anti-TNF biologics. Published blood
transcriptomic models report 76-86% accuracy. Do those signals survive leakage-free evaluation, a second tissue,
a second platform, and data they were never trained on? And is the signal just immune-cell composition?

**Answer (4 public cohorts, 2 tissues, 2 platforms).** No transcriptomic predictor of anti-TNF response, ours or
published, clearly beats chance on unseen data. The weak signals that exist (a neutrophil-to-lymphocyte proxy and
interferon genes) appear only in whole blood. The strongest within-cohort predictor, anti-CCP serostatus, is a
cohort-selection effect that does not replicate.

> Transcriptomic response prediction only; no genotypes are used (local folder and config keep the old name `ra-pgx-ml`).
> **Research use only.** Nothing here is fit for treatment decisions.

## Data

| Cohort | Role | Tissue / platform | Drugs | Labels used |
|---|---|---|---|---|
| [GSE138746](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138746) | discovery | PBMC, RNA-seq | adalimumab, etanercept | 22 good / 41 none (6-mo EULAR) |
| [GSE129705](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE129705) | validation | whole blood, RNA-seq | infliximab / adalimumab | 36 good / 27 none (3-mo EULAR) |
| [GSE15258](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE15258) | validation | whole blood, Affymetrix | anti-TNF | 24 good / 22 none |
| [GSE33377](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE33377) | validation | white blood cells, Affymetrix exon | infliximab / adalimumab | 18 R / 24 NR |

## Pipeline

```mermaid
flowchart LR
  X[config/pipeline_config.xml] --> F[fetch_geo.sh<br/>curl + SHA-256 pins]
  F --> P[parse_geo_xml.py<br/>MINiML + series matrix]
  P --> Q[qc_de.py<br/>QC, VST, PyDESeq2]
  Q --> S[features.py<br/>per-sample PROGENy,<br/>Hallmark, cell markers]
  S --> T[train.py<br/>repeated nested CV,<br/>permutation null]
  S --> I[improve.py E1-E4<br/>hypotheses.py H1-H3]
  T --> V[validate_explain.py<br/>external AUC, SHAP]
  I --> C[calibration.py<br/>calibration + decision curve]
  S --> ST[stress_test.py<br/>any gene signature]
  S --> PW[power.py<br/>sample size]
  V --> R[build_report.py<br/>Word report]
  C --> R
  S --> A[app/streamlit_app.py]
```

**Leakage controls.** Features are computed one sample at a time (within-sample z-scores), so no statistic crosses
the train/test boundary. Imputation, scaling and tuning live in one scikit-learn Pipeline refit inside each outer
fold. The gene filter is fitted on discovery only. Pre-specified hypothesis tests (H1-H3) use fixed directions and no
training at all.

## Key results

| Test | Result |
|---|---|
| Re-test of published 79-86% accuracy (GSE138746, nested CV 5x10) | best AUC 0.61; same model on one split 0.48, permutation p = 0.58 |
| Drug-specific vs pooled | no better; etanercept-only models below chance (11 responders) |
| Pathways beyond composition (paired folds) | composition +0.17-0.19 over serostatus; pathways then -0.09 to -0.14 |
| PBMC model on whole blood | AUC 0.33 (95% CI 0.20-0.47): direction reverses across tissue |
| Leave-one-cohort-out, 3 blood cohorts | 0.38-0.63, every CI spans 0.5; adding PBMC training data hurts |
| GSE129705 sub-cohort transfer | 0.72-0.77, but 0.30-0.49 within anti-CCP+ only: it was serostatus |
| Serostatus | anti-CCP+ 74% vs 24% response in GSE129705; 35% vs 35% in GSE138746 |
| NLR proxy, fixed direction, no training | 0.63 / 0.51 / 0.59 in the 3 blood cohorts, pooled 0.58 (0.49-0.67) |
| Out-of-cohort calibration of NLR proxy | AUC 0.53, Brier 0.253 vs 0.250 base rate: no net clinical benefit |
| Published 39-gene IFN signature (PMID 42370093), clean cohorts | 0.62 (0.44-0.78) whole blood, 0.49 PBMC |
| Same signature vs 1,000 random gene sets of equal size | random sets reach 0.62-0.66 (95th pct); p = 0.15 in clean whole blood |
| Power: patients needed for 80% power to show AUC > 0.5 | AUC 0.60: 260; 0.65: 120; 0.70: 70 (discovery cohort had 24% power for 0.60) |

Full tables and figures: `results/`, and the generated report `docs/RA-PGx-ML_Project_Report.docx`.

## Run it

```bash
pip install -r requirements.txt          # exact versions: requirements.lock
bash scripts/run_pipeline.sh             # Day-1 pipeline (~3 h, mostly the permutation test)
bash scripts/run_day2.sh                 # 4-cohort experiments E1-E4 + H1-H3 (~1 h)
python src/calibration.py                # calibration + decision curve
python src/power.py                      # sample-size / power curves
streamlit run app/streamlit_app.py       # explorer: scores vs reference cohorts, no prediction
```

All data are public GEO downloads. Raw, processed and model files are committed (largest 87 MB) so a clone works
offline; `data/raw/SHA256SUMS` verifies them.

## Stress-test your own signature

Any blood gene signature can be scored on the 4 cohorts with no training, against 1,000 random gene sets of the same
size:

```bash
# .txt: one gene symbol per line (all 'up'); or .csv with columns gene,direction (up/down)
PYTHONPATH=src python src/stress_test.py --genes my_signature.csv --discovery "GSE129705"
```

Output (`results/stress_test/<name>.csv`): per-cohort AUC with bootstrap 95% CI, the 95th percentile of random-set
AUCs, an empirical p-value against random sets, and a `circular` flag for cohorts used to build the signature.
Examples: `config/signatures/`.

## Limitations

- Small cohorts: 63 discovery patients (22 responders); drug-specific arms have 11 responders each.
- Validation cohorts differ in tissue, platform, drug and response horizon (3 vs 6 months); this is the point of the
  test, but it also limits what any single number means.
- Moderate EULAR responders are excluded in the main analysis (sensitivity analysis E1 includes them).
- The NLR proxy is marker-gene based and is not checked against measured blood counts (no cohort reports them).
- Many configurations were compared in E1-E4; only the pre-specified H1-H3 tests are free of selection.
- GSE129705 sub-cohorts come from one registry, so E3 is not fully independent.

## Related work and references

Tao et al. 2021 [1] built the GSE138746 models re-tested here; GSE129705 comes from Farutin et al. 2019 [2]. Choi et al. 2026 [3] is an 8-cohort blood meta-analysis whose 39-gene signature is benchmarked here on cohorts it did not use. Zhu et al. 2026 [4] report high baseline NLR with better adalimumab response.

1. Tao W, Concepcion AN, Vianen M, et al. Multiomics and machine learning accurately predict clinical response to adalimumab and etanercept therapy in patients with rheumatoid arthritis. Arthritis Rheumatol. 2021. doi:10.1002/art.41516. PMID [32909363](https://pubmed.ncbi.nlm.nih.gov/32909363/).
2. Farutin V, Prod'homme T, McConnell K, et al. Molecular profiling of rheumatoid arthritis patients reveals an association between innate and adaptive cell populations and response to anti-tumor necrosis factor. Arthritis Res Ther. 2019. doi:10.1186/s13075-019-1999-3. PMID [31647025](https://pubmed.ncbi.nlm.nih.gov/31647025/).
3. Choi Y, Kim T, Kim HJ, Lee D, Lee KE. Blood-based gene signatures associated with therapeutic response to anti-TNF therapy in rheumatoid arthritis: a combined meta-analytical and machine learning approach. EULAR Rheumatol Open. 2026. doi:10.1016/j.ero.2025.11.022. PMID [42370093](https://pubmed.ncbi.nlm.nih.gov/42370093/).
4. Zhu J, Hu J, Dai S, et al. High baseline neutrophil-to-lymphocyte ratio is associated with better adalimumab response in patients with rheumatoid arthritis. J Int Med Res. 2026. doi:10.1177/03000605261457287. PMID [42315332](https://pubmed.ncbi.nlm.nih.gov/42315332/).
5. Boumechache M, Dilekh T, Malki I, Slimani S. Machine learning and artificial intelligence for predicting anti-TNF treatment response in rheumatoid arthritis: a systematic review. Clin Rheumatol. 2026. doi:10.1007/s10067-026-08525-w. PMID [43058391](https://pubmed.ncbi.nlm.nih.gov/43058391/).
6. Kim TH, Choi SJ, Lee YH, Song GG, Ji JD. Gene expression profile predicting the response to anti-TNF treatment in patients with rheumatoid arthritis; analysis of GEO datasets. Joint Bone Spine. 2014. doi:10.1016/j.jbspin.2014.01.013. PMID [24561023](https://pubmed.ncbi.nlm.nih.gov/24561023/).

## Cite

See `CITATION.cff` (GitHub's "Cite this repository" button). Code: MIT license. Data: public NCBI GEO series listed above.
