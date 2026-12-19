# Blood transcriptomic predictors of anti-TNF response in rheumatoid arthritis do not survive leakage-free, cross-tissue validation: a four-cohort stress test

<!-- DRAFT v0.1, 2026-12-19. Target: medRxiv preprint, then Arthritis Research & Therapy or Rheumatology Advances in Practice.
     TODO before submission: author names/affiliations/ORCID, Figure 1 (pipeline diagram as an image), read-through,
     check journal word limits (abstract 350, main text ~3,500). -->

**Author:** TODO (name, affiliation, ORCID, email)

---

## Abstract

**Objective.** Blood transcriptomic models have been reported to predict response to tumour necrosis factor
inhibitors (TNFi) in rheumatoid arthritis (RA) with 79-86% accuracy, yet none is in clinical use. We tested whether
these signals survive leakage-free evaluation, transfer across tissue and platform, and comparison with simple
baselines.

**Methods.** We analysed four public baseline cohorts (337 patients with EULAR response; 153 responders): PBMC RNA-seq
(GSE138746, n = 63), whole-blood RNA-seq (GSE129705, n = 63), whole-blood microarray (GSE15258, n = 46) and white-cell
exon array (GSE33377, n = 42). Per-sample pathway (PROGENy, Hallmark) and cell-type marker scores were computed one
sample at a time. Models (elastic net, random forest, XGBoost) were evaluated with repeated nested cross-validation
(5x10 outer, 3 inner) and permutation tests, then transferred across cohorts, including leave-one-cohort-out.
Three pre-specified, training-free hypotheses were tested: serostatus confounding, a transcriptomic
neutrophil-to-lymphocyte (NLR) proxy, and a published 39-gene signature on cohorts not used to derive it, compared
against 1,000 random gene sets of equal size. We estimated the sample size required to detect modest predictors.

**Results.** In the PBMC cohort originally reported at 79-86% accuracy, the best nested-CV AUC was 0.61, and a
permutation test gave AUC 0.48 (p = 0.58). Pathway scores added nothing beyond cell composition. A PBMC-trained model
reversed direction in whole blood (AUC 0.33, 95% CI 0.20-0.47). Leave-one-cohort-out AUCs ranged 0.38-0.63 with every
interval spanning 0.5, and adding PBMC data to whole-blood training worsened performance. Apparent transfer between
two whole-blood sub-cohorts (AUC 0.72-0.77) collapsed to 0.30-0.49 within anti-CCP-positive patients, revealing a
serostatus effect (response 74% vs 24% by anti-CCP status in one cohort, 35% vs 35% in another). The NLR proxy was
weakly and consistently positive in whole blood (pooled AUC 0.58, 95% CI 0.49-0.67) but had no net clinical benefit
out of cohort. The 39-gene signature reached AUC 0.62 in a clean whole-blood cohort and 0.49 in PBMC, but did not beat
random gene sets of the same size (p = 0.15 and 0.87). Detecting a true AUC of 0.65 with 80% power requires about 120
patients; the discovery cohort had 51% power for that effect.

**Conclusions.** Current public data do not support a blood transcriptomic predictor of TNFi response that
generalises across tissue or platform. Future studies need matched tissue and platform, serostatus-adjusted analyses,
random-gene-set baselines and several hundred patients. We provide a reusable, checksum-pinned pipeline that applies
this stress test to any candidate signature.

---

## Introduction

Around 30-40% of patients with RA do not achieve a good response to their first TNF inhibitor, and the choice of
biologic is still made largely by trial and error [5]. Baseline blood gene expression is an attractive source of
predictive biomarkers because it is minimally invasive and reflects the circulating immune state. Several studies
have reported transcriptomic predictors of TNFi response, including multi-omics machine-learning models with 79-86%
accuracy in PBMC and purified cell subsets [1], and, most recently, an eight-cohort meta-analysis of blood datasets
that derived a 39-gene interferon-rich signature [3]. Earlier comparisons across GEO datasets found little overlap
between published gene lists [6], and a 2026 systematic review highlighted small samples and limited external
validation as recurring weaknesses [5].

Three methodological problems can inflate reported performance. First, normalisation, feature selection or tuning on
the full dataset before cross-validation leaks information from test to training folds. Second, tissue and platform
differ between studies (PBMC vs whole blood; RNA-seq vs microarray), and whole blood contains neutrophils that PBMC
preparations remove, so a signal learned in one tissue may not transfer, or may reverse. Third, clinical covariates
that differ between cohorts, notably anti-citrullinated protein antibody (anti-CCP) status, can masquerade as
transcriptomic signal. Finally, gene-set scores in blood are strongly correlated with each other through cell
composition, so a signature's AUC should be compared with random gene sets of the same size rather than with 0.5.

We therefore built a leakage-free, fully scripted pipeline over four public cohorts spanning two tissues and two
platforms and asked: (i) does a published PBMC result reproduce without leakage; (ii) do pathway scores add to cell
composition; (iii) do models transfer across tissue, platform and cohort; and (iv) do pre-specified, untrained
hypotheses, including a published signature, beat chance and random gene sets on cohorts they were not derived from.

## Methods

### Cohorts

All data were public, de-identified NCBI GEO series (Table 1). GSE138746 [1]: PBMC RNA-seq before adalimumab or
etanercept; 6-month EULAR response. GSE129705 [2]: whole-blood RNA-seq at baseline (two sub-cohorts, 34 and 29
patients) before infliximab or adalimumab; 3-month EULAR response. GSE15258: whole-blood Affymetrix GPL570 before
anti-TNF. GSE33377: white-blood-cell Affymetrix GPL5175 exon array before infliximab or adalimumab. Labels were mapped
as good response = responder and no response = non-responder; moderate responders were excluded in the main analysis
and treated as responders in a sensitivity analysis. Purified monocyte and CD4+ T-cell data from GSE138746 were not
used. The study used only publicly available de-identified data and required no ethics approval.

**Table 1. Cohorts.**

| Cohort | Tissue / platform | Drugs | Endpoint | n (responders) |
|---|---|---|---|---|
| GSE138746 | PBMC, RNA-seq | adalimumab, etanercept | EULAR, 6 months | 63 (22) |
| GSE129705 | whole blood, RNA-seq | infliximab, adalimumab | EULAR, 3 months | 63 (36) |
| GSE15258 | whole blood, Affymetrix GPL570 | anti-TNF | EULAR | 46 (24) |
| GSE33377 | white blood cells, Affymetrix GPL5175 | infliximab, adalimumab | EULAR | 42 (18) |

### Processing and features

A single XML configuration file defined every cohort, label mapping and analysis parameter. Files were downloaded
with SHA-256 checksums pinned on first download. Metadata were parsed from GEO MINiML XML and series matrices;
microarray probes were mapped to gene symbols with the platform annotation, and probes mapping to more than one gene
were dropped. Ensembl identifiers were mapped to symbols with MyGene. Analyses used the 10,581 genes measured in all
four cohorts after a low-count filter fitted on the discovery cohort only.

To avoid cross-sample leakage, every feature was computed within a single sample: counts were converted to
log-CPM (arrays used their log values), z-scored across genes within the sample, and scored with univariate linear
models (decoupler 2.1) against PROGENy pathway footprints (top 500 genes per pathway), six MSigDB Hallmark sets and
PanglaoDB markers for monocytes, neutrophils, T, B and NK cells. Clinical features were rheumatoid factor and anti-CCP
status where available. Differential expression in the discovery cohort (PyDESeq2) was exploratory only.

### Models and validation

Feature sets were clinical (serostatus), composition (clinical + cell markers) and full (composition + pathways).
Elastic-net logistic regression, random forest (500 trees) and XGBoost were each wrapped in one scikit-learn pipeline
(median imputation, scaling, model) and tuned by grid search in an inner 3-fold loop nested within a 5-fold, 10-repeat
outer loop, so every preprocessing and tuning step was refit inside each training fold. Analyses were run pooled and
per drug. The best pooled model was tested against 200 label permutations. Paired fold-wise AUC differences compared
feature sets. Final discovery models were applied to GSE129705 with and without label-blind per-cohort feature
alignment; 95% CIs used 1,000 bootstrap resamples.

Additional experiments: (E1) moderate responders counted as responders; (E2) leukocyte and haemoglobin counts added;
(E3) transfer between the two GSE129705 sub-cohorts; (E4) leave-one-cohort-out across the three blood cohorts, with
and without PBMC training data.

### Pre-specified hypothesis tests (no training)

H1: the published 39-gene recurrent signature and its 7-gene top-ranked subset [3] were scored per sample as the
mean within-sample z of their genes; cohorts used in the signature's derivation (GSE129705, GSE33377) were flagged as
circular. Each score was compared with 1,000 random gene sets of equal size (two-sided empirical p). H2: an NLR proxy,
neutrophil marker score minus the mean of T, B and NK scores, with direction fixed in advance (higher NLR, better
response [4]). H3: E3 repeated within anti-CCP-positive patients only. Calibration and decision-curve analysis of the
NLR proxy used leave-one-cohort-out logistic recalibration.

### Power analysis

We simulated binormal cohorts with 45% responders at true AUCs of 0.60-0.80 (2,000 replicates per size) and tested
AUC > 0.5 with a two-sided Mann-Whitney test at alpha 0.05. The sample size needed to estimate AUC within +-0.05 used
the Hanley-McNeil standard error.

### Software and reproducibility

Python 3.10 with pandas, scikit-learn 1.7, XGBoost 3.2, PyDESeq2 0.5, decoupler 2.1 and SHAP 0.49 (exact versions in
requirements.lock). The full pipeline runs from one shell script; data files are checksum-verified.

## Results

### The published PBMC result does not reproduce without leakage

No differentially expressed gene reached significance in the pooled or etanercept analyses; one gene (IFIT1B) did in
adalimumab-treated patients. Across 27 configurations, the best nested-CV AUC was 0.61 (pooled composition, random
forest; 2.5-97.5th percentile of folds 0.28-0.85). On a single 5-fold split the same model scored 0.48 against a
permutation null mean of 0.49 (p = 0.58). Drug-specific models were no better; etanercept-only models scored
0.30-0.45, consistent with overfitting with 11 responders. Counting moderate responders as responders (E1) or adding
blood counts (E2, 0.56-0.62) did not change this.

### Pathways add nothing beyond composition

Adding cell-marker scores to serostatus raised pooled tree-model AUC by 0.17-0.19 (positive in 72-82% of paired
folds); adding pathway scores on top lowered it by 0.09-0.14.

### Signals do not transfer across tissue or cohort

The discovery composition model scored AUC 0.33 (95% CI 0.20-0.47) in whole-blood GSE129705: the direction of the
composition-response association reversed between PBMC and whole blood. Label-blind alignment moved this to 0.41
(0.27-0.55). Leave-one-cohort-out across the three blood cohorts gave AUCs of 0.38-0.63, every interval spanning 0.5;
adding PBMC training data lowered performance in most comparisons.

### Apparent within-tissue transfer is a serostatus effect

Transfer between the two GSE129705 sub-cohorts looked promising (AUC 0.72-0.77, serostatus alone 0.72-0.75). In
GSE129705, 74% of anti-CCP-positive and 24% of anti-CCP-negative patients responded; in GSE138746 both groups had a
35% response rate. Restricted to anti-CCP-positive patients (H3), the same transfer fell to 0.30-0.49.

### Pre-specified hypotheses: weak signals, no clinical value

The NLR proxy (H2) was positive in all three blood cohorts (AUC 0.63, 0.51, 0.59; pooled 0.58, 95% CI 0.49-0.67) and,
as expected, not in PBMC (0.43). Out of cohort its predicted probabilities stayed close to the base rate and were uninformative: AUC 0.53, Brier score 0.253
vs 0.250 for the base rate, and a maximum net-benefit gain of 0.036 over treating all patients.

The published 39-gene signature (H1) scored 0.62 (0.44-0.78) in clean whole blood (GSE15258) and 0.49 in clean PBMC
(GSE138746), and 0.59-0.68 in the cohorts used to derive it. However, random gene sets of the same size reached AUC
0.62-0.66 at their 95th percentile in each cohort, and the signature did not beat them in any cohort (clean whole blood
p = 0.15, PBMC p = 0.87, circular cohorts p = 0.07-0.26). The 7-gene subset behaved similarly.

### Current cohorts are underpowered for modest effects

Detecting a true AUC of 0.60, 0.65 or 0.70 with 80% power requires about 260, 120 and 70 patients respectively.
The discovery cohort (63 patients) had 24%, 51% and 74% power for these effects; the pooled blood cohorts (151) had
57% power for AUC 0.60. Estimating any AUC to within +-0.05 requires 320-500 patients, more than any public cohort.

**Table 2. Summary of tests.**

| Test | Result |
|---|---|
| Nested CV, PBMC discovery | best AUC 0.61; permutation p = 0.58 |
| PBMC model on whole blood | 0.33 (0.20-0.47) |
| Leave-one-cohort-out, blood | 0.38-0.63, all CIs span 0.5 |
| Sub-cohort transfer, all / anti-CCP+ only | 0.72-0.77 / 0.30-0.49 |
| NLR proxy, pooled blood | 0.58 (0.49-0.67); no net benefit |
| 39-gene signature, clean whole blood / PBMC | 0.62 / 0.49; not better than random gene sets |
| Patients for 80% power at AUC 0.65 | about 120 |

## Discussion

Under leakage-free evaluation, no blood transcriptomic predictor of TNFi response, either trained here or published,
clearly beat chance on data it had not seen. Four findings explain why reported accuracies may not generalise.

First, tissue matters more than modelling. Whole blood contains neutrophils that PBMC preparations largely remove,
and the composition-response association learned in PBMC reversed in whole blood. Pooling tissues made predictions
worse, not better. Validation should match the tissue and platform intended for clinical use.

Second, clinical covariates can masquerade as transcriptomic signal. The most convincing within-tissue transfer was
explained by anti-CCP status, whose association with response differed sharply between cohorts. Serostatus-stratified
or -adjusted analyses should be standard.

Third, AUCs of 0.6-0.65 for a gene signature in a single cohort are not evidence of specific biology. Because blood
gene-set scores share variance through cell composition, random gene sets of the same size often reach these values.
Reporting a random-gene-set baseline is a simple safeguard; our pipeline does this for any signature.

Fourth, the field is underpowered. The weak, consistent NLR signal in whole blood (AUC about 0.58-0.63) agrees with a
recent clinical report that high baseline NLR is associated with better adalimumab response [4], but showing an effect
of this size needs several hundred patients, more than any public cohort provides. Collaborative cohorts with matched
tissue and platform are needed before blood transcriptomics can guide TNFi choice.

**Limitations.** Cohorts were small and heterogeneous in drug, platform and response horizon (3 vs 6 months);
heterogeneity is the subject of the test but limits any single estimate. Moderate responders were excluded from the
main analysis. The NLR proxy is marker-based and could not be checked against measured differential counts. Many
configurations were explored in E1-E4; only H1-H3 were pre-specified. The two GSE129705 sub-cohorts come from one
registry. We could not obtain the original gene lists of [1], so their models were re-tested by retraining on the same
data rather than by applying the published models.

## Data availability

All data are public in NCBI GEO (GSE138746, GSE129705, GSE15258, GSE33377).

## Code availability

Pipeline, results and the signature stress-test tool: https://github.com/kparjanyaram/ra-antitnf-stress-test
(MIT license). TODO: Zenodo DOI.

## Declarations

Funding: none. Competing interests: none. Ethics: analysis of public de-identified data; no approval required.
Use of AI tools: TODO, describe how AI coding assistants were used in pipeline development and drafting, per the
target journal's policy.

## References

1. Tao W, Concepcion AN, Vianen M, et al. Multiomics and machine learning accurately predict clinical response to adalimumab and etanercept therapy in patients with rheumatoid arthritis. Arthritis Rheumatol. 2021. doi:10.1002/art.41516
2. Farutin V, Prod'homme T, McConnell K, et al. Molecular profiling of rheumatoid arthritis patients reveals an association between innate and adaptive cell populations and response to anti-tumor necrosis factor. Arthritis Res Ther. 2019. doi:10.1186/s13075-019-1999-3
3. Choi Y, Kim T, Kim HJ, Lee D, Lee KE. Blood-based gene signatures associated with therapeutic response to anti-TNF therapy in rheumatoid arthritis: a combined meta-analytical and machine learning approach. EULAR Rheumatol Open. 2026. doi:10.1016/j.ero.2025.11.022
4. Zhu J, Hu J, Dai S, et al. High baseline neutrophil-to-lymphocyte ratio is associated with better adalimumab response in patients with rheumatoid arthritis. J Int Med Res. 2026. doi:10.1177/03000605261457287
5. Boumechache M, Dilekh T, Malki I, Slimani S. Machine learning and artificial intelligence for predicting anti-TNF treatment response in rheumatoid arthritis: a systematic review. Clin Rheumatol. 2026. doi:10.1007/s10067-026-08525-w
6. Kim TH, Choi SJ, Lee YH, Song GG, Ji JD. Gene expression profile predicting the response to anti-TNF treatment in patients with rheumatoid arthritis; analysis of GEO datasets. Joint Bone Spine. 2014. doi:10.1016/j.jbspin.2014.01.013

## Figure legends

**Figure 1.** Pipeline and leakage controls. TODO: export the README diagram as an image.
**Figure 2.** PCA of variance-stabilised PBMC expression by drug and response (`results/qc_pca.png`).
**Figure 3.** Power to detect a predictor by sample size and true AUC (`results/power_curves.png`).
**Figure 4.** Out-of-cohort calibration and decision curve for the NLR proxy (`results/calibration_dca.png`).
**Supplementary Figure S1.** SHAP summary for the pooled full-feature model (`results/shap_summary.png`).
