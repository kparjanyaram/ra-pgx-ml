"""Regenerate docs/RA-PGx-ML_Project_Report.docx from docs/progress.csv and results/*.csv.

Re-run after each work session (run_pipeline.sh does it): new progress rows and new results flow in automatically.
"""
from pathlib import Path

import pandas as pd
from docx import Document
from docx.shared import Inches, Pt

R, D = Path("results"), Path("docs")
OUT = D / "RA-PGx-ML_Project_Report.docx"

doc = Document()
doc.styles["Normal"].font.name = "Calibri"
doc.styles["Normal"].font.size = Pt(11)


def para(text, style=None):
    doc.add_paragraph(text, style=style)


def bullets(items):
    for t in items:
        para(t, "List Bullet")


def table(df):
    t = doc.add_table(rows=1, cols=len(df.columns), style="Light Grid Accent 1")
    for c, name in zip(t.rows[0].cells, df.columns):
        c.text = str(name)
    for _, r in df.iterrows():
        for c, v in zip(t.add_row().cells, r):
            c.text = f"{v:.3f}" if isinstance(v, float) else str(v)
    doc.add_paragraph()


def figure(name, caption):
    if (R / name).exists():
        doc.add_picture(str(R / name), width=Inches(6))
        para(caption, "Caption")


doc.add_heading("RA-PGx-ML: Is the anti-TNF response signal in blood transcriptomes just immune-cell composition?", 0)
para("Explainable pathway-level machine learning for predicting anti-TNF response in rheumatoid arthritis. "
     "Note: the local project folder keeps the old name ra-pgx-ml, but this is transcriptomic response prediction; no genotypes are used.")

doc.add_heading("1. Problem statement", 1)
para("30-40% of rheumatoid arthritis (RA) patients do not respond to anti-TNF biologics such as adalimumab and "
     "etanercept, and the drug is still chosen by trial and error. Tao et al. (2021, PMID 32909363) reported 85.9% and "
     "79% accuracy for drug-specific gene-level models on GSE138746, but without nested cross-validation or an external "
     "cohort. The whole-blood study behind GSE129705 (PMID 31647025) found that baseline differences in innate vs "
     "adaptive immune-cell composition explain much of the response. This project tests that tension directly.")
doc.add_heading("Aims", 2)
bullets([
    "Aim 1: re-evaluate the published within-cohort accuracy under leakage-free repeated nested CV with a permutation null.",
    "Aim 2: test whether pathway activity adds predictive value beyond immune-cell composition plus serostatus.",
    "Aim 3: test whether PBMC-trained models transfer to whole blood, with and without label-blind cohort alignment.",
])

doc.add_heading("2. My input (project owner)", 1)
bullets([
    "Conceived the project: explainable, pathway-level response prediction for anti-TNF therapy in RA.",
    "Selected the discovery (GSE138746) and external validation (GSE129705) cohorts.",
    "Set the engineering constraints: Bash + XML + Python, zero data leakage, reproducible from public data only.",
    "Set the timeline around university exams and the target audience (pharma/CRO bioinformatics, immunology labs).",
    "Directed the review and reframing toward a niche question distinct from the published paper.",
])

doc.add_heading("3. Data", 1)
table(pd.DataFrame([
    ["GSE138746", "Discovery", "PBMC (+ CD14, CD4)", "Adalimumab 38 / Etanercept 42 patients", "6 mo EULAR", "PBMC: 22 good / 41 none (17 moderate excluded)"],
    ["GSE129705", "External validation", "Whole blood", "Infliximab or adalimumab (not per sample)", "3 mo EULAR", "Baseline: 36 good / 27 none"],
], columns=["Cohort", "Role", "Tissue", "Drugs", "Outcome", "Samples used"]))

doc.add_heading("4. Method and leakage controls", 1)
bullets([
    "Bash: fetch_geo.sh downloads every file named in config/pipeline_config.xml and pins SHA-256 checksums.",
    "XML: pipeline_config.xml is the single source of truth; parse_geo_xml.py reads GEO MINiML XML for labels, drug and serostatus.",
    "QC + PyDESeq2: library-size check, label-blind gene filter fitted on discovery only, blind VST for EDA, per-arm DE.",
    "Features: per-sample PROGENy, MSigDB Hallmark and PanglaoDB cell-marker scores (decoupler ULM) on within-sample z-scores, "
    "so no statistic crosses samples and nothing leaks between CV folds.",
    "Models: Elastic Net, Random Forest, XGBoost in a Pipeline (impute, scale, model) tuned by inner 3-fold CV inside "
    "outer 5-fold x 10 repeats; identical splits for every feature set, so gains are paired.",
    "Null: label-permutation test (200 permutations) on the best pooled model.",
    "External: final models fit on all discovery PBMC, scored on whole blood; bootstrap 95% CI on AUC.",
])

doc.add_heading("5. Timeline", 1)
table(pd.DataFrame([
    ["Dec 11-13", "Setup, data ingestion, QC, DE, features, models, validation, SHAP (pulled forward)", "Done / in progress"],
    ["Dec 16-26", "Exams: no project work", "Planned pause"],
    ["Dec 27-Jan 2", "Sensitivity analyses (moderate as responder, monocyte/CD4 cell types), robustness checks", "Planned"],
    ["Jan 3-6", "Deeper external validation, SHAP interpretation write-up", "Planned"],
    ["Jan 7-8", "run_pipeline.sh polish, Streamlit app deployment", "Planned"],
    ["Jan 9-10", "README, metrics table, limitations, outreach pitch", "Planned"],
], columns=["Dates", "Work", "Status"]))

doc.add_heading("6. Outcomes so far", 1)
if (R / "de_summary.csv").exists():
    doc.add_heading("Single-gene differential expression", 2)
    table(pd.read_csv(R / "de_summary.csv"))
    para("Top-gene AUC is in-sample (picked and scored on the same data), so it is an optimistic upper bound.")
figure("qc_pca.png", "Figure 1. PBMC VST PCA coloured by drug and response.")
if (R / "cv_summary.csv").exists():
    doc.add_heading("Nested cross-validation (Aims 1-2)", 2)
    s = pd.read_csv(R / "cv_summary.csv")
    table(s[["arm", "feature_set", "model", "n", "auc_mean", "auc_p2_5", "auc_p97_5", "pr_auc", "bal_acc"]])
    para("auc_p2_5 / auc_p97_5: spread of fold-level AUCs across 50 outer folds, not a formal confidence interval.")
if (R / "permutation.csv").exists():
    table(pd.read_csv(R / "permutation.csv"))
if (R / "external_validation.csv").exists():
    doc.add_heading("External validation (Aim 3)", 2)
    table(pd.read_csv(R / "external_validation.csv"))
    para("Day-1 tables above use the 2-cohort gene universe (13,205 genes). Day-2 experiments below use the "
         "4-cohort universe (10,581 genes); E1_standard is the like-for-like Day-2 baseline.")
if (R / "improve_cv.csv").exists():
    doc.add_heading("Day-2 improvement experiments", 2)
    para("E1: moderate responders counted as responders. E2: routine blood counts added. Nested CV on discovery PBMC.")
    table(pd.read_csv(R / "improve_cv.csv").drop(columns=["average_precision", "balanced_accuracy"]))
    if (R / "improve_permutation.csv").exists():
        table(pd.read_csv(R / "improve_permutation.csv"))
if (R / "improve_transfer.csv").exists():
    para("E3: train on one GSE129705 sub-cohort, test on the other (same tissue). E4: leave-one-cohort-out across "
         "blood cohorts. constant=True means the model shrank to a constant prediction (no usable signal).")
    table(pd.read_csv(R / "improve_transfer.csv").drop(columns=["n_train"]))
if (R / "hypotheses.csv").exists():
    doc.add_heading("Corrections after the novelty check (H1-H3)", 2)
    para("Pre-specified tests, no model selection. H3: GSE129705 sub-cohort transfer repeated within anti-CCP+ patients. "
         "H2: transcriptome NLR proxy (neutrophil minus lymphocyte marker scores), direction fixed in advance (higher = "
         "response). H1: the 39-gene recurrent signature and 7-gene top-ranked set from PMID 42370093, scored without "
         "training; cohorts that paper used for discovery are marked circular.")
    table(pd.read_csv(R / "hypotheses.csv").drop(columns=["responders"]))
if (R / "calibration.csv").exists():
    doc.add_heading("Calibration and decision curve (NLR proxy, out-of-cohort)", 2)
    table(pd.read_csv(R / "calibration.csv"))
    figure("calibration_dca.png", "Calibration (left) and decision curve (right) for the out-of-cohort NLR proxy model.")
if (R / "power.csv").exists():
    doc.add_heading("Power analysis: how many patients are needed?", 2)
    para("Simulated binormal cohorts (45% responders), two-sided Mann-Whitney test of AUC > 0.5 at alpha 0.05; "
         "precision column: patients needed for a 95% CI of +-0.05 (Hanley-McNeil).")
    table(pd.read_csv(R / "power.csv"))
    figure("power_curves.png", "Power to show a predictor beats chance, by sample size and true AUC.")
st = R / "stress_test" / "recurrent_39_PMID42370093.csv"
if st.exists():
    doc.add_heading("Signature stress test: 39-gene signature vs random gene sets", 2)
    para("Each cohort scored with no training; p_vs_random_sets compares the signature with 1,000 random gene sets of "
         "the same size. Reusable for any signature: src/stress_test.py.")
    table(pd.read_csv(st))
figure("shap_summary.png", "Figure 2. SHAP summary of the pooled full model.")
figure("shap_waterfall.png", "Figure 3. SHAP breakdown for the most confident predicted non-responder.")
if (R / "findings.txt").exists():
    doc.add_heading("Interpretation", 2)
    bullets([l for l in (R / "findings.txt").read_text().splitlines() if l.strip()])

doc.add_heading("7. Impact", 1)
bullets([
    "For pharma/CRO biomarker teams: a leakage-free, externally validated benchmark showing how much of a published "
    "transcriptomic response signal survives honest evaluation.",
    "For immunology labs: a direct test of whether pathway biology adds anything beyond cell composition and serostatus.",
    "For reproducibility: one config file, checksum-pinned public data, one command to rebuild every number.",
    "Clinical caveat: research use only; small cohorts mean no result here is fit for treatment decisions.",
])

doc.add_heading("8. Limitations", 1)
bullets([
    "Small n: 63 PBMC patients (22 responders); drug-specific arms have 11 responders each.",
    "Validation mismatch: whole blood vs PBMC, 3 vs 6 months, no etanercept, drug not recorded per sample.",
    "Moderate responders excluded to match the validation labels; sensitivity analysis E1 (moderate counted as responders) changed nothing.",
    "Gene universe reduced to the 10,581 genes measured in all four cohorts after probe/Ensembl-to-symbol mapping.",
    "The NLR proxy is marker-gene based and is not checked against measured blood counts (no cohort reports them).",
    "Many configurations were compared in E1-E4; only the pre-specified H1-H3 tests are free of selection.",
])

doc.add_heading("9. Daily progress reports", 1)
log = pd.read_csv(D / "progress.csv")
for date, g in log.groupby("date", sort=True):
    doc.add_heading(date, 2)
    for _, r in g.iterrows():
        p = doc.add_paragraph(style="List Bullet")
        p.add_run(r["work"] + ". ").bold = True
        p.add_run(r["outcome"])

doc.add_heading("10. References", 1)
for _, r in pd.read_csv(D / "references.csv").iterrows():
    doc.add_paragraph(f"{r['citation']}. PMID {r['pmid']}.", style="List Number")

doc.save(OUT)
print("wrote", OUT)
