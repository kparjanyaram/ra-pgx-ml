"""RA anti-TNF response explorer: per-sample immune scores against 4 reference cohorts. Research use only.

Shows scores, not a trained prediction: in this project no model beat chance on unseen cohorts.
Run locally from the repo root: streamlit run app/streamlit_app.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import streamlit as st

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import os
os.chdir(ROOT)  # features.py reads config/ relative to the repo root
from features import nets, score  # noqa: E402

A = ROOT / "app"
LYMPH = ["cell_markers:T cells", "cell_markers:B cells", "cell_markers:NK cells"]

st.set_page_config(page_title="RA anti-TNF response explorer", layout="wide")
st.title("RA anti-TNF response explorer")
st.warning("Research use only. Across 4 public cohorts, no transcriptomic score predicted anti-TNF response reliably on "
           "unseen data (best out-of-cohort AUC about 0.53-0.62). Do not use for treatment decisions.")


@st.cache_resource
def networks():
    return nets()  # downloads PROGENy / Hallmark / PanglaoDB once


@st.cache_data
def reference():
    return pd.read_csv(A / "reference_scores.csv", index_col=0)


ref = reference()
sig = pd.read_csv(ROOT / "config/published_signatures.csv")
sig = sig.loc[sig["signature"].str.startswith("recurrent"), "gene"]

src = st.radio("Input", ["Demo: 3 GSE129705 whole-blood samples", "Upload CSV"], horizontal=True)
st.caption("CSV layout: first column gene symbols, one column per sample.")
if src.startswith("Demo"):
    expr, is_counts = pd.read_csv(A / "demo_input.csv", index_col=0), True
else:
    up = st.file_uploader("Expression CSV", type="csv")
    is_counts = st.radio("Values are", ["raw counts (RNA-seq)", "log expression (array / log CPM)"]).startswith("raw")
    if up is None:
        st.stop()
    expr = pd.read_csv(up, index_col=0)

expr = expr.apply(pd.to_numeric, errors="coerce").dropna()
expr = expr[~expr.index.duplicated()]
# Score on the same gene universe as the reference cohorts, so percentiles are comparable.
genes = sorted(set(expr.index) & set(pd.read_csv(A / "demo_input.csv", index_col=0, usecols=[0]).index))
if len(genes) < 5000 or expr.shape[1] == 0:
    st.error(f"Need at least 5,000 reference genes as symbols and one sample column; matched {len(genes)}.")
    st.stop()
if is_counts and (expr.values < 0).any():
    st.error("Raw counts cannot be negative; choose 'log expression' instead.")
    st.stop()

with st.spinner("Scoring samples..."):
    feats = score(expr, genes, networks(), is_counts)
    feats["nlr_proxy"] = feats["cell_markers:Neutrophils"] - feats[LYMPH].mean(axis=1)
    x = np.log1p(expr / expr.sum() * 1e6) if is_counts else expr
    z = (x - x.mean()) / x.std()
    feats["ifn_signature_39"] = z.loc[z.index.intersection(sig)].mean()

blood = ref[ref["tissue"] != "PBMC"]
st.subheader("Scores per sample, as percentile of 151 reference blood samples")
pct = pd.DataFrame({c: [(blood[c] < v).mean() * 100 for v in feats[c]] for c in ["nlr_proxy"]}, index=feats.index)
st.dataframe(feats[["nlr_proxy", "ifn_signature_39"]].round(3).join(pct.add_suffix(" percentile").round(0)))
st.caption("NLR proxy: higher pointed toward response in 3/3 blood cohorts but was weak (pooled AUC 0.58). "
           "39-gene interferon signature from PMID 42370093: 0.62 on clean whole blood, 0.49 on clean PBMC.")

st.subheader("Reference: NLR proxy by response (blood cohorts)")
st.bar_chart(blood.groupby(["cohort", "label"])["nlr_proxy"].median().unstack())

st.subheader("All pathway and cell-type scores")
st.dataframe(feats.drop(columns=["nlr_proxy", "ifn_signature_39"]).round(3))
