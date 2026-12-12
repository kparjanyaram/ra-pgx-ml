"""Build the small files the Streamlit app ships with (run from repo root after features.py):
app/reference_scores.csv (per-sample scores of the 3 blood cohorts + PBMC discovery, with labels),
app/demo_input.csv (3 GSE129705 baseline samples, raw counts, shared gene universe only).
"""
from pathlib import Path

import pandas as pd

P, A = Path("data/processed"), Path("app")
LYMPH = ["cell_markers:T cells", "cell_markers:B cells", "cell_markers:NK cells"]
COHORTS = {"GSE138746": "PBMC", "GSE129705": "whole blood", "GSE15258": "whole blood", "GSE33377": "white blood cells"}

ref = []
for g, tissue in COHORTS.items():
    d = pd.read_csv(P / f"{g}_features.csv", index_col=0)
    d = d[(d["label"] != "exclude") & (d["cell_type"].isin(["PBMC", "whole blood", "white blood cells"]))]
    feats = [c for c in d.columns if ":" in c]
    d = d[["cohort", "label"] + feats].assign(tissue=tissue, nlr_proxy=d["cell_markers:Neutrophils"] - d[LYMPH].mean(axis=1))
    ref.append(d)
pd.concat(ref).round(4).to_csv(A / "reference_scores.csv")

genes = sorted(set((P / "genes_kept.txt").read_text().split()).intersection(
    *[set(pd.read_parquet(P / f"{g}_counts.parquet").index) for g in COHORTS]))
demo = pd.read_parquet(P / "GSE129705_counts.parquet")
demo.loc[demo.index.intersection(genes)].iloc[:, :3].to_csv(A / "demo_input.csv")
print("reference rows", sum(len(r) for r in ref), "| demo genes", len(demo.loc[demo.index.intersection(genes)]))
