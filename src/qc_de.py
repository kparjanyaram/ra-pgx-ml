"""QC, VST and the single-gene DE check on the discovery PBMC cohort.

Writes: data/processed/genes_kept.txt (the discovery gene filter, reused for validation),
results/qc_pca.png, results/de_summary.csv. Run from repo root: python src/qc_de.py
"""
import xml.etree.ElementTree as ET
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from sklearn.decomposition import PCA
from sklearn.metrics import roc_auc_score

CFG = ET.parse("config/pipeline_config.xml").getroot()
P, R = Path(CFG.findtext("paths/processed")), Path("results")
GSE = CFG.find("cohorts/cohort[@role='discovery']").get("id")
CELL = CFG.find("cohorts/cohort[@role='discovery']/cell_type").get("primary")
QC, GF = CFG.find("qc"), CFG.find("qc/gene_filter")
R.mkdir(exist_ok=True)

meta = pd.read_csv(P / f"{GSE}_meta.csv").query("cell_type == @CELL and label != 'exclude'").set_index("title")
counts = pd.read_parquet(P / f"{GSE}_counts.parquet")[meta.index]

lib = counts.sum()
assert (lib >= float(QC.findtext("min_library_size"))).all(), lib[lib < float(QC.findtext("min_library_size"))]

# Label-blind expression filter, fitted on discovery only (config apply_to="discovery").
keep = (counts >= int(GF.get("min_count"))).mean(axis=1) >= float(GF.get("min_samples_frac"))
counts = counts[keep]
(P / "genes_kept.txt").write_text("\n".join(counts.index))

meta["response"] = meta["label"]
dds = DeseqDataSet(counts=counts.T, metadata=meta[["response"]], design="~response", quiet=True)
dds.deseq2()
dds.vst(use_design=False)  # blind VST: EDA only, never a model feature
vst = pd.DataFrame(dds.layers["vst_counts"], index=counts.columns, columns=counts.index)

pc = PCA(2).fit(vst)
xy = pc.transform(vst)
z = np.abs((xy - xy.mean(0)) / xy.std(0))
outliers = list(vst.index[(z > float(QC.findtext("pca_outlier_sd"))).any(1)])
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for a, col in zip(ax, ["drug", "label"]):
    for g, idx in meta.groupby(col).groups.items():
        m = vst.index.isin(idx)
        a.scatter(xy[m, 0], xy[m, 1], label=g, s=18)
    a.set(title=f"PBMC VST PCA by {col}", xlabel=f"PC1 {pc.explained_variance_ratio_[0]:.0%}",
          ylabel=f"PC2 {pc.explained_variance_ratio_[1]:.0%}")
    a.legend(fontsize=8)
fig.tight_layout(); fig.savefig(R / "qc_pca.png", dpi=150)

# Single-gene check per arm. Top-gene AUC is in-sample (picked and scored on the same data), so it is an upper bound.
rows = []
alpha = float(CFG.find("normalization/de").get("alpha"))
for arm in CFG.iter("arm"):
    m = meta[meta["drug"].isin(arm.get("drugs").split(","))]
    d = DeseqDataSet(counts=counts[m.index].T, metadata=m[["response"]], design="~response", quiet=True)
    d.deseq2()
    st = DeseqStats(d, contrast=["response", "responder", "non_responder"], quiet=True)
    st.summary()
    res = st.results_df.dropna(subset=["padj"])
    top = res["pvalue"].idxmin()
    y = (m["label"] == "responder").astype(int)
    auc = roc_auc_score(y, vst.loc[m.index, top])
    rows.append(dict(arm=arm.get("id"), n=len(m), responders=int(y.sum()), genes_tested=len(res),
                     padj_lt_alpha=int((res["padj"] < alpha).sum()), top_gene=top,
                     top_gene_padj=res.loc[top, "padj"], top_gene_insample_auc=max(auc, 1 - auc)))
de = pd.DataFrame(rows)
de.to_csv(R / "de_summary.csv", index=False)
print(f"libsize min {lib.min():.2e}; genes kept {keep.sum()}/{len(keep)}; PCA outliers {outliers}")
print(de.to_string(index=False))
