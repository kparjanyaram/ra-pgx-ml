"""Aim 3 + explainability: fit on all discovery PBMC, score the whole-blood cohort, then SHAP.

Two transfer modes per feature set:
  raw            - validation features used as-is.
  cohort_aligned - each validation feature re-centred/re-scaled to the discovery distribution. Label-blind
                   (uses no validation labels), so it is fair domain alignment, not leakage.
Writes results/external_validation.csv, results/shap_summary.png, results/shap_waterfall.png, models/final.joblib.
Run after train.py: python src/validate_explain.py
"""
from pathlib import Path

import joblib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import shap
from sklearn.metrics import roc_auc_score

from train import CFG, ML, P, R, SEED, build, feature_cols, load_discovery

N_BOOT = 1000


def boot_ci(y, p, rng):
    aucs = []
    for _ in range(N_BOOT):
        i = rng.integers(0, len(y), len(y))
        if y[i].min() != y[i].max():
            aucs.append(roc_auc_score(y[i], p[i]))
    return np.quantile(aucs, [.025, .975])


if __name__ == "__main__":
    rng = np.random.default_rng(SEED)
    df, y = load_discovery()
    val_id = CFG.find("cohorts/cohort[@role='external_validation']").get("id")
    val = pd.read_csv(P / f"{val_id}_features.csv", index_col=0)
    yv = (val["label"] == "responder").astype(int).to_numpy()
    sets = {s.get("id"): s for s in ML.iter("set")}
    summ = pd.read_csv(R / "cv_summary.csv")

    rows, fitted = [], {}
    for arm in ("pooled", "ada_only"):  # validation drugs are IFX/ADA: etanercept models cannot be tested
        m = df["drug"].isin(ML.find(f"comparison/arm[@id='{arm}']").get("drugs").split(","))
        for sid in sets:
            best = summ.query("arm == @arm and feature_set == @sid").sort_values("auc_mean").iloc[-1]
            cols = feature_cols(df, sets[sid], sets)
            est = build(ML.find(f"model[@id='{best['model']}']")).fit(df.loc[m, cols], y[m])
            fitted[(arm, sid)] = (est, cols)
            Xv = val[cols]
            aligned = (Xv - Xv.mean()) / Xv.std() * df.loc[m, cols].std() + df.loc[m, cols].mean()
            for mode, X in (("raw", Xv), ("cohort_aligned", aligned)):
                p = est.predict_proba(X)[:, 1]
                lo, hi = boot_ci(yv, p, rng)
                rows.append(dict(arm=arm, feature_set=sid, model=best["model"], mode=mode, n=len(yv),
                                 cv_auc=round(best["auc_mean"], 3), external_auc=round(roc_auc_score(yv, p), 3),
                                 ci_low=round(lo, 3), ci_high=round(hi, 3)))
    ext = pd.DataFrame(rows)
    ext.to_csv(R / "external_validation.csv", index=False)
    print(ext.to_string(index=False))

    # SHAP on the pooled full model: which pathways push a patient toward non-response.
    est, cols = fitted[("pooled", "full")]
    pipe = est.best_estimator_
    Xt = pd.DataFrame(pipe[:-1].transform(df[cols]), columns=cols, index=df.index)
    model = pipe[-1]
    explainer = (shap.LinearExplainer(model, Xt) if hasattr(model, "coef_") else shap.TreeExplainer(model))
    sv = explainer(Xt)
    if sv.values.ndim == 3:  # tree models return one slice per class
        sv = sv[:, :, 1]
    plt.figure(); shap.plots.beeswarm(sv, max_display=int(CFG.find("explain").get("top_n")), show=False)
    plt.title("SHAP: push toward response (+) / non-response (-)"); plt.tight_layout()
    plt.savefig(R / "shap_summary.png", dpi=150, bbox_inches="tight"); plt.close("all")
    i = int(np.argmin(est.predict_proba(df[cols])[:, 1]))  # most confident predicted non-responder
    plt.figure(); shap.plots.waterfall(sv[i], max_display=10, show=False)
    plt.title(f"Patient {df.index[i]}"); plt.savefig(R / "shap_waterfall.png", dpi=150, bbox_inches="tight")
    Path("models").mkdir(exist_ok=True)
    joblib.dump({"model": est, "features": cols}, "models/final.joblib")
    print("SHAP model:", type(model).__name__, "| waterfall patient:", df.index[i])
