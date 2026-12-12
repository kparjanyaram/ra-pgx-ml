"""Aims 1-2: repeated nested CV for every arm x feature set x model, plus a label-permutation null.

Leakage guard: imputation, scaling and tuning sit in one sklearn Pipeline that GridSearchCV refits inside
each outer training fold; the outer test fold is never seen. All feature sets use identical splits (paired).
Writes results/cv_scores.csv, results/cv_summary.csv, results/permutation.csv. Run: python src/train.py
"""
import importlib
import os
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.impute import SimpleImputer
from sklearn.model_selection import (GridSearchCV, RepeatedStratifiedKFold, StratifiedKFold,
                                     cross_validate, permutation_test_score)
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

CFG = ET.parse("config/pipeline_config.xml").getroot()
SEED = int(CFG.get("seed"))
ML, CV = CFG.find("ml"), CFG.find("ml/cv")
P, R = Path(CFG.findtext("paths/processed")), Path("results")
DISC = CFG.find("cohorts/cohort[@role='discovery']")
SCORING = {"roc_auc": "roc_auc", "average_precision": "average_precision", "balanced_accuracy": "balanced_accuracy"}
assert list(SCORING) == ML.findtext("metrics").split(",")


def cast(v):
    for t in (int, float):
        try:
            return t(v)
        except ValueError:
            pass
    return None if v == "None" else v


def build(model_el):
    """Pipeline + grid from one <model> element."""
    mod, cls = model_el.get("class").rsplit(".", 1)
    kw = {k: cast(v) for k, v in model_el.attrib.items() if k not in ("id", "class")}
    est = getattr(importlib.import_module(mod), cls)(random_state=SEED, **kw)
    pipe = make_pipeline(SimpleImputer(strategy="median"), StandardScaler(), est)
    name = pipe.steps[-1][0]
    grid = {f"{name}__{g.get('param')}": [cast(v) for v in g.text.split(",")] for g in model_el.iter("grid")}
    inner = StratifiedKFold(int(CV.get("inner_folds")), shuffle=True, random_state=SEED)
    return GridSearchCV(pipe, grid, scoring=ML.get("scoring"), cv=inner, n_jobs=1)


def feature_cols(df, set_el, sets):
    """Expand a feature-set spec ('clinical,cell_markers,...') into column names."""
    cols = []
    for part in set_el.text.split(","):
        if part in sets:
            cols += feature_cols(df, sets[part], sets)
        elif part in df.columns:
            cols.append(part)
        else:
            cols += [c for c in df.columns if c.startswith(part + ":")]
    return list(dict.fromkeys(cols))


def load_discovery(moderate_as_responder=False):
    df = pd.read_csv(P / f"{DISC.get('id')}_features.csv", index_col=0)
    df = df[df["cell_type"] == DISC.find("cell_type").get("primary")]
    if moderate_as_responder:  # sensitivity analysis: moderate rows carry label "exclude"
        df = df.assign(label=df["label"].replace("exclude", "responder"))
    df = df[df["label"] != "exclude"]
    return df, (df["label"] == "responder").astype(int)


if __name__ == "__main__":
    R.mkdir(exist_ok=True)
    df, y = load_discovery()
    sets = {s.get("id"): s for s in ML.iter("set")}
    outer = RepeatedStratifiedKFold(n_splits=int(CV.get("outer_folds")), n_repeats=int(CV.get("outer_repeats")),
                                    random_state=SEED)
    rows = []
    # RESUME=1 reuses a finished CV run (cv_scores.csv) and only redoes the permutation test.
    resume = os.environ.get("RESUME") == "1" and (R / "cv_scores.csv").exists()
    for arm in ([] if resume else ML.iter("arm")):
        m = df["drug"].isin(arm.get("drugs").split(","))
        for sid, s in sets.items():
            X = df.loc[m, feature_cols(df, s, sets)]
            for model_el in ML.iter("model"):
                cv = cross_validate(build(model_el), X, y[m], cv=outer, scoring=SCORING, n_jobs=-1)
                for i in range(len(cv["fit_time"])):
                    rows.append(dict(arm=arm.get("id"), feature_set=sid, model=model_el.get("id"), fold=i,
                                     n=int(m.sum()), n_features=X.shape[1],
                                     **{k: cv[f"test_{k}"][i] for k in SCORING}))
                print(arm.get("id"), sid, model_el.get("id"), f"AUC {np.mean(cv['test_roc_auc']):.3f}", flush=True)
    scores = pd.read_csv(R / "cv_scores.csv") if resume else pd.DataFrame(rows)
    scores.to_csv(R / "cv_scores.csv", index=False)

    q = lambda p: (lambda s: s.quantile(p))
    summ = scores.groupby(["arm", "feature_set", "model"]).agg(
        n=("n", "first"), auc_mean=("roc_auc", "mean"), auc_p2_5=("roc_auc", q(.025)), auc_p97_5=("roc_auc", q(.975)),
        pr_auc=("average_precision", "mean"), bal_acc=("balanced_accuracy", "mean")).reset_index()
    summ.to_csv(R / "cv_summary.csv", index=False)

    # Aim 2: paired fold-wise AUC gain of each richer feature set over the one below it.
    piv = scores.pivot_table(index=["arm", "model", "fold"], columns="feature_set", values="roc_auc")
    for a, b in [("composition", "clinical"), ("full", "composition")]:
        d = (piv[a] - piv[b]).groupby(level=[0, 1])
        print(f"\nAUC gain {a} - {b} (mean, share of folds > 0):")
        print(pd.DataFrame({"mean": d.mean(), "frac_pos": d.apply(lambda x: (x > 0).mean())}).round(3).to_string())

    # Permutation null for the best pooled model (config: outer loop once, best model only).
    pt = ML.find("permutation_test")
    best = summ[summ["arm"] == "pooled"].sort_values("auc_mean").iloc[-1]
    m = df["drug"].isin(ML.find("comparison/arm[@id='pooled']").get("drugs").split(","))
    X = df.loc[m, feature_cols(df, sets[best["feature_set"]], sets)]
    est = build(ML.find(f"model[@id='{best['model']}']"))
    sk = StratifiedKFold(int(CV.get("outer_folds")), shuffle=True, random_state=SEED)
    obs, null, p = permutation_test_score(est, X, y[m], cv=sk, scoring="roc_auc", n_permutations=int(pt.get("n")),
                                          n_jobs=-1, random_state=SEED)
    pd.DataFrame([dict(feature_set=best["feature_set"], model=best["model"], observed_auc=obs,
                       null_mean=null.mean(), null_p95=np.quantile(null, .95), p_value=p)]).to_csv(
        R / "permutation.csv", index=False)
    print("\n", summ.round(3).to_string(index=False))
    print(f"\nPermutation ({best['feature_set']}/{best['model']}): AUC {obs:.3f}, null mean {null.mean():.3f}, p={p:.3f}")
