"""Day-2 improvement experiments (pre-specified models: elastic_net primary, random_forest secondary).

E1  moderate responders counted as responders (discovery n 63 -> 80), repeated nested CV.
E2  routine blood counts (leukocytes, haemoglobin) added to serostatus + composition, repeated nested CV.
E3  same-tissue validation inside GSE129705: train on sub-cohort 1, test on 2, and the reverse.
E4  leave-one-cohort-out across blood cohorts (GSE129705, GSE15258, GSE33377), trained on blood only or blood + PBMC.
    'aligned' = each cohort's features z-scored within that cohort (label-blind domain alignment).
Writes results/improve_cv.csv, results/improve_transfer.csv, results/improve_permutation.csv.
Run: python src/improve.py   (QUICK=1 for a fast wiring check: 1 CV repeat, elastic net only, 20 permutations)
"""
import os
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedKFold, cross_validate, permutation_test_score

from train import CFG, CV, ML, P, R, SCORING, SEED, build, feature_cols, load_discovery
from validate_explain import boot_ci

QUICK = os.environ.get("QUICK") == "1"
MODELS = ["elastic_net"] if QUICK else ["elastic_net", "random_forest"]
SETS = {s.get("id"): s for s in ML.iter("set")}
BLOOD = [c.get("id") for c in CFG.iter("cohort") if c.get("role") in ("external_validation", "blood_validation")]
DISC_ID = CFG.find("cohorts/cohort[@role='discovery']").get("id")


def spec(text):
    el = ET.Element("set"); el.text = text
    return el


def model(mid):
    return build(ML.find(f"model[@id='{mid}']"))


def nested_cv(df, y, cols):
    outer = RepeatedStratifiedKFold(n_splits=int(CV.get("outer_folds")),
                                    n_repeats=1 if QUICK else int(CV.get("outer_repeats")), random_state=SEED)
    for mid in MODELS:
        cv = cross_validate(model(mid), df[cols], y, cv=outer, scoring=SCORING, n_jobs=-1)
        yield mid, {k: float(np.mean(cv[f"test_{k}"])) for k in SCORING} | {
            "auc_p2_5": float(np.quantile(cv["test_roc_auc"], .025)), "auc_p97_5": float(np.quantile(cv["test_roc_auc"], .975))}


def transfer(train, test, cols, rng):
    ytr, yte = (train["label"] == "responder").astype(int), (test["label"] == "responder").astype(int).to_numpy()
    for mid in MODELS:
        p = model(mid).fit(train[cols], ytr).predict_proba(test[cols])[:, 1]
        lo, hi = boot_ci(yte, p, rng)
        yield mid, dict(n_train=len(train), n_test=len(test), auc=roc_auc_score(yte, p), ci_low=lo, ci_high=hi,
                        constant=bool(np.ptp(p) == 0))  # True: all coefficients shrunk to 0, AUC 0.5 means "no signal"


def align(df, cols):
    """Label-blind: z-score each feature within each cohort."""
    out = df.copy()
    out[cols] = df.groupby("cohort")[cols].transform(lambda s: (s - s.mean()) / s.std())
    return out


def load(gse):
    df = pd.read_csv(P / f"{gse}_features.csv", index_col=0)
    if gse == DISC_ID:
        df = df[df["cell_type"] == CFG.find("cohorts/cohort[@role='discovery']/cell_type").get("primary")]
    return df[df["label"] != "exclude"]


if __name__ == "__main__":
    rng = np.random.default_rng(SEED)
    cv_rows, tr_rows = [], []

    # E1 + E2: nested CV on discovery PBMC (pooled drugs).
    e2 = {"labs": spec("clinical,leukocytes,hemoglobin"), "labs_composition": spec("clinical,leukocytes,hemoglobin,cell_markers")}
    for exp, mod_resp, sets in [("E1_standard", False, ["clinical", "composition", "full"]),
                                ("E1_moderate_as_responder", True, ["clinical", "composition", "full"]),
                                ("E2_blood_counts", False, list(e2))]:
        df, y = load_discovery(moderate_as_responder=mod_resp)
        for sid in sets:
            cols = feature_cols(df, e2[sid] if sid in e2 else SETS[sid], SETS)  # empty Element is falsy: no "or"
            for mid, res in nested_cv(df, y, cols):
                cv_rows.append(dict(experiment=exp, feature_set=sid, model=mid, n=len(y), responders=int(y.sum()), **res))
                print(exp, sid, mid, f"AUC {res['roc_auc']:.3f}", flush=True)
    pd.DataFrame(cv_rows).round(3).to_csv(R / "improve_cv.csv", index=False)

    # Permutation null for the pre-specified primary model on the larger E1 label (outer loop once).
    df, y = load_discovery(moderate_as_responder=True)
    cols = feature_cols(df, SETS["composition"], SETS)
    obs, null, p = permutation_test_score(model("elastic_net"), df[cols], y, scoring="roc_auc", n_jobs=-1,
                                          cv=StratifiedKFold(int(CV.get("outer_folds")), shuffle=True, random_state=SEED),
                                          n_permutations=20 if QUICK else int(ML.find("permutation_test").get("n")),
                                          random_state=SEED)
    pd.DataFrame([dict(experiment="E1_moderate_as_responder", feature_set="composition", model="elastic_net",
                       observed_auc=obs, null_mean=null.mean(), null_p95=np.quantile(null, .95), p_value=p)]
                 ).round(3).to_csv(R / "improve_permutation.csv", index=False)
    print(f"permutation EN composition (moderate as responder): AUC {obs:.3f}, p={p:.3f}", flush=True)

    # E3: GSE129705 sub-cohort 1 <-> 2 (same tissue, same platform).
    wb = load(BLOOD[0])
    b = sorted(wb["batch"].unique())
    assert len(b) == 2, b
    for tr, te in [(b[0], b[1]), (b[1], b[0])]:
        for sid in ["clinical", "composition", "full"]:
            cols = feature_cols(wb, SETS[sid], SETS)
            for mid, res in transfer(wb[wb["batch"] == tr], wb[wb["batch"] == te], cols, rng):
                tr_rows.append(dict(experiment="E3_subcohort", train=tr, test=te, feature_set=sid, model=mid, mode="raw", **res))

    # E4: leave-one-cohort-out across blood cohorts; no clinical features (arrays lack serostatus).
    data = pd.concat([load(g) for g in BLOOD + [DISC_ID]])
    loco_sets = {"composition": spec("cell_markers"), "composition_pathways": spec("cell_markers,progeny,msigdb")}
    for sid, s in loco_sets.items():
        cols = feature_cols(data, s, SETS)
        for mode, d in [("raw", data), ("aligned", align(data, cols))]:
            for held in BLOOD:
                for pool, train_ids in [("blood_only", [g for g in BLOOD if g != held]),
                                        ("blood_plus_pbmc", [g for g in BLOOD + [DISC_ID] if g != held])]:
                    tr = d[d["cohort"].isin(train_ids)]
                    for mid, res in transfer(tr, d[d["cohort"] == held], cols, rng):
                        tr_rows.append(dict(experiment="E4_loco", train=pool, test=held, feature_set=sid, model=mid,
                                            mode=mode, **res))
    out = pd.DataFrame(tr_rows).round(3)
    out.to_csv(R / "improve_transfer.csv", index=False)
    print(pd.DataFrame(cv_rows).round(3).to_string(index=False))
    print(out.to_string(index=False))
