"""Calibration + decision-curve analysis for the one pre-specified blood score (NLR proxy).

Leave-one-cohort-out over the 3 blood cohorts: a 1-feature logistic regression maps the within-cohort-z NLR proxy to a
probability on two cohorts and is applied to the third, so every probability is out-of-cohort.
Decision curve: net benefit = TP/n - FP/n * pt/(1-pt), where 'treat' means 'start anti-TNF'.
Writes results/calibration_dca.png and results/calibration.csv. Run: python src/calibration.py
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.calibration import calibration_curve
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import brier_score_loss, roc_auc_score

from improve import BLOOD, load
from train import R

LYMPH = ["cell_markers:T cells", "cell_markers:B cells", "cell_markers:NK cells"]


def net_benefit(y, p, pt):
    treat = p >= pt
    return (treat & (y == 1)).mean() - (treat & (y == 0)).mean() * pt / (1 - pt)


if __name__ == "__main__":
    d = pd.concat([load(g) for g in BLOOD])
    x = d["cell_markers:Neutrophils"] - d[LYMPH].mean(axis=1)
    d = d.assign(nlr=x.groupby(d["cohort"]).transform(lambda s: (s - s.mean()) / s.std()),
                 y=(d["label"] == "responder").astype(int))
    d["p"] = np.nan
    for held in BLOOD:
        tr, te = d["cohort"] != held, d["cohort"] == held
        d.loc[te, "p"] = LogisticRegression().fit(d.loc[tr, ["nlr"]], d.loc[tr, "y"]).predict_proba(d.loc[te, ["nlr"]])[:, 1]
    y, p = d["y"].to_numpy(), d["p"].to_numpy()
    assert not np.isnan(p).any()

    pts = np.linspace(0.05, 0.95, 91)
    nb = pd.DataFrame({"threshold": pts, "nlr_model": [net_benefit(y, p, t) for t in pts],
                       "treat_all": [y.mean() - (1 - y.mean()) * t / (1 - t) for t in pts], "treat_none": 0.0})
    best = (nb["nlr_model"] - nb[["treat_all", "treat_none"]].max(axis=1)).max()
    pd.DataFrame([dict(n=len(y), responders=int(y.sum()), auc=roc_auc_score(y, p), brier=brier_score_loss(y, p),
                       brier_base_rate=brier_score_loss(y, np.full_like(p, y.mean())),
                       max_net_benefit_gain=best)]).round(3).to_csv(R / "calibration.csv", index=False)

    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    fp, mp = calibration_curve(y, p, n_bins=5, strategy="quantile")
    ax[0].plot([0, 1], [0, 1], "k--", lw=1, label="perfect")
    ax[0].plot(mp, fp, "o-", label="NLR proxy (out-of-cohort)")
    ax[0].set(xlabel="Predicted probability of response", ylabel="Observed response rate", title="Calibration")
    ax[0].legend(fontsize=8)
    for col, style in [("nlr_model", "-"), ("treat_all", "--"), ("treat_none", ":")]:
        ax[1].plot(nb["threshold"], nb[col], style, label=col.replace("nlr_model", "NLR proxy model").replace("_", " "))
    ax[1].set(ylim=(-0.1, max(0.6, nb["treat_all"].max() + 0.05)), xlabel="Threshold probability",
              ylabel="Net benefit", title="Decision curve")
    ax[1].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(R / "calibration_dca.png", dpi=150)
    print(pd.read_csv(R / "calibration.csv").to_string(index=False))
