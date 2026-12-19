"""Power analysis: how many patients does a study need to show a predictor beats chance?

Binormal model: scores ~ N(0,1) in non-responders and N(d,1) in responders, AUC = Phi(d/sqrt(2)).
For each true AUC, simulate cohorts and test AUC > 0.5 with a two-sided Mann-Whitney test (alpha 0.05).
Also: n needed to pin AUC down to a 95% CI of +-0.05 (Hanley-McNeil standard error).
Writes results/power.csv, results/power_curves.png. Run: python src/power.py
"""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, norm

from train import R, SEED

AUCS = [0.60, 0.65, 0.70, 0.75, 0.80]
PREV = 0.45          # responder share across the 4 cohorts (153/337)
N_SIM, ALPHA = 2000, 0.05
STUDIES = {"GSE138746 discovery (63, 22 R)": (63, 22), "ETN arm (34, 11 R)": (34, 11),
           "3 blood cohorts pooled (151, 78 R)": (151, 78)}


def power(auc, n_resp, n_non, rng):
    d = np.sqrt(2) * norm.ppf(auc)
    r = rng.normal(d, 1, (N_SIM, n_resp))
    nr = rng.normal(0, 1, (N_SIM, n_non))
    return (mannwhitneyu(r, nr, axis=1).pvalue < ALPHA).mean()


def hanley_mcneil_se(auc, n_resp, n_non):
    q1, q2 = auc / (2 - auc), 2 * auc ** 2 / (1 + auc)
    return np.sqrt((auc * (1 - auc) + (n_resp - 1) * (q1 - auc ** 2) + (n_non - 1) * (q2 - auc ** 2)) / (n_resp * n_non))


def split(n):
    r = round(n * PREV)
    return r, n - r


if __name__ == "__main__":
    rng = np.random.default_rng(SEED)
    assert abs(power(0.5, 30, 30, rng) - ALPHA) < 0.02, "null power should equal alpha"
    ns = np.arange(20, 1001, 10)
    rows, curves = [], {}
    for a in AUCS:
        curve = [power(a, *split(n), rng) for n in ns]
        curves[a] = curve
        n80 = next((int(n) for n, p in zip(ns, curve) if p >= 0.8), None)
        n_prec = next(int(n) for n in range(20, 20001, 10) if 1.96 * hanley_mcneil_se(a, *split(n)) <= 0.05)
        rows.append(dict(true_auc=a, n_for_80pct_power=n80, n_for_ci_halfwidth_0_05=n_prec,
                         **{f"power_{k}": round(power(a, r, n - r, rng), 2) for k, (n, r) in STUDIES.items()}))
    out = pd.DataFrame(rows)
    out.to_csv(R / "power.csv", index=False)

    fig, ax = plt.subplots(figsize=(6.5, 4))
    for a, c in curves.items():
        ax.plot(ns, c, label=f"true AUC {a:.2f}")
    ax.axhline(0.8, color="k", ls="--", lw=1)
    for n, label in [(63, "discovery"), (151, "pooled blood")]:
        ax.axvline(n, color="grey", ls=":", lw=1)
        ax.text(n + 5, 0.05, label, rotation=90, fontsize=8, color="grey")
    ax.set(xscale="log", xlabel="Patients (45% responders)", ylabel="Power (AUC > 0.5, alpha 0.05)",
           title="Sample size needed to detect a predictor")
    ax.legend(fontsize=8)
    fig.tight_layout(); fig.savefig(R / "power_curves.png", dpi=150)
    print(out.to_string(index=False))
