"""Corrections after the novelty check: three pre-specified tests, no model selection.

H3  serostatus adjustment: repeat the GSE129705 sub-cohort transfer (E3) within anti-CCP+ patients only.
H2  NLR hypothesis: transcriptome NLR proxy = Neutrophils - mean(T, B, NK cell) marker score. Direction fixed in
    advance from the literature (higher NLR -> better response), so it is scored, never trained: no leakage.
H1  published signature: config/published_signatures.csv (signature,gene,direction) scored as the mean within-sample
    z of its genes (sign-flipped for direction=down). Cohorts the signature was discovered on are flagged circular.
Writes results/hypotheses.csv. Run after features.py: python src/hypotheses.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

from improve import BLOOD, DISC_ID, SETS, load, spec, transfer
from train import CFG, P, R, SEED, feature_cols
from validate_explain import boot_ci

SIG = Path("config/published_signatures.csv")


def fixed_auc(y, score, rng):
    """AUC of a pre-specified score (higher = responder); no fitting, so no train/test split is needed."""
    lo, hi = boot_ci(y, score, rng)
    return dict(n=len(y), responders=int(y.sum()), auc=roc_auc_score(y, score), ci_low=lo, ci_high=hi)


def within_sample_z(gse):
    """Genes x samples -> per-sample z across genes (same transform as features.py)."""
    x = pd.read_parquet(P / f"{gse}_counts.parquet")
    if CFG.find(f"cohorts/cohort[@id='{gse}']/matrix") is None:
        x = np.log1p(x / x.sum() * 1e6)
    return (x - x.mean()) / x.std()


if __name__ == "__main__":
    rng = np.random.default_rng(SEED)
    rows = []
    cohorts = {g: load(g) for g in [DISC_ID] + BLOOD}

    # H3: E3 within anti-CCP+ only (arrays have no serostatus, so LOCO cannot be stratified).
    wb = cohorts[BLOOD[0]]
    pos = wb[wb["anti_ccp"] == 1]
    b = sorted(pos["batch"].unique())
    for tr, te in [(b[0], b[1]), (b[1], b[0])]:
        for sid, s in {"composition": spec("cell_markers"), "full": spec("cell_markers,progeny,msigdb")}.items():
            cols = feature_cols(pos, s, SETS)
            for mid, res in transfer(pos[pos["batch"] == tr], pos[pos["batch"] == te], cols, rng):
                rows.append(dict(analysis="H3_ccp_positive_only", cohort=f"{tr}->{te}", feature=sid, model=mid,
                                 n=res["n_test"], responders=None, auc=res["auc"], ci_low=res["ci_low"],
                                 ci_high=res["ci_high"], note="constant prediction" if res["constant"] else ""))

    # H2: fixed-direction NLR proxy in every cohort (and anti-CCP+ subset where serostatus exists).
    lymph = ["cell_markers:T cells", "cell_markers:B cells", "cell_markers:NK cells"]
    for g, d in cohorts.items():
        nlr = d["cell_markers:Neutrophils"] - d[lymph].mean(axis=1)
        y = (d["label"] == "responder").astype(int).to_numpy()
        note = "PBMC: no neutrophils by design" if g == DISC_ID else ""
        rows.append(dict(analysis="H2_nlr_proxy", cohort=g, feature="NLR proxy", model="none (fixed)", note=note,
                         **fixed_auc(y, nlr.to_numpy(), rng)))
        if d["anti_ccp"].notna().any():
            m = (d["anti_ccp"] == 1).to_numpy()
            rows.append(dict(analysis="H2_nlr_proxy", cohort=g + " anti-CCP+", feature="NLR proxy", model="none (fixed)",
                             note=note, **fixed_auc(y[m], nlr.to_numpy()[m], rng)))

    # H2 pooled: the three blood cohorts together, proxy z-scored within each cohort (label-blind).
    blood = pd.concat([cohorts[g] for g in BLOOD])
    nlr = blood["cell_markers:Neutrophils"] - blood[lymph].mean(axis=1)
    nlr = nlr.groupby(blood["cohort"]).transform(lambda s: (s - s.mean()) / s.std())
    rows.append(dict(analysis="H2_nlr_proxy", cohort="3 blood cohorts pooled", feature="NLR proxy", model="none (fixed)",
                     note="within-cohort z", **fixed_auc((blood["label"] == "responder").astype(int).to_numpy(),
                                                         nlr.to_numpy(), rng)))

    # H1: published signatures, fixed direction, scored per sample.
    if SIG.exists():
        sigs = pd.read_csv(SIG)
        for name, s in sigs.groupby("signature"):
            used_in = set(str(s["discovery_cohorts"].iloc[0]).split(";"))
            for g, d in cohorts.items():
                z = within_sample_z(g)
                sign = s.set_index("gene")["direction"].map({"up": 1, "down": -1})
                genes = sign.index.intersection(z.index)
                score = z.loc[genes, d.index].mul(sign[genes], axis=0).mean()
                y = (d["label"] == "responder").astype(int).to_numpy()
                rows.append(dict(analysis="H1_published_signature", cohort=g, feature=f"{name} ({len(genes)}/{len(sign)} genes)",
                                 model="none (fixed)", note="circular: used in discovery" if g in used_in else "clean test",
                                 **fixed_auc(y, score.to_numpy(), rng)))
    else:
        print(f"skip H1: {SIG} not found")

    out = pd.DataFrame(rows).round(3)
    assert len(out), "no analyses ran"
    out.to_csv(R / "hypotheses.csv", index=False)
    print(out.to_string(index=False))
