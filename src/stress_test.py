"""Stress-test any blood gene signature for anti-TNF response on the 4 cohorts, with no training at all.

Input: a text file with one gene symbol per line, or a CSV with columns gene,direction (up/down).
For each cohort the signature is scored per sample (mean within-sample z of its genes, sign-flipped for 'down'),
then reported as AUC with a bootstrap 95% CI and an empirical p-value against 1,000 random gene sets of the same size
(does the signature beat random genes in that cohort?). Cohorts the signature was discovered on are flagged circular.

Run from the repo root, after features.py:
  python src/stress_test.py --genes my_signature.txt --name my_sig [--discovery GSE129705;GSE33377]
Writes results/stress_test/<name>.csv
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from hypotheses import fixed_auc, within_sample_z
from improve import BLOOD, DISC_ID, load
from train import R, SEED

N_RANDOM = 1000
TISSUE = {DISC_ID: "PBMC, RNA-seq", "GSE129705": "whole blood, RNA-seq", "GSE15258": "whole blood, array",
          "GSE33377": "white blood cells, exon array"}


def read_signature(path):
    p = Path(path)
    if p.suffix.lower() == ".csv":
        s = pd.read_csv(p)
        assert {"gene", "direction"} <= set(s.columns), "CSV needs columns gene,direction"
    else:
        s = pd.DataFrame({"gene": [g.strip() for g in p.read_text().split() if g.strip()], "direction": "up"})
    s = s.drop_duplicates("gene")
    bad = set(s["direction"]) - {"up", "down"}
    assert not bad, f"direction must be up or down, got {bad}"
    assert len(s) >= 3, "need at least 3 genes"
    return s.set_index("gene")["direction"].map({"up": 1, "down": -1})


def auc_many(scores, y):
    """AUC of many scores at once: scores is (n_sets, n_samples)."""
    r = rankdata(scores, axis=1)
    n1, n0 = y.sum(), (1 - y).sum()
    return (r[:, y == 1].sum(axis=1) - n1 * (n1 + 1) / 2) / (n1 * n0)


def stress_test(sign, discovery=(), rng=None):
    rng = rng or np.random.default_rng(SEED)
    rows = []
    for g in [DISC_ID] + BLOOD:
        d, z = load(g), within_sample_z(g)
        z = z[d.index]
        genes = sign.index.intersection(z.index)
        if len(genes) < 3:
            rows.append(dict(cohort=g, tissue=TISSUE[g], genes_found=f"{len(genes)}/{len(sign)}", note="too few genes"))
            continue
        y = (d["label"] == "responder").astype(int).to_numpy()
        score = z.loc[genes].mul(sign[genes], axis=0).mean().to_numpy()
        res = fixed_auc(y, score, rng)
        idx = np.array([rng.choice(len(z), len(genes), replace=False) for _ in range(N_RANDOM)])
        null = auc_many(z.to_numpy()[idx].mean(axis=1), y)
        # two-sided: is the signature further from 0.5 than random gene sets of the same size?
        p_random = (1 + (np.abs(null - 0.5) >= abs(res["auc"] - 0.5)).sum()) / (N_RANDOM + 1)
        rows.append(dict(cohort=g, tissue=TISSUE[g], genes_found=f"{len(genes)}/{len(sign)}", **res,
                         random_set_auc_p95=np.quantile(null, 0.95), p_vs_random_sets=p_random,
                         note="circular: used in discovery" if g in discovery else "clean test"))
    return pd.DataFrame(rows).round(3)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genes", required=True, help="gene list (.txt, one per line) or .csv with gene,direction")
    ap.add_argument("--name", help="name for the output file (default: input file name)")
    ap.add_argument("--discovery", default="", help="semicolon-separated GSE ids the signature was built on")
    a = ap.parse_args()
    out = stress_test(read_signature(a.genes), set(filter(None, a.discovery.split(";"))))
    assert out["auc"].notna().any(), "signature genes not found in any cohort (use HGNC symbols)"
    (R / "stress_test").mkdir(exist_ok=True)
    path = R / "stress_test" / f"{a.name or Path(a.genes).stem}.csv"
    out.to_csv(path, index=False)
    print(out.to_string(index=False))
    print(f"\nwrote {path}")
