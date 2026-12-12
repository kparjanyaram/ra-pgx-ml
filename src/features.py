"""Per-sample pathway + cell-composition scores for both cohorts.

Each sample is scored alone (its own CPM, its own z-scores across genes), so no statistic is shared
between samples: the features carry no train/test leakage and are portable across cohorts.
Writes data/processed/<GSE>_features.csv. Run from repo root: python src/features.py
"""
import xml.etree.ElementTree as ET
from pathlib import Path

import decoupler as dc
import numpy as np
import pandas as pd

CFG = ET.parse("config/pipeline_config.xml").getroot()
P = Path(CFG.findtext("paths/processed"))
PW = CFG.find("pathways")
TMIN = int(PW.findtext("min_set_size"))


def nets():
    res = {r.get("name"): r for r in PW.iter("resource")}
    sets = lambda name: [s.text for s in res[name].iter("set")]
    prog = dc.op.progeny(organism="human", top=int(res["progeny"].get("top")))
    hall = dc.op.hallmark(organism="human").assign(weight=1.0)
    pang = dc.op.resource("PanglaoDB", organism="human")
    pang = pang[pang["human"].astype(bool) & pang["canonical_marker"].astype(bool)]
    pang = pang.rename(columns={"cell_type": "source", "genesymbol": "target"}).assign(weight=1.0)
    want_h = [s.removeprefix("HALLMARK_") for s in sets("msigdb")]
    out = {
        "progeny": prog[prog["source"].isin(sets("progeny"))][["source", "target", "weight"]],
        "msigdb": hall[hall["source"].isin(want_h)],
        "cell_markers": pang[pang["source"].isin(sets("cell_markers"))][["source", "target", "weight"]].drop_duplicates(),
    }
    for k, n in out.items():
        assert n["source"].nunique() == len(sets(k)), (k, sorted(n["source"].unique()))
    return out


def score(counts, genes, networks, is_counts=True):
    # Counts -> log CPM with library size from the full sample; microarray values are already log-scale.
    expr = (np.log1p(counts / counts.sum() * 1e6) if is_counts else counts).loc[genes].T  # samples x genes
    z = expr.sub(expr.mean(1), axis=0).div(expr.std(1), axis=0)       # within-sample z: rows are independent
    feats = []
    for prefix, net in networks.items():
        s = dc.mt.ulm(data=z, net=net, tmin=TMIN, verbose=False)[0]
        feats.append(s.add_prefix(f"{prefix}:"))
    return pd.concat(feats, axis=1)


if __name__ == "__main__":
    networks = nets()
    is_counts = {c.get("id"): c.find("matrix") is None for c in CFG.iter("cohort")}
    counts = {g: pd.read_parquet(P / f"{g}_counts.parquet") for g in is_counts}
    genes = set((P / "genes_kept.txt").read_text().split())
    for c in counts.values():
        genes &= set(c.index)  # one gene universe shared by every cohort
    genes = sorted(genes)
    for g, c in counts.items():
        f = score(c, genes, networks, is_counts[g])
        meta = pd.read_csv(P / f"{g}_meta.csv").set_index("title")
        out = meta.join(f)
        assert out[f.columns].notna().all().all()
        out.to_csv(P / f"{g}_features.csv")
        print(g, f.shape, "genes", len(genes))
