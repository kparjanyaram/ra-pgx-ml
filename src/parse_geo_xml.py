"""Parse GEO MINiML XML + count files into clean, label-mapped artifacts in data/processed.

Outputs per cohort: <GSE>_meta.csv (one row per kept sample) and <GSE>_counts.parquet (genes x samples, gene symbols).
Run from the repo root: python src/parse_geo_xml.py
"""
import xml.etree.ElementTree as ET
from pathlib import Path

import pandas as pd

CFG = ET.parse("config/pipeline_config.xml").getroot()
RAW, OUT = Path(CFG.findtext("paths/raw")), Path(CFG.findtext("paths/processed"))
NS = {"m": "http://www.ncbi.nlm.nih.gov/geo/info/MINiML"}
LABELS = {m.get("from"): m.get("to") for m in CFG.iter("map")}


def read_miniml(gse):
    """One row per GSM: title + every <Characteristics tag=...>."""
    root = ET.parse(RAW / "miniml" / f"{gse}_family.xml").getroot()
    rows = []
    for s in root.iterfind("m:Sample", NS):
        row = {"gsm": s.get("iid"), "title": s.findtext("m:Title", namespaces=NS).strip()}
        for c in s.iterfind("m:Channel/m:Characteristics", NS):
            row[c.get("tag")] = (c.text or "").strip()
        rows.append(row)
    return pd.DataFrame(rows)


def map_labels(raw):
    y = raw.map(LABELS)
    assert y.notna().all(), f"unmapped response values: {sorted(set(raw[y.isna()]))}"
    return y


def serostatus(s):
    return s.str.lower().str[:3].map({"pos": 1, "neg": 0})


def ensembl_to_symbol(ids):
    """Cached Ensembl -> symbol map via mygene (network only on first run)."""
    cache = OUT / "ensembl2symbol.csv"
    if not cache.exists():
        import mygene
        hits = mygene.MyGeneInfo().querymany(list(ids), scopes="ensembl.gene", fields="symbol",
                                             species="human", as_dataframe=True, verbose=False)
        hits = hits[~hits.index.duplicated()]["symbol"].dropna()
        hits.rename_axis("ensembl").to_csv(cache)
    return pd.read_csv(cache, index_col=0)["symbol"]


def discovery(c):
    gse = c.get("id")
    meta = read_miniml(gse)
    meta["label"] = map_labels(meta["response"])
    # Moderate rows are kept (label "exclude") so the moderate-as-responder sensitivity analysis can use them.
    meta = meta.assign(
        cohort=gse, batch=gse, drug=meta["drug"], cell_type=meta["cell type"],
        rf=serostatus(meta["rf"]), anti_ccp=serostatus(meta["anti-ccp"]),
        leukocytes=pd.to_numeric(meta["leucocytencount"], errors="coerce"),
        hemoglobin=pd.to_numeric(meta["hemoglobinecount"], errors="coerce"))

    counts = pd.read_csv(RAW / Path(c.findtext("counts")).name, index_col=0, header=[0, 1])
    counts.columns = counts.columns.get_level_values(0).str.replace("^cd", "CD", regex=True)  # file says cd14_, XML says CD14_
    assert counts.shape == (60680, 240), counts.shape
    # Free cross-check: titles encode drug and response (PBMC_A_g_09 = adalimumab, good).
    code = meta["title"].str.split("_", expand=True)
    assert (code[1] == meta["drug"].str[0]).all() and (code[2] == meta["response"].str[0]).all()

    sym = ensembl_to_symbol(counts.index)
    counts = counts.loc[counts.index.intersection(sym.index)].groupby(sym).sum()  # several Ensembl IDs -> one symbol
    return meta, counts[meta["title"]]


def validation(c):
    gse = c.get("id")
    tp = c.find("timepoint")
    meta = read_miniml(gse)
    meta = meta[meta[tp.get("field")] == tp.get("keep")]
    meta["label"] = map_labels(meta["eular_response"])
    meta = meta.assign(cohort=gse, batch=meta["cohort"], drug="anti-TNF (IFX/ADA)", cell_type="whole blood",
                       rf=serostatus(meta["rf_status_bl"]), anti_ccp=serostatus(meta["ccp_status_bl"]))
    counts = pd.read_csv(RAW / Path(c.findtext("counts")).name, sep="\t", index_col=0)
    counts = counts.drop(columns=c.find("counts").get("drop_cols").split(","))
    assert len(meta) == 63, len(meta)
    return meta, counts[meta["title"]]


def read_table(path):
    """GEO text table: skip header lines until the 'ID' row, stop at '!...table_end'."""
    import gzip
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith(("ID\t", '"ID_REF"')):
                cols = [x.strip('"') for x in line.rstrip("\n").split("\t")]
                break
        rows = [[x.strip('"') for x in l.rstrip("\n").split("\t")] for l in fh if not l.startswith("!")]
    return pd.DataFrame(rows, columns=cols).set_index(cols[0])


def array_cohort(c):
    """Series-matrix microarray cohort -> (meta, genes x samples log-expression keyed by symbol)."""
    gse = c.get("id")
    path = RAW / Path(c.findtext("matrix")).name
    import gzip
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        head = [l.rstrip("\n").split("\t") for l in fh if l.startswith("!Sample_")]
    ch = {}
    for f in head:
        vals = [v.strip('"') for v in f[1:]]
        if f[0] == "!Sample_characteristics_ch1" and ":" in vals[0]:
            ch[vals[0].split(":")[0].strip()] = [v.split(":", 1)[1].strip() for v in vals]
        elif f[0] in ("!Sample_geo_accession", "!Sample_title"):
            ch[f[0][8:]] = vals
    meta = pd.DataFrame(ch).rename(columns={"geo_accession": "gsm"})
    meta["title"] = meta["gsm"]  # titles are free text in these series; GSM is the column key
    meta["label"] = map_labels(meta[c.find("fields").get("response")])
    meta = meta.assign(cohort=gse, batch=gse, drug="anti-TNF", cell_type=c.get("tissue"))

    expr = read_table(path).apply(pd.to_numeric, errors="coerce")
    ann = c.find("annotation")
    sym = read_table(RAW / ann.get("file", Path(ann.text.strip()).name))[ann.get("symbol_col")]
    if ann.get("symbol_col") == "gene_assignment":
        sym = sym.str.split(" // ").str[1]
    sym = sym.dropna().str.strip()
    sym = sym[(sym != "") & (sym != "---") & ~sym.str.contains("///")]  # drop probes mapping to several genes
    sym.index = sym.index.astype(str)
    expr.index = expr.index.astype(str)
    expr = expr.loc[expr.index.intersection(sym.index)].groupby(sym).mean().dropna()
    assert expr.shape[1] == len(meta) and len(expr) > 10000, expr.shape
    return meta, expr[meta["gsm"]].set_axis(meta["title"], axis=1)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    keep = ["gsm", "title", "cohort", "batch", "cell_type", "drug", "label", "rf", "anti_ccp", "leukocytes", "hemoglobin"]
    parsers = {"discovery": discovery, "external_validation": validation, "blood_validation": array_cohort}
    for c in CFG.iter("cohort"):
        meta, counts = parsers[c.get("role")](c)
        assert counts.notna().all().all()
        assert c.find("matrix") is not None or (counts.values >= 0).all()  # raw counts are never negative
        meta.reindex(columns=keep).to_csv(OUT / f"{c.get('id')}_meta.csv", index=False)
        counts.to_parquet(OUT / f"{c.get('id')}_counts.parquet")
        print(c.get("id"), counts.shape, meta.groupby(["cell_type", "drug", "label"]).size().to_dict())
