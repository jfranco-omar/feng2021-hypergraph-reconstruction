"""Every number the paper publishes that can be checked against a hypergraph.

Hyperedge sizes come from the Excel and are fitted, so they only confirm the fit. The rest
are not fitted: IFIT1 ∩ USP18 = 103 (p. 7), "nearly 6 million" intersecting pairs (p. 8),
"< 1%" of genes linked to another at s = 50, Pearson 0.25 between each gene's number of
intersecting genes and its CLR degree (p. 8 and the "CLR degree" sheet), and the vertex
degree histogram of Fig. 3b (digitized: 20 bins summing to 179, degrees 1 to 566).

The "Average fold change" sheet depends on neither the thresholds nor the vertices. It checks
the processing: mean |log2FC| per gene over the paper's log2FC table (179 vertices + 73
conditions that are in the table but not in the hypergraph, from the thesis repo), with
PNNL's log2FC where a DataHub counterpart exists.
"""

import numpy as np
import pandas as pd
from scipy import stats

from .inputs import DATA, fig3b, geo_tables, sheets

PUBLISHED = {
    "L1 of hyperedge sizes vs Excel": 0, "hyperedges (genes with >= 1 condition)": 7782, "genes of size 1": 1247,
    "incidences": 62993, "IFIT1 ∩ USP18": 103, "pairs of genes that intersect (millions)": "nearly 6",
    "% of genes sharing >= 50 conditions with another": "< 1", "Pearson(# intersecting genes, CLR degree)": 0.25,
    "vertices": 179, "min vertex degree (Fig. 3b)": 1, "max vertex degree (Fig. 3b)": 566,
    "Fig. 3b histogram, L1 vs digitized counts": 0,
}


def hypergraph_numbers(Y: np.ndarray, genes: list[str]) -> dict:
    h = sheets()
    k = h["Hyperedge size"].reindex(genes, fill_value=0).to_numpy()
    size = Y.sum(1)
    A = Y.astype(np.float32)
    I = A @ A.T
    np.fill_diagonal(I, 0)
    neighbours = (I > 0).sum(1)
    clr = h["CLR degree"].reindex(genes).to_numpy()
    has = size > 0
    ok = has & ~np.isnan(clr)
    edges, counts = fig3b()
    D = Y.sum(0)
    hist, _ = np.histogram(D, bins=edges)
    outside = int(((D < edges[0]) | (D > edges[-1])).sum())
    i1, i2 = genes.index("IFIT1"), genes.index("USP18")
    return {
        "L1 of hyperedge sizes vs Excel": int(np.abs(size - k).sum()), "hyperedges (genes with >= 1 condition)": int(has.sum()),
        "genes of size 1": int((size == 1).sum()), "incidences": int(size.sum()), "IFIT1 ∩ USP18": int(I[i1, i2]),
        "pairs of genes that intersect (millions)": round(float((I > 0).sum() / 2 / 1e6), 3),
        "% of genes sharing >= 50 conditions with another": round(100 * float((I.max(1) >= 50)[has].mean()), 2),
        "Pearson(# intersecting genes, CLR degree)": round(float(np.corrcoef(neighbours[ok], clr[ok])[0, 1]), 3),
        "vertices": int((D > 0).sum()), "min vertex degree (Fig. 3b)": int(D.min()), "max vertex degree (Fig. 3b)": int(D.max()),
        "Fig. 3b histogram, L1 vs digitized counts": int(np.abs(hist - counts).sum() + outside),
    }


def afc_per_gene(pnnl_fc_for: dict[str, pd.Series]) -> tuple[pd.DataFrame, int, int]:
    """Average fold change per gene: the Excel sheet, ours (GEO) and ours with PNNL where
    available. Only genes measured in every condition of the table are kept."""
    fc_geo, _ = geo_tables()
    comp = pd.read_csv(DATA / "geo" / "log2fc_table_composition.csv")
    conds = comp.loc[comp["role"] != "out", "condition"].tolist()
    mixed = fc_geo.copy()
    replaced = [c for c in conds if c in pnnl_fc_for]
    for c in replaced:
        mixed[c] = pnnl_fc_for[c].reindex(fc_geo.index)
    t = pd.DataFrame({"afc_excel": sheets()["Average fold change"].reindex(fc_geo.index),
                      "afc_geo": fc_geo[conds].abs().mean(axis=1), "afc_pnnl": mixed[conds].abs().mean(axis=1)})
    ok = t.notna().all(axis=1) & fc_geo[conds].notna().all(axis=1) & mixed[conds].notna().all(axis=1)
    return t[ok], len(conds), len(replaced)


def average_fold_change(pnnl_fc_for: dict[str, pd.Series]) -> dict:
    t, n_conds, n_replaced = afc_per_gene(pnnl_fc_for)
    out = {}
    for label, col in (("GEO processing only", "afc_geo"), ("PNNL DataHub where available", "afc_pnnl")):
        out[label] = {"genes": len(t), "sum of squared errors": round(float(((t[col] - t["afc_excel"]) ** 2).sum()), 3),
                      "Spearman": round(stats.spearmanr(t[col], t["afc_excel"])[0], 4)}
    out["conditions in the table / replaced by PNNL"] = f"{n_conds} / {n_replaced}"
    return out
