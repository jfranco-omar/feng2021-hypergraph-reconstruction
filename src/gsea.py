"""GSEA of the gene rankings (the paper's Figs. 4 and 5), on the paper's Excel and on our hypergraph.

Enrichment score as in Subramanian et al. (2005) with weight p = 1: walk down the ranking (largest
value first); a gene in the set adds |value| / (sum of |value| over the set), any other gene
subtracts 1 / (number of genes not in the set); ES is the largest deviation from 0. Each ranking is
the list of genes its sheet has (7,782 for the centralities, 8,588 for hyperedge size, 9,760 for
CLR and AFC); genes of a set outside that list are ignored.

Calibration (the paper's own Excel rankings, `paper` rows): this choice reproduces Fig. 5 to about
0.02 for hypergraph betweenness and closeness, hyperedge size and average fold change (p = 0, the
unweighted score, gives 0.1-0.2). The three CLR rankings do not reproduce it (see the README).

p-value: the fraction of `n_perm` random gene sets of the same size, drawn from the same list,
whose ES is at least as extreme (same sign); 0 is reported as "< 1/n_perm", as in Fig. 5.

Rows of results/gsea.csv:
- source "paper": the 7 Excel sheets (s = 50 for the centralities), with p-values;
- source "ours": our betweenness and closeness averaged over s = 1..50, hyperedge size (equal to
  the Excel's by construction, so not evidence) and our average fold change, with p-values;
- source "ours", s = 1..50: our centralities averaged over 1..s, for Fig. 4 (no p-values).

Usage:  python -m src.gsea [--results results/variants/with_interferon] [--permutations 100000]
Needs results/centrality.csv and centrality_by_s.csv.gz (python -m src.centrality).
"""

import argparse

import numpy as np
import pandas as pd

from . import genesets
from .inputs import RESULTS, sheets

# Enrichment scores read from the paper's Fig. 5 bars (s = 50); approximate to about 0.01.
FIG5 = {("Hypergraph betweenness", "IR"): 0.83, ("Hypergraph betweenness", "ISG"): 0.83,
        ("Hypergraph betweenness", "PT"): 0.82, ("Hypergraph closeness", "IR"): 0.58,
        ("Hypergraph closeness", "ISG"): 0.57, ("Hypergraph closeness", "PT"): 0.48,
        ("Hyperedge size", "IR"): 0.59, ("Hyperedge size", "ISG"): 0.60, ("Hyperedge size", "PT"): 0.50,
        ("CLR degree", "IR"): 0.28, ("CLR degree", "ISG"): 0.20, ("CLR degree", "PT"): 0.32,
        ("CLR betweenness", "IR"): 0.15, ("CLR betweenness", "ISG"): 0.04, ("CLR betweenness", "PT"): 0.24,
        ("CLR closeness", "IR"): 0.16, ("CLR closeness", "ISG"): 0.06, ("CLR closeness", "PT"): 0.22,
        ("Average fold change", "IR"): 0.32, ("Average fold change", "ISG"): 0.39,
        ("Average fold change", "PT"): 0.25}


def _sorted_weights(values: pd.Series) -> tuple[pd.Index, np.ndarray]:
    v = values.dropna().sort_values(ascending=False, kind="stable")
    return v.index, np.abs(v.to_numpy(dtype=float))


def _es_from_hits(pos: np.ndarray, w: np.ndarray, n: int) -> np.ndarray:
    """ES for each row of `pos` (sorted 0-based hit positions, shape (B, k)) in a list of n genes
    with weights w. The extremes of the running sum are reached at a hit (maximum) or just before
    one (minimum), so only the k hit positions are needed."""
    k = pos.shape[1]
    wh = w[pos]
    total = wh.sum(axis=1, keepdims=True)
    total[total == 0] = 1.0
    cum = np.cumsum(wh, axis=1) / total
    before = np.concatenate([np.zeros((len(pos), 1)), cum[:, :-1]], axis=1)
    i = np.arange(k)
    p_miss = (pos - i) / (n - k)               # misses up to (not including) each hit
    top = (cum - p_miss).max(axis=1)
    bottom = (before - p_miss).min(axis=1)
    return np.where(top >= -bottom, top, bottom)


def enrichment(values: pd.Series, gene_set: set[str], n_perm: int = 0, seed: int = 0) -> dict:
    genes, w = _sorted_weights(values)
    n = len(genes)
    hits = np.flatnonzero(genes.isin(list(gene_set)))
    k = len(hits)
    es = float(_es_from_hits(hits[None, :], w, n)[0])
    out = {"n_list": n, "n_set_in_list": k, "es": es, "p": np.nan, "n_perm": n_perm}
    if n_perm:
        rng = np.random.default_rng(seed)
        extreme, done = 0, 0
        while done < n_perm:
            b = min(2000, n_perm - done)
            pos = np.sort(np.argpartition(rng.random((b, n)), k, axis=1)[:, :k], axis=1)
            null = _es_from_hits(pos, w, n)
            extreme += int((null >= es).sum() if es >= 0 else (null <= es).sum())
            done += b
        out["p"] = extreme / n_perm
    return out


def rankings_paper() -> dict[str, pd.Series]:
    return {name: s.astype(float) for name, s in sheets().items()}


def rankings_ours(results) -> tuple[dict[str, pd.Series], pd.DataFrame]:
    cent = pd.read_csv(results / "centrality.csv", index_col="gene")
    by_s = pd.read_csv(results / "centrality_by_s.csv.gz")
    excel_sizes = sheets()["Hyperedge size"]
    sizes = pd.read_csv(results / "hypergraph.csv").groupby("gene").size()
    genes = pd.read_csv(results / "genes.csv", index_col="gene")
    ours = {"Hypergraph betweenness": cent["betweenness"], "Hypergraph closeness": cent["closeness"],
            "Hyperedge size": sizes.reindex(excel_sizes.index, fill_value=0).astype(float),
            "Average fold change": genes["afc_pnnl"]}
    return ours, by_s


def run(results=RESULTS, n_perm: int = 100_000) -> pd.DataFrame:
    sets = genesets.load()
    rows = []
    ours, by_s = rankings_ours(results)
    for source, ranking in (("paper", rankings_paper()), ("ours", ours)):
        for name, values in ranking.items():
            for set_name, genes in sets.items():
                rows.append({"source": source, "ranking": name, "s": "1-50" if "Hypergraph" in name else "",
                             "gene_set": set_name, **enrichment(values, genes, n_perm),
                             "paper_fig5": FIG5.get((name, set_name))})
    wide = by_s.pivot(index="gene", columns="s")
    for measure, name in (("betweenness", "Hypergraph betweenness"), ("closeness", "Hypergraph closeness")):
        running = wide[measure].cumsum(axis=1) / np.arange(1, wide[measure].shape[1] + 1)
        for s in running.columns:
            for set_name, genes in sets.items():
                rows.append({"source": "ours", "ranking": name, "s": str(s), "gene_set": set_name,
                             **enrichment(running[s], genes)})
    return pd.DataFrame(rows)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", type=type(RESULTS), default=RESULTS)
    ap.add_argument("--permutations", type=int, default=100_000)
    a = ap.parse_args()
    table = run(a.results, a.permutations)
    table.to_csv(a.results / "gsea.csv", index=False, float_format="%.6g")
    fig5 = table[table["s"].isin(["", "1-50"])]
    print(fig5.pivot_table(index=["ranking", "gene_set"], columns="source", values="es")
          .join(fig5.drop_duplicates(["ranking", "gene_set"]).set_index(["ranking", "gene_set"])["paper_fig5"])
          .round(3).to_string())
