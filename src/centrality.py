"""Optional and slow: average s-betweenness and harmonic s-closeness, s = 1..50, vs the Excel.

Definitions as in the paper (Aksoy et al. 2020), checked against the Excel's magnitudes:
- s-line graph: one node per gene; an edge when two genes share >= s conditions.
- s-betweenness: unnormalized betweenness (each pair once) times 2 / ((n-1)(n-2)), with n =
  the number of hyperedges. This is the normalization of HyperNetX 2.4.3 (s_betweenness_centrality).
- harmonic s-closeness: sum_f 1/d_s(e, f) / (|E_s| - 1), E_s = genes of size >= s; 0 outside E_s.
  This normalization follows HyperNetX 1.x; HyperNetX 2.4.3 normalizes harmonic closeness differently.
Both are averaged over s = 1..50. Uses NetworKit; s = 1 and 2 take most of the ~6 minutes, so the
progress bar's time estimate is pessimistic at first and speeds up after s = 2.

Usage:  python -m src.centrality [--threads 12] [--results results/variants/with_interferon]
        python -m src.centrality --control thresholds     (or random; about 6 min each)
Writes results/centrality.csv (the averages over s = 1..50) and results/centrality_by_s.csv.gz (each
gene's s-betweenness and harmonic s-closeness for every s, which the GSEA of Fig. 4 needs), and prints
Spearman and top-20 overlap with the Excel sheets. With
--control it only prints them, for one of the README's two controls (see control()).
"""

import argparse
import time
from pathlib import Path

import networkit as nk
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats
from tqdm import tqdm

from .inputs import RESULTS, sheets

S_MAX = 50


def averages(hypergraph: pd.DataFrame, by_s: list | None = None) -> pd.DataFrame:
    """Average s-betweenness and harmonic s-closeness over s = 1..S_MAX. If `by_s` is a list, one
    DataFrame per s (columns s, gene, betweenness, closeness) is appended to it."""
    genes = sorted(hypergraph["gene"].unique())
    conds = sorted(hypergraph["condition"].unique())
    gi = {g: i for i, g in enumerate(genes)}
    ci = {c: j for j, c in enumerate(conds)}
    M = sp.csr_matrix((np.ones(len(hypergraph), np.float32),
                       (hypergraph["gene"].map(gi), hypergraph["condition"].map(ci))), shape=(len(genes), len(conds)))
    size = np.asarray(M.sum(axis=1)).ravel().astype(int)
    A = sp.triu(M @ M.T, k=1).tocoo()
    A.data = np.rint(A.data).astype(np.int32)
    G, n_edges = len(genes), int((size > 0).sum())
    bc_sum, hc_sum = np.zeros(G), np.zeros(G)
    bar = tqdm(range(1, S_MAX + 1), desc="s-line graphs", unit="s")
    for s in bar:
        t0 = time.time()
        sel = A.data >= s
        if not sel.any():
            if by_s is not None:
                by_s.append(pd.DataFrame({"s": s, "gene": genes, "betweenness": 0.0, "closeness": 0.0}))
            continue
        g = nk.GraphFromCoo(sp.coo_matrix((np.ones(sel.sum()), (A.row[sel], A.col[sel])), shape=(G, G)),
                            n=G, directed=False, weighted=False)
        bc = np.array(nk.centrality.Betweenness(g, normalized=False).run().scores()) / 2   # pairs counted twice
        bc_s = bc * 2 / ((n_edges - 1) * (n_edges - 2))
        harmonic = np.array(nk.centrality.HarmonicCloseness(g, normalized=False).run().scores())
        in_Es = size >= s
        hc_s = np.where(in_Es, harmonic / max(in_Es.sum() - 1, 1), 0.0)
        bc_sum += bc_s
        hc_sum += hc_s
        if by_s is not None:
            by_s.append(pd.DataFrame({"s": s, "gene": genes, "betweenness": bc_s, "closeness": hc_s}))
        bar.set_postfix_str(f"s = {s}: {sel.sum():,} edges, {time.time() - t0:.0f} s")
        if s <= 4:
            tqdm.write(f"  s = {s}: {sel.sum():,} edges, {time.time() - t0:.0f} s")
    return pd.DataFrame({"gene": genes, "betweenness": bc_sum / S_MAX, "closeness": hc_sum / S_MAX}).set_index("gene")


def control(folder: Path, kind: str, seed: int = 0) -> pd.DataFrame:
    """A hypergraph to compare the candidate in `folder` with:
    - "thresholds": the one before step 4 (hypergraph.csv with every change in changes.csv undone);
    - "random": every hyperedge keeps its size, but its conditions are drawn uniformly from the
      179 vertices."""
    hyper = pd.read_csv(folder / "hypergraph.csv")
    if kind == "thresholds":                      # hyper + removed - added
        undone = hyper.merge(pd.read_csv(folder / "changes.csv")[["gene", "condition", "change"]], how="outer")
        return undone.loc[undone["change"] != "added", ["gene", "condition"]]
    rng = np.random.default_rng(seed)
    vertices = np.sort(hyper["condition"].unique())
    return pd.DataFrame([(gene, c) for gene, k in hyper.groupby("gene").size().items()
                         for c in rng.choice(vertices, k, replace=False)], columns=["gene", "condition"])


def compare(table: pd.DataFrame) -> pd.DataFrame:
    h = sheets()
    rows = []
    for col, sheet in (("betweenness", "Hypergraph betweenness"), ("closeness", "Hypergraph closeness")):
        theirs = h[sheet]
        common = theirs.index.intersection(table.index)
        rows.append({"measure": col, "Spearman vs Excel": round(stats.spearmanr(table.loc[common, col], theirs[common])[0], 4),
                     "Excel top 20 in our top 20": len(set(theirs.nlargest(20).index) & set(table[col].nlargest(20).index))})
    return pd.DataFrame(rows)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--threads", type=int, default=0, help="0 = all cores")
    ap.add_argument("--results", type=Path, default=RESULTS, help="folder with hypergraph.csv (default results/)")
    ap.add_argument("--control", choices=["thresholds", "random"], help="print the centrality of a control instead")
    a = ap.parse_args()
    if a.threads:
        nk.setNumberOfThreads(a.threads)
    if a.control:
        print(compare(averages(control(a.results, a.control))).to_string(index=False))
    else:
        per_s = []
        table = averages(pd.read_csv(a.results / "hypergraph.csv"), by_s=per_s)
        table.to_csv(a.results / "centrality.csv")
        pd.concat(per_s).to_csv(a.results / "centrality_by_s.csv.gz", index=False, float_format="%.10g")
        print(compare(table).to_string(index=False))
