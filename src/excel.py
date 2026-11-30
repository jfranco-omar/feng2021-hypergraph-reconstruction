"""Our version of the paper's Additional file 1, in the same format, plus a comparison sheet.

Writes results/additional_file_1_reconstructed.xlsx:
- "Hypergraph betweenness", "Hypergraph closeness", "Hyperedge size", "Average fold change":
  same sheet names and layout as the paper's file (no header; gene, value; largest first).
  Ties keep the paper's row order, so the sheets can be compared row by row with the original.
  "Hyperedge size" lists the same 8,588 genes as the paper (806 of them with size 0).
- The three CLR sheets are not included: the CLR graph is not part of this repository.
- "Comparison" (with header): for every gene, the paper's value and rank next to ours.

Needs results/hypergraph.csv and results/genes.csv (python run.py) and results/centrality.csv
(python -m src.centrality).

Usage:  python -m src.excel [--results results/variants/with_interferon]
"""

import argparse
from pathlib import Path

import pandas as pd

from .inputs import RESULTS, sheets

NAME = "additional_file_1_reconstructed.xlsx"


def like_paper(ours: pd.Series, paper: pd.Series, genes: pd.Index | None = None) -> pd.Series:
    """Our values on the paper's genes (or `genes`), largest first, ties in the paper's order."""
    genes = paper.index if genes is None else genes
    s = ours.reindex(genes)
    order = s.reset_index(drop=True).sort_values(ascending=False, kind="stable", na_position="last").index
    return s.iloc[order]


def main(folder: Path = RESULTS) -> None:
    paper = sheets()
    hyper = pd.read_csv(folder / "hypergraph.csv")
    genes = pd.read_csv(folder / "genes.csv", index_col="gene")
    cent = pd.read_csv(folder / "centrality.csv", index_col="gene")
    out_file = folder / NAME
    size = hyper.groupby("gene").size()

    ours = {
        "Hypergraph betweenness": like_paper(cent["betweenness"], paper["Hypergraph betweenness"]),
        "Hypergraph closeness": like_paper(cent["closeness"], paper["Hypergraph closeness"]),
        "Hyperedge size": like_paper(size.reindex(paper["Hyperedge size"].index, fill_value=0), paper["Hyperedge size"]),
        "Average fold change": like_paper(genes["afc_pnnl"], paper["Average fold change"]),
    }
    rank = lambda s: s.rank(ascending=False, method="min")
    comp = pd.DataFrame(index=paper["Average fold change"].index)
    for name, short in [("Hypergraph betweenness", "betweenness"), ("Hypergraph closeness", "closeness"),
                        ("Hyperedge size", "size"), ("Average fold change", "afc")]:
        comp[f"{short}_paper"] = paper[name].reindex(comp.index)
        comp[f"{short}_ours"] = ours[name].reindex(comp.index)
        comp[f"{short}_rank_paper"] = rank(paper[name]).reindex(comp.index)
        comp[f"{short}_rank_ours"] = rank(ours[name]).reindex(comp.index)
    comp = comp.sort_values("betweenness_rank_paper", na_position="last").rename_axis("gene")

    with pd.ExcelWriter(out_file, engine="openpyxl") as w:
        for name, s in ours.items():
            s.reset_index().to_excel(w, sheet_name=name, header=False, index=False)
        comp.reset_index().to_excel(w, sheet_name="Comparison", index=False, float_format="%.6g")
    print(f"written {out_file.relative_to(RESULTS.parent)}")
    for name, s in ours.items():
        p = paper[name]
        common = p.index.intersection(s.dropna().index)
        print(f"  {name:24s} {len(s):5,} rows (paper {len(p):,}); Spearman with the paper "
              f"{s[common].corr(p[common], method='spearman'):.4f}; "
              f"top 20 shared {len(set(s.nlargest(20).index) & set(p.nlargest(20).index))}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", type=Path, default=RESULTS, help="folder with the run's outputs (default results/)")
    main(ap.parse_args().results.resolve())
