"""Inputs: the paper's supplementary Excel, our GEO-derived tables, and threshold margins.

- `sheets()`: the 7 sheets of Additional file 1 as gene -> value Series (symbols upper-cased).
- `geo_tables()`: log2 fold change and adjusted p-value, 9,760 genes x 382 candidate
  conditions, from our processing of the 27 GEO series (see data/MANIFEST.txt).
- `sizes()`: hyperedge size of each of the 9,760 compendium genes from the "Hyperedge size"
  sheet (genes the sheet does not list get 0).
- `margins(log2fc, padj)`: how far each (gene, condition) is from the paper's thresholds,
      m = min(|z| / 2, log(padj) / log(0.05)),
  with z the log2FC standardized within the condition over the compendium genes it measured
  (9,751 to 9,760 of the 9,760). m >= 1 exactly when |z| >= 2 and padj <= 0.05; no p-value in
  the data is exactly 0.05, so this is the paper's padj < 0.05. Missing values become -inf
  (impossible incidence).
"""

import functools
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
RESULTS = ROOT / "results"
EXCEL = DATA / "paper" / "additional_file_1.xlsx"


@functools.cache
def _sheets() -> dict[str, pd.Series]:
    excel = pd.read_excel(EXCEL, sheet_name=None, header=None)
    out = {}
    for name, table in excel.items():
        s = pd.Series(table[1].to_numpy(), index=pd.Index(table[0].astype(str).str.upper(), name="gene"))
        out[name] = s[~s.index.duplicated()]
    return out


def sheets() -> dict[str, pd.Series]:
    return {k: v.copy() for k, v in _sheets().items()}


@functools.cache
def geo_tables() -> tuple[pd.DataFrame, pd.DataFrame]:
    read = lambda name: pd.read_csv(DATA / "geo" / name, index_col="gene", float_precision="round_trip")
    return read("log2fc.csv.gz"), read("padj.csv.gz")


def sizes() -> pd.Series:
    log2fc, _ = geo_tables()
    return sheets()["Hyperedge size"].reindex(log2fc.index, fill_value=0).astype(int)


def margins(log2fc: pd.DataFrame, padj: pd.DataFrame) -> pd.DataFrame:
    z = (log2fc - log2fc.mean()) / log2fc.std()
    m = np.minimum(z.abs() / 2, np.log(padj.clip(lower=1e-300)) / np.log(0.05))
    return m.where(log2fc.notna() & padj.notna(), -np.inf)


def fig3b() -> tuple[np.ndarray, np.ndarray]:
    """Bin edges and counts of the digitized Fig. 3b (vertex degree histogram).

    The figure has 20 equal bins from the lowest vertex degree to the highest. The digitized
    edges, 1.3 to 566.3, are pixel estimates (about half a degree), so the extremes are 1 and 566
    and the edges are linspace(1, 566, 21). With the raw edges a degree-1 vertex would fall
    outside the histogram, so not even the paper's hypergraph would match it.
    """
    t = pd.read_csv(DATA / "paper" / "fig3b_counts.csv")
    lowest, highest = round(t["left_edge"].iloc[0]), round(t["right_edge"].iloc[-1])
    return np.linspace(lowest, highest, len(t) + 1), t["count"].to_numpy()
