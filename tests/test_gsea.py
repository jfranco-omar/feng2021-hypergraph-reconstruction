"""The GSEA gene sets match the paper's Table 1, and the enrichment score reproduces Fig. 5 on the
paper's own rankings (no permutations, so these run in a few seconds)."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from src import genesets, gsea  # noqa: E402


def test_gene_sets_match_table1():
    t = genesets.table1(genesets.load())
    assert len(t) >= 3
    assert (t["ours"] == t["paper"]).all(), t


def test_fast_es_equals_direct_running_sum():
    rng = np.random.default_rng(1)
    values = pd.Series(rng.exponential(size=500), index=[f"G{i}" for i in range(500)])
    gene_set = set(rng.choice(values.index, 40, replace=False))
    v = values.sort_values(ascending=False)
    hit = v.index.isin(list(gene_set))
    run = np.cumsum(np.where(hit, v, 0)) / v[hit].sum() - np.cumsum(~hit) / (~hit).sum()
    assert gsea.enrichment(values, gene_set)["es"] == pytest.approx(run[np.argmax(np.abs(run))], abs=1e-12)


@pytest.mark.parametrize("ranking", ["Hypergraph betweenness", "Hypergraph closeness", "Hyperedge size",
                                     "Average fold change"])
def test_paper_rankings_reproduce_fig5(ranking):
    values = gsea.rankings_paper()[ranking]
    for name, genes in genesets.load().items():
        # hyperedge size: the paper's own Figs. 4 and 5 disagree (0.68 / 0.64 vs 0.59 / 0.50); ours fall between
        tolerance = 0.04 if ranking == "Hyperedge size" else 0.03
        assert gsea.enrichment(values, genes)["es"] == pytest.approx(gsea.FIG5[(ranking, name)], abs=tolerance)
