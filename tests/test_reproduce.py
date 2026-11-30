"""results/ is consistent with the paper's constraints and reproducible from data/.

The last two tests need the DataHub zips (python -m src.datahub --download); they are
skipped without them.
"""

import hashlib
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from src.inputs import DATA, RESULTS, sheets  # noqa: E402

HYPER = pd.read_csv(RESULTS / "hypergraph.csv")


def test_every_hyperedge_size_matches_the_excel():
    ours = HYPER.groupby("gene").size()
    excel = sheets()["Hyperedge size"]
    assert set(ours.index) == set(excel.index[excel > 0])
    assert (ours == excel.reindex(ours.index)).all()
    assert len(HYPER) == 62993


def test_vertices_and_degrees_follow_fig3b():
    degree = HYPER.groupby("condition").size()
    assert len(degree) == 179
    assert degree.min() == 1 and degree.max() == 566


def test_ifit1_usp18_intersection_is_103():
    s = HYPER.groupby("gene")["condition"].apply(set)
    assert len(s["IFIT1"] & s["USP18"]) == 103


def test_hypergraph_file_matches_run_json():
    run = json.loads((RESULTS / "run.json").read_text())
    assert hashlib.sha256((RESULTS / "hypergraph.csv").read_bytes()).hexdigest() == run["sha256_hypergraph_csv"]


ZIPS = sorted((DATA / "datahub").glob("*.zip"))


@pytest.mark.skipif(not ZIPS, reason="DataHub zips not downloaded")
def test_datahub_zips_are_the_ones_used():
    manifest = (DATA / "MANIFEST.txt").read_text()
    expected = dict((name, h) for h, name in re.findall(r"^([0-9a-f]{64})  datahub/(\S+)$", manifest, re.M))
    for z in ZIPS:
        if z.name in expected:
            assert hashlib.sha256(z.read_bytes()).hexdigest() == expected[z.name], f"{z.name} changed on DataHub"


@pytest.mark.skipif(not ZIPS, reason="DataHub zips not downloaded")
def test_pipeline_rebuilds_the_same_hypergraph():
    from src.candidates import candidates
    from src.exact_sizes import exact_hypergraph
    from src.inputs import sizes
    from src.vertices import select

    m, _, _ = candidates()
    k = sizes()
    V, _ = select(m, k)
    genes = list(k.index[k > 0])
    Y, _ = exact_hypergraph(m.loc[genes, V].to_numpy(), k[genes].to_numpy())
    g, c = np.nonzero(Y)
    rebuilt = set(zip(np.array(genes)[g], np.array(V)[c]))
    assert rebuilt == set(zip(HYPER["gene"], HYPER["condition"]))
