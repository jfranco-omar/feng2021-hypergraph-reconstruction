"""results/ and results/variants/with_interferon/ are consistent with the paper's constraints and
reproducible from data/.

The last tests need the DataHub zips (python -m src.datahub --download); they are skipped without them.
"""

import hashlib
import json
import sys
from functools import cache
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from src.inputs import DATA, RESULTS, sheets  # noqa: E402

# (folder, allow_interferon): the main candidate and the variant that lets interferon-only studies be vertices
RUNS = [(RESULTS, False), (RESULTS / "variants" / "with_interferon", True)]
FOLDERS = pytest.mark.parametrize("folder", [f for f, _ in RUNS], ids=["main", "with_interferon"])


@cache
def hyper(folder: Path) -> pd.DataFrame:
    return pd.read_csv(folder / "hypergraph.csv")


@FOLDERS
def test_every_hyperedge_size_matches_the_excel(folder):
    ours = hyper(folder).groupby("gene").size()
    excel = sheets()["Hyperedge size"]
    assert set(ours.index) == set(excel.index[excel > 0])
    assert (ours == excel.reindex(ours.index)).all()
    assert len(hyper(folder)) == 62993


@FOLDERS
def test_vertices_and_degrees_follow_fig3b(folder):
    degree = hyper(folder).groupby("condition").size()
    assert len(degree) == 179
    assert degree.min() == 1 and degree.max() == 566


@FOLDERS
def test_ifit1_usp18_intersection_is_103(folder):
    s = hyper(folder).groupby("gene")["condition"].apply(set)
    assert len(s["IFIT1"] & s["USP18"]) == 103


@FOLDERS
def test_hypergraph_file_matches_run_json(folder):
    run = json.loads((folder / "run.json").read_text())
    assert hashlib.sha256((folder / "hypergraph.csv").read_bytes()).hexdigest() == run["sha256_hypergraph_csv"]


ZIPS = sorted((DATA / "datahub").glob("*.zip"))


@pytest.mark.skipif(not ZIPS, reason="DataHub zips not downloaded")
def test_datahub_zips_are_the_ones_used():
    """Every zip in MANIFEST.txt is present with its sha256, and no other zip is there."""
    from src.datahub import manifest

    expected = manifest()
    assert {z.name for z in ZIPS} == set(expected), "data/datahub/ differs from MANIFEST.txt"
    for z in ZIPS:
        assert hashlib.sha256(z.read_bytes()).hexdigest() == expected[z.name], f"{z.name} changed on DataHub"


@FOLDERS
def test_vertices_respect_exclusions_and_shared_samples(folder):
    """No vertex from an excluded study, and never both members of a same-samples pair."""
    from src.candidates import our_study
    from src.vertices import EXCLUDED_STUDIES, TECHNICAL_REPLICATES_ONLY, same_samples_pairs

    run = json.loads((folder / "run.json").read_text())
    excluded = TECHNICAL_REPLICATES_ONLY if run["variant"] == "with interferon" else EXCLUDED_STUDIES
    V = sorted(hyper(folder)["condition"].unique())
    assert not [v for v in V if our_study(v) in excluded]
    assert same_samples_pairs(V) == []


@cache
def candidate_margins() -> pd.DataFrame:
    """The same for both versions (exclusions are applied by select()), so computed once."""
    from src.candidates import candidates

    return candidates()[0]


@pytest.mark.skipif(not ZIPS, reason="DataHub zips not downloaded")
@pytest.mark.parametrize("folder,allow_interferon", RUNS, ids=["main", "with_interferon"])
def test_pipeline_rebuilds_the_same_hypergraph(folder, allow_interferon):
    from src.exact_sizes import exact_hypergraph
    from src.inputs import sizes
    from src.vertices import EXCLUDED_STUDIES, TECHNICAL_REPLICATES_ONLY, select

    m = candidate_margins()
    k = sizes()
    V, _ = select(m, k, TECHNICAL_REPLICATES_ONLY if allow_interferon else EXCLUDED_STUDIES)
    genes = list(k.index[k > 0])
    Y, _ = exact_hypergraph(m.loc[genes, V].to_numpy(), k[genes].to_numpy())
    g, c = np.nonzero(Y)
    rebuilt = set(zip(np.array(genes)[g], np.array(V)[c]))
    assert rebuilt == set(zip(hyper(folder)["gene"], hyper(folder)["condition"]))
