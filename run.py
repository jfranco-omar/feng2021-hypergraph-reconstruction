"""Rebuild the candidate hypergraph and check it against everything the paper publishes.

Steps as numbered in the README (15-50 s depending on the machine; the DataHub zips must be in
data/datahub/, see README):
  1-2. candidate conditions, PNNL DataHub comparisons plus our GEO conditions with no PNNL
       counterpart, and their memberships at the paper's thresholds (src/candidates.py);
  3. 179 vertices by integer programming against the Excel hyperedge sizes (src/vertices.py);
  4. exact sizes with the fewest changes, vertex degrees kept, Fig. 3b's extremes
     (src/exact_sizes.py);
  then the verification table (src/verify.py).

Writes results/hypergraph.csv, results/vertices.csv, results/verification.csv and
results/run.json, plus three small tables used by notebooks/results.ipynb: genes.csv (sizes
and average fold change per gene), candidates.csv (every candidate condition and whether it
is a vertex) and changes.csv (the incidences added or removed in step 4).

Usage:  python run.py
        python run.py --allow-interferon --out results/variants/with_interferon
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from src import datahub
from src.candidates import candidates, our_study
from src.exact_sizes import exact_hypergraph
from src.inputs import DATA, RESULTS, sizes
from src.verify import PUBLISHED, afc_per_gene, average_fold_change, hypergraph_numbers
from src.vertices import EXCLUDED_STUDIES, TECHNICAL_REPLICATES_ONLY, select


def main(out: Path = RESULTS, allow_interferon: bool = False) -> None:
    if not datahub.zips():
        raise SystemExit("No DataHub zips in data/datahub/. Run: python -m src.datahub --download")
    out.mkdir(parents=True, exist_ok=True)
    excluded = TECHNICAL_REPLICATES_ONLY if allow_interferon else EXCLUDED_STUDIES
    print("1-2. candidate conditions and their memberships", flush=True)
    m, origin, pnnl_fc_for = candidates()
    source = origin.drop_duplicates("condition").set_index("condition")["source"]
    print(f"   {m.shape[1]} candidates: " + ", ".join(f"{n} {s}" for s, n in source.reindex(m.columns).value_counts().items()))

    print("3. vertices (MILP)", flush=True)
    k_all = sizes()
    V, info_v = select(m, k_all, excluded)
    print(f"   {info_v['status']}: {len(V)} vertices, L1 at the thresholds {info_v['L1_at_thresholds']}")

    print("4. exact sizes (flow LP)", flush=True)
    genes = list(k_all.index[k_all > 0])
    M = m.loc[genes, V].to_numpy()
    Y, info_y = exact_hypergraph(M, k_all[genes].to_numpy())
    print("   " + ", ".join(f"{a} {b}" for a, b in info_y.items()))

    # Compare with the hypergraph at the thresholds over ALL genes, as verification.csv does: genes the
    # Excel gives size 0 lose every incidence they had (forced removals, not part of the LP).
    X0 = m[V] >= 1
    Y_all = pd.DataFrame(False, index=X0.index, columns=V)
    Y_all.loc[genes] = Y
    sized = (k_all > 0).reindex(X0.index).to_numpy()
    added, removed = (Y_all & ~X0).to_numpy(), (~Y_all & X0).to_numpy()
    shift = Y_all.sum(0).to_numpy() - X0.sum(0).to_numpy()
    changes = {"total": int(added.sum() + removed.sum()), "added": int(added.sum()),
               "removed_to_fit_sizes": int(removed[sized].sum()),
               "removed_genes_with_excel_size_0": int(removed[~sized].sum()),
               "equals_L1_at_thresholds": int(added.sum() + removed.sum()) == info_v["L1_at_thresholds"],
               "largest_vertex_degree_gain": int(shift.max()), "largest_vertex_degree_drop": int(shift.min()),
               "vertex_with_largest_drop": V[int(shift.argmin())]}
    print("   vs the full hypergraph at the thresholds: " + ", ".join(f"{a} {b}" for a, b in changes.items()))

    g_idx, c_idx = np.nonzero(Y)
    hyper = pd.DataFrame({"gene": np.array(genes)[g_idx], "condition": np.array(V)[c_idx]}).sort_values(["gene", "condition"])
    hyper.to_csv(out / "hypergraph.csv", index=False, lineterminator="\n")

    samples = pd.read_csv(DATA / "geo" / "samples.csv")
    meta = samples[~samples["is_mock"]].groupby("condition").agg(geo_series=("series", lambda s: ",".join(sorted(set(s)))),
                                                                   infected=("gsm", "size"))
    vt = pd.DataFrame({"condition": V, "source": source.reindex(V).fillna("GEO").to_numpy(),
                       "study": [our_study(c) for c in V],
                       "degree": Y.sum(0), "degree_at_thresholds": X0.sum(0).to_numpy(),
                       "forced_removals": removed[~sized].sum(0)})
    vt = vt.join(meta, on="condition")
    vt.to_csv(out / "vertices.csv", index=False, lineterminator="\n")

    # small tables for notebooks/results.ipynb (so it needs no solver, and the DataHub zips only for one heat map)
    B = m >= 1
    pd.DataFrame({"condition": m.columns, "source": source.reindex(m.columns).fillna("GEO").to_numpy(),
                  "study": [our_study(c) for c in m.columns],
                  "genes_at_thresholds": B.sum(0).to_numpy(), "vertex": [c in set(V) for c in m.columns]}) \
        .to_csv(out / "candidates.csv", index=False, lineterminator="\n")
    gi, ci = np.nonzero(added | removed)
    pd.DataFrame({"gene": X0.index[gi], "condition": np.array(V)[ci],
                  "change": np.where(added[gi, ci], "added", "removed"),
                  "reason": np.where(sized[gi], "fit sizes", "gene has Excel size 0"),
                  "margin": m[V].to_numpy()[gi, ci].round(4)}) \
        .sort_values(["gene", "condition"]).to_csv(out / "changes.csv", index=False, lineterminator="\n")
    afc_table, _, _ = afc_per_gene(pnnl_fc_for)
    genes_table = pd.DataFrame({"size_excel": k_all, "size_at_thresholds": X0.sum(1),
                                "size_candidate": hyper.groupby("gene").size().reindex(k_all.index, fill_value=0)})
    genes_table.join(afc_table.round(5)).rename_axis("gene").to_csv(out / "genes.csv", lineterminator="\n")

    print("verification", flush=True)
    at_thresholds = hypergraph_numbers(X0.to_numpy(), list(X0.index))
    ours = hypergraph_numbers(Y, genes)
    table = pd.DataFrame({"published": PUBLISHED, "at the thresholds, before fitting sizes": at_thresholds,
                          "candidate hypergraph": ours})
    afc = average_fold_change(pnnl_fc_for)
    for label in ("GEO processing only", "PNNL DataHub where available"):
        table.loc[f"Average fold change sheet, sum of squared errors ({label})"] = ["0 (sheet)", "", afc[label]["sum of squared errors"]]
        table.loc[f"Average fold change sheet, Spearman ({label})"] = [1, "", afc[label]["Spearman"]]
    table.index.name = "check"
    whole = lambda v: isinstance(v, (int, float)) and float(v).is_integer()
    table = table.map(lambda v: f"{int(v):,}" if whole(v) else v)          # 7782 -> "7,782"
    table.to_csv(out / "verification.csv", lineterminator="\n")
    print(table.to_string())

    digest = hashlib.sha256((out / "hypergraph.csv").read_bytes()).hexdigest()
    run = {"variant": "with interferon" if allow_interferon else "main", "excluded_studies": sorted(excluded),
           "vertices": info_v, "exact_sizes_genes_with_size": info_y, "changes_vs_thresholds": changes, "average_fold_change": afc,
           "datahub_zips": [p.name for p in datahub.zips()], "sha256_hypergraph_csv": digest}
    (out / "run.json").write_text(json.dumps(run, indent=1, ensure_ascii=False) + "\n")
    shown = out.relative_to(RESULTS.parent) if out.is_relative_to(RESULTS.parent) else out
    print(f"\n{shown}/hypergraph.csv: {len(hyper)} incidences, sha256 {digest[:16]}…")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--allow-interferon", action="store_true", help="let interferon-only studies be vertices")
    ap.add_argument("--out", type=Path, default=RESULTS, help="output folder (default results/)")
    a = ap.parse_args()
    main(a.out.resolve(), a.allow_interferon)
