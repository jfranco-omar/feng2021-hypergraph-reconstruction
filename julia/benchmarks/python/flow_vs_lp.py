"""Is the slowness the language, or the algorithm / file format?  (Python only, GEO proxy)

1. I/O: the same table from csv.gz (round_trip, as the repo does), csv.gz (default parser), Parquet.
2. Step 4 (exact sizes): the repo's generic LP (scipy/HiGHS) vs the same problem as a
   min-cost flow (OR-tools network solver), compared cell by cell.
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

REPO, OUT = Path(sys.argv[1]), Path(sys.argv[2])
sys.path.insert(0, str(REPO))
from src import inputs, vertices  # noqa: E402
from src.exact_sizes import ALPHA, LAMBDA, MAX_DEGREE, UNITS, exact_hypergraph  # noqa: E402

# ---------------- 1. I/O ----------------
gz = REPO / "data" / "geo" / "log2fc.csv.gz"
t = time.perf_counter(); a = pd.read_csv(gz, index_col="gene", float_precision="round_trip"); t_rt = time.perf_counter() - t
t = time.perf_counter(); b = pd.read_csv(gz, index_col="gene"); t_def = time.perf_counter() - t
pq = OUT / "log2fc.parquet"
a.to_parquet(pq, compression="zstd")
t = time.perf_counter(); c = pd.read_parquet(pq); t_pq = time.perf_counter() - t
diff_def = int(((a != b) & a.notna()).to_numpy().sum())
same_pq = a.equals(c)
print("1. reading log2fc (9,760 x 382), one table:")
print(f"   csv.gz, round_trip (repo)  {t_rt:6.2f} s   {gz.stat().st_size / 1e6:5.1f} MB")
print(f"   csv.gz, default parser     {t_def:6.2f} s   cells differing from round_trip: {diff_def:,}")
print(f"   parquet (zstd)             {t_pq:6.2f} s   {pq.stat().st_size / 1e6:5.1f} MB   identical to round_trip: {same_pq}")

# ---------------- 2. exact sizes: LP vs min-cost flow ----------------
fc, padj = inputs.geo_tables()
m = inputs.margins(fc, padj)
k_all = inputs.sizes()
V, _ = vertices.select(m, k_all)
genes = list(k_all.index[k_all > 0])
M = m.loc[genes, V].to_numpy()
k = k_all[genes].to_numpy()

t = time.perf_counter(); Y_lp, info = exact_hypergraph(M, k); t_lp = time.perf_counter() - t


def exact_by_flow(m, k, lam=LAMBDA, J=UNITS, maxdeg=MAX_DEGREE, scale=10**6):
    from ortools.graph.python import min_cost_flow
    G, n = m.shape
    x0 = m >= 1
    D0 = x0.sum(0)
    tgt = np.minimum(D0, maxdeg)
    fixed = {int(np.argmin(D0)), int(np.argmax(D0))}
    g_idx, c_idx = np.nonzero(np.isfinite(m))
    cost = np.where(x0[g_idx, c_idx], -1.0, 1.0) * (1 + ALPHA * np.abs(m[g_idx, c_idx] - 1))
    sink = G + n
    tails, heads, caps, costs = [g_idx], [G + c_idx], [np.ones(len(g_idx), np.int64)], [np.rint(cost * scale).astype(np.int64)]
    BIG = 10**12
    for v in range(n):
        t_v = int(tgt[v])
        jd = 0 if v in fixed else min(J, t_v)                       # deficit units allowed
        je = 0 if v in fixed else int(max(0, min(J, maxdeg - t_v)))  # excess units allowed (ceiling)
        units, ucost = [t_v - jd], [-BIG]                            # forced part of the degree
        units += [1] * jd; ucost += [-lam * scale * j for j in range(jd, 0, -1)]   # marginal of deficit
        units += [1] * je; ucost += [lam * scale * j for j in range(1, je + 1)]    # marginal of excess
        tails.append(np.full(len(units), G + v)); heads.append(np.full(len(units), sink))
        caps.append(np.array(units, np.int64)); costs.append(np.rint(ucost).astype(np.int64))
    f = min_cost_flow.SimpleMinCostFlow()
    arcs = f.add_arcs_with_capacity_and_unit_cost(np.concatenate(tails), np.concatenate(heads),
                                                  np.concatenate(caps), np.concatenate(costs))
    f.set_nodes_supplies(np.arange(G + n + 1), np.r_[k, np.zeros(n, np.int64), -k.sum()])
    status = f.solve()
    assert status == f.OPTIMAL, status
    flow = f.flows(arcs)[:len(g_idx)]
    Y = np.zeros((G, n), bool)
    Y[g_idx, c_idx] = flow > 0
    return Y


def lp_objective(Y, m, lam=LAMBDA):
    x0 = m >= 1
    fin = np.isfinite(m)
    cell = ((1 + ALPHA * np.abs(m - 1)) * (Y != x0))[fin].sum()
    dev = np.abs(Y.sum(0) - np.minimum(x0.sum(0), MAX_DEGREE))
    return cell + lam * (dev * (dev + 1) / 2).sum()


t = time.perf_counter(); Y_fl = exact_by_flow(M, k); t_fl = time.perf_counter() - t
print("\n2. exact sizes (step 4), same problem, same constraints:")
print(f"   generic LP, scipy/HiGHS (repo)   {t_lp:6.2f} s   objective {lp_objective(Y_lp, M):.4f}")
print(f"   min-cost flow, OR-tools          {t_fl:6.2f} s   objective {lp_objective(Y_fl, M):.4f}")
print(f"   sizes exact: {(Y_fl.sum(1) == k).all()}   max degree {Y_fl.sum(0).max()} (LP {Y_lp.sum(0).max()})   "
      f"cells that differ LP vs flow: {int((Y_lp != Y_fl).sum())} of {Y_lp.sum():,} incidences")
