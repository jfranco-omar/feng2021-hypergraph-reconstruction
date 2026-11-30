"""Profile each stage of the pipeline on the shipped GEO data (proxy: no DataHub zips needed).

Uses the repo's own modules unchanged. Candidates = our 382 GEO conditions only, so the MILP and
the flow LP have the same shape as the real ones (~330-380 candidates, 179 vertices, ~9.7k genes).
"""
import sys
import time

T0 = time.perf_counter()
REPO = sys.argv[1]
sys.path.insert(0, REPO)

t = time.perf_counter()
import numpy as np
import pandas as pd
import scipy.sparse as sparse
from scipy.optimize import Bounds, LinearConstraint, milp
t_import = time.perf_counter() - t

from src import inputs
from src.exact_sizes import exact_hypergraph
from src.verify import hypergraph_numbers
from src import vertices

timings = {"python + numpy/pandas/scipy import": t_import}

def lap(name, fn, *a, **k):
    t = time.perf_counter()
    out = fn(*a, **k)
    timings[name] = time.perf_counter() - t
    print(f"{name:45s} {timings[name]:7.2f} s", flush=True)
    return out

sh = lap("Excel: 7 sheets (openpyxl)", inputs._sheets)
fc, padj = lap("GEO tables: 2 x csv.gz (round_trip)", inputs.geo_tables)
m = lap("margins (z-score, thresholds)", inputs.margins, fc, padj)
k_all = inputs.sizes()

V, info = lap("MILP: choose 179 vertices", vertices.select, m, k_all)
print("   ", info)

genes = list(k_all.index[k_all > 0])
M = m.loc[genes, V].to_numpy()
try:
    Y, info_y = lap("flow LP: exact sizes", exact_hypergraph, M, k_all[genes].to_numpy())
    print("   ", info_y)
except AssertionError as e:   # GEO-only proxy may violate the Fig. 3b assumptions; time the LP anyway
    print("    exact_hypergraph assertion:", e)
    Y = M >= 1
X0 = m[V] >= 1
lap("verify: numbers at thresholds (9.7k genes)", hypergraph_numbers, X0.to_numpy(), list(X0.index))
lap("verify: numbers on the fitted Y", hypergraph_numbers, Y, genes)
timings["TOTAL wall (process)"] = time.perf_counter() - T0
print(f"{'TOTAL wall (process)':45s} {timings['TOTAL wall (process)']:7.2f} s")

# ---- Is the MILP optimum unique?  Forbid the found set, require the same L1, re-solve. ----
print("\nUniqueness of the 179-vertex MILP optimum (no-good cuts, same L1):", flush=True)
B_full = m >= 1
conds = [c for c in m.columns if B_full[c].any()]
rows = B_full[conds].any(axis=1) | (k_all > 0)
B = sparse.csr_matrix(B_full.loc[rows, conds].to_numpy().astype(float))
k = k_all[rows].to_numpy().astype(float)
G, n = B.shape
L1 = info["L1_at_thresholds"]
x_prev = np.array([c in set(V) for c in conds])
found = [x_prev]
s = pd.Series(conds)
im = s[s.str.startswith("IM103@")]
groups = [list(g.index) for _, g in im.groupby(im.str.replace(r"@GSE\d+", "", regex=True)) if len(g) > 1]
for it in range(3):
    A = [sparse.hstack([B, -sparse.eye(G), sparse.eye(G)])]
    lo, hi = [k], [k]
    for grp in groups:
        r = np.zeros(n + 2 * G); r[grp] = 1
        A.append(sparse.csr_matrix(r)); lo.append([0]); hi.append([1])
    A.append(sparse.csr_matrix(np.r_[np.ones(n), np.zeros(2 * G)])); lo.append([179]); hi.append([179])
    A.append(sparse.csr_matrix(np.r_[np.zeros(n), np.ones(2 * G)])); lo.append([0]); hi.append([L1])   # same L1
    for xs in found:                                                      # forbid every set found so far
        A.append(sparse.csr_matrix(np.r_[xs.astype(float), np.zeros(2 * G)])); lo.append([0]); hi.append([178])
    t = time.perf_counter()
    res = milp(c=np.r_[np.zeros(n), np.ones(2 * G)],
               constraints=LinearConstraint(sparse.vstack(A).tocsr(), np.concatenate(lo), np.concatenate(hi)),
               integrality=np.r_[np.ones(n), np.zeros(2 * G)],
               bounds=Bounds(0, np.r_[np.ones(n), np.full(2 * G, np.inf)]), options={"time_limit": 120})
    dt = time.perf_counter() - t
    if res.x is None:
        print(f"  alternative {it + 1}: none found ({res.message}, {dt:.1f} s)")
        break
    x = res.x[:n] > 0.5
    l1 = int(np.abs(B @ x - k).sum())
    diff = int((x & ~x_prev).sum())
    print(f"  alternative {it + 1}: L1 = {l1} (optimum {L1}); swaps {diff} of 179 vertices vs the first; {dt:.1f} s")
    found.append(x)

print("\nmax() with NaN depends on order:", max([float("nan"), 0.95]), "vs", max([0.95, float("nan")]))
