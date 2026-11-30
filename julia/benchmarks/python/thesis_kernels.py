"""Kernels the thesis will need downstream, on the real results/hypergraph.csv.

(a) Degree-preserving double-edge swaps on the incidence (null model, configuration-model style):
    loop-heavy, branchy, not vectorizable -> pure Python vs numba.
(b) Random walk with restart with edge-dependent vertex weights (Chitra & Raphael 2019):
    sparse mat-vec products -> scipy.
"""
import random
import sys
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp

H = pd.read_csv(sys.argv[1])
gi = {g: i for i, g in enumerate(sorted(H.gene.unique()))}
ci = {c: j for j, c in enumerate(sorted(H.condition.unique()))}
G, C = len(gi), len(ci)
eg = H.gene.map(gi).to_numpy(np.int64)
ec = H.condition.map(ci).to_numpy(np.int64)
E = len(eg)
SWAPS = 2_000_000
print(f"hypergraph: {G} genes, {C} conditions, {E} incidences; {SWAPS:,} swap attempts")


def swaps_python(eg, ec, n, seed=1):
    rnd = random.Random(seed)
    g, c = list(map(int, eg)), list(map(int, ec))
    have = set(zip(g, c))
    acc = 0
    for _ in range(n):
        i, j = rnd.randrange(E), rnd.randrange(E)
        g1, c1, g2, c2 = g[i], c[i], g[j], c[j]
        if g1 == g2 or c1 == c2 or (g1, c2) in have or (g2, c1) in have:
            continue
        have.discard((g1, c1)); have.discard((g2, c2)); have.add((g1, c2)); have.add((g2, c1))
        c[i], c[j] = c2, c1
        acc += 1
    return acc


t = time.perf_counter(); acc = swaps_python(eg, ec, SWAPS); tp = time.perf_counter() - t
print(f"(a) pure Python              {tp:7.2f} s   accepted {acc:,}")

from numba import njit  # noqa: E402


@njit(cache=False)
def swaps_numba(eg, ec, G, C, n, seed):
    np.random.seed(seed)
    M = np.zeros((G, C), np.bool_)
    for k in range(len(eg)):
        M[eg[k], ec[k]] = True
    c = ec.copy()
    E = len(eg)
    acc = 0
    for _ in range(n):
        i, j = np.random.randint(E), np.random.randint(E)
        g1, c1, g2, c2 = eg[i], c[i], eg[j], c[j]
        if g1 == g2 or c1 == c2 or M[g1, c2] or M[g2, c1]:
            continue
        M[g1, c1] = False; M[g2, c2] = False; M[g1, c2] = True; M[g2, c1] = True
        c[i], c[j] = c2, c1
        acc += 1
    return acc


t = time.perf_counter(); swaps_numba(eg, ec, G, C, 10, 1); t_compile = time.perf_counter() - t
t = time.perf_counter(); acc = swaps_numba(eg, ec, G, C, SWAPS, 1); tn = time.perf_counter() - t
print(f"(a) numba (after {t_compile:.2f} s JIT) {tn:7.3f} s   accepted {acc:,}   -> {tp / tn:.0f}x vs pure Python")

# (b) RWR with EDVW: walk on genes through conditions. R[c, g] = |weight| of gene g in condition c.
rng = np.random.default_rng(0)
w = rng.lognormal(size=E)                          # stand-in for |log2FC| per incidence
R = sp.csr_matrix((w, (ec, eg)), shape=(C, G))      # condition -> gene weights (edge-dependent)
Wt = sp.csr_matrix((np.ones(E), (eg, ec)), shape=(G, C))
P_gc = sp.diags(1 / np.asarray(Wt.sum(1)).ravel()) @ Wt    # gene -> condition, uniform
P_cg = sp.diags(1 / np.asarray(R.sum(1)).ravel()) @ R      # condition -> gene, by weight
A1, A2 = P_gc.T.tocsr(), P_cg.T.tocsr()                     # P^T factorized: never form gene x gene
seeds = np.zeros((G, 200)); seeds[rng.choice(G, 200, replace=False), np.arange(200)] = 1
t = time.perf_counter()
p = seeds.copy()
for _ in range(100):
    p = 0.85 * (A2 @ (A1 @ p)) + 0.15 * seeds
tr = time.perf_counter() - t
print(f"(b) RWR scipy: 200 seeds x 100 iters  {tr:7.3f} s   col-sum check {p.sum(0).mean():.6f}")
