"""Exact hyperedge sizes with the fewest changes, keeping vertex degrees and Fig. 3b's extremes.

With the 179 vertices fixed, the hypergraph at the paper's thresholds (X0) still differs from
the Excel sizes for 27% of the genes the Excel gives a size > 0, 91% of them by 1-2 conditions
(ZZZ3, 6 against 68, is the outlier; README question 5). We pick the hypergraph Y
closest to X0 that has every size exactly, as a min-cost flow (totally unimodular, so the LP
optimum is integral):

    min  sum_cells cost * |y - x0|  +  lam * sum_c phi(D_c(Y) - target_c)
    s.t. sum_c y_gc = size_g (Excel), 0 <= y <= 1, y = 0 where the gene was not measured

- cost = 1 + |m - 1|: among equally many changes, prefer incidences next to the thresholds.
- phi is convex piecewise linear (the j-th unit of deviation at a vertex costs j), so vertex
  degrees stay within a few units of X0 instead of piling the net change on a few vertices.
- target = degrees of X0 capped at 566; no vertex may exceed 566, and the minimum-degree
  vertex keeps degree 1: Fig. 3b's histogram spans exactly 1..566.
"""

import numpy as np
from scipy import sparse
from scipy.optimize import linprog

ALPHA = 1.0
LAMBDA = 0.25
UNITS = 60           # slack units per vertex and side
MAX_DEGREE = 566     # Fig. 3b


def solve(m: np.ndarray, k: np.ndarray, lam: float = LAMBDA, fixed=(), target=None, ceiling=None) -> np.ndarray:
    """m: margins (genes x vertices, -inf = not measured); k: sizes. Returns Y (bool)."""
    G, n = m.shape
    J = UNITS
    x0 = m >= 1
    g_idx, c_idx = np.nonzero(np.isfinite(m))
    N = len(g_idx)
    cost = 1 + ALPHA * np.abs(m[g_idx, c_idx] - 1)
    sign = np.where(x0[g_idx, c_idx], -1.0, 1.0)           # removing an X0 incidence costs (1 - y)
    steps = np.tile(np.arange(1, J + 1, dtype=float), n)
    c = np.r_[sign * cost, lam * steps, lam * steps]
    rows = sparse.csr_matrix((np.ones(N), (g_idx, np.arange(N))), shape=(G, N))
    cols = sparse.csr_matrix((np.ones(N), (c_idx, np.arange(N))), shape=(n, N))
    H = sparse.csr_matrix((np.ones(n * J), (np.repeat(np.arange(n), J), np.arange(n * J))), shape=(n, n * J))
    A_eq = sparse.vstack([sparse.hstack([rows, sparse.csr_matrix((G, 2 * n * J))]),
                          sparse.hstack([cols, -H, H])]).tocsr()   # degree = target + excess - deficit
    tgt = x0.sum(0) if target is None else target
    b_eq = np.r_[k, tgt]
    upper = np.ones(N + 2 * n * J)
    if ceiling is not None:
        for v in range(n):
            free = int(max(0, min(J, ceiling - tgt[v])))
            upper[N + v * J + free: N + (v + 1) * J] = 0
    for v in fixed:
        upper[N + v * J: N + (v + 1) * J] = 0
        upper[N + n * J + v * J: N + n * J + (v + 1) * J] = 0
    res = linprog(c, A_eq=A_eq, b_eq=b_eq, bounds=np.c_[np.zeros(len(upper)), upper], method="highs")
    if res.status != 0:
        raise RuntimeError(f"exact-sizes LP failed: {res.message}")
    y = res.x[:N]
    if np.abs(y - np.rint(y)).max() > 1e-6:
        raise RuntimeError("exact-sizes LP solution is not integral")
    Y = np.zeros((G, n), bool)
    Y[g_idx, c_idx] = y > 0.5
    return Y


def exact_hypergraph(m: np.ndarray, k: np.ndarray) -> tuple[np.ndarray, dict]:
    """m, k for the genes with size > 0 and the 179 vertices."""
    x0 = m >= 1
    D0 = x0.sum(0)
    target = np.minimum(D0, MAX_DEGREE)
    i_min, i_max = int(np.argmin(D0)), int(np.argmax(D0))
    if D0[i_min] != 1:
        raise ValueError(f"the lowest vertex degree at the thresholds is {D0[i_min]}, but Fig. 3b starts at 1")
    Y = solve(m, k, fixed=(i_min, i_max), target=target, ceiling=MAX_DEGREE)
    if (Y.sum(1) != k).any():
        raise RuntimeError("the exact-sizes hypergraph does not have every Excel size")
    added, removed = Y & ~x0, ~Y & x0
    return Y, {"changes_vs_thresholds": int(added.sum() + removed.sum()), "added": int(added.sum()),
               "removed": int(removed.sum()), "added_with_margin_below_0.5": int((added & (m < 0.5)).sum()),
               "max_vertex_degree_shift": int(np.abs(Y.sum(0) - D0).max())}
