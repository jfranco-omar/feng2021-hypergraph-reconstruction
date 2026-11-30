"""Which 179 conditions are the vertices: an integer program against the Excel hyperedge sizes.

The paper publishes each gene's hyperedge size but not the conditions. Whether a condition
contains a gene does not depend on the other conditions, so a gene's size is linear in the
selection: size = B x, with B the (gene x candidate) incidence at the paper's thresholds and
x in {0, 1}. We solve

    min  sum_g |(B x)_g - size_g|
    s.t. sum x = 179                         (the paper's vertex count, also Fig. 3b)
         x_a + x_b <= 1 for every pair (a, b) that shares samples (same_samples_pairs): a GEO
         condition and a DataHub comparison, or two GEO copies of one condition (IM103 is in
         GSE65575 and GSE72008), with the same study, strain and time

with scipy.optimize.milp (HiGHS). Absolute values use two slacks per gene.

Tie-break. With the real candidates two sets reach the same minimum L1 (3,160); they differ in
one vertex, WCB001|PNNL|WNVWT218A_VS_Mock_6d or EHUH001|PNNL|mucin_VS_mock_8h. A second MILP
keeps L1 at its minimum and maximizes the strength of the chosen vertices: the sum, over each
vertex's incidences at the thresholds, of their margin m (how far past the thresholds they are).
This uses only the data and makes the result independent of the solver version.
"""

from itertools import combinations

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, milp

from .candidates import label, our_study, same_study

N_VERTICES = 179

# Studies that cannot be vertices, decided before looking at the fit.
# - Technical replicates only: one culture hybridized several times (GEO source_name), so their
#   p-values measure array noise, not the virus. Allowing them breaks independent checks
#   (IFIT1 ∩ USP18 becomes 104 and the lowest vertex degree 5, against 103 and 1 in the paper).
TECHNICAL_REPLICATES_ONLY = {"WCN002", "WCN003", "WGCN002", "WGCN003"}
# - Interferon treatments without virus. The paper does not settle whether they are vertices: its
#   Methods list only infection conditions, but its GEO list includes GSE106523 (IFN-treated
#   fibroblasts) and DataHub links IFNFB001 to the paper. Excluded in results/; allowed in
#   results/variants/with_interferon/ (python run.py --allow-interferon).
INTERFERON_ONLY = {"IFNa", "IFNaCL001", "IFNaIHH001", "IFNFB001"}
EXCLUDED_STUDIES = TECHNICAL_REPLICATES_ONLY | INTERFERON_ONLY


def solve(B: sparse.csr_matrix, k: np.ndarray, at_most_one: list[list[int]], total: int,
          strength: np.ndarray | None = None, time_limit: float = 300) -> tuple[np.ndarray, str]:
    """Stage 1: minimum L1. Stage 2 (if `strength` is given): among the sets with that L1, the one
    with the largest total strength. Without stage 2 the solver breaks ties arbitrarily, and
    different scipy/HiGHS versions pick different optima (the real candidates have two)."""
    G, n = B.shape
    A = [sparse.hstack([B, -sparse.eye(G), sparse.eye(G)])]
    lo, hi = [k.astype(float)], [k.astype(float)]
    for group in at_most_one:
        row = np.zeros(n + 2 * G)
        row[group] = 1
        A.append(sparse.csr_matrix(row)); lo.append([0]); hi.append([1])
    row = np.r_[np.ones(n), np.zeros(2 * G)]
    A.append(sparse.csr_matrix(row)); lo.append([total]); hi.append([total])
    l1 = np.r_[np.zeros(n), np.ones(2 * G)]

    def run(c, A, lo, hi):
        res = milp(c=c, constraints=LinearConstraint(sparse.vstack(A).tocsr(), np.concatenate(lo), np.concatenate(hi)),
                   integrality=np.r_[np.ones(n), np.zeros(2 * G)],
                   bounds=Bounds(0, np.r_[np.ones(n), np.full(2 * G, np.inf)]),
                   options={"time_limit": time_limit})
        if res.x is None:
            raise SystemExit(f"MILP found no solution: {res.message}")
        return res

    res = run(l1, A, lo, hi)
    status = "optimal" if res.status == 0 else res.message
    if strength is not None:
        best = round(res.fun)                                # L1 is an integer
        res = run(np.r_[-strength, np.zeros(2 * G)], A + [sparse.csr_matrix(l1)], lo + [[0]], hi + [[best]])
        status += "; tie-break optimal" if res.status == 0 else f"; tie-break: {res.message}"
    return res.x[:n] > 0.5, status


def same_samples_pairs(conds: list[str]) -> list[tuple[int, int]]:
    """Index pairs of candidates that measure the same samples: equal (study, strain, time) labels,
    with at least one GEO member. Two DataHub comparisons are never paired: EHUH001's mucin 0h and
    00h share a label but are different time courses (TC1 and TC2), both legitimate."""
    labels = [label(c) for c in conds]
    geo = [c.split("|")[1] != "PNNL" for c in conds]
    pairs = []
    for i, j in combinations(range(len(conds)), 2):
        a, b = labels[i], labels[j]
        if a is None or b is None or not (geo[i] or geo[j]) or a[1:] != b[1:]:
            continue
        if not (same_study(a[0], b[0]) or same_study(b[0], a[0])):
            continue
        if geo[i] and geo[j] and conds[i].split("|")[0] == conds[j].split("|")[0]:
            continue                       # two GEO conditions are paired only across GSE copies
        pairs.append((i, j))
    return pairs


def select(m: pd.DataFrame, sizes: pd.Series, excluded: set[str] = EXCLUDED_STUDIES) -> tuple[list[str], dict]:
    """m: margins, genes x candidates. Returns the chosen conditions (in candidate order)."""
    B_full = m >= 1
    conds = [c for c in m.columns if B_full[c].any() and our_study(c) not in excluded]
    rows = B_full[conds].any(axis=1) | (sizes > 0)
    B = sparse.csr_matrix(B_full.loc[rows, conds].to_numpy().astype(float))
    k = sizes[rows].to_numpy()
    pairs = same_samples_pairs(conds)
    strength = m.loc[rows, conds].where(B_full.loc[rows, conds], 0).sum().to_numpy()   # sum of margins of its incidences
    x, status = solve(B, k, [list(p) for p in pairs], N_VERTICES, strength)
    chosen = [c for c, e in zip(conds, x) if e]
    return chosen, {"status": status, "candidates_with_genes": len(conds), "same_samples_pairs": len(pairs),
                    "L1_at_thresholds": int(np.abs(B @ x - k).sum())}
