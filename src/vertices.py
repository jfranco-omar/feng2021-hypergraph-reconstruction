"""Which 179 conditions are the vertices: an integer program against the Excel hyperedge sizes.

The paper publishes each gene's hyperedge size but not the conditions. Whether a condition
contains a gene does not depend on the other conditions, so a gene's size is linear in the
selection: size = B x, with B the (gene x candidate) incidence at the paper's thresholds and
x in {0, 1}. We solve

    min  sum_g |(B x)_g - size_g|
    s.t. sum x = 179                         (the paper's vertex count, also Fig. 3b)
         at most one of the two platform copies of each IM103 condition
         (GEO deposited the same IM103 mouse samples twice, GSE65575 and GSE72008)

with scipy.optimize.milp (HiGHS). Absolute values use two slacks per gene.
"""

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, milp

N_VERTICES = 179

# Studies that cannot be vertices, fixed by biology before looking at the fit:
# - interferon treatments without virus (the paper's conditions are infections);
# - studies whose replicates are technical only (one culture hybridized several times, per the
#   GEO source_name), so their p-values do not measure the effect of the virus.
EXCLUDED_STUDIES = {"IFNa", "IFNaCL001", "IFNaIHH001", "IFNFB001",
                    "WCN002", "WCN003", "WGCN002", "WGCN003"}


def solve(B: sparse.csr_matrix, k: np.ndarray, at_most_one: list[list[int]], total: int,
          time_limit: float = 300) -> tuple[np.ndarray, str]:
    G, n = B.shape
    A = [sparse.hstack([B, -sparse.eye(G), sparse.eye(G)])]
    lo, hi = [k.astype(float)], [k.astype(float)]
    for group in at_most_one:
        row = np.zeros(n + 2 * G)
        row[group] = 1
        A.append(sparse.csr_matrix(row)); lo.append([0]); hi.append([1])
    row = np.r_[np.ones(n), np.zeros(2 * G)]
    A.append(sparse.csr_matrix(row)); lo.append([total]); hi.append([total])
    res = milp(c=np.r_[np.zeros(n), np.ones(2 * G)],
               constraints=LinearConstraint(sparse.vstack(A).tocsr(), np.concatenate(lo), np.concatenate(hi)),
               integrality=np.r_[np.ones(n), np.zeros(2 * G)],
               bounds=Bounds(0, np.r_[np.ones(n), np.full(2 * G, np.inf)]),
               options={"time_limit": time_limit})
    if res.x is None:
        raise SystemExit(f"MILP found no solution: {res.message}")
    return res.x[:n] > 0.5, ("optimal" if res.status == 0 else res.message)


def select(m: pd.DataFrame, sizes: pd.Series) -> tuple[list[str], dict]:
    """m: margins, genes x candidates. Returns the chosen conditions (in candidate order)."""
    B_full = m >= 1
    conds = [c for c in m.columns if B_full[c].any() and c.split("|")[0].split("@")[0] not in EXCLUDED_STUDIES]
    rows = B_full[conds].any(axis=1) | (sizes > 0)
    B = sparse.csr_matrix(B_full.loc[rows, conds].to_numpy().astype(float))
    k = sizes[rows].to_numpy()
    s = pd.Series(conds)
    im = s[s.str.startswith("IM103@")]
    groups = [list(g.index) for _, g in im.groupby(im.str.replace(r"@GSE\d+", "", regex=True)) if len(g) > 1]
    x, status = solve(B, k, groups, N_VERTICES)
    chosen = [c for c, e in zip(conds, x) if e]
    return chosen, {"status": status, "candidates_with_genes": len(conds),
                    "L1_at_thresholds": int(np.abs(B @ x - k).sum())}
