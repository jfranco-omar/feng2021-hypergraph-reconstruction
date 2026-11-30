# CLAUDE.md

Guide for working on this repository: what it is, how to work in it, what is done and what is
left. Last reviewed 2026-11-30.

## What this repository is

A public, English-language reconstruction of the gene × condition hypergraph of Feng et al.,
*BMC Bioinformatics* 22:287 (2021). It is meant for the paper's authors (PNNL). The paper publishes
each gene's hyperedge size (Additional file 1) but not its 179 conditions. We rebuild the hypergraph
from PNNL's own DataHub differential-expression results, plus our GEO processing where DataHub has
none. Then we check the result against every number the paper publishes. Start with `README.md`.

It grew out of a master's thesis. Two sibling folders, outside this repo, give context:
- `../tesis-hipergrafos`: the thesis repo, in Spanish. Our GEO processing in `data/geo/` comes from
  its commit 3908060.
- `../hipergrafo-modelo-A`: the exploration archive, in Spanish. It has:
  - the "Model A" sampler and the β sweeps;
  - the DataHub matching and the BV-BRC SARS test;
  - the ZZZ3 analysis and the label review against GEO metadata.

Only its final path was ported here.

## Working conventions

- **Language.** Everything in the repo is in English, because the authors read it. The user writes
  in Spanish; answer in Spanish.
- **Environment.**
  - `.venv` was made with uv: Python 3.15.2, `requirements.txt`.
  - The Jupyter kernel is `feng2021 (.venv)`.
  - pandas must stay < 3, because HyperNetX 2.4 needs it.
- **Commands for the user.** One command per line, no `#` comments, no `\` continuations: the user
  pastes whole blocks into zsh.
- **Git.** Do not commit or push unless asked. The user pushes over SSH
  (`git@github.com:jfranco-omar/...`).
- **Centrality is slow.** `python -m src.centrality` takes about 6 min, mostly s = 1 and 2. Do not
  run it unless the user asks. Rerun it, and `python -m src.excel`, only if `results/hypergraph.csv`
  changes. Its sha256 is in `results/run.json`.
- **After any change to `src/` or `run.py`:**
  1. `.venv/bin/python run.py` (about 15 s);
  2. `.venv/bin/python -m pytest -q tests` (6 tests; one rebuilds the hypergraph from `data/`).
  3. Check that the sha256 in `results/run.json` is unchanged, unless the change is meant to alter
     the result.
- **The notebook.** `notebooks/results.ipynb` reads only `results/` and `data/`. When the user has
  JupyterLab open on port 8888, run it on a kernel of that server, through its REST/websocket API,
  so the session stays alive for them.

## Layout

| Path | Role |
|---|---|
| `run.py` | Steps 1–4 below. Writes `results/` (except centrality and the Excel). |
| `src/inputs.py` | Paper Excel, GEO tables, threshold margins `m = min(\|z\|/2, log p / log 0.05)` |
| `src/datahub.py` | Download and parse the PNNL DataHub zips (`*_mRNA_DE_Test_Results.csv`) |
| `src/candidates.py` | Step 1: DataHub comparisons, plus GEO conditions with no counterpart (r ≤ 0.9) |
| `src/vertices.py` | Step 2: MILP. 179 vertices, at most one IM103 platform copy, min L1 to the Excel sizes |
| `src/exact_sizes.py` | Step 3: flow LP. Exact sizes, fewest changes, degrees ±3, Fig. 3b extremes 1–566 |
| `src/verify.py` | Step 4: every checkable published number, and the Average fold change |
| `src/centrality.py`, `src/excel.py` | Average s-betweenness / s-closeness; the Excel in the paper's layout |
| `data/` | Paper inputs, our GEO tables, 34 DataHub zips (about 0.9 GB, tracked); hashes in `MANIFEST.txt` |
| `results/` | All outputs, tracked |
| `notebooks/results.ipynb` | One figure per step, Fig. 3 redrawn with HyperNetX, centrality |
| `julia/` | Review and benchmarks, in Spanish: Julia port vs Python, min-cost flow, Parquet. Read `julia/README.md` |

## Current state

| | Result |
|---|---|
| Vertices | 179: 139 from DataHub, 34 SARS + 2 EIHH002 + 4 IM103-NS1trunc124 from GEO |
| Hyperedge sizes vs Excel | L1 3,160 at the thresholds; 0 after step 3 (3,037 changed incidences out of 62,993) |
| Fitted, so not evidence | 7,782 hyperedges, 1,247 of size 1, 62,993 incidences, 179 vertices, degrees 1–566 |
| Independent checks | IFIT1∩USP18 103 (paper 103); 5.98 M pairs ("nearly 6 M"); 0.87% at s = 50 (< 1%); Pearson with CLR degree 0.256 (0.25); Fig. 3b histogram L1 26 |
| Average fold change sheet | Sum of squared errors 4.79 with GEO, 3.12 with PNNL (9,749 genes); every one of the 22 studies improves |
| Centrality vs Excel | Spearman 0.995 (betweenness), 0.998 (closeness); top 20 shared 20/20 for both; top 6 by betweenness at the paper's exact ranks; ZZZ3 10th (paper 7th) |
| Controls | At the thresholds: 0.963 / 0.975. Exact sizes with random memberships: 0.959 / 0.985 |
| Identifiability | ~10^87,000 hypergraphs on these 179 vertices share the sizes and vertex degrees; ~10^4,700 effective ones remain once the data are taken into account (Model A, β = 32). The published numbers do not identify the hypergraph; only the authors' list can. |

## Done

- [x] Reconstruction pipeline (`run.py`), reproducible in about 15 s. Tests rebuild it incidence by
  incidence.
- [x] DataHub zips and GEO tables shipped, with sha256 and provenance.
- [x] Verification table, centrality (s = 1…50) and the Excel in the paper's layout with a
  *Comparison* sheet.
- [x] Figure notebook (7 figures) on the repo's `.venv` kernel.
- [x] README for the authors, with five open questions (below).
- [x] Julia vs Python review (`julia/`): do not port this repo; Julia only pays off for the thesis'
  loop-heavy kernels.
- [x] Pushed to GitHub.

## To do

### Before contacting the authors
- [ ] **License** for the code (data licenses are already cited) and a `CITATION.cff`.
- [ ] **README table:** mark which rows are fitted and which are independent (review finding 3,
  below).
- [ ] **Email the authors** (Emilie Purvine, PNNL) with the repo link and the open questions.

### Code review findings (`julia/README.md`, "Hallazgos")
- [ ] **MILP ties.** With the real DataHub candidates (checked on the laptop, 2026-11-30) the vertex MILP
  has exactly two optimal sets with L1 3,160. They differ in one vertex:
  `WCB001|PNNL|WNVWT218A_VS_Mock_6d` (ours) or `EHUH001|PNNL|mucin_VS_mock_8h`. So far both machines
  pick the same one. Options:
  - a lexicographic tie-break (e.g. prefer DataHub, or the sum of margins);
  - report the vertices common to all optima;
  - make `test_pipeline_rebuilds_the_same_hypergraph` also accept an equal objective, since another
    scipy/HiGHS version may break ties differently.
- [x] **Gene symbols in six DataHub zips** (fixed on branch `fix-datahub-symbols`). IFNaCL001,
  IFNaIHH001, WCN002/3 and WGCN002/3 have no symbol column, and their `GeneName` is the long name.
  Only 1 compendium gene was read from each, so their 38 GEO conditions were dropped silently.
  `datahub.symbol_from_description()` now reads the symbol from `Description`; it is validated on the
  26 zips that have both: 95.8% equal, 4.1% none, 0.1% different.
- [x] **NaN in `candidates()`.** It uses `np.nanmax` and an explicit `else`, so a condition whose
  correlations are all NaN is kept as "no PNNL counterpart" instead of vanishing.
- [x] **Studies excluded by rule** (`vertices.EXCLUDED_STUDIES`): interferon without virus and
  technical-replicate-only studies. Without the rule, the fixed reading lets the MILP pick
  IFNaIHH001 IFN 18h, WCN002 8h and WGCN002 12h. L1 improves 3,160 → 3,140, but IFIT1∩USP18 becomes
  104 and the minimum degree 5. With the rule the hypergraph is identical to before (sha256 b2170432…).
- [x] **Fig. 3b minimum.** `exact_hypergraph()` raises an error if the lowest degree at the
  thresholds is not 1.
- [ ] **Speed, optional.**
  - Step 3 as a min-cost flow (OR-tools; 13× faster, identical result; adds a dependency).
  - Parquet next to the csv.gz (25× faster reads, bit-identical).
- [ ] **`datahub.download()`.** Stream to disk (`shutil.copyfileobj`) and check each zip's sha256
  against `MANIFEST.txt` while downloading.
- [ ] **Tests.** Add cheap unit tests: margins at the threshold, `comparison_name`,
  `read_de_results` on a synthetic zip, `exact_sizes.solve` on a toy case, and the NaN case. Move
  `sys.path` handling to `pyproject.toml`.
- [ ] **Small inconsistencies.**
  - The `run.py` docstring says "about one minute"; the README says about 15 s.
  - The `inputs.py` docstring says z uses all 9,760 genes; in PNNL conditions it uses only the
    measured ones.
  - Validation through `assert` disappears under `python -O`.

### Science, optional, mostly for the thesis
- [ ] **Ensemble.** A degree- and size-preserving MCMC around the candidate, weighted by the
  margins. Check each sample with `src/verify.py`, and run centrality on a few, to put uncertainty
  intervals on the gene rankings.
- [ ] **CLR graph** (spline 3, 10 bins, MI ≥ 2) on the log2FC table, to fill the three CLR sheets.
  It is also an independent check of the 73 "silent" conditions in
  `data/geo/log2fc_table_composition.csv`.
- [ ] **Export per-incidence weights** (log2FC, q-value, margin) for hyperedge-dependent random walks.
- [ ] **Sensitivity of rankings:** at the thresholds vs fitted, and across alternative MILP optima.
- [ ] **GSEA** (the paper's Figs. 4–5). Out of scope so far.

### Questions only the authors can answer (also in the README)
1. The exact list of 179 conditions.
2. The processed SARS-CoV results (SCL005/6/8, SM001, SM012; "New uploads pending" on DataHub).
3. Which IM103 was used: GEO's VN1203-NS1trunc124, or DataHub's CA04 / VN1203 / PB2-627E.
4. EHUH001's two 0 h time courses (we follow DataHub and keep them separate).
5. The ZZZ3 row: 68 vs ~6. It is consistent with ~100 unannotated probes collapsed into the last
   symbol.
