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

## Starting a session

1. `git pull` first. The repo is also worked on from a Fedora laptop clone, so `main` may have moved.
2. If `.venv/` is missing, create it:
   `uv venv .venv --python 3.15.2`, then `uv pip install --python .venv/bin/python -r requirements.txt`.
   If the Jupyter kernel is missing, register it:
   `.venv/bin/python -m ipykernel install --user --name feng2021 --display-name "feng2021 (.venv)"`.
3. `.venv/bin/python -m pytest -q tests` must give 19 passed (about 40 s) before changing anything.
4. Read "Current state" and "To do" below. The thesis context is in `../tesis-hipergrafos` and in
   `../hipergrafo-modelo-A`, both in Spanish.

## Working conventions

- **Language.** Everything in the repo is in English, because the authors read it, except
  `julia/`, `notebooks/results.ipynb`, `notebooks/mcmc_distancia.ipynb` and `presentacion/`, which are in Spanish (the notebook
  and the slides by the user's decision, 2026-11-30). The user writes in Spanish; answer in Spanish.
- **The slides** (`presentacion/`, beamer, ~25 min seminar for an audience that knows classical
  networks). Figures are vector PDFs: `.venv/bin/python presentacion/extraer_figuras.py` (~1 min)
  runs both notebooks in memory on the `feng2021` kernel with `InlineBackend.figure_formats =
  ['png', 'pdf']` (the `.ipynb` files are not touched), then `pdflatex presentacion.tex` twice inside
  `presentacion/` (no latexmk). Only the published Fig. 3 stays PNG (a raster from the paper).
  Slides carry almost no text; what to say goes in `\note[itemize]`, printed interleaved
  (`\setbeameroption{show notes}`). Re-extract after changing a notebook.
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
  changes. Its sha256 is in `results/run.json`. `--control thresholds` and `--control random` print
  the README's two controls (about 6 min each) and write nothing.
- **Step numbers** follow the README everywhere (run.py, the notebook, this file): 1 candidates,
  2 membership, 3 vertices (MILP), 4 exact sizes (flow LP); the verification has no number.
- **After any change to `src/` or `run.py`:**
  1. `.venv/bin/python run.py` (15–50 s), and the same with `--allow-interferon --out results/variants/with_interferon`;
  2. `.venv/bin/python -m pytest -q tests` (19 tests: 13 over both versions, two of which rebuild the hypergraphs from `data/`, and 6 for the GSEA).
  3. Check that the sha256 in `results/run.json` is unchanged, unless the change is meant to alter
     the result.
- **The notebook.** `notebooks/results.ipynb` reads only `results/` and `data/`. It is the source:
  edit its cells directly. There is no generator script.
  - To run it in the user's open JupyterLab, so the kernel stays alive for them, use
    `.venv/bin/python tools/run_notebook_in_jupyter.py notebooks/results.ipynb`.
  - JupyterLab must be started from this folder or a parent of it. Otherwise the server cannot see the
    file and the tool stops with that message.
  - With no server running, the tool's docstring gives the local `nbclient` command.
  - JupyterLab appends an empty cell when the last cell is run with Shift+Enter. Do not commit that:
    `git restore notebooks/results.ipynb`.
- **The Excel.** `python -m src.excel` rewrites `results/*.xlsx` with new bytes even when the values
  are equal (zip timestamps). Commit it only when the centrality or the hypergraph changed.

## Layout

| Path | Role |
|---|---|
| `run.py` | Steps 1–4 and the verification. Writes `results/` (except centrality and the Excel). |
| `presentacion/` | Beamer seminar, in Spanish: `presentacion.tex` (14 slides + 3 backup, notes interleaved) and `extraer_figuras.py` (vector PDFs from running the notebooks, keyed by a code fragment of each cell). `figuras/` and the PDF are git-ignored |
| `src/inputs.py` | Paper Excel, GEO tables, step 2's threshold margins `m = min(\|z\|/2, log p / log 0.05)` |
| `src/datahub.py` | Download the PNNL DataHub zips listed in `data/MANIFEST.txt` (sha256-checked) and parse them (`*_mRNA_DE_Test_Results.csv`) |
| `src/candidates.py` | Step 1: DataHub comparisons, plus GEO conditions with no counterpart (r ≤ 0.9); `label()` and `STUDY_ALIASES` (GSE106523 = IFNFB001) |
| `src/vertices.py` | Step 3: MILP. 179 vertices, min L1 to the Excel sizes, excluded studies, at most one of each `same_samples_pairs` pair, tie-break by the sum of margins |
| `src/exact_sizes.py` | Step 4: flow LP on genes with Excel size > 0. Exact sizes, fewest changes, degrees ±3 from the fit, Fig. 3b extremes 1–566 |
| `src/verify.py` | Verification: every checkable published number, and the Average fold change |
| `src/centrality.py`, `src/excel.py` | Average s-betweenness / s-closeness (and the two controls, and each s in `centrality_by_s.csv.gz`); the Excel in the paper's layout |
| `src/genesets.py`, `src/gsea.py` | GSEA target sets IR and PT (rebuilt exactly as Table 1; `data/genesets/`) and the weighted ES with permutation p-values → `results/gsea.csv` (~5 min per variant) |
| `data/` | Paper inputs, our GEO tables, 34 DataHub zips (about 0.9 GB, tracked); hashes in `MANIFEST.txt` |
| `results/` | All outputs, tracked; `results/variants/with_interferon/` is the variant that allows interferon-only studies |
| `notebooks/results.ipynb` | In Spanish, §0–§11: one figure per step, Figs. 2 and 3 redrawn with HyperNetX, centrality |
| `tools/run_notebook_in_jupyter.py` | Development helper: run the notebook on a kernel of the user's open JupyterLab |
| `julia/` | Review and benchmarks, in Spanish: Julia port vs Python, min-cost flow, Parquet. Read `julia/README.md` |
| `julia/distancia_hipergrafos.jl`, `notebooks/mcmc_distancia.ipynb` | RWR distance between hypergraphs under the configuration-model MCMC. Modes `cadena` (one 1 M-step chain, ~4 s), `abanico` (200 chains × 10,000 steps from H₀, MDS, ~17 s) and `grafo` (100 chains × 1000 steps, each node stored as its incidence diff vs H₀; `nx.Graph` of 10-NN + MST drawn with spring seed 42, ~10 s). Outputs in `julia/salidas/{mcmc,abanico,grafo}/`, git-ignored; the notebook regenerates them. Julia computes; the notebook plots |

## Current state

| | Result |
|---|---|
| Vertices | 179: 139 from DataHub, 34 SARS + 2 EIHH002 + 4 IM103-NS1trunc124 from GEO |
| Hyperedge sizes vs Excel | L1 3,160 at the thresholds; 0 after step 4, with exactly 3,160 changes (the minimum): 1,734 added and 1,303 removed to fit sizes, plus 123 forced removals of 93 genes with Excel size 0 (111 on GEO vertices, 105 of them SARS). Degree shift +3 / −14 (SM001 10^2 pfu 24 h) |
| Fitted, so not evidence | 7,782 hyperedges, 1,247 of size 1, 62,993 incidences, 179 vertices, degrees 1–566 |
| Independent checks | IFIT1∩USP18 103 (paper 103); 5.98 M pairs ("nearly 6 M"); 0.87% at s = 50 (< 1%); Pearson with CLR degree 0.256 (0.25); Fig. 3b histogram L1 30, as before fitting (26–32 with its edges moved by half a degree) |
| Average fold change sheet | Sum of squared errors 4.79 with GEO, 3.12 with PNNL (9,749 genes); Spearman 0.983 → 0.990; each of the 25 studies with PNNL counterparts lowers the error on its own |
| Centrality vs Excel | Spearman 0.995 (betweenness), 0.998 (closeness); top 20 shared 20/20 for both; top 6 by betweenness at the paper's exact ranks; ZZZ3 10th (paper 7th). Interferon variant: 0.9955 / 0.9983, same top 20 |
| GSEA (Figs. 4, 5) | Sets IR (GO 2019-12-09, regulates closure) and PT (Dyer 2008) = Table 1 exactly; ISG missing (interferome.org offline). Weighted ES (p = 1) on the paper's Excel reproduces Fig. 5 to ~0.02 except the CLR bars. Ours: betweenness 0.846 / 0.832 (paper 0.83 / 0.82), closeness 0.574 / 0.480 (0.58 / 0.48); Fig. 4 curves match (closeness s = 1: 0.243 / 0.136 vs 0.24 / 0.14) |
| Controls | `src.centrality --control`. At the thresholds (before step 4): 0.981 / 0.987, top 20 19 / 20, ZZZ3 ~3,700th. Exact sizes with random memberships (seed 0): 0.958 / 0.985, top 20 16 / 18. (The 0.963 / 0.975 once quoted was the thesis' hypergraph from our own GEO processing, not this one.) |
| Identifiability | ~10^87,000 hypergraphs on these 179 vertices share the sizes and vertex degrees; ~10^4,700 effective ones remain once the data are taken into account (Model A, β = 32). The published numbers do not identify the hypergraph; only the authors' list can. |

## Done

- [x] Reconstruction pipeline (`run.py`), reproducible in 15–50 s. Tests rebuild it incidence by
  incidence.
- [x] DataHub zips and GEO tables shipped, with sha256 and provenance.
- [x] Verification table, centrality (s = 1…50) and the Excel in the paper's layout with a
  *Comparison* sheet.
- [x] Figure notebook (13 figures, in Spanish) on the repo's `.venv` kernel. Clarity pass on
  2026-11-30: §2 says that 97% of the replaced log2FC cells are identical in both processings (so
  60% of genes tie in the Average fold change), §4 states the tie-break, §5 separates forced
  removals in the degree-change panel, labels no longer overlap points, and §9 types each check by name.
- [x] Interferon variant (`results/variants/with_interferon/`), with its centrality and Excel.
- [x] README for the authors, with eight open questions (below).
- [x] Julia vs Python review (`julia/`): do not port this repo; Julia only pays off for the thesis'
  loop-heavy kernels.
- [x] Pushed to GitHub.

## To do

### Before contacting the authors
- [ ] **License** for the code (data licenses are already cited) and a `CITATION.cff`.
- [x] **README table:** a *Kind* column marks which rows are fitted and which are independent
  (`julia/README.md`, finding 3).
- [ ] **Email the authors** (Emilie Purvine, PNNL) with the repo link and the open questions.

### Code review findings (`julia/README.md`, "Hallazgos")
- [x] **MILP ties** (resolved 2026-11-30, user chose the sum of margins). With the real candidates
  two sets reach L1 3,160 (rechecked after the fixes; no third one). They differ in one vertex,
  `EHUH001|PNNL|mucin_VS_mock_8h` or `WCB001|PNNL|WNVWT218A_VS_Mock_6d`, both of degree 1.
  `vertices.solve()` now runs a second MILP: L1 fixed at its minimum, maximize the sum of margins of
  each chosen vertex's incidences. It picks EHUH001 in both variants, which also agrees with the
  inferred log2FC table. Documented in the README (step 3 and question 1).
  - Centrality and both reconstructed Excels recomputed after this change (commit 7bc70a8): the
    numbers under "Current state" still hold (0.9954 / 0.9983, top 20 shared, top 6 exact, ZZZ3 10th).
- [x] **Gene symbols in six DataHub zips** (fixed in commit c2f1b32). IFNaCL001,
  IFNaIHH001, WCN002/3 and WGCN002/3 have no symbol column, and their `GeneName` is the long name.
  Only 1 compendium gene was read from each, so their 38 GEO conditions were dropped silently.
  `datahub.symbol_from_description()` now reads the symbol from `Description`; it is validated on the
  26 zips that have both: 95.8% equal, 4.1% none, 0.1% different.
- [x] **NaN in `candidates()`.** It uses `np.nanmax` and an explicit `else`, so a condition whose
  correlations are all NaN is kept as "no PNNL counterpart" instead of vanishing.
- [x] **Studies set aside before fitting** (`vertices.TECHNICAL_REPLICATES_ONLY`, `INTERFERON_ONLY`).
  - Technical-replicate-only studies are always excluded. Allowing them lets the MILP pick WCN002 8h
    and WGCN002 12h/8h, and breaks independent checks: IFIT1∩USP18 becomes 104 and the minimum degree 5.
  - Interferon without virus is **not settled by the paper**: Methods list only infections, but
    GSE106523 (IFN-treated fibroblasts) is among its GEO series and DataHub links IFNFB001 to it.
    The data do not settle it either (one vertex and 194 incidences change; Fig. 3b L1 30 vs 32).
    So there are two versions: `results/` (excluded) and `results/variants/with_interferon/`
    (`run.py --allow-interferon --out ...`). Both are covered by the tests. Question 6 to the authors.
- [x] **Fig. 3b minimum.** `exact_hypergraph()` raises an error if the lowest degree at the
  thresholds is not 1.
- [ ] **Speed, optional.**
  - Step 4 as a min-cost flow (OR-tools; 13× faster, identical result; adds a dependency).
  - Parquet next to the csv.gz (25× faster reads, bit-identical).
- [x] **`datahub.download()`** streams to disk and checks each zip's sha256 against `MANIFEST.txt`
  (`datahub.manifest()`, also used by the zips test). Tested with `file://` and with MCL002 from DataHub.
- [ ] **Tests.** Add cheap unit tests: margins at the threshold, `comparison_name`,
  `read_de_results` on a synthetic zip, `exact_sizes.solve` on a toy case, and the NaN case. Move
  `sys.path` handling to `pyproject.toml`.
- [x] **Review of 2026-11-30, findings 1, 3, 4, 5** (none changed either hypergraph; the MILP tie-break
  later did, to sha256 e95f557f… and 3dc08de5…):
  - 1: changes and degree shifts are now counted against the full hypergraph at the thresholds
    (`changes.csv` has a `reason`; `vertices.csv` has `forced_removals`; `run.json` has `changes_vs_thresholds`).
  - 3: `STUDY_ALIASES` maps GSE106523 to IFNFB001, so its interferon conditions are excluded with it.
  - 4: `same_samples_pairs()` forbids choosing two candidates with the same study, strain and time
    (GEO vs DataHub, or two GEO copies; never two DataHub comparisons). 14 pairs.
  - 5: IM101 NS1-124 explained in the README (other mice, no double counting); centrality docstring
    (closeness normalization follows HyperNetX 1.x); the zips test now fails on missing or unlisted
    zips; run time "15–50 s".
- [x] **Small inconsistencies.** The z-score docstring (and README step 2) now say "the compendium
  genes it measured"; `exact_sizes` raises errors instead of `assert`.
- [x] **Deep review of 2026-11-30 (second pass).** Every number in the README and here rechecked.
  Neither hypergraph changed (same sha256; centrality recomputed within 4e-14); only
  `verification.csv` did, in its Fig. 3b row.
  - Corrected numbers: forced removals on SARS 105 (was 102); the variants differ by 194
    incidences (204 was before the tie-break); AFC Spearman 0.983 (was 0.982) and 25 studies (was
    22); IM103's r by time.
  - Controls: 0.981 / 0.987 at the thresholds (the 0.963 / 0.975 quoted before was the thesis'
    GEO hypergraph); both now reproducible with `src.centrality --control`.
  - Fig. 3b: `inputs.fig3b()` used the raw digitized edges (1.3–566.3), which leave a degree-1
    vertex outside the histogram, so not even the paper's hypergraph could score 0. With 1–566
    the L1 is 30 before and after step 4 (it read 32 → 26), and 30 → 32 with interferon (was 32 → 28).
  - Fixed: `run.py --out` and `src.excel --results` outside the repo crashed at the last print.
    Step numbers unified with the README.
  - ZZZ3 pseudo-gene (question 5) rechecked on PNNL's probes: ~100 random unannotated probes give
    55 of 139 DataHub vertices (target 53) and |log2FC| 1.2; all of them give 127 and 3.1.
  - Not rechecked: the ~10^4,700 effective hypergraphs (Model A, in the archive). The ~10^87,000
    was: a Barvinok–Hartigan estimate gives 10^87,021.

### Science, optional, mostly for the thesis
- [x] **RWR distance under the configuration-model MCMC** (`julia/distancia_hipergrafos.jl`,
  `notebooks/mcmc_distancia.ipynb`, 2026-11-30). H₀ (no interferon) plateaus at d ≈ 0.019 from the chain after
  ~30,000 steps, ~3× the distance between two stationary samples (0.0065). The graph of hypergraphs (10-NN + MST) keeps
  D (Spearman 0.99 on shortest paths); no 2D drawing keeps local neighbours (trustworthiness ≈ 0.6).
- [ ] **Ensemble.** A degree- and size-preserving MCMC around the candidate, weighted by the
  margins. Check each sample with `src/verify.py`, and run centrality on a few, to put uncertainty
  intervals on the gene rankings.
- [ ] **CLR graph** (spline 3, 10 bins, MI ≥ 2) on the log2FC table, to fill the three CLR sheets.
  It is also an independent check of the 73 "silent" conditions in
  `data/geo/log2fc_table_composition.csv`.
- [ ] **Export per-incidence weights** (log2FC, q-value, margin) for hyperedge-dependent random walks.
- [ ] **Sensitivity of rankings:** at the thresholds vs fitted, and across alternative MILP optima.
- [x] **GSEA** (the paper's Figs. 4–5), 2026-11-30: `src/genesets.py`, `src/gsea.py`, §10b of the notebook.
- [ ] **ISG gene set**: retry interferome.org (offline 2026-11-30) or ask the authors (question 7). Adding
  `data/genesets/ISG.txt` is enough; `genesets.load()` and the tests pick it up.

### Questions only the authors can answer (also in the README)
1. The exact list of 179 conditions.
2. The processed SARS-CoV results (SCL005/6/8, SM001, SM012; "New uploads pending" on DataHub).
3. Which IM103 was used: GEO's VN1203-NS1trunc124, or DataHub's CA04 / VN1203 / PB2-627E.
4. EHUH001's two 0 h time courses (we follow DataHub and keep them separate).
5. The ZZZ3 row: 68 vs ~6. It is consistent with ~100 unannotated probes collapsed into the last
   symbol.
6. Whether interferon treatments without virus were vertices (we ship both versions).
7. The 1,071 ISGs (interferome.org was offline).
8. Whether the CLR sheets and the CLR bars of Figs. 4–5 come from the same CLR graph (the sheets do not reproduce the bars).
