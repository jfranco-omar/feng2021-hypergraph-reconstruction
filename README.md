# Reconstructing the hypergraph of Feng et al. (2021)

This repository rebuilds, from public data, the gene × condition hypergraph of

> Feng S, Heath E, Jefferson B, … Purvine E. *Hypergraph models of biological networks to identify
> genes critical to pathogenic viral response.* BMC Bioinformatics 22:287 (2021).
> https://doi.org/10.1186/s12859-021-04197-2

The paper publishes each gene's hyperedge size (Additional file 1), but not the 179 conditions or
which conditions each gene contains. We combined PNNL's own differential-expression results (PNNL
DataHub, Omics-LHV) with our processing of the GEO series that DataHub lacks. The result,
`results/hypergraph.csv`, matches every published number we can check, exactly or closely.

It was built for a master's thesis. We would be grateful if the authors could confirm it or
correct it. The questions that only the authors can answer are at the end.

## The result

| Check | Kind² | Published | Before fitting sizes¹ | **This hypergraph** |
|---|---|---|---|---|
| Hyperedge sizes, L1 distance to the Excel | fitted | 0 | 3,160 | **0** |
| Hyperedges / genes of size 1 / incidences | fitted | 7,782 / 1,247 / 62,993 | 7,768 / 1,240 / 62,685 | **7,782 / 1,247 / 62,993** |
| IFIT1 ∩ USP18 (p. 7) | independent | 103 | 102 | **103** |
| Pairs of genes that intersect (p. 8) | independent | "nearly 6 million" | 5.96 M | **5.98 M** |
| Genes sharing ≥ 50 conditions with another | independent | "< 1%" | 0.90% | **0.87%** |
| Pearson(# intersecting genes, CLR degree) (p. 8) | independent | 0.25 | 0.250 | **0.256** |
| Vertices; min / max vertex degree (Fig. 3b) | fitted | 179; 1 / 566 | 179; 1 / 567 | **179; 1 / 566** |
| Fig. 3b histogram, L1 to the digitized bars³ | independent shape | 0 | 30 | **30** |

¹ The same 179 vertices with the paper's thresholds applied as stated (|z| ≥ 2 and adjusted
p < 0.05), before step 4 below.

² *Fitted* rows hold by construction: steps 3–4 impose the sizes, the vertex count and Fig. 3b's
extremes, so matching them proves nothing. *Independent* rows were never used to build the
hypergraph, so matching them is evidence; Fig. 3b's histogram counts only for its shape between
the imposed extremes. One caveat: IFIT1 ∩ USP18 and the lowest vertex degree were among the
reasons to exclude technical-replicate studies (step 3).

³ Twenty equal bins from degree 1 to 566, as the figure implies. The digitized edges are only
known to about half a degree, and moving them that much gives 26–32 for this hypergraph and
28–32 before fitting: fitting the sizes leaves the histogram's shape about as close as it was.

**Three independent checks** (none was used to build the hypergraph):

- **Average fold change sheet.** It depends on neither the thresholds nor the vertices. With PNNL's
  log2FC instead of ours, the sum of squared errors drops from 4.79 to 3.12 and Spearman rises from
  0.983 to 0.990 (9,749 genes). Each of the 25 studies with PNNL counterparts lowers the error on
  its own. Our reading is that the paper used PNNL's processing.
- **Hypergraph centrality sheets** (average s-betweenness and harmonic s-closeness, s = 1…50,
  `results/centrality.csv`). Spearman against the Excel is **0.995** (betweenness) and **0.998**
  (closeness), and the paper's top 20 is our top 20 for both. The top six genes by betweenness (ATF3,
  IFIT1, USP18, IFIT2, RSAD2, IL6) have exactly the paper's ranks. Two controls
  (`python -m src.centrality --control thresholds` or `random`) show that both the data and the
  exact sizes matter: the hypergraph at the thresholds, before step 4, gives 0.981 and 0.987, and
  one with the exact sizes but random memberships gives 0.958 and 0.985.
  The interferon variant (step 3) gives 0.995 and 0.998 too, with the same top 20: that choice does
  not change the rankings.
- **GSEA (Figs. 4 and 5)**, `python -m src.gsea` → `results/gsea.csv`. Two of the three target gene
  sets are rebuilt exactly as in Table 1, within the 9,760 compendium genes (`src/genesets.py`,
  `data/genesets/`): IR, GO:0006955 with AmiGO's regulates closure in the GO release of 2019-12-09
  (1,202 genes, 297 shared with PT; today's GO gives 956), and PT, the human proteins of Dyer et al.
  (2008) from the authors' archived supplementary site (906 genes). The weighted enrichment score
  (p = 1) on each sheet's gene list reproduces Fig. 5 from the paper's own Excel to about 0.02 for
  betweenness, closeness, hyperedge size and Average fold change; the unweighted one gives 0.1–0.2.
  On our hypergraph, betweenness gives ES 0.846 (IR) and 0.832 (PT) against the paper's 0.83 and
  0.82, and closeness 0.574 and 0.480 against 0.58 and 0.48. Fig. 4 is reproduced too: at s = 1,
  closeness gives 0.243 / 0.136 (paper ≈ 0.24 / 0.14), and betweenness reaches its plateau by
  s ≈ 15–20, as the paper says. (Hyperedge size equals the Excel's by construction, so its bar is
  not evidence.) Two gaps remain: ISG (question 7) and the CLR bars (question 8).

## How it is built

1. **Candidate conditions** (`src/candidates.py`): every virus-vs-time-matched-mock comparison in
   the DataHub zips of 33 studies (`*_mRNA_DE_Test_Results.csv`; log2FC and q-value per probe).
   For each comparison and gene we keep the probe with the smallest q-value. Our GEO conditions
   enter only where DataHub has no counterpart (log2FC correlation ≤ 0.9).
2. **Membership** as in the paper's Methods: z-score of log2FC within each condition over the
   compendium genes it measured (9,751 to 9,760 of the 9,760); a gene is in a condition when
   |z| ≥ 2 and q < 0.05.
3. **The 179 vertices** (`src/vertices.py`): an integer program that chooses the conditions whose
   hyperedge sizes best match the Excel (L1), with exactly 179 vertices and never two candidates
   that measure the same samples: a GEO condition and a DataHub comparison, or two GEO copies, with
   the same study, strain and time (`same_samples_pairs`; 14 pairs among the eligible candidates).
   Two kinds of study are set aside before any fitting:
   - **Technical replicates only** (WCN002/3, WGCN002/3): one culture hybridized several times, so
     their p-values measure array noise, not the virus. Allowing them improves the fit slightly (L1
     3,141 instead of 3,160), but IFIT1 ∩ USP18 becomes 104 and the lowest vertex degree 5, against
     103 and 1 in the paper. They are always excluded.
   - **Interferon treatments without virus** (IFNa*, IFNFB001). The paper does not settle this. Its
     Methods list only infection conditions, but its GEO list includes GSE106523 (IFN-treated
     fibroblasts), and DataHub links IFNFB001 to the paper. The data do not settle it either.
     Allowing them swaps one vertex (`IM103|PNNL|VN1203_VS_Mock_1d` out, `IFNaIHH001|PNNL|IFN_18h` in)
     and changes 194 incidences (0.3%), with L1 3,155 instead of 3,160; the independent checks barely
     move (Fig. 3b's histogram: L1 32 instead of 30). `results/` excludes them;
     `results/variants/with_interferon/` is the same pipeline allowing them. GSE106523, titled
     "MMVE001" in GEO, holds IFNFB001's interferon-treated fibroblasts (r 0.998–0.999 with its
     DataHub comparisons), and is treated as IFNFB001.

   **A tie.** Two sets of 179 reach the minimum L1 of 3,160, and no third one does. They differ in
   one vertex, `EHUH001|PNNL|mucin_VS_mock_8h` or `WCB001|PNNL|WNVWT218A_VS_Mock_6d`, both of
   degree 1. A second integer program keeps L1 at its minimum and picks the set whose incidences
   lie furthest past the thresholds (largest sum of margins). That is the EHUH001 set, in both
   versions. Without this step the choice depended on the scipy/HiGHS version.
4. **Exact sizes** (`src/exact_sizes.py`): the hypergraph closest to step 2's that has every
   Excel size exactly. It is a min-cost flow with an integral LP solution, and its constraints are:
   - fewest changes: 3,160, which is the L1 distance at the thresholds, so no hypergraph with these
     vertices can need fewer. 3,037 fit the sizes of genes the Excel lists (1,734 added, 1,303
     removed). The other 123 are forced: they are incidences of 93 genes that the Excel gives size 0.
     Nearly all changes are next to a threshold (the forced ones have a mean margin of 1.14);
   - vertex degrees kept within ±3 by the fit. With the forced removals, a vertex can lose up to 14
     (`SM001|SARS@10^2pfu|24h`). 111 of the 123 forced removals fall on vertices from our GEO
     processing, 105 of them on SARS (question 2);
   - degrees between 1 and 566, as in Fig. 3b.

   `results/changes.csv` lists every change, with its reason and margin.

Of the 179 vertices, 139 come from PNNL DataHub and 40 from our GEO processing:
- 34 from the SARS-CoV studies, which are not on DataHub;
- 2 from EIHH002, also not on DataHub;
- 4 from the IM103 VN1203-NS1trunc124 mutant, which the DataHub IM103 does not contain. DataHub's
  IM101 does contain a VN1203 NS1-124 mutant (1–7 d), and those vertices are also chosen. They are
  other mice: r ≤ 0.90 between them, against 0.96–0.99 between our processing and PNNL's of the
  same IM101 samples, so nothing is counted twice.

The list is in `results/vertices.csv`.

## Reproduce

Results were produced with Python 3.15.2 and the versions pinned in `requirements.txt`. With
[uv](https://docs.astral.sh/uv/), from the repository root:

```
uv venv .venv --python 3.15.2
uv pip install --python .venv/bin/python -r requirements.txt
.venv/bin/python run.py
.venv/bin/python -m pytest -q tests
.venv/bin/python -m src.centrality
.venv/bin/python -m src.excel
.venv/bin/python -m src.gsea
```

With plain `pip`, use `python -m venv .venv` and `.venv/bin/pip install -r requirements.txt`, then run
the same commands. On Python 3.15, pandas 2.3.3 (required by HyperNetX 2.4) has no wheel and is built
from source.

- **The DataHub zips** we used (about 0.9 GB, CC BY 4.0) are included in `data/datahub/`.
  `data/MANIFEST.txt` lists their sha256. A test fails if any differs, is missing, or is not listed.
  If they are missing, `python -m src.datahub --download` fetches them and checks each sha256.
- **`run.py`** takes 15–50 s, depending on the machine, and rewrites `results/`. It rebuilds the same hypergraph,
  incidence by incidence; the tests check this.
- **`src.centrality`** writes `results/centrality.csv`: average s-betweenness and harmonic s-closeness,
  s = 1…50, as in the paper, and `results/centrality_by_s.csv.gz`, every gene's value at each s. It
  takes about 6 minutes, mostly s = 1 and 2.
- **`src.gsea`** writes `results/gsea.csv`: the enrichment score and permutation p-value (100,000
  random sets) of every ranking, from the paper's Excel and from ours, and of our centralities averaged
  over s = 1…k for Fig. 4. About 5 minutes. The gene sets are in `data/genesets/`;
  `python -m src.genesets` downloads their sources again (GO release 2019-12-09, the Wayback Machine
  copy of Dyer et al.'s table) and checks Table 1.
- **`src.excel`** writes `results/additional_file_1_reconstructed.xlsx`, laid out like the paper's
  Additional file 1 (same sheets, no header, largest first), plus a *Comparison* sheet with the paper's
  value and rank next to ours for every gene. The CLR sheets are not included: the CLR graph is not
  part of this repository.
- **The interferon variant:** `.venv/bin/python run.py --allow-interferon --out results/variants/with_interferon`,
  then `python -m src.centrality` and `python -m src.excel` with `--results results/variants/with_interferon`.
- **Figures:** `notebooks/results.ipynb` (in Spanish) shows each step with one figure, redraws the
  paper's Figs. 2 and 3 with HyperNetX and compares the centrality rankings. It reads only `results/`
  and `data/`. To use the environment above as a Jupyter kernel, run
  `.venv/bin/python -m ipykernel install --user --name feng2021 --display-name "feng2021 (.venv)"`.

| Path | Content |
|---|---|
| `results/hypergraph.csv` | The hypergraph: one row per (gene, condition), 62,993 rows |
| `results/vertices.csv` | The 179 conditions: source, study, degree before and after step 4, forced removals |
| `results/verification.csv` | The table above, generated |
| `results/run.json` | Run summary and the sha256 of `hypergraph.csv` |
| `results/variants/with_interferon/` | The same outputs when interferon-only studies may be vertices (step 3) |
| `results/centrality.csv` | Average s-betweenness and harmonic s-closeness of every gene (s = 1…50) |
| `results/centrality_by_s.csv.gz` | The same at each s, for Fig. 4 |
| `results/gsea.csv` | GSEA of every ranking (Figs. 4 and 5), paper's Excel and ours |
| `data/genesets/` | The GSEA target gene sets IR and PT, with their sources in the header |
| `results/additional_file_1_reconstructed.xlsx` | Our Additional file 1, in the paper's layout, plus a gene-by-gene *Comparison* sheet |
| `results/genes.csv`, `candidates.csv`, `changes.csv` | Small tables behind the notebook's figures |
| `notebooks/results.ipynb` | The figures, in Spanish: processing, membership, vertices, exact sizes, Figs. 2 and 3 with HyperNetX, centrality |
| `data/paper/` | Additional file 1 (unmodified), the published Fig. 3 and its digitized panel b |
| `data/geo/` | Our GEO processing (log2FC, adjusted p, sample table), with provenance in `data/MANIFEST.txt` |
| `src/` | One module per step |

**Condition names.** DataHub conditions keep PNNL's column names, e.g.
`ICL103|PNNL|X627E_24hr` comes from `ICL103_mRNA_DE_Test_Results.csv`. GEO conditions are
`study|strain[@dose]|time`, parsed from the GEO sample titles, e.g. `SM001|SARS@10^3pfu|96h`.

## Questions for the authors

1. **The 179 conditions.** Is the list in `results/vertices.csv` close to yours? Your list would
   settle the vertices exactly. In particular, the sizes alone cannot tell EHUH001 mucin 8 h
   (in our list) from WCB001 WNV-E218A 6 d (see step 3).
2. **SARS-CoV (SCL005, SCL006, SCL008, SM001, SM012; 34 vertices here).** Their DataHub pages say
   "New uploads pending", and there are no zips. BV-BRC has these experiments only as lists of
   DE genes. Could you share the processed results used in the paper? Our processing of them likely
   differs from yours: 105 of the 123 incidences that we remove because the Excel gives their gene
   size 0 lie on SARS vertices.
3. **IM103.** GEO has IM103 with VN1203 and VN1203-NS1trunc124 (GSE65575 and GSE72008, the same
   mouse samples on two platforms). DataHub's IM103 has CA04, VN1203 and VN1203-PB2-627E, and its
   VN1203 differs from GEO's (r 0.83–0.87 at 2 and 4 d, 0.33–0.37 at 1 d). Which one did the paper
   use? (DataHub's IM101 has an NS1-124 mutant too, from other mice.)
4. **EHUH001 at 0 h** has two time courses (TC1 "0h" and TC2 "00h"), each with its own mocks.
   We treat them as separate conditions, as DataHub does.
5. **ZZZ3.** The Excel gives it size 68, an Average fold change of 1.33 and betweenness rank 7. Every
   processing we tried gives size ≈ 6 and an AFC of ≈ 0.47, and its CLR sheets are those of a quiet
   gene. On PNNL's probes, a pseudo-gene that takes, in each condition, the most significant of
   ~100 unannotated probes (random subsets) is in 55 of our 139 DataHub vertices (68/179 would be
   53) and has a mean |log2FC| of 1.2; with all of them (thousands) it is in 127, with 3.1. Could
   unannotated probes have been collapsed into the last symbol in alphabetical order?
6. **Interferon-only conditions.** Were interferon treatments without virus (e.g. IFNaIHH001,
   IFNFB001, GSE106523) vertices of the hypergraph? We provide both versions (step 3).
7. **The ISG gene set.** interferome.org was offline when we tried (November 2026) and has no bulk
   download. Could you share the 1,071 ISGs, or the search settings used? Our GSEA has IR and PT only.
8. **The CLR bars of Figs. 4 and 5.** The same GSEA that reproduces the other four rankings from
   the Excel does not reproduce the CLR ones from the three CLR sheets: for IR, CLR betweenness gives
   0.37 (Fig. 5: 0.15) and CLR closeness 0.10 (0.16), and no variant we tried (genes of the
   hypergraph only, ranks, reversed order) gets close. Were the CLR sheets and the CLR bars computed
   from the same CLR graph?

## Provenance and license of the inputs

- **Additional file 1** and **Fig. 3** are from the paper (CC BY 4.0).
- **DataHub data** are PNNL's (DOIs on each dataset page, e.g. 10.25584/LHVEHUH001/1661905).
- **Our GEO processing** comes from the thesis repository `tesis-hipergrafos`, commit 3908060.
  It uses limma-equivalent moderated t-tests against time-matched mocks, Benjamini–Hochberg per
  condition, and the most significant probe per gene. Details and file hashes are in
  `data/MANIFEST.txt`.
