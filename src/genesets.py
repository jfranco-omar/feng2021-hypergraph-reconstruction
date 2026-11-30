"""The paper's three target gene sets for GSEA (Methods, "Comparison of rankings"; Table 1).

All three are restricted to the 9,760 compendium genes (the "Average fold change" sheet): that is
what Table 1 counts. Two of them are rebuilt exactly:

- IR: genes annotated to GO:0006955 "immune response" or any of its descendants through is_a,
  part_of and (positively/negatively_)regulates, which is AmiGO's "regulates closure". GO release
  2019-12-09 (go-basic.obo + goa_human.gaf, NOT qualifiers dropped) gives 1,202 compendium genes,
  297 of them in PT: both as in Table 1. Neighbouring releases give 1,197-1,203; today's GO, 956.
- PT: the human proteins of Dyer et al. (2008), PLoS Pathog 4:e32, read from the "Gene" column of
  dyer2008a_protein_prioritization_data.txt on the authors' supplementary site (archived by the
  Wayback Machine in 2010): 1,232 proteins, 1,193 symbols, 906 in the compendium, as in Table 1.
- ISG: interferome.org search results. The site was offline on 2026-11-30 ("Temporarily
  Offline") and has no bulk download, so ISG is used only if data/genesets/ISG.txt exists.

The lists are shipped in data/genesets/ (one symbol per line, after # comments). `build()`
downloads the sources again and rewrites them; `python -m src.genesets` does that and checks
Table 1.
"""

import gzip
import io
import tempfile
import urllib.request
from pathlib import Path

import pandas as pd

from .inputs import DATA, sheets

FOLDER = DATA / "genesets"
GO_RELEASE = "2019-12-09"
GO_ROOT = "GO:0006955"
GO_URLS = {"obo": f"https://release.geneontology.org/{GO_RELEASE}/ontology/go-basic.obo",
           "gaf": f"https://release.geneontology.org/{GO_RELEASE}/annotations/goa_human.gaf.gz"}
DYER_URL = ("http://web.archive.org/web/2010id_/http://staff.vbi.vt.edu/dyermd/publications/files/"
            "dyer2008a_protein_prioritization_data.txt")
REGULATES_CLOSURE = {"part_of", "regulates", "positively_regulates", "negatively_regulates"}

# Table 1 of the paper: set sizes (diagonal) and pairwise intersections, within the compendium.
TABLE1 = {("IR", "IR"): 1202, ("ISG", "ISG"): 1071, ("PT", "PT"): 906,
          ("IR", "ISG"): 250, ("IR", "PT"): 297, ("ISG", "PT"): 152}


def compendium() -> set[str]:
    return set(sheets()["Average fold change"].index)


def _go_descendants(obo_lines, root: str) -> set[str]:
    children, term = {}, None
    for line in obo_lines:
        line = line.rstrip("\n")
        if line.startswith("["):
            term = None
        elif line.startswith("id: GO:"):
            term = line[4:]
        elif term and line.startswith("is_a: "):
            children.setdefault(line[6:16], set()).add(term)
        elif term and line.startswith("relationship: "):
            rel, parent = line.split()[1:3]
            if rel in REGULATES_CLOSURE:
                children.setdefault(parent, set()).add(term)
    seen, stack = {root}, [root]
    while stack:
        for child in children.get(stack.pop(), ()):
            if child not in seen:
                seen.add(child)
                stack.append(child)
    return seen


def immune_response(obo: Path, gaf: Path) -> set[str]:
    with open(obo) as f:
        terms = _go_descendants(f, GO_ROOT)
    ann = pd.read_csv(gaf, sep="\t", comment="!", header=None, usecols=[2, 3, 4],
                      names=["symbol", "qualifier", "go"], dtype=str)
    ann = ann[~ann["qualifier"].fillna("").str.contains("NOT")]
    return set(ann.loc[ann["go"].isin(terms), "symbol"].str.upper()) & compendium()


def pathogen_targets(table: Path) -> set[str]:
    text = table.read_text(encoding="latin-1").replace("\r", "\n")   # the file uses CR line ends
    return set(pd.read_csv(io.StringIO(text), sep="\t")["Gene"].dropna().str.upper()) & compendium()


def _write(name: str, genes: set[str], header: str) -> None:
    FOLDER.mkdir(exist_ok=True)
    (FOLDER / f"{name}.txt").write_text(header + "\n".join(sorted(genes)) + "\n")


def _download(url: str, path: Path) -> None:
    # release.geneontology.org refuses urllib's default User-Agent
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (compatible; genesets-rebuild)"})
    with urllib.request.urlopen(req, timeout=600) as r, open(path, "wb") as f:
        f.write(r.read())


def build() -> None:
    """Download the sources and rewrite data/genesets/IR.txt and PT.txt."""
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        for key, url in GO_URLS.items():
            _download(url, tmp / key)
        _download(DYER_URL, tmp / "dyer.txt")
        with gzip.open(tmp / "gaf") as g, open(tmp / "gaf.tsv", "wb") as out:
            out.write(g.read())
        ir = immune_response(tmp / "obo", tmp / "gaf.tsv")
        pt = pathogen_targets(tmp / "dyer.txt")
    _write("IR", ir, f"# IR: GO:0006955 immune response, regulates closure, GO release {GO_RELEASE}\n"
                     f"# sources: {GO_URLS['obo']}\n#          {GO_URLS['gaf']}\n"
                     f"# restricted to the 9,760 compendium genes: {len(ir)} genes (Table 1: 1,202)\n")
    _write("PT", pt, f"# PT: human proteins targeted by pathogens, Dyer et al. 2008 (PLoS Pathog 4:e32)\n"
                     f"# source: {DYER_URL}\n"
                     f"# restricted to the 9,760 compendium genes: {len(pt)} genes (Table 1: 906)\n")


def load() -> dict[str, set[str]]:
    """The gene sets shipped in data/genesets/, in the order IR, ISG, PT (ISG only if present)."""
    out = {}
    for name in ("IR", "ISG", "PT"):
        path = FOLDER / f"{name}.txt"
        if path.exists():
            out[name] = {l.strip() for l in path.read_text().splitlines() if l.strip() and not l.startswith("#")}
    return out


def table1(sets: dict[str, set[str]]) -> pd.DataFrame:
    rows = []
    for (a, b), paper in TABLE1.items():
        if a in sets and b in sets:
            rows.append({"sets": a if a == b else f"{a} ∩ {b}", "ours": len(sets[a] & sets[b]), "paper": paper})
    return pd.DataFrame(rows)


if __name__ == "__main__":
    build()
    print(table1(load()).to_string(index=False))
