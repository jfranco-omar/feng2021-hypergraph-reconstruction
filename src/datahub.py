"""PNNL DataHub (Omics-LHV) differential-expression results.

Each study zip at https://g-83fdd0.1beed.03c0.data.globus.org/LHV/<STUDY>.zip contains
<STUDY>_mRNA_DE_Test_Result(s).csv: for every probe and every virus-vs-time-matched-mock
comparison, PNNL's log2 fold change and q-value (MCL002's zip has no mRNA results). There is no
zip for the SARS-CoV studies (SCL005, SCL006, SCL008, SM001, SM012; "New uploads pending" on
their DataHub pages), EIHH001, EIHH002, IM104 or MDC001.

`read_de_results(zip)` returns gene-level tables: for each comparison, the probe with the
smallest q-value (ties: largest |log2FC|), i.e. "the probe with the most significant change".
Virus-vs-virus comparisons are skipped.

Usage:  python -m src.datahub --download     (about 0.9 GB into data/datahub/, the zips listed
        in data/MANIFEST.txt, each checked against its sha256 there)
"""

import argparse
import hashlib
import re
import urllib.request
import zipfile
from pathlib import Path

import pandas as pd

from .inputs import DATA

URL = "https://g-83fdd0.1beed.03c0.data.globus.org/LHV/{}"
FOLDER = DATA / "datahub"


def manifest() -> dict[str, str]:
    """sha256 of every DataHub zip used for results/, by file name (from data/MANIFEST.txt)."""
    text = (DATA / "MANIFEST.txt").read_text()
    return {name: digest for digest, name in re.findall(r"^([0-9a-f]{64})  datahub/(\S+)$", text, re.M)}


def download() -> None:
    """Fetch the missing zips, streaming to disk. Stops if one differs from its sha256 in
    MANIFEST.txt: DataHub has changed it, and results/ could not be rebuilt from it."""
    FOLDER.mkdir(parents=True, exist_ok=True)
    for name, expected in manifest().items():
        target, part = FOLDER / name, FOLDER / f"{name}.part"
        if target.exists():
            continue
        print(f"downloading {name}", flush=True)
        digest = hashlib.sha256()
        request = urllib.request.Request(URL.format(name), headers={"User-Agent": "python-urllib"})
        with urllib.request.urlopen(request, timeout=600) as r, open(part, "wb") as f:
            while chunk := r.read(1 << 20):
                digest.update(chunk)
                f.write(chunk)
        if digest.hexdigest() != expected:
            raise SystemExit(f"{part} does not match its sha256 in data/MANIFEST.txt: DataHub has changed it")
        part.rename(target)


def zips() -> list[Path]:
    return sorted(FOLDER.glob("*.zip"), key=lambda p: p.stem)


SYMBOL_IN_DESCRIPTION = re.compile(r"\(([^()\s]+)\)(?=,)")


def symbol_from_description(description) -> str | None:
    """'Mus musculus MIF4G domain containing (Mif4gd), transcript variant 1, mRNA [NM_027162]' -> 'Mif4gd'.

    Six zips have no symbol column; their GeneName is the long gene name. The symbol is the last
    parenthesized word followed by a comma in Description. On the 26 zips that have both columns,
    this rule returns their GeneSymbol for 95.8% of compendium probes, none for 4.1%, and a
    different word for 0.1% (e.g. "(SII), 2, mRNA").
    """
    found = SYMBOL_IN_DESCRIPTION.findall(str(description))
    return found[-1] if found else None


def read_de_results(path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(log2FC, q-value), genes x comparisons; empty if the zip has no mRNA results."""
    with zipfile.ZipFile(path) as z:
        names = [n for n in z.namelist()
                 if re.search(r"_mRNA_DE_Test_Results?\.csv$", n) and not n.startswith("__MACOSX")]
        if not names:
            return pd.DataFrame(), pd.DataFrame()
        with z.open(names[0]) as f:
            t = pd.read_csv(f, encoding="utf-8-sig", low_memory=False)
    cols = list(t.columns)
    symbol_col = next((c for c in cols if c.lower() in ("genesymbol", "gene_symbol", "symbol")), None)
    if symbol_col is not None:
        raw = t[symbol_col]
    else:
        raw = t["Description"].map(symbol_from_description)   # IFNaCL001, IFNaIHH001, WCN002/3, WGCN002/3
    symbol = raw.astype(str).str.upper()
    valid = raw.notna() & (symbol != "") & (symbol != "NAN")
    fc_gene, q_gene = {}, {}
    for i, c in enumerate(cols):
        if not re.search(r"log2\s*fc$", c, re.I):
            continue
        parts = re.split(r"_VS_", c, flags=re.I)
        if len(parts) > 1 and "mock" not in parts[1].lower():
            continue                                                # virus vs virus
        q_col = None
        for c2 in cols[i + 1:]:
            if re.search(r"log2\s*fc$", c2, re.I):
                break
            if re.search(r"q\s*-?\s*val|adj|fdr", c2, re.I):
                q_col = c2
                break
        if q_col is None:
            continue
        d = pd.DataFrame({"gene": symbol[valid], "fc": pd.to_numeric(t.loc[valid, c], errors="coerce"),
                          "q": pd.to_numeric(t.loc[valid, q_col], errors="coerce")}).dropna()
        d = d.assign(a=-d["fc"].abs()).sort_values(["q", "a"]).drop_duplicates("gene").set_index("gene")
        fc_gene[c], q_gene[c] = d["fc"], d["q"]
    return pd.DataFrame(fc_gene), pd.DataFrame(q_gene)


def comparison_name(study: str, column: str) -> str:
    """Condition name used in results/: '<STUDY>|PNNL|<DataHub column without _Log2FC>'."""
    return f"{study}|PNNL|{re.sub(r'_?(Ave)?log2\s*FC$', '', column, flags=re.I)}"


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--download", action="store_true")
    if ap.parse_args().download:
        download()
        print(f"{len(zips())} zips in {FOLDER}")
