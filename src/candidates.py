"""Candidate conditions: PNNL's DataHub comparisons first, ours only where PNNL has none.

- Every virus-vs-mock comparison in a DataHub zip is a candidate, named
  '<STUDY>|PNNL|<column>', with margins from PNNL's log2FC and q-value.
- Each of our GEO conditions whose log2FC does not correlate above 0.9 with any comparison of
  the same study (in PNNL's data) is kept as '<STUDY>|<strain>|<time>' with our margins. This
  keeps the SARS studies, EIHH002, the GEO version of IM103, etc.
- Our conditions with a PNNL counterpart (r > 0.9) are replaced by it.

Why PNNL first: with PNNL's results, the L1 distance to the Excel hyperedge sizes drops from
4,649 to 3,450 on the same vertices, and the "Average fold change" sheet (which depends on
neither thresholds nor vertices) is matched 35% better.
"""

import re

import numpy as np
import pandas as pd

from . import datahub
from .inputs import geo_tables, margins

# GEO series whose samples belong to another DataHub study than their titles say.
# GSE106523 ("MMVE001_..." titles) holds IFNFB001's interferon-treated fibroblasts: its six
# conditions correlate 0.998-0.999 with the IFNFB001 comparisons.
STUDY_ALIASES = {"MMVE001@GSE106523": "IFNFB001"}


def our_study(condition: str) -> str:
    """Study code of a condition name, GEO ('IM103@GSE65575|...') or DataHub ('IM103|PNNL|...')."""
    prefix = condition.split("|")[0]
    return STUDY_ALIASES.get(prefix, prefix.split("@")[0])


def label(condition: str) -> tuple[str, str, float] | None:
    """(study, strain, hours) of a condition, comparable across GEO and DataHub names.

    GEO:    'IM103@GSE65575|VN1203-NS1trunc124|48h' -> ('IM103', 'vn1203ns1trunc124', 48)
            (a dose stays in the strain: SM001 at 10^2 and 10^3 pfu are different conditions)
    DataHub: 'IM103|PNNL|VN1203_VS_Mock_2d' -> ('IM103', 'vn1203', 48); 'EHUH001|PNNL|mucin_VS_mock_00h'
            -> ('EHUH001', 'mucin', 0). The strain is what precedes '_VS_' or the time token, without a
            leading study code. Returns None if no time can be read: only MM001's DataHub names
            ('Day2_MERS10e4_Vs_Mock'), whose GEO conditions all have a PNNL counterpart and so are
            never candidates.
    """
    norm = lambda s: re.sub(r"[^a-z0-9]", "", s.lower())
    parts = condition.split("|")
    study = our_study(condition)
    if len(parts) == 3 and parts[1] == "PNNL":
        tokens = parts[2].split("_")
        times = [i for i, t in enumerate(tokens) if re.fullmatch(r"\d+(h|hr|hrs|d)", t, re.I)]
        if not times:
            return None
        t = tokens[times[-1]]
        hours = float(re.match(r"\d+", t).group()) * (24 if t.lower().endswith("d") else 1)
        vs = [i for i, tok in enumerate(tokens) if tok.upper() == "VS"]
        strain = tokens[:vs[0]] if vs else tokens[:times[-1]]
        if strain and norm(strain[0]) == norm(study):
            strain = strain[1:]
        return study, norm("".join(strain)), hours
    if len(parts) == 3:
        r = re.fullmatch(r"(\d+(?:\.\d+)?)h", parts[2])
        return (study, norm(parts[1]), float(r.group(1))) if r else None
    return None


def same_study(datahub_code: str, study: str) -> bool:
    """EHUVEC001 (DataHub) is EHUVEC in GEO titles."""
    rest = datahub_code[len(study):]
    return datahub_code == study or (datahub_code.startswith(study) and rest.isdigit())


def candidates() -> tuple[pd.DataFrame, pd.DataFrame, dict[str, pd.Series]]:
    """Margins (genes x candidates), a table of their origin, and PNNL log2FC by our condition
    (best PNNL comparison with r > 0.9; used only by verify.py for the Average fold change)."""
    fc_geo, padj_geo = geo_tables()
    genes = fc_geo.index
    m_geo = margins(fc_geo, padj_geo)
    columns, origin, with_pnnl, pnnl_fc_for = {}, [], set(), {}
    for path in datahub.zips():
        code = path.stem
        fc_p, q_p = datahub.read_de_results(path)
        if fc_p.empty:
            continue
        fc_p, q_p = fc_p.reindex(genes), q_p.reindex(genes)
        m_p = margins(fc_p, q_p)
        for col in fc_p.columns:
            name = datahub.comparison_name(code, col)
            columns[name] = m_p[col]
            origin.append({"condition": name, "source": "PNNL DataHub", "study": code})
        for c in fc_geo.columns:
            if same_study(code, our_study(c)):
                with np.errstate(divide="ignore", invalid="ignore"):   # constant columns give NaN
                    r_all = [fc_geo[c].corr(fc_p[p]) for p in fc_p.columns]
                r = np.nanmax(r_all) if np.isfinite(r_all).any() else np.nan
                if r > 0.9:
                    with_pnnl.add(c)
                else:                                   # includes r = NaN: keep it, never drop it silently
                    origin.append({"condition": c, "source": "GEO (no PNNL counterpart)", "study": code,
                                   "max_r_with_pnnl": round(r, 3)})
                rs = pd.Series(r_all, index=fc_p.columns).dropna()
                if len(rs) and rs.max() > 0.9:
                    pnnl_fc_for[c] = fc_p[rs.idxmax()]
    studies_with_pnnl = {o["study"] for o in origin if o["source"] == "PNNL DataHub"}
    for c in fc_geo.columns:
        if c in with_pnnl:
            continue
        if any(o["condition"] == c for o in origin):
            columns[c] = m_geo[c]
            continue
        if not any(same_study(p, our_study(c)) for p in studies_with_pnnl):
            columns[c] = m_geo[c]
            origin.append({"condition": c, "source": "GEO (study not on DataHub)", "study": our_study(c)})
    return pd.DataFrame(columns), pd.DataFrame(origin), pnnl_fc_for
