"""Experimental larval cyst proteomics support lookup for the WBPS18 adhesome catalog.

Joins the curated *Taenia solium* WBPS18 adhesome gene catalog
(``adhesome_gene_catalog.csv`` from ``analysis/deconvolve_adhesome.py``) against
the published larval cysticercus proteome of Navarrete-Perea et al. (2017,
*PLOS Neglected Tropical Diseases*, PMC5634658 / PRIDE PXD005270; S2 Data DOI:
``https://doi.org/10.1371/journal.pntd.0005962.s009``) to append protein-level
existence evidence without shifting the manuscript's adhesome mapping focus.

Zero external dependencies beyond Python 3.10+ standard library, ``numpy``, and
``pandas``: includes a native pure-Python ``.xlsx`` reader built on ``zipfile``
and ``xml.etree.ElementTree`` (with optional ``openpyxl`` fallback if installed),
plus ``.csv``/``.tsv`` support and pure-Python exact Fisher's exact tests +
Benjamini-Hochberg FDR.

Outputs written to ``--output-dir``:
- ``adhesome_proteomics_support.csv``: full gene catalog with appended
  cyst-proteome detection, peptide-confidence, and tissue-niche columns.
- ``proteomics_support_by_tier.csv``: detection counts/rates per
  ``Evidence_Tier`` and exact Fisher's exact tests vs. ``Non_Adhesin`` and vs.
  ``Tier3_Homology_Only_Unconfirmed``.
- ``proteomics_support_manifest.json``: source provenance, citation, SHA-256
  checksum, WBPS18 ID match-rate audit, and peptide ambiguity caveats.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import posixpath
import re
import sys
import urllib.request
import warnings
import xml.etree.ElementTree as ET
import zipfile
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Sequence

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Constants & citation metadata
# ---------------------------------------------------------------------------

NAVARRETE_PEREA_S2_URL = "https://doi.org/10.1371/journal.pntd.0005962.s009"

NAVARRETE_PEREA_CITATION = (
    "Navarrete-Perea J, Isasa M, Paulo JA, Corral-Corral R, Flores-Bautista J, "
    "Hernandez-Tellez B, Bobes RJ, Fragoso G, Sciutto E, Soberon X, Gygi SP, "
    "Laclette JP (2017). Quantitative multiplexed proteomics of Taenia solium "
    "cysts obtained from the skeletal muscle and central nervous system of pigs. "
    "PLOS Neglected Tropical Diseases 11(9): e0005962. PMC5634658; PRIDE PXD005270; "
    "S2 Data: https://doi.org/10.1371/journal.pntd.0005962.s009"
)

DETECTED_INTERPRETATION_NOTE = (
    "Protein-level existence in larval cyst extract; does not independently "
    "establish surface localization or host adhesion"
)

UNDETECTED_INTERPRETATION_NOTE = (
    "Not detected in Navarrete-Perea et al. (2017) larval cyst extract; absence "
    "does not exclude stage-specific expression, low abundance, or extraction/MS limits"
)

COMPARATOR_TIERS: tuple[str, ...] = (
    "Non_Adhesin",
    "Tier3_Homology_Only_Unconfirmed",
)

TIER_SUMMARY_COLUMNS: list[str] = [
    "Evidence_Tier",
    "Comparator_Tier",
    "Total_Proteins",
    "Unique_Genes",
    "Any_Detected_Genes",
    "Any_Detected_Pct",
    "HighConf_2Pep_Genes",
    "HighConf_2Pep_Pct",
    "Comparator_Genes",
    "Comparator_Any_Detected_Genes",
    "Comparator_Any_Detected_Pct",
    "Odds_Ratio",
    "Fisher_P_Greater",
    "Fisher_P_TwoSided",
    "BH_FDR_Greater",
    "Comparator_HighConf_2Pep_Genes",
    "Comparator_HighConf_2Pep_Pct",
    "HighConf_Odds_Ratio",
    "HighConf_Fisher_P_Greater",
    "HighConf_Fisher_P_TwoSided",
    "HighConf_BH_FDR_Greater",
]

_ISOFORM_SUFFIX_RE = re.compile(
    r"(?:\.(?:t|p)?\d+|-(?:t|p)\d+(?:_\d+)?|_(?:t|p)\d+)$",
    re.IGNORECASE,
)
_TSM_ID_RE = re.compile(r"\b(TsM_\d+(?:\.\d+)?)\b", re.IGNORECASE)
_UNIPROT_ID_RE = re.compile(r"\b(?:sp|tr)\|[A-Za-z0-9_]+\|[A-Za-z0-9_]+\b")
_CELL_REF_COL_RE = re.compile(r"^([A-Za-z]+)")
_SM_REP_COL_RE = re.compile(r"^sm[\s_\-]?\d+(?:[\s_\-]+log2?)?$", re.IGNORECASE)
_CNS_REP_COL_RE = re.compile(r"^cns[\s_\-]?\d+(?:[\s_\-]+log2?)?$", re.IGNORECASE)

_ID_HEADER_TOKENS: frozenset[str] = frozenset(
    {
        "accession",
        "protein_accession",
        "protein_id",
        "gene_id",
        "tsm_id",
        "wbps_gene_id",
        "protein",
        "majority_protein_ids",
        "id",
        "identifier",
    }
)
_SELF_DESCRIBING_SUBHEADERS: frozenset[str] = frozenset(
    {
        "sm_average",
        "cns_average",
        "sm_mean",
        "cns_mean",
        "sm_avg",
        "cns_avg",
        "skeletal_muscle_average",
        "skeletal_muscle_mean",
        "central_nervous_system_average",
        "t_test",
        "t_test_p_value",
        "student_t_test_p_value",
        "p_value",
        "pvalue",
        "p_val",
        "pval",
        "ttest",
        "number_of_peptides",
        "unique_peptides",
        "peptides",
        "peptide_count",
        "protein_id",
        "gene_id",
        "accession",
        "protein_accession",
        "tsm_id",
    }
)
_SUBHEADER_EXACT_TOKENS: frozenset[str] = _SELF_DESCRIBING_SUBHEADERS | frozenset(
    {
        "log",
        "log2",
        "average",
        "mean",
        "median",
        "sd",
        "std",
        "fold_change",
        "ratio",
        "fdr",
        "q_value",
        "qvalue",
    }
)


# ---------------------------------------------------------------------------
# Pure-Python exact Fisher's exact test & Benjamini-Hochberg FDR (zero SciPy)
# ---------------------------------------------------------------------------


def _log_choose(n: int, k: int) -> float:
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def fisher_exact_2x2(a: int, b: int, c: int, d: int) -> tuple[float, float, float]:
    """Exact 2x2 Fisher's exact test returning ``(odds_ratio, p_greater, p_two_sided)``.

    Contingency table::

        [[a, b],
         [c, d]]

    Returns ``(NaN, NaN, NaN)`` on degenerate margins (any row sum or column sum == 0).
    """
    a, b, c, d = int(a), int(b), int(c), int(d)
    if min(a, b, c, d) < 0:
        raise ValueError(f"Contingency table entries must be non-negative: {(a, b, c, d)}")

    row1 = a + b
    row2 = c + d
    col1 = a + c
    col2 = b + d
    total = row1 + row2

    if row1 == 0 or row2 == 0 or col1 == 0 or col2 == 0 or total == 0:
        return float("nan"), float("nan"), float("nan")

    if b == 0 or c == 0:
        odds_ratio = float("inf") if (a > 0 and d > 0) else 0.0
    else:
        odds_ratio = (a * d) / (b * c)

    k_min = max(0, col1 - row2)
    k_max = min(row1, col1)
    denom = _log_choose(total, col1)

    probs: list[tuple[int, float]] = []
    obs_prob = 0.0
    for k in range(k_min, k_max + 1):
        lp = _log_choose(row1, k) + _log_choose(row2, col1 - k) - denom
        pk = math.exp(lp) if lp > -745.0 else 0.0
        probs.append((k, pk))
        if k == a:
            obs_prob = pk

    p_greater = min(1.0, sum(pk for k, pk in probs if k >= a))
    thresh = obs_prob * (1.0 + 1.0e-12)
    p_two_sided = min(1.0, sum(pk for _, pk in probs if pk <= thresh))
    return odds_ratio, p_greater, p_two_sided


def benjamini_hochberg(pvalues: Sequence[float] | np.ndarray) -> np.ndarray:
    """Compute Benjamini-Hochberg FDR adjusted p-values preserving NaN entries."""
    p = np.asarray(pvalues, dtype=float)
    out = np.full(p.shape, np.nan, dtype=float)
    valid_mask = np.isfinite(p)
    n_valid = int(valid_mask.sum())
    if n_valid == 0:
        return out
    valid_p = np.clip(p[valid_mask], 0.0, 1.0)
    order = np.argsort(valid_p, kind="mergesort")
    ranked_p = valid_p[order]
    ranks = np.arange(1, n_valid + 1, dtype=float)
    raw_q = ranked_p * (n_valid / ranks)
    monotone_q = np.minimum.accumulate(raw_q[::-1])[::-1]
    monotone_q = np.clip(monotone_q, 0.0, 1.0)
    adj_valid = np.empty(n_valid, dtype=float)
    adj_valid[order] = monotone_q
    out[valid_mask] = adj_valid
    return out


# ---------------------------------------------------------------------------
# File checksum & download helpers
# ---------------------------------------------------------------------------


def compute_sha256(path: str | Path) -> str:
    """Compute hex SHA-256 checksum of a file in streaming chunks."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as fh:
        while True:
            chunk = fh.read(1 << 20)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


def download_navarrete_perea_s2(
    dest_path: str | Path,
    url: str = NAVARRETE_PEREA_S2_URL,
    timeout_seconds: int = 60,
) -> Path:
    """Download Navarrete-Perea et al. (2017) S2 Data to ``dest_path``."""
    out = Path(dest_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(
        url,
        headers={
            "User-Agent": (
                "Mozilla/5.0 (compatible; TaeniaSoliumAdhesomePipeline/1.0; "
                "+https://journals.plos.org/plosntds/)"
            )
        },
    )
    with urllib.request.urlopen(req, timeout=timeout_seconds) as resp, out.open("wb") as fh:
        while True:
            chunk = resp.read(1 << 16)
            if not chunk:
                break
            fh.write(chunk)
    return out


# ---------------------------------------------------------------------------
# Pure-Python .xlsx reader (zipfile + xml.etree.ElementTree, zero openpyxl)
# ---------------------------------------------------------------------------


def _local_tag(tag: str) -> str:
    """Strip XML namespace URI from an ElementTree tag."""
    if "}" in tag:
        return tag.rsplit("}", 1)[1]
    return tag


def _excel_col_to_index(col_letters: str) -> int:
    """Convert Excel column letters (A -> 0, Z -> 25, AA -> 26) to 0-based index."""
    idx = 0
    for ch in col_letters.upper():
        if "A" <= ch <= "Z":
            idx = idx * 26 + (ord(ch) - ord("A") + 1)
    return max(0, idx - 1)


def _read_shared_strings(zf: zipfile.ZipFile) -> list[str]:
    """Parse ``xl/sharedStrings.xml`` preserving rich-text run concatenation."""
    candidates = [name for name in zf.namelist() if name.lower() == "xl/sharedstrings.xml"]
    if not candidates:
        return []
    shared: list[str] = []
    with zf.open(candidates[0]) as fh:
        root = ET.parse(fh).getroot()
    for elem in root:
        if _local_tag(elem.tag) != "si":
            continue
        parts: list[str] = []
        for sub in elem.iter():
            if _local_tag(sub.tag) == "t" and sub.text is not None:
                parts.append(sub.text)
        shared.append("".join(parts))
    return shared


def _list_xlsx_sheets(zf: zipfile.ZipFile) -> list[tuple[str, str]]:
    """Return ordered ``[(sheet_name, archive_member_path), ...]`` from workbook XML."""
    namelist = set(zf.namelist())
    rels_map: dict[str, str] = {}

    if "xl/_rels/workbook.xml.rels" in namelist:
        with zf.open("xl/_rels/workbook.xml.rels") as fh:
            rels_root = ET.parse(fh).getroot()
        for rel in rels_root:
            if _local_tag(rel.tag) != "Relationship":
                continue
            rid = rel.attrib.get("Id", "")
            target = rel.attrib.get("Target", "")
            if not rid or not target:
                continue
            if target.startswith("/"):
                member = target.lstrip("/")
            else:
                member = posixpath.normpath(posixpath.join("xl", target))
            rels_map[rid] = member

    sheets: list[tuple[str, str]] = []
    if "xl/workbook.xml" in namelist:
        with zf.open("xl/workbook.xml") as fh:
            wb_root = ET.parse(fh).getroot()
        for elem in wb_root.iter():
            if _local_tag(elem.tag) != "sheet":
                continue
            name = elem.attrib.get("name", f"Sheet{len(sheets) + 1}")
            rid = ""
            for k, v in elem.attrib.items():
                if _local_tag(k) == "id":
                    rid = v
                    break
            member = rels_map.get(rid, "")
            if not member:
                sheet_idx = len(sheets) + 1
                member = f"xl/worksheets/sheet{sheet_idx}.xml"
            if member in namelist:
                sheets.append((name, member))

    if not sheets:
        ws_members = sorted(
            m
            for m in namelist
            if m.startswith("xl/worksheets/sheet") and m.endswith(".xml")
        )
        for idx, member in enumerate(ws_members, start=1):
            sheets.append((f"Sheet{idx}", member))

    return sheets


def _parse_worksheet_rows(
    zf: zipfile.ZipFile,
    member_path: str,
    shared_strings: Sequence[str],
) -> list[list[str]]:
    """Parse a worksheet XML member into a dense list of string rows."""
    raw_rows: list[dict[int, str]] = []
    max_col = -1

    with zf.open(member_path) as fh:
        root = ET.parse(fh).getroot()

    for elem in root.iter():
        if _local_tag(elem.tag) != "row":
            continue
        row_cells: dict[int, str] = {}
        next_col = 0
        for cell in elem:
            if _local_tag(cell.tag) != "c":
                continue
            ref = cell.attrib.get("r", "")
            col_match = _CELL_REF_COL_RE.match(ref)
            if col_match:
                col_idx = _excel_col_to_index(col_match.group(1))
            else:
                col_idx = next_col
            next_col = col_idx + 1

            ctype = cell.attrib.get("t", "n")
            val = ""
            if ctype == "inlineStr":
                parts = [
                    sub.text
                    for sub in cell.iter()
                    if _local_tag(sub.tag) == "t" and sub.text is not None
                ]
                val = "".join(parts)
            else:
                v_text = ""
                for child in cell:
                    if _local_tag(child.tag) == "v" and child.text is not None:
                        v_text = child.text
                        break
                if ctype == "s":
                    try:
                        s_idx = int(v_text.strip())
                        val = shared_strings[s_idx] if 0 <= s_idx < len(shared_strings) else ""
                    except ValueError:
                        val = ""
                elif ctype == "b":
                    val = "TRUE" if v_text.strip() == "1" else "FALSE"
                elif ctype == "e":
                    val = ""
                else:
                    val = v_text

            if val != "":
                row_cells[col_idx] = val
                if col_idx > max_col:
                    max_col = col_idx

        if row_cells:
            raw_rows.append(row_cells)

    if max_col < 0:
        return []

    width = max_col + 1
    dense: list[list[str]] = []
    for row_cells in raw_rows:
        dense.append([row_cells.get(c, "") for c in range(width)])
    return dense


def _count_tsm_hits_in_rows(rows: Sequence[Sequence[str]], limit: int = 500) -> int:
    hits = 0
    for row in rows[:limit]:
        if any(_TSM_ID_RE.search(cell) for cell in row if cell):
            hits += 1
    return hits


def _detect_header_row_index(rows: Sequence[Sequence[str]]) -> int:
    """Detect the 0-based header row index, tolerating leading title/legend rows."""
    header_keywords = {
        "accession",
        "protein",
        "protein_id",
        "gene_id",
        "tsm_id",
        "peptides",
        "number_of_peptides",
        "unique_peptides",
        "sm_average",
        "cns_average",
        "t_test",
        "p_value",
        "pvalue",
        "description",
    }

    best_idx = 0
    best_score = -1
    first_tsm_row: int | None = None

    scan_limit = min(len(rows), 40)
    for r_idx in range(scan_limit):
        row = rows[r_idx]
        non_empty = [c.strip() for c in row if str(c).strip()]
        if not non_empty:
            continue
        has_tsm = any(_TSM_ID_RE.search(c) for c in non_empty)
        if has_tsm:
            if first_tsm_row is None:
                first_tsm_row = r_idx
            break

        norm_cells = [re.sub(r"[^a-z0-9]+", "_", c.lower()).strip("_") for c in non_empty]
        kw_hits = sum(1 for c in norm_cells if c in header_keywords)
        # Reward rows with recognized headers and multiple non-empty columns
        score = kw_hits * 10 + (len(non_empty) if kw_hits > 0 else 0)
        if score > best_score:
            best_score = score
            best_idx = r_idx

    if best_score > 0:
        return best_idx
    if first_tsm_row is not None and first_tsm_row > 0:
        return first_tsm_row - 1
    return 0


def _is_numeric_text(text: str) -> bool:
    s = str(text).strip()
    if not s:
        return False
    if "," in s and "." not in s and s.count(",") == 1:
        s = s.replace(",", ".")
    try:
        val = float(s)
        return math.isfinite(val)
    except ValueError:
        return False


def _is_self_describing_subheader(cell: str) -> bool:
    s = str(cell).strip()
    norm = re.sub(r"[^a-z0-9]+", "_", s.lower()).strip("_")
    return (
        norm in _SELF_DESCRIBING_SUBHEADERS
        or bool(_SM_REP_COL_RE.match(s))
        or bool(_SM_REP_COL_RE.match(norm))
        or bool(_CNS_REP_COL_RE.match(s))
        or bool(_CNS_REP_COL_RE.match(norm))
    )


def _is_subheader_token(cell: str) -> bool:
    s = str(cell).strip()
    norm = re.sub(r"[^a-z0-9]+", "_", s.lower()).strip("_")
    if not norm:
        return False
    if _is_self_describing_subheader(s) or norm in _SUBHEADER_EXACT_TOKENS:
        return True
    tokens = set(norm.split("_"))
    return bool(tokens & {"average", "mean", "log", "log2", "pvalue", "ttest", "peptides", "fdr"})


def _is_subheader_row(top_row: Sequence[str], cand_row: Sequence[str]) -> bool:
    """Detect whether ``cand_row`` is a second header row beneath ``top_row``."""
    non_empty = [str(c).strip() for c in cand_row if str(c).strip()]
    if not non_empty:
        return False
    if any(_TSM_ID_RE.search(c) or _UNIPROT_ID_RE.search(c) for c in non_empty):
        return False

    n_numeric = sum(1 for c in non_empty if _is_numeric_text(c))
    if n_numeric * 2 >= len(non_empty):
        return False

    width = max(len(top_row), len(cand_row))
    id_col_idx = -1
    for j in range(len(top_row)):
        norm_top = re.sub(r"[^a-z0-9]+", "_", str(top_row[j]).strip().lower()).strip("_")
        if norm_top in _ID_HEADER_TOKENS:
            id_col_idx = j
            break
    if id_col_idx < 0 and len(top_row) > 0 and str(top_row[0]).strip():
        id_col_idx = 0

    blank_under_id = (
        0 <= id_col_idx < len(top_row)
        and bool(str(top_row[id_col_idx]).strip())
        and (id_col_idx >= len(cand_row) or not str(cand_row[id_col_idx]).strip())
    )
    if not blank_under_id and n_numeric > 0:
        return False

    fills_blank_top = sum(
        1
        for j in range(width)
        if (j >= len(top_row) or not str(top_row[j]).strip())
        and (j < len(cand_row) and bool(str(cand_row[j]).strip()))
    )
    sub_hits = sum(1 for c in non_empty if _is_subheader_token(c))

    if sub_hits >= 1 and (blank_under_id or fills_blank_top >= 1 or sub_hits >= 2):
        return True
    if blank_under_id and fills_blank_top >= 1 and n_numeric == 0:
        return True
    return False


def _merge_header_rows(top_row: Sequence[str], sub_row: Sequence[str]) -> list[str]:
    """Merge a 2-row Excel/CSV header column-by-column preserving specific sub-headers."""
    width = max(len(top_row), len(sub_row))
    merged: list[str] = []
    for j in range(width):
        top = str(top_row[j]).strip() if j < len(top_row) else ""
        sub = str(sub_row[j]).strip() if j < len(sub_row) else ""
        if not top and not sub:
            merged.append("")
        elif not top:
            merged.append(sub)
        elif not sub:
            merged.append(top)
        elif top.lower() == sub.lower() or _is_self_describing_subheader(sub):
            merged.append(sub)
        else:
            merged.append(f"{top} {sub}")
    return merged


def _rows_to_dataframe(rows: Sequence[Sequence[str]]) -> pd.DataFrame:
    """Convert raw worksheet/CSV rows into a clean DataFrame with unique column names."""
    if not rows:
        return pd.DataFrame()
    header_idx = _detect_header_row_index(rows)
    if header_idx + 1 < len(rows) and _is_subheader_row(rows[header_idx], rows[header_idx + 1]):
        raw_header = _merge_header_rows(rows[header_idx], rows[header_idx + 1])
        data_start = header_idx + 2
    elif header_idx > 0 and _is_subheader_row(rows[header_idx - 1], rows[header_idx]):
        raw_header = _merge_header_rows(rows[header_idx - 1], rows[header_idx])
        data_start = header_idx + 1
    else:
        raw_header = list(rows[header_idx])
        data_start = header_idx + 1

    data_rows = rows[data_start:]
    width = max(
        len(raw_header),
        max((len(r) for r in data_rows), default=0),
    )
    seen: dict[str, int] = defaultdict(int)
    columns: list[str] = []
    for idx in range(width):
        col = raw_header[idx] if idx < len(raw_header) else ""
        base = str(col).strip() or f"Column_{idx + 1}"
        seen[base] += 1
        columns.append(base if seen[base] == 1 else f"{base}_{seen[base]}")

    if not data_rows:
        return pd.DataFrame(columns=columns)
    normalized_data = [
        list(r) + [""] * (width - len(r)) if len(r) < width else list(r[:width])
        for r in data_rows
    ]
    return pd.DataFrame(normalized_data, columns=columns)


def read_xlsx_pure_python(
    path: str | Path,
    sheet: str | int | None = None,
) -> tuple[pd.DataFrame, str]:
    """Read an ``.xlsx`` workbook using only Python's standard library.

    Falls back to ``openpyxl`` only if native XML extraction fails and
    ``openpyxl`` is installed.
    """
    xlsx_path = Path(path)
    try:
        with zipfile.ZipFile(xlsx_path, "r") as zf:
            sheets = _list_xlsx_sheets(zf)
            if not sheets:
                raise ValueError(f"No worksheet XML files found inside '{xlsx_path}'.")
            shared_strings = _read_shared_strings(zf)

            selected_name = ""
            selected_rows: list[list[str]] = []

            if sheet is not None and str(sheet).lower() != "auto":
                chosen: tuple[str, str] | None = None
                if isinstance(sheet, int) or (isinstance(sheet, str) and sheet.isdigit()):
                    idx = int(sheet)
                    if 0 <= idx < len(sheets):
                        chosen = sheets[idx]
                else:
                    for sname, member in sheets:
                        if sname.lower() == str(sheet).strip().lower():
                            chosen = (sname, member)
                            break
                if chosen is None:
                    avail = ", ".join(name for name, _ in sheets)
                    raise ValueError(
                        f"Worksheet '{sheet}' not found in '{xlsx_path}'. Available: {avail}"
                    )
                selected_name = chosen[0]
                selected_rows = _parse_worksheet_rows(zf, chosen[1], shared_strings)
            else:
                # Auto-select the worksheet with the most TsM_ IDs (fallback: largest sheet)
                best_rank = (-1, -1)
                for sname, member in sheets:
                    rows = _parse_worksheet_rows(zf, member, shared_strings)
                    rank = (_count_tsm_hits_in_rows(rows), len(rows))
                    if rank > best_rank:
                        best_rank = rank
                        selected_name = sname
                        selected_rows = rows

            return _rows_to_dataframe(selected_rows), selected_name
    except Exception as native_exc:
        try:
            import openpyxl  # type: ignore[import-not-found]
        except ImportError:
            raise native_exc

        wb = openpyxl.load_workbook(xlsx_path, read_only=True, data_only=True)
        try:
            if sheet is not None and str(sheet).lower() != "auto":
                if isinstance(sheet, int) or (isinstance(sheet, str) and sheet.isdigit()):
                    ws = wb.worksheets[int(sheet)]
                else:
                    ws = wb[str(sheet)]
            else:
                best_ws = wb.worksheets[0]
                best_rank = (-1, -1)
                for cand_ws in wb.worksheets:
                    cand_rows = [
                        ["" if v is None else str(v) for v in r]
                        for r in cand_ws.iter_rows(values_only=True)
                    ]
                    rank = (_count_tsm_hits_in_rows(cand_rows), len(cand_rows))
                    if rank > best_rank:
                        best_rank = rank
                        best_ws = cand_ws
                ws = best_ws

            rows = [
                ["" if v is None else str(v) for v in r]
                for r in ws.iter_rows(values_only=True)
            ]
            return _rows_to_dataframe(rows), str(ws.title)
        finally:
            wb.close()


def read_proteomics_table(
    path: str | Path,
    sheet: str | int | None = None,
) -> tuple[pd.DataFrame, str]:
    """Read Navarrete-Perea S2 Data from ``.xlsx``, ``.tsv``, or ``.csv`` (plain or ``.gz``)."""
    file_path = Path(path)
    suffixes = [s.lower() for s in file_path.suffixes]
    if ".xlsx" in suffixes or zipfile.is_zipfile(file_path):
        return read_xlsx_pure_python(file_path, sheet=sheet)

    if ".tsv" in suffixes or ".txt" in suffixes:
        sep = "\t"
    elif ".csv" in suffixes:
        sep = ","
    else:
        # Sniff delimiter from first non-empty line
        opener = gzip.open if file_path.suffix.lower() == ".gz" else open
        with opener(file_path, "rt", encoding="utf-8", errors="replace") as fh:
            first_line = ""
            for line in fh:
                if line.strip():
                    first_line = line
                    break
        sep = "\t" if first_line.count("\t") >= first_line.count(",") else ","

    opener = gzip.open if file_path.suffix.lower() == ".gz" else open
    raw_rows: list[list[str]] = []
    max_width = 0
    with opener(file_path, "rt", encoding="utf-8-sig", errors="replace", newline="") as fh:
        reader = csv.reader(fh, delimiter=sep)
        for row in reader:
            if any(cell.strip() for cell in row):
                raw_rows.append(row)
                if len(row) > max_width:
                    max_width = len(row)

    if not raw_rows:
        return pd.DataFrame(), "tabular"
    dense_rows = [
        row + [""] * (max_width - len(row)) if len(row) < max_width else row
        for row in raw_rows
    ]
    return _rows_to_dataframe(dense_rows), "tabular"


# ---------------------------------------------------------------------------
# ID normalization & automatic column detection
# ---------------------------------------------------------------------------


def normalize_tsm_gene_id(raw_id: Any) -> str:
    """Normalize WBPS18 / Navarrete-Perea protein/gene IDs (e.g. ``TsM_00000100.1`` -> ``TsM_00000100``)."""
    if raw_id is None or (isinstance(raw_id, float) and math.isnan(raw_id)):
        return ""
    text = str(raw_id).strip()
    if not text or text.lower() == "nan":
        return ""
    m = _TSM_ID_RE.search(text)
    if m:
        token = m.group(1)
        # Canonicalize capitalization to TsM_
        token = "TsM_" + token[4:]
        return _ISOFORM_SUFFIX_RE.sub("", token)
    token = text.split()[0]
    for prefix in ("gene:", "transcript:", "protein:", "pseudogene:"):
        if token.startswith(prefix):
            token = token[len(prefix) :]
            break
    return _ISOFORM_SUFFIX_RE.sub("", token) or token


def extract_all_gene_ids(cell_value: Any) -> list[str]:
    """Extract one or more normalized IDs from a proteomics accession cell."""
    if cell_value is None or (isinstance(cell_value, float) and math.isnan(cell_value)):
        return []
    text = str(cell_value).strip()
    if not text or text.lower() == "nan":
        return []
    tsm_matches = _TSM_ID_RE.findall(text)
    if tsm_matches:
        seen: list[str] = []
        for tok in tsm_matches:
            norm = normalize_tsm_gene_id(tok)
            if norm and norm not in seen:
                seen.append(norm)
        return seen
    parts = [p.strip() for p in re.split(r"[;|,]+", text) if p.strip()]
    out: list[str] = []
    for p in parts:
        norm = normalize_tsm_gene_id(p)
        if norm and norm not in out:
            out.append(norm)
    return out


def _norm_header(name: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", str(name).strip().lower()).strip("_")


def detect_proteomics_columns(df: pd.DataFrame) -> dict[str, Any]:
    """Auto-detect ID, peptide-count, SM/CNS abundance, and p-value columns."""
    cols = list(df.columns)
    norm_map = {c: _norm_header(c) for c in cols}

    # 1. ID column: score by TsM_ regex hits + known header priority
    id_header_priority = [
        "accession",
        "protein_accession",
        "protein_id",
        "gene_id",
        "tsm_id",
        "wbps_gene_id",
        "protein",
        "majority_protein_ids",
        "id",
        "identifier",
    ]
    best_id_col: str | None = None
    best_id_score = (-1, -1)
    for col in cols:
        series = df[col].dropna().astype(str)
        tsm_hits = int(series.map(lambda s: bool(_TSM_ID_RE.search(s))).sum())
        hdr_norm = norm_map[col]
        hdr_bonus = 0
        if hdr_norm in id_header_priority:
            hdr_bonus = len(id_header_priority) - id_header_priority.index(hdr_norm)
        score = (tsm_hits, hdr_bonus)
        if (tsm_hits > 0 or hdr_bonus > 0) and score > best_id_score:
            best_id_score = score
            best_id_col = col
    if best_id_col is None:
        raise ValueError(
            "Could not auto-detect a TsM_ ID / Accession column in proteomics table. "
            f"Columns seen: {cols}"
        )

    # 2. Peptide-count column
    pep_candidates = [
        "unique_peptides",
        "number_of_peptides",
        "number_of_unique_peptides",
        "peptides",
        "peptide_count",
        "num_peptides",
        "razor_unique_peptides",
        "peptides_count",
    ]
    pep_col: str | None = None
    for target in pep_candidates:
        for col in cols:
            if norm_map[col] == target:
                pep_col = col
                break
        if pep_col is not None:
            break
    if pep_col is None:
        for col in cols:
            h = norm_map[col]
            if "peptide" in h and "score" not in h and "seq" not in h:
                pep_col = col
                break

    # 3. Quantitative SM / CNS average columns or replicate columns (SM1..SM5, CNS1..CNS5)
    sm_avg_col: str | None = None
    cns_avg_col: str | None = None
    sm_rep_cols: list[str] = []
    cns_rep_cols: list[str] = []

    for col in cols:
        h = norm_map[col]
        if h in {"sm_average", "sm_mean", "sm_avg", "skeletal_muscle_average", "skeletal_muscle_mean"}:
            sm_avg_col = col
        elif h in {"cns_average", "cns_mean", "cns_avg", "central_nervous_system_average"}:
            cns_avg_col = col
        elif _SM_REP_COL_RE.match(col.strip()) or _SM_REP_COL_RE.match(h):
            sm_rep_cols.append(col)
        elif _CNS_REP_COL_RE.match(col.strip()) or _CNS_REP_COL_RE.match(h):
            cns_rep_cols.append(col)

    # 4. P-value / T-test column
    pval_candidates = [
        "t_test",
        "t_test_p_value",
        "student_t_test_p_value",
        "p_value",
        "pvalue",
        "p_val",
        "pval",
        "ttest",
    ]
    pval_col: str | None = None
    for target in pval_candidates:
        for col in cols:
            if norm_map[col] == target:
                pval_col = col
                break
        if pval_col is not None:
            break
    if pval_col is None:
        for col in cols:
            h = norm_map[col]
            if ("p_val" in h or "pvalue" in h or "t_test" in h) and "diff" not in h:
                pval_col = col
                break

    return {
        "id_col": best_id_col,
        "peptide_col": pep_col,
        "sm_avg_col": sm_avg_col,
        "cns_avg_col": cns_avg_col,
        "sm_rep_cols": sm_rep_cols,
        "cns_rep_cols": cns_rep_cols,
        "pvalue_col": pval_col,
    }


def _to_float_or_nan(val: Any) -> float:
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return float("nan")
    text = str(val).strip()
    if not text or text.lower() in {"nan", "na", "n/a", "nd", "-", ""}:
        return float("nan")
    # Handle European decimal commas only when there is a single comma and no dot
    if "," in text and "." not in text and text.count(",") == 1:
        text = text.replace(",", ".")
    try:
        out = float(text)
        return out if math.isfinite(out) else float("nan")
    except ValueError:
        return float("nan")


def build_proteomics_lookup(
    prot_df: pd.DataFrame,
    col_map: dict[str, Any],
) -> tuple[dict[str, dict[str, float]], dict[str, Any]]:
    """Collapse proteomics rows into a per-Gene_ID lookup dictionary."""
    id_col = col_map["id_col"]
    pep_col = col_map["peptide_col"]
    sm_avg_col = col_map["sm_avg_col"]
    cns_avg_col = col_map["cns_avg_col"]
    sm_rep_cols = col_map["sm_rep_cols"]
    cns_rep_cols = col_map["cns_rep_cols"]
    pval_col = col_map["pvalue_col"]

    grouped_pep: dict[str, list[float]] = defaultdict(list)
    grouped_sm: dict[str, list[float]] = defaultdict(list)
    grouped_cns: dict[str, list[float]] = defaultdict(list)
    grouped_pval: dict[str, list[float]] = defaultdict(list)
    multi_id_rows = 0
    valid_rows = 0
    rows_with_peptides = 0
    rows_with_sm = 0
    rows_with_cns = 0
    rows_with_pvalue = 0

    for row in prot_df.to_dict(orient="records"):
        ids = extract_all_gene_ids(row.get(id_col))
        if not ids:
            continue
        valid_rows += 1
        if len(ids) > 1:
            multi_id_rows += 1

        pep_val = _to_float_or_nan(row.get(pep_col)) if pep_col else float("nan")

        if sm_avg_col:
            sm_val = _to_float_or_nan(row.get(sm_avg_col))
        elif sm_rep_cols:
            rep_vals = [_to_float_or_nan(row.get(c)) for c in sm_rep_cols]
            finite_reps = [v for v in rep_vals if math.isfinite(v)]
            sm_val = float(np.mean(finite_reps)) if finite_reps else float("nan")
        else:
            sm_val = float("nan")

        if cns_avg_col:
            cns_val = _to_float_or_nan(row.get(cns_avg_col))
        elif cns_rep_cols:
            rep_vals = [_to_float_or_nan(row.get(c)) for c in cns_rep_cols]
            finite_reps = [v for v in rep_vals if math.isfinite(v)]
            cns_val = float(np.mean(finite_reps)) if finite_reps else float("nan")
        else:
            cns_val = float("nan")

        pval = _to_float_or_nan(row.get(pval_col)) if pval_col else float("nan")

        if math.isfinite(pep_val):
            rows_with_peptides += 1
        if math.isfinite(sm_val):
            rows_with_sm += 1
        if math.isfinite(cns_val):
            rows_with_cns += 1
        if math.isfinite(pval):
            rows_with_pvalue += 1

        for gid in ids:
            if math.isfinite(pep_val):
                grouped_pep[gid].append(pep_val)
            else:
                grouped_pep.setdefault(gid, [])
            if math.isfinite(sm_val):
                grouped_sm[gid].append(sm_val)
            if math.isfinite(cns_val):
                grouped_cns[gid].append(cns_val)
            if math.isfinite(pval):
                grouped_pval[gid].append(pval)

    lookup: dict[str, dict[str, float]] = {}
    for gid in grouped_pep.keys():
        peps = grouped_pep[gid]
        sms = grouped_sm.get(gid, [])
        cnss = grouped_cns.get(gid, [])
        pvals = grouped_pval.get(gid, [])

        sm_mean = float(np.mean(sms)) if sms else float("nan")
        cns_mean = float(np.mean(cnss)) if cnss else float("nan")
        diff = (
            cns_mean - sm_mean
            if (math.isfinite(cns_mean) and math.isfinite(sm_mean))
            else float("nan")
        )
        lookup[gid] = {
            "peptide_count": float(max(peps)) if peps else float("nan"),
            "sm_mean": sm_mean,
            "cns_mean": cns_mean,
            "cns_vs_sm_diff": diff,
            "pvalue": float(min(pvals)) if pvals else float("nan"),
        }

    quant_cols_detected: list[str] = []
    if pep_col is not None:
        quant_cols_detected.append(pep_col)
    if sm_avg_col is not None:
        quant_cols_detected.append(sm_avg_col)
    quant_cols_detected.extend(sm_rep_cols)
    if cns_avg_col is not None:
        quant_cols_detected.append(cns_avg_col)
    quant_cols_detected.extend(cns_rep_cols)
    if pval_col is not None:
        quant_cols_detected.append(pval_col)

    quant_issues: list[str] = []
    if valid_rows > 0:
        if pep_col is None:
            quant_issues.append("peptide count column missing")
        elif rows_with_peptides == 0:
            quant_issues.append(
                f"peptide column '{pep_col}' yielded 0 finite values across {valid_rows} rows"
            )
        if sm_avg_col is None and not sm_rep_cols:
            quant_issues.append("SM abundance column(s) missing")
        elif rows_with_sm == 0:
            quant_issues.append(
                f"SM abundance column(s) yielded 0 finite values across {valid_rows} rows"
            )
        if cns_avg_col is None and not cns_rep_cols:
            quant_issues.append("CNS abundance column(s) missing")
        elif rows_with_cns == 0:
            quant_issues.append(
                f"CNS abundance column(s) yielded 0 finite values across {valid_rows} rows"
            )
        if pval_col is None:
            quant_issues.append("p-value / T-test column missing")
        elif rows_with_pvalue == 0:
            quant_issues.append(
                f"p-value column '{pval_col}' yielded 0 finite values across {valid_rows} rows"
            )

    quant_warning_msg: str | None = None
    if quant_issues:
        quant_warning_msg = (
            "Proteomics quantitative coverage issue(s) detected "
            f"(valid_rows={valid_rows}): {'; '.join(quant_issues)}. "
            "Verify multi-row header parsing or source workbook column names."
        )
        warnings.warn(quant_warning_msg, UserWarning, stacklevel=2)

    stats: dict[str, Any] = {
        "proteomics_valid_rows": valid_rows,
        "proteomics_multi_id_group_rows": multi_id_rows,
        "proteomics_unique_ids": len(lookup),
        "proteomics_rows_with_peptides": rows_with_peptides,
        "proteomics_rows_with_sm_abundance": rows_with_sm,
        "proteomics_rows_with_cns_abundance": rows_with_cns,
        "proteomics_rows_with_pvalue": rows_with_pvalue,
        "quantitative_columns_detected": quant_cols_detected,
        "quantitative_coverage_warning": quant_warning_msg,
    }
    return lookup, stats


# ---------------------------------------------------------------------------
# Tier-level summary & exact Fisher's exact tests
# ---------------------------------------------------------------------------


def summarize_proteomics_by_tier(annotated_df: pd.DataFrame) -> pd.DataFrame:
    """Compute detection rates per Evidence_Tier and exact Fisher tests vs. comparators."""
    if annotated_df.empty or "Evidence_Tier" not in annotated_df.columns:
        return pd.DataFrame(columns=TIER_SUMMARY_COLUMNS)

    work = annotated_df.copy()
    work["Gene_ID_Norm"] = work["Gene_ID"].map(normalize_tsm_gene_id)
    empty_mask = work["Gene_ID_Norm"] == ""
    if empty_mask.any() and "Protein_ID" in work.columns:
        work.loc[empty_mask, "Gene_ID_Norm"] = work.loc[empty_mask, "Protein_ID"].map(
            normalize_tsm_gene_id
        )

    # Collapse to gene-level per tier (avoids isoform pseudoreplication in Fisher tests)
    tier_prot_counts = work.groupby("Evidence_Tier", sort=False).size().to_dict()
    gene_tier_df = (
        work.groupby(["Evidence_Tier", "Gene_ID_Norm"], sort=False, as_index=False)
        .agg(
            Detected=("Detected_in_Cyst_Proteome", "any"),
            HighConf=("Proteomics_HighConf_2Peptides", "any"),
        )
    )

    preferred_order = [
        "Tier1_Surface_Secreted_Adhesin",
        "Tier2_Intracellular_Adhesome_Linker",
        "Tier2_Sarcomeric_Signaling_FNIII_Ig",
        "Tier3_Homology_Only_Unconfirmed",
        "Ambiguous_Incomplete",
        "Non_Adhesin",
    ]
    present_tiers = list(gene_tier_df["Evidence_Tier"].unique())
    ordered_tiers = [t for t in preferred_order if t in present_tiers] + [
        t for t in sorted(present_tiers) if t not in preferred_order
    ]

    tier_stats: dict[str, tuple[int, int, int, int]] = {}
    for tier in ordered_tiers:
        sub = gene_tier_df[gene_tier_df["Evidence_Tier"] == tier]
        n_genes = int(len(sub))
        n_det = int(sub["Detected"].sum())
        n_hc = int(sub["HighConf"].sum())
        n_prot = int(tier_prot_counts.get(tier, 0))
        tier_stats[tier] = (n_prot, n_genes, n_det, n_hc)

    rows: list[dict[str, Any]] = []
    for comparator in COMPARATOR_TIERS:
        _, comp_genes, comp_det, comp_hc = tier_stats.get(comparator, (0, 0, 0, 0))
        comp_det_pct = round(100.0 * comp_det / comp_genes, 4) if comp_genes > 0 else float("nan")
        comp_hc_pct = round(100.0 * comp_hc / comp_genes, 4) if comp_genes > 0 else float("nan")

        comp_rows: list[dict[str, Any]] = []
        p_greater_any_list: list[float] = []
        p_greater_hc_list: list[float] = []

        for tier in ordered_tiers:
            n_prot, n_genes, n_det, n_hc = tier_stats[tier]
            any_pct = round(100.0 * n_det / n_genes, 4) if n_genes > 0 else float("nan")
            hc_pct = round(100.0 * n_hc / n_genes, 4) if n_genes > 0 else float("nan")

            if tier == comparator or comp_genes == 0 or n_genes == 0:
                or_any, p_g_any, p_2_any = float("nan"), float("nan"), float("nan")
                or_hc, p_g_hc, p_2_hc = float("nan"), float("nan"), float("nan")
            else:
                or_any, p_g_any, p_2_any = fisher_exact_2x2(
                    a=n_det,
                    b=n_genes - n_det,
                    c=comp_det,
                    d=comp_genes - comp_det,
                )
                or_hc, p_g_hc, p_2_hc = fisher_exact_2x2(
                    a=n_hc,
                    b=n_genes - n_hc,
                    c=comp_hc,
                    d=comp_genes - comp_hc,
                )

            p_greater_any_list.append(p_g_any)
            p_greater_hc_list.append(p_g_hc)

            comp_rows.append(
                {
                    "Evidence_Tier": tier,
                    "Comparator_Tier": comparator,
                    "Total_Proteins": n_prot,
                    "Unique_Genes": n_genes,
                    "Any_Detected_Genes": n_det,
                    "Any_Detected_Pct": any_pct,
                    "HighConf_2Pep_Genes": n_hc,
                    "HighConf_2Pep_Pct": hc_pct,
                    "Comparator_Genes": comp_genes,
                    "Comparator_Any_Detected_Genes": comp_det,
                    "Comparator_Any_Detected_Pct": comp_det_pct,
                    "Odds_Ratio": round(or_any, 6) if math.isfinite(or_any) else or_any,
                    "Fisher_P_Greater": p_g_any,
                    "Fisher_P_TwoSided": p_2_any,
                    "BH_FDR_Greater": float("nan"),
                    "Comparator_HighConf_2Pep_Genes": comp_hc,
                    "Comparator_HighConf_2Pep_Pct": comp_hc_pct,
                    "HighConf_Odds_Ratio": round(or_hc, 6) if math.isfinite(or_hc) else or_hc,
                    "HighConf_Fisher_P_Greater": p_g_hc,
                    "HighConf_Fisher_P_TwoSided": p_2_hc,
                    "HighConf_BH_FDR_Greater": float("nan"),
                }
            )

        q_any = benjamini_hochberg(p_greater_any_list)
        q_hc = benjamini_hochberg(p_greater_hc_list)
        for idx, r in enumerate(comp_rows):
            r["BH_FDR_Greater"] = float(q_any[idx])
            r["HighConf_BH_FDR_Greater"] = float(q_hc[idx])

        rows.extend(comp_rows)

    return pd.DataFrame(rows, columns=TIER_SUMMARY_COLUMNS)


# ---------------------------------------------------------------------------
# End-to-end annotation workflow
# ---------------------------------------------------------------------------


def _sanitize_for_json(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): _sanitize_for_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_sanitize_for_json(v) for v in obj]
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        return val if math.isfinite(val) else None
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    return obj


def annotate_cyst_proteomics(
    gene_catalog_path: str | Path,
    proteomics_path: str | Path | None = None,
    download_s2: bool = False,
    sheet: str | int | None = None,
    min_peptides_highconf: int = 2,
    output_dir: str | Path | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Join WBPS18 adhesome gene catalog against Navarrete-Perea et al. (2017) cyst proteome."""
    out_dir = Path(output_dir) if output_dir is not None else Path("data/analysis/proteomics_support")

    downloaded_now = False
    if download_s2:
        target_prot_path = (
            Path(proteomics_path)
            if proteomics_path is not None
            else (out_dir / "navarrete_perea_2017_S2_Data.xlsx")
        )
        download_navarrete_perea_s2(target_prot_path)
        downloaded_now = True
        resolved_prot_path = target_prot_path
    else:
        if proteomics_path is None:
            raise ValueError("Either --proteomics or --download-s2 must be provided.")
        resolved_prot_path = Path(proteomics_path)
        if not resolved_prot_path.is_file():
            raise FileNotFoundError(f"Proteomics file not found: {resolved_prot_path}")

    cat_path = Path(gene_catalog_path)
    cat_sep = "\t" if cat_path.suffix.lower() in {".tsv", ".txt"} else ","
    catalog_df = pd.read_csv(cat_path, sep=cat_sep)

    if "Gene_ID" not in catalog_df.columns and "Protein_ID" not in catalog_df.columns:
        raise ValueError(
            f"Gene catalog '{cat_path}' must contain 'Gene_ID' or 'Protein_ID'."
        )

    prot_df, selected_sheet = read_proteomics_table(resolved_prot_path, sheet=sheet)
    col_map = detect_proteomics_columns(prot_df)
    prot_lookup, prot_stats = build_proteomics_lookup(prot_df, col_map)
    quant_coverage_warning = prot_stats.pop("quantitative_coverage_warning", None)

    # Normalize catalog gene & protein IDs for robust matching
    if "Gene_ID" in catalog_df.columns:
        cat_gene_ids = catalog_df["Gene_ID"].map(normalize_tsm_gene_id)
    else:
        cat_gene_ids = catalog_df["Protein_ID"].map(normalize_tsm_gene_id)

    if "Protein_ID" in catalog_df.columns:
        cat_prot_norm_ids = catalog_df["Protein_ID"].map(normalize_tsm_gene_id)
    else:
        cat_prot_norm_ids = cat_gene_ids

    catalog_id_set = set(cat_gene_ids[cat_gene_ids != ""]) | set(
        cat_prot_norm_ids[cat_prot_norm_ids != ""]
    )
    prot_id_set = set(prot_lookup.keys())
    matched_ids = prot_id_set & catalog_id_set
    unmatched_ids = sorted(prot_id_set - catalog_id_set)

    proteomics_total_ids = len(prot_id_set)
    matched_to_wbps18 = len(matched_ids)
    match_rate_pct = (
        round(100.0 * matched_to_wbps18 / proteomics_total_ids, 4)
        if proteomics_total_ids > 0
        else 0.0
    )

    detected_list: list[bool] = []
    highconf_list: list[bool] = []
    pep_list: list[float] = []
    sm_list: list[float] = []
    cns_list: list[float] = []
    diff_list: list[float] = []
    pval_list: list[float] = []
    note_list: list[str] = []

    for gid, pid_norm in zip(cat_gene_ids, cat_prot_norm_ids):
        rec = prot_lookup.get(gid) or prot_lookup.get(pid_norm)
        if rec is None:
            detected_list.append(False)
            highconf_list.append(False)
            pep_list.append(float("nan"))
            sm_list.append(float("nan"))
            cns_list.append(float("nan"))
            diff_list.append(float("nan"))
            pval_list.append(float("nan"))
            note_list.append(UNDETECTED_INTERPRETATION_NOTE)
        else:
            pep = rec["peptide_count"]
            is_hc = math.isfinite(pep) and (pep >= float(min_peptides_highconf))
            detected_list.append(True)
            highconf_list.append(is_hc)
            pep_list.append(pep)
            sm_list.append(rec["sm_mean"])
            cns_list.append(rec["cns_mean"])
            diff_list.append(rec["cns_vs_sm_diff"])
            pval_list.append(rec["pvalue"])
            note_list.append(DETECTED_INTERPRETATION_NOTE)

    annotated_df = catalog_df.copy()
    annotated_df["Detected_in_Cyst_Proteome"] = detected_list
    annotated_df["Proteomics_HighConf_2Peptides"] = highconf_list
    annotated_df["Proteomics_Peptide_Count"] = pep_list
    annotated_df["SM_Mean_Abundance"] = sm_list
    annotated_df["CNS_Mean_Abundance"] = cns_list
    annotated_df["CNS_vs_SM_Diff"] = diff_list
    annotated_df["Proteomics_PValue"] = pval_list
    annotated_df["Proteomics_Interpretation_Note"] = note_list

    tier_df = summarize_proteomics_by_tier(annotated_df)

    # Audit unique detected genes in catalog
    unique_cat_genes = int(cat_gene_ids[cat_gene_ids != ""].nunique())
    det_genes_df = pd.DataFrame(
        {
            "Gene_ID": cat_gene_ids,
            "Detected": detected_list,
            "HighConf": highconf_list,
        }
    )
    det_by_gene = det_genes_df[det_genes_df["Gene_ID"] != ""].groupby("Gene_ID").any()
    cat_detected_genes = int(det_by_gene["Detected"].sum()) if not det_by_gene.empty else 0
    cat_highconf_genes = int(det_by_gene["HighConf"].sum()) if not det_by_gene.empty else 0

    single_pep_genes = cat_detected_genes - cat_highconf_genes

    manifest: dict[str, Any] = _sanitize_for_json(
        {
            "analysis": "larval_cyst_proteomics_support",
            "generated_utc": datetime.now(timezone.utc).isoformat(),
            "source_citation": NAVARRETE_PEREA_CITATION,
            "source_identifiers": {
                "pmc": "PMC5634658",
                "pride": "PXD005270",
                "s2_data_url": NAVARRETE_PEREA_S2_URL,
            },
            "provenance": {
                "gene_catalog_path": str(cat_path),
                "gene_catalog_sha256": compute_sha256(cat_path),
                "proteomics_path": str(resolved_prot_path),
                "proteomics_sha256": compute_sha256(resolved_prot_path),
                "downloaded_via_s2_flag": downloaded_now,
                "selected_sheet": selected_sheet,
                "detected_columns": col_map,
                "min_peptides_highconf": int(min_peptides_highconf),
            },
            "id_match_audit": {
                "Proteomics_Total_IDs": proteomics_total_ids,
                "Matched_To_WBPS18": matched_to_wbps18,
                "Match_Rate_Pct": match_rate_pct,
                "Unmatched_Proteomics_IDs_Count": len(unmatched_ids),
                "Unmatched_Sample_IDs": unmatched_ids[:20],
                **prot_stats,
            },
            "quantitative_coverage_warning": quant_coverage_warning,
            "catalog_detection_summary": {
                "Catalog_Total_Proteins": int(len(annotated_df)),
                "Catalog_Unique_Genes": unique_cat_genes,
                "Catalog_Detected_Genes": cat_detected_genes,
                "Catalog_HighConf_2Peptides_Genes": cat_highconf_genes,
                "Catalog_Single_Or_Unquantified_Peptide_Genes": single_pep_genes,
            },
            "caveats": [
                DETECTED_INTERPRETATION_NOTE,
                (
                    "Peptide ambiguity caveat: single-peptide identifications carry elevated "
                    "false-positive and paralog/isoform assignment uncertainty; multi-peptide "
                    f"support (Proteomics_HighConf_2Peptides, >= {min_peptides_highconf} "
                    "peptides) should be prioritized, and shared tryptic peptides among "
                    "tandem-repeat or closely related paralogs cannot uniquely resolve isoforms."
                ),
                (
                    "Cross-release ID caveat: Navarrete-Perea et al. (2017) searched an earlier "
                    "Taenia solium proteome release; unmatched TsM_ IDs are audited explicitly "
                    "in id_match_audit."
                ),
            ],
        }
    )

    if output_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
        annotated_df.to_csv(out_dir / "adhesome_proteomics_support.csv", index=False)
        tier_df.to_csv(out_dir / "proteomics_support_by_tier.csv", index=False)
        (out_dir / "proteomics_support_manifest.json").write_text(
            json.dumps(manifest, indent=2) + "\n",
            encoding="utf-8",
        )

    return annotated_df, tier_df, manifest


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser for larval cyst proteomics support lookup."""
    parser = argparse.ArgumentParser(
        description=(
            "Join the WBPS18 adhesome gene catalog against Navarrete-Perea et al. "
            "(2017, PLOS NTDs, PMC5634658 / PXD005270 S2 Data) to annotate larval "
            "cyst protein-level existence evidence per gene and Evidence_Tier."
        )
    )
    parser.add_argument(
        "--gene-catalog",
        required=True,
        help="Path to adhesome_gene_catalog.csv produced by analysis/deconvolve_adhesome.py.",
    )
    parser.add_argument(
        "--proteomics",
        default=None,
        help=(
            "Path to local Navarrete-Perea S2 Data (.xlsx, .tsv, or .csv). When combined "
            "with --download-s2, specifies the local destination path for the downloaded file."
        ),
    )
    parser.add_argument(
        "--download-s2",
        action="store_true",
        default=False,
        help=(
            "Download Navarrete-Perea et al. (2017) S2 Data from "
            f"{NAVARRETE_PEREA_S2_URL} to --proteomics (or <output-dir>/navarrete_perea_2017_S2_Data.xlsx) "
            "with SHA-256 logging."
        ),
    )
    parser.add_argument(
        "--sheet",
        default="auto",
        help="Optional worksheet name or 0-based index for .xlsx input (default: auto).",
    )
    parser.add_argument(
        "--min-peptides-highconf",
        type=int,
        default=2,
        help=(
            "Minimum peptide count required for Proteomics_HighConf_2Peptides "
            "(default: 2)."
        ),
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        default="data/analysis/proteomics_support",
        help=(
            "Output directory for adhesome_proteomics_support.csv, "
            "proteomics_support_by_tier.csv, and proteomics_support_manifest.json."
        ),
    )
    return parser


def main(argv: Sequence[str] | None = None) -> None:
    """CLI entry point."""
    args = build_parser().parse_args(argv)
    annotated_df, tier_df, manifest = annotate_cyst_proteomics(
        gene_catalog_path=args.gene_catalog,
        proteomics_path=args.proteomics,
        download_s2=args.download_s2,
        sheet=args.sheet,
        min_peptides_highconf=args.min_peptides_highconf,
        output_dir=args.output_dir,
    )

    audit = manifest["id_match_audit"]
    print(
        f"\nAnnotated {len(annotated_df)} WBPS18 proteins against Navarrete-Perea et al. (2017) "
        f"(WBPS18 match rate: {audit['Matched_To_WBPS18']}/{audit['Proteomics_Total_IDs']} = "
        f"{audit['Match_Rate_Pct']:.2f}%) -> {args.output_dir}"
    )
    if not tier_df.empty:
        print("\nProteomics support by Evidence_Tier (vs Non_Adhesin):")
        sub = tier_df[tier_df["Comparator_Tier"] == "Non_Adhesin"]
        print(
            sub[
                [
                    "Evidence_Tier",
                    "Unique_Genes",
                    "Any_Detected_Genes",
                    "Any_Detected_Pct",
                    "HighConf_2Pep_Genes",
                    "HighConf_2Pep_Pct",
                    "Odds_Ratio",
                    "Fisher_P_Greater",
                    "BH_FDR_Greater",
                ]
            ].to_string(index=False)
        )
    print()


if __name__ == "__main__":
    main()
