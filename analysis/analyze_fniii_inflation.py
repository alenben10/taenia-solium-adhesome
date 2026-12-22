"""FNIII/Ig repeat, protein-length, exon-number, and sarcomeric inflation analysis.

Directly tests whether apparent Fibronectin (or any target adhesin family) and
overall adhesome HSP/interval abundance persists after accounting for protein
length, exon count, tandem FNIII/Ig repeat architecture, and giant intracellular
sarcomeric/signaling confounders.

Zero external dependencies beyond Python 3.10+ standard library, ``numpy``, and
``pandas`` (pure-``numpy`` multivariate OLS with HC3 heteroskedasticity-consistent
standard errors and exact pure-Python Student-t p-values & 95%% CIs via
regularized incomplete beta).

Outputs written to ``--output-dir``:
- ``gene_inflation_features.csv``: per-gene merged feature table.
- ``fniii_inflation_regression.csv``: HC3-robust OLS regression results.
- ``fniii_leave_giant_out_sensitivity.csv``: leave-giant-out sensitivity across
  five cohorts with deterministic bootstrap 95%% CIs on target-family HSP reduction.
- ``fniii_inflation_manifest.json``: cohort counts, key regression coefficients,
  and explicit interpretive notes.
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import re
import sys
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Sequence, TextIO
from urllib.parse import unquote

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# Constants & schemas
# ---------------------------------------------------------------------------

FEATURE_COLUMNS: list[str] = [
    "Gene_ID",
    "Protein_ID",
    "Protein_Length_aa",
    "Exon_Count",
    "FNIII_Count",
    "Ig_Count",
    "Total_FNIII_Ig_Repeats",
    "Evidence_Tier",
    "Is_Target_Family",
    "Is_Sarcomeric_Signaling_FNIII_Ig",
    "Is_Tier1_Surface_Adhesin",
    "Homology_HSP_Count",
    "Adhesome_HSP_Count",
    "Target_Family_HSP_Count",
    "Intervals_Per_Gene",
    "Exonic_Intervals_Per_Gene",
    "Target_Family_Intervals_Per_Gene",
]

REGRESSION_COLUMNS: list[str] = [
    "Model_Name",
    "Outcome",
    "Cohort",
    "Predictor",
    "Beta",
    "SE_HC3",
    "T_Stat",
    "P_Value",
    "CI95_Lower",
    "CI95_Upper",
    "N",
    "DF_Resid",
    "R2",
    "Adj_R2",
    "Dropped_Predictors",
]

SENSITIVITY_COLUMNS: list[str] = [
    "Cohort",
    "Exclusion_Rule",
    "Genes_Retained",
    "Genes_Pct_Retained",
    "Total_Adhesome_Genes",
    "Total_Adhesome_HSPs",
    "Total_Adhesome_HSPs_Pct_Reduction",
    "Tier1_Surface_Adhesin_Genes",
    "Target_Family_Genes",
    "Target_Family_Genes_Pct_Reduction",
    "Target_Family_HSPs",
    "Target_Family_HSPs_Pct_Reduction",
    "Target_Family_HSPs_Pct_Reduction_CI95_Low",
    "Target_Family_HSPs_Pct_Reduction_CI95_High",
    "Target_Family_Intervals",
    "Target_Family_Intervals_Pct_Reduction",
]

_GENE_FEATURE_TYPES: frozenset[str] = frozenset(
    {"gene", "pseudogene", "ncrna_gene", "protein_coding_gene"}
)
_TRANSCRIPT_FEATURE_TYPES: frozenset[str] = frozenset(
    {
        "mrna",
        "transcript",
        "pseudogenic_transcript",
        "ncrna",
        "lnc_rna",
        "primary_transcript",
        "nontranslating_cds",
    }
)
_ISOFORM_SUFFIX_RE = re.compile(
    r"(?:\.(?:t|p)?\d+|-(?:t|p)\d+(?:_\d+)?|_(?:t|p)\d+)$",
    re.IGNORECASE,
)


# ---------------------------------------------------------------------------
# Pure-Python exact Student-t & incomplete beta helpers (zero SciPy)
# ---------------------------------------------------------------------------


def _betacf(a: float, b: float, x: float, max_iter: int = 300, eps: float = 3.0e-14) -> float:
    """Evaluate continued fraction for regularized incomplete beta via Lentz's method."""
    fpmin = 1.0e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, max_iter + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c

        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def regularized_incomplete_beta(a: float, b: float, x: float) -> float:
    """Compute exact regularized incomplete beta function I_x(a, b)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    if a <= 0.0 or b <= 0.0:
        return float("nan")
    log_bt = (
        math.lgamma(a + b)
        - math.lgamma(a)
        - math.lgamma(b)
        + a * math.log(x)
        + b * math.log(1.0 - x)
    )
    bt = math.exp(log_bt) if log_bt > -745.0 else 0.0
    if x < (a + 1.0) / (a + b + 2.0):
        val = bt * _betacf(a, b, x) / a
    else:
        val = 1.0 - bt * _betacf(b, a, 1.0 - x) / b
    return min(max(val, 0.0), 1.0)


def student_t_two_sided_pvalue(t_stat: float, df: float) -> float:
    """Compute exact two-sided Student-t p-value for ``t_stat`` and ``df``."""
    if not math.isfinite(df) or df <= 0.0 or math.isnan(t_stat):
        return float("nan")
    if math.isinf(t_stat):
        return 0.0
    if t_stat == 0.0:
        return 1.0
    x = df / (df + t_stat * t_stat)
    return regularized_incomplete_beta(0.5 * df, 0.5, x)


def student_t_critical_value(df: float, alpha: float = 0.05) -> float:
    """Compute exact two-sided Student-t critical value t_{1 - alpha/2, df} via bisection."""
    if not math.isfinite(df) or df <= 0.0 or not (0.0 < alpha < 1.0):
        return float("nan")
    lo = 0.0
    hi = 2.0
    while student_t_two_sided_pvalue(hi, df) > alpha and hi < 1.0e9:
        hi *= 2.0
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if student_t_two_sided_pvalue(mid, df) > alpha:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------------
# File & ID normalization helpers
# ---------------------------------------------------------------------------


def _open_text(path: Path) -> TextIO:
    """Open plain text or ``.gz`` compressed files transparently."""
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def normalize_gene_id(raw_id: Any) -> str:
    """Normalize WBPS18 gene/transcript/protein identifiers to canonical Gene_ID."""
    if raw_id is None or (isinstance(raw_id, float) and math.isnan(raw_id)):
        return ""
    token = str(raw_id).strip()
    if not token or token.lower() == "nan":
        return ""
    token = token.split()[0]
    for prefix in ("gene:", "transcript:", "protein:", "pseudogene:", "ncRNA_gene:"):
        if token.startswith(prefix):
            token = token[len(prefix) :]
            break
    stripped = _ISOFORM_SUFFIX_RE.sub("", token)
    return stripped or token


def _merge_intervals(intervals: Sequence[tuple[int, int]]) -> list[tuple[int, int]]:
    """Merge overlapping or adjacent 1-based inclusive intervals."""
    if not intervals:
        return []
    ordered = sorted(intervals)
    merged: list[tuple[int, int]] = [ordered[0]]
    for s, e in ordered[1:]:
        prev_s, prev_e = merged[-1]
        if s <= prev_e + 1:
            merged[-1] = (prev_s, max(prev_e, e))
        else:
            merged.append((s, e))
    return merged


def _parse_gff3_attributes(attr_str: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for item in attr_str.split(";"):
        item = item.strip()
        if not item or "=" not in item:
            continue
        key, val = item.split("=", 1)
        attrs[key.strip()] = unquote(val.strip())
    return attrs


def parse_gff3_exon_counts(gff3_path: str | Path) -> dict[str, int]:
    """Stream WBPS18 GFF3 (plain or ``.gz``) and count merged exons per Gene_ID.

    Falls back to merged CDS segment counts only for genes with CDS records and
    no explicit ``exon`` records.
    """
    path = Path(gff3_path)
    raw_to_clean: dict[str, str] = {}
    transcript_to_genes: dict[str, list[str]] = defaultdict(list)
    deferred_exons: list[tuple[list[str], int, int]] = []
    deferred_cds: list[tuple[list[str], int, int]] = []

    with _open_text(path) as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line:
                continue
            if line == "##FASTA":
                break
            if line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 9:
                continue

            ftype = fields[2].strip().lower()
            try:
                start = int(fields[3])
                end = int(fields[4])
            except ValueError:
                continue
            if start > end:
                start, end = end, start

            attrs = _parse_gff3_attributes(fields[8])
            feat_id = attrs.get("ID", "").strip()
            parent_str = attrs.get("Parent", "")
            parents = [p.strip() for p in parent_str.split(",") if p.strip()]

            if ftype in _GENE_FEATURE_TYPES:
                raw_gid = feat_id or attrs.get("Name", "").strip()
                if raw_gid:
                    raw_to_clean[raw_gid] = normalize_gene_id(raw_gid)
                    name_val = attrs.get("Name", "").strip()
                    if name_val:
                        raw_to_clean.setdefault(name_val, normalize_gene_id(name_val))
            elif ftype in _TRANSCRIPT_FEATURE_TYPES:
                if feat_id:
                    for pid in parents:
                        if pid not in transcript_to_genes[feat_id]:
                            transcript_to_genes[feat_id].append(pid)
            elif ftype == "exon" and parents:
                deferred_exons.append((parents, start, end))
            elif ftype == "cds" and parents:
                deferred_cds.append((parents, start, end))

    exons_by_gene: dict[str, list[tuple[int, int]]] = defaultdict(list)
    cds_by_gene: dict[str, list[tuple[int, int]]] = defaultdict(list)

    def _resolve_clean_genes(parents: Sequence[str]) -> set[str]:
        resolved: set[str] = set()
        for pid in parents:
            if pid in raw_to_clean:
                resolved.add(raw_to_clean[pid])
            elif pid in transcript_to_genes:
                for gid in transcript_to_genes[pid]:
                    resolved.add(raw_to_clean.get(gid, normalize_gene_id(gid)))
            else:
                norm = normalize_gene_id(pid)
                if norm:
                    resolved.add(norm)
        return resolved

    for parents, start, end in deferred_exons:
        for gid in _resolve_clean_genes(parents):
            exons_by_gene[gid].append((start, end))

    for parents, start, end in deferred_cds:
        for gid in _resolve_clean_genes(parents):
            cds_by_gene[gid].append((start, end))

    all_genes = set(raw_to_clean.values()) | set(exons_by_gene.keys()) | set(cds_by_gene.keys())
    counts: dict[str, int] = {}
    for gid in all_genes:
        if not gid:
            continue
        if exons_by_gene.get(gid):
            counts[gid] = len(_merge_intervals(exons_by_gene[gid]))
        elif cds_by_gene.get(gid):
            counts[gid] = len(_merge_intervals(cds_by_gene[gid]))
        else:
            counts[gid] = 0
    return counts


def parse_reconciliation_counts_with_family(
    reconciliation_path: str | Path,
    target_family: str,
) -> tuple[dict[str, tuple[int, int, int]], bool]:
    """Aggregate ``(Intervals, Exonic_Intervals, Target_Family_Intervals)`` per gene.

    When the reconciliation table includes ``Primary_Family``, target-family
    intervals are counted strictly from rows whose ``Primary_Family`` matches
    ``target_family`` (case-insensitive). Returns ``(counts_map, has_primary_family)``.
    """
    path = Path(reconciliation_path)
    sep = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
    df = pd.read_csv(path, sep=sep, dtype=str)
    if "Assigned_Gene_ID" not in df.columns:
        raise ValueError(
            f"Reconciliation table '{path}' is missing required column 'Assigned_Gene_ID'."
        )

    rec_col = "Reconciliation_Class" if "Reconciliation_Class" in df.columns else None
    has_primary_family = "Primary_Family" in df.columns
    target_lower = target_family.strip().lower()

    total_counts: dict[str, int] = defaultdict(int)
    exonic_counts: dict[str, int] = defaultdict(int)
    target_counts: dict[str, int] = defaultdict(int)

    for row in df.itertuples(index=False):
        raw_gid = getattr(row, "Assigned_Gene_ID", "")
        gid = normalize_gene_id(raw_gid)
        if not gid:
            continue
        total_counts[gid] += 1
        if rec_col is not None:
            raw_cls = getattr(row, "Reconciliation_Class", "")
            rcls = "" if pd.isna(raw_cls) else str(raw_cls).strip()
            if rcls == "Annotated_Exonic":
                exonic_counts[gid] += 1
        if has_primary_family:
            raw_fam = getattr(row, "Primary_Family", "")
            fam = "" if pd.isna(raw_fam) else str(raw_fam).strip().lower()
            if fam == target_lower:
                target_counts[gid] += 1

    counts = {
        gid: (total_counts[gid], exonic_counts.get(gid, 0), target_counts.get(gid, 0))
        for gid in total_counts
    }
    return counts, has_primary_family


def parse_reconciliation_counts(
    reconciliation_path: str | Path,
    target_family: str | None = None,
) -> dict[str, tuple[int, int]] | dict[str, tuple[int, int, int]]:
    """Aggregate interval counts per ``Assigned_Gene_ID`` from Phase B2 CSV.

    When ``target_family`` is ``None`` (default), returns backward-compatible
    2-tuples ``(Intervals_Per_Gene, Exonic_Intervals_Per_Gene)``. When
    ``target_family`` is provided, returns 3-tuples
    ``(Intervals_Per_Gene, Exonic_Intervals_Per_Gene, Target_Family_Intervals_Per_Gene)``.
    """
    counts3, _ = parse_reconciliation_counts_with_family(
        reconciliation_path,
        target_family or "",
    )
    if target_family is None:
        return {gid: (tot, ex) for gid, (tot, ex, _tf) in counts3.items()}
    return counts3


# ---------------------------------------------------------------------------
# Catalog ingestion & per-gene feature construction
# ---------------------------------------------------------------------------


def _split_families(raw_val: Any) -> list[str]:
    if raw_val is None or (isinstance(raw_val, float) and math.isnan(raw_val)):
        return []
    text = str(raw_val).strip()
    if not text or text.lower() == "nan":
        return []
    return [tok.strip() for tok in re.split(r"[;|,]+", text) if tok.strip()]


def _extract_target_family_hsp_from_json(raw_json: Any, target_lower: str) -> float:
    if raw_json is None or (isinstance(raw_json, float) and math.isnan(raw_json)):
        return float("nan")
    text = str(raw_json).strip()
    if not text or text.lower() == "nan":
        return 0.0
    try:
        parsed = json.loads(text)
    except json.JSONDecodeError:
        return float("nan")
    if not isinstance(parsed, dict):
        return float("nan")
    for k, v in parsed.items():
        if str(k).strip().lower() == target_lower:
            try:
                return float(v)
            except (TypeError, ValueError):
                return 0.0
    return 0.0


def build_gene_inflation_features(
    catalog_path: str | Path,
    target_family: str = "Fibronectin",
    gff3_path: str | Path | None = None,
    reconciliation_path: str | Path | None = None,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Load WBPS18 adhesome catalog and build per-gene inflation feature table."""
    cat_path = Path(catalog_path)
    sep = "\t" if cat_path.suffix.lower() in {".tsv", ".txt"} else ","
    raw_df = pd.read_csv(cat_path, sep=sep)

    required_cols = [
        "Protein_ID",
        "Gene_ID",
        "Protein_Length_aa",
        "FNIII_Count",
        "Ig_Count",
        "Evidence_Tier",
        "Legacy_Regex_Families",
        "Homology_HSP_Count",
    ]
    missing = [c for c in required_cols if c not in raw_df.columns]
    if missing:
        raise ValueError(
            f"Gene catalog '{cat_path}' is missing required column(s): {', '.join(missing)}"
        )

    df = raw_df.copy()
    df["Gene_ID_Norm"] = df["Gene_ID"].map(normalize_gene_id)
    empty_gene_mask = df["Gene_ID_Norm"] == ""
    if empty_gene_mask.any():
        df.loc[empty_gene_mask, "Gene_ID_Norm"] = df.loc[empty_gene_mask, "Protein_ID"].map(
            normalize_gene_id
        )

    df["Protein_Length_aa"] = pd.to_numeric(df["Protein_Length_aa"], errors="coerce").fillna(0.0)
    df["FNIII_Count"] = pd.to_numeric(df["FNIII_Count"], errors="coerce").fillna(0).astype(int)
    df["Ig_Count"] = pd.to_numeric(df["Ig_Count"], errors="coerce").fillna(0).astype(int)
    df["Total_FNIII_Ig_Repeats"] = df["FNIII_Count"] + df["Ig_Count"]
    df["Homology_HSP_Count"] = (
        pd.to_numeric(df["Homology_HSP_Count"], errors="coerce").fillna(0.0)
    )
    if "Unique_Adhesome_HSPs" in df.columns:
        df["Adhesome_HSP_Count"] = (
            pd.to_numeric(df["Unique_Adhesome_HSPs"], errors="coerce").fillna(0.0)
        )
        adhesome_hsp_source = "Unique_Adhesome_HSPs"
    else:
        df["Adhesome_HSP_Count"] = df["Homology_HSP_Count"]
        adhesome_hsp_source = "Homology_HSP_Count_fallback"
    df["Evidence_Tier"] = df["Evidence_Tier"].fillna("Non_Adhesin").astype(str).str.strip()

    target_lower = target_family.strip().lower()
    target_col_slug = re.sub(r"[^a-z0-9]+", "_", target_lower).strip("_") + "_hsp_count"
    explicit_col: str | None = None
    for col in df.columns:
        norm_col = re.sub(r"[^a-z0-9]+", "_", col.strip().lower()).strip("_")
        if norm_col == target_col_slug:
            explicit_col = col
            break

    has_json_col = "Family_HSP_Counts_JSON" in df.columns

    # Determine target-family membership and HSP counts per protein row
    in_legacy = df["Legacy_Regex_Families"].map(
        lambda v: any(f.lower() == target_lower for f in _split_families(v))
    )

    if explicit_col is not None:
        hsp_source = f"explicit_column:{explicit_col}"
        target_hsps = pd.to_numeric(df[explicit_col], errors="coerce").fillna(0.0)
        is_target = in_legacy | (target_hsps > 0.0)
    elif has_json_col:
        hsp_source = "family_hsp_counts_json"
        parsed_hsps = df["Family_HSP_Counts_JSON"].map(
            lambda v: _extract_target_family_hsp_from_json(v, target_lower)
        )
        # If JSON was missing/unparseable on a row, fall back to Homology_HSP_Count for target rows
        target_hsps = np.where(
            np.isfinite(parsed_hsps),
            parsed_hsps,
            np.where(in_legacy, df["Homology_HSP_Count"], 0.0),
        )
        target_hsps = pd.Series(target_hsps, index=df.index, dtype=float)
        is_target = in_legacy | (target_hsps > 0.0)
    else:
        hsp_source = "homology_hsp_proxy_for_target_family_genes"
        is_target = in_legacy
        target_hsps = pd.Series(
            np.where(is_target, df["Homology_HSP_Count"], 0.0),
            index=df.index,
            dtype=float,
        )

    df["Is_Target_Family"] = is_target.astype(bool)
    df["Target_Family_HSP_Count"] = target_hsps.astype(float)

    # Collapse multi-isoform genes to one canonical representative isoform per Gene_ID
    # to prevent isoform pseudoreplication in OLS and sensitivity accounting.
    input_protein_rows = len(df)
    df = df.sort_values(
        by=[
            "Gene_ID_Norm",
            "Protein_Length_aa",
            "Total_FNIII_Ig_Repeats",
            "Homology_HSP_Count",
            "Protein_ID",
        ],
        ascending=[True, False, False, False, True],
        kind="mergesort",
    )

    # Preserve gene-level target-family status & max HSP counts across isoforms
    gene_any_target = df.groupby("Gene_ID_Norm", sort=False)["Is_Target_Family"].any()
    gene_max_hsp = df.groupby("Gene_ID_Norm", sort=False)["Homology_HSP_Count"].max()
    gene_max_adhesome_hsp = df.groupby("Gene_ID_Norm", sort=False)["Adhesome_HSP_Count"].max()
    gene_max_target_hsp = df.groupby("Gene_ID_Norm", sort=False)["Target_Family_HSP_Count"].max()

    gene_df = df.drop_duplicates(subset=["Gene_ID_Norm"], keep="first").copy()
    gene_df["Is_Target_Family"] = gene_df["Gene_ID_Norm"].map(gene_any_target).astype(bool)
    gene_df["Homology_HSP_Count"] = gene_df["Gene_ID_Norm"].map(gene_max_hsp).astype(float)
    gene_df["Adhesome_HSP_Count"] = (
        gene_df["Gene_ID_Norm"].map(gene_max_adhesome_hsp).astype(float)
    )
    gene_df["Target_Family_HSP_Count"] = (
        gene_df["Gene_ID_Norm"].map(gene_max_target_hsp).astype(float)
    )
    if hsp_source == "homology_hsp_proxy_for_target_family_genes":
        gene_df["Target_Family_HSP_Count"] = np.where(
            gene_df["Is_Target_Family"], gene_df["Homology_HSP_Count"], 0.0
        )

    gene_df["Is_Sarcomeric_Signaling_FNIII_Ig"] = (
        gene_df["Evidence_Tier"] == "Tier2_Sarcomeric_Signaling_FNIII_Ig"
    )
    gene_df["Is_Tier1_Surface_Adhesin"] = (
        gene_df["Evidence_Tier"] == "Tier1_Surface_Secreted_Adhesin"
    )

    # Merge optional GFF3 exon counts
    gff3_matched = 0
    if gff3_path is not None:
        exon_map = parse_gff3_exon_counts(gff3_path)
        gene_df["Exon_Count"] = gene_df["Gene_ID_Norm"].map(
            lambda gid: float(exon_map[gid]) if gid in exon_map else float("nan")
        )
        gff3_matched = int(gene_df["Exon_Count"].notna().sum())
    else:
        gene_df["Exon_Count"] = float("nan")

    # Merge optional Phase B2 reconciliation interval counts
    rec_matched = 0
    target_family_interval_source: str | None = None
    if reconciliation_path is not None:
        rec_map, has_primary_family = parse_reconciliation_counts_with_family(
            reconciliation_path,
            target_family=target_family,
        )
        gene_df["Intervals_Per_Gene"] = gene_df["Gene_ID_Norm"].map(
            lambda gid: int(rec_map[gid][0]) if gid in rec_map else 0
        )
        gene_df["Exonic_Intervals_Per_Gene"] = gene_df["Gene_ID_Norm"].map(
            lambda gid: int(rec_map[gid][1]) if gid in rec_map else 0
        )
        if has_primary_family:
            gene_df["Target_Family_Intervals_Per_Gene"] = gene_df["Gene_ID_Norm"].map(
                lambda gid: int(rec_map[gid][2]) if gid in rec_map else 0
            )
            target_family_interval_source = "Primary_Family_column"
        else:
            gene_df["Target_Family_Intervals_Per_Gene"] = float("nan")
            target_family_interval_source = "gene_level_fallback_no_primary_family_col"
        rec_matched = int((gene_df["Intervals_Per_Gene"] > 0).sum())
    else:
        gene_df["Intervals_Per_Gene"] = float("nan")
        gene_df["Exonic_Intervals_Per_Gene"] = float("nan")
        gene_df["Target_Family_Intervals_Per_Gene"] = float("nan")

    gene_df["Gene_ID"] = gene_df["Gene_ID_Norm"]
    out_df = gene_df[FEATURE_COLUMNS].reset_index(drop=True)

    meta = {
        "input_protein_rows": int(input_protein_rows),
        "unique_genes": int(len(out_df)),
        "target_family": target_family,
        "adhesome_hsp_source": adhesome_hsp_source,
        "target_family_hsp_source": hsp_source,
        "target_family_interval_source": target_family_interval_source,
        "gff3_supplied": gff3_path is not None,
        "gff3_matched_genes": gff3_matched,
        "reconciliation_supplied": reconciliation_path is not None,
        "reconciliation_genes_with_intervals": rec_matched,
    }
    return out_df, meta


# ---------------------------------------------------------------------------
# Pure-numpy multivariate OLS with HC3 robust standard errors
# ---------------------------------------------------------------------------


def _select_full_rank_predictors(
    X_raw: np.ndarray,
    names: Sequence[str],
    tol: float = 1.0e-10,
) -> tuple[np.ndarray, list[str], list[str]]:
    """Keep Intercept + linearly independent, non-constant predictor columns."""
    kept_cols: list[np.ndarray] = []
    kept_names: list[str] = []
    dropped: list[str] = []

    # Orthogonal basis Q (columns) maintained incrementally via modified Gram-Schmidt
    basis: list[np.ndarray] = []

    for idx, name in enumerate(names):
        col = X_raw[:, idx].astype(float)
        if name != "Intercept":
            if np.nanstd(col) <= 1.0e-12:
                dropped.append(f"{name}(constant)")
                continue

        norm_col = float(np.linalg.norm(col))
        if norm_col <= 1.0e-12:
            dropped.append(f"{name}(zero)")
            continue

        resid = col.copy()
        for q in basis:
            resid = resid - float(np.dot(q, resid)) * q
        resid_norm = float(np.linalg.norm(resid))
        if resid_norm <= tol * norm_col:
            dropped.append(f"{name}(collinear)")
            continue

        basis.append(resid / resid_norm)
        kept_cols.append(col)
        kept_names.append(name)

    if not kept_cols:
        return np.empty((X_raw.shape[0], 0), dtype=float), [], dropped
    return np.column_stack(kept_cols), kept_names, dropped


def fit_ols_hc3(
    df: pd.DataFrame,
    outcome_col: str,
    outcome_label: str,
    cohort_label: str,
    model_name: str,
    predictor_specs: Sequence[tuple[str, np.ndarray]],
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Fit pure-numpy OLS with HC3 heteroskedasticity-consistent SEs and exact Student-t CIs."""
    y_raw = pd.to_numeric(df[outcome_col], errors="coerce").to_numpy(dtype=float)
    n_total = len(y_raw)
    if n_total == 0:
        return [], {
            "model_name": model_name,
            "outcome": outcome_label,
            "cohort": cohort_label,
            "status": "skipped_empty_cohort",
            "n": 0,
        }

    # Build raw candidate matrix and identify rows with finite outcome & active predictors
    y_trans = np.log1p(np.maximum(y_raw, 0.0))
    valid_mask = np.isfinite(y_raw) & (y_raw >= 0.0)

    active_names: list[str] = ["Intercept"]
    active_arrays: list[np.ndarray] = [np.ones(n_total, dtype=float)]
    pre_dropped: list[str] = []

    for pred_name, arr in predictor_specs:
        vals = np.asarray(arr, dtype=float)
        finite_in_cohort = np.isfinite(vals) & valid_mask
        if int(finite_in_cohort.sum()) == 0:
            pre_dropped.append(f"{pred_name}(all_missing)")
            continue
        if float(np.std(vals[finite_in_cohort])) <= 1.0e-12:
            pre_dropped.append(f"{pred_name}(constant)")
            continue
        active_names.append(pred_name)
        active_arrays.append(vals)
        valid_mask = valid_mask & np.isfinite(vals)

    y = y_trans[valid_mask]
    n = int(len(y))
    if n < 3:
        return [], {
            "model_name": model_name,
            "outcome": outcome_label,
            "cohort": cohort_label,
            "status": f"skipped_insufficient_n({n})",
            "n": n,
        }

    X_cand = np.column_stack([a[valid_mask] for a in active_arrays])
    X, kept_names, rank_dropped = _select_full_rank_predictors(X_cand, active_names)
    all_dropped = pre_dropped + rank_dropped
    p = X.shape[1]
    df_resid = n - p

    if p == 0 or df_resid < 1:
        return [], {
            "model_name": model_name,
            "outcome": outcome_label,
            "cohort": cohort_label,
            "status": f"skipped_insufficient_df(n={n},p={p})",
            "n": n,
            "dropped_predictors": all_dropped,
        }

    # SVD-based OLS: X = U * diag(s) * Vt
    u, s, vt = np.linalg.svd(X, full_matrices=False)
    s_inv = 1.0 / s
    # beta = V * S^{-1} * U^T * y
    beta = vt.T @ (s_inv * (u.T @ y))
    fitted = X @ beta
    resid = y - fitted

    rss = float(np.dot(resid, resid))
    y_centered = y - float(np.mean(y))
    tss = float(np.dot(y_centered, y_centered))
    if tss > 1.0e-15:
        r2 = 1.0 - (rss / tss)
        adj_r2 = 1.0 - (1.0 - r2) * ((n - 1) / df_resid) if n > 1 else float("nan")
    else:
        r2 = float("nan")
        adj_r2 = float("nan")

    # (X^T X)^{-1} = V * S^{-2} * V^T
    xtx_inv = (vt.T * (s_inv**2)) @ vt
    # Hat matrix diagonal h_ii = sum_k U_ik^2
    leverage = np.sum(u**2, axis=1)
    max_leverage = float(np.max(leverage))
    lev1_mask = (1.0 - leverage) <= 1.0e-7
    h_beta = (vt.T * s_inv) @ u.T
    lev1_affected = np.any((np.abs(h_beta) > 1.0e-10) & lev1_mask[None, :], axis=1)
    safe_one_minus_h = np.where(lev1_mask, 1.0, 1.0 - leverage)
    hc3_weights = np.where(lev1_mask, 0.0, (resid / safe_one_minus_h) ** 2)

    # Meat = X^T * diag(hc3_weights) * X
    meat = (X.T * hc3_weights) @ X
    cov_hc3 = xtx_inv @ meat @ xtx_inv
    se_hc3 = np.sqrt(np.maximum(np.diag(cov_hc3), 0.0))
    se_hc3[lev1_affected] = float("nan")

    t_crit = student_t_critical_value(float(df_resid), alpha=0.05)
    dropped_str = ";".join(all_dropped)

    rows: list[dict[str, Any]] = []
    coef_summary: dict[str, dict[str, float]] = {}

    for j, pred_name in enumerate(kept_names):
        b_j = float(beta[j])
        se_j = float(se_hc3[j])
        if math.isfinite(se_j) and se_j > 1.0e-12:
            t_j = b_j / se_j
            p_j = student_t_two_sided_pvalue(t_j, float(df_resid))
            ci_lo = b_j - t_crit * se_j
            ci_hi = b_j + t_crit * se_j
        else:
            t_j = float("nan")
            p_j = float("nan")
            ci_lo = float("nan")
            ci_hi = float("nan")

        rows.append(
            {
                "Model_Name": model_name,
                "Outcome": outcome_label,
                "Cohort": cohort_label,
                "Predictor": pred_name,
                "Beta": round(b_j, 6),
                "SE_HC3": round(se_j, 6) if math.isfinite(se_j) else float("nan"),
                "T_Stat": round(t_j, 6) if math.isfinite(t_j) else float("nan"),
                "P_Value": p_j,
                "CI95_Lower": round(ci_lo, 6) if math.isfinite(ci_lo) else float("nan"),
                "CI95_Upper": round(ci_hi, 6) if math.isfinite(ci_hi) else float("nan"),
                "N": n,
                "DF_Resid": df_resid,
                "R2": round(r2, 6) if math.isfinite(r2) else float("nan"),
                "Adj_R2": round(adj_r2, 6) if math.isfinite(adj_r2) else float("nan"),
                "Dropped_Predictors": dropped_str,
            }
        )
        coef_summary[pred_name] = {
            "beta": round(b_j, 6),
            "se_hc3": round(se_j, 6) if math.isfinite(se_j) else float("nan"),
            "p_value": p_j,
        }

    has_unit_leverage = bool(np.any(lev1_mask))
    hc3_undefined_predictors = [
        kept_names[j] for j in range(len(kept_names)) if lev1_affected[j]
    ]
    model_meta = {
        "model_name": model_name,
        "outcome": outcome_label,
        "cohort": cohort_label,
        "status": "non_estimable_unit_leverage" if has_unit_leverage else "ok",
        "n": n,
        "df_resid": df_resid,
        "r2": round(r2, 6) if math.isfinite(r2) else None,
        "adj_r2": round(adj_r2, 6) if math.isfinite(adj_r2) else None,
        "max_leverage": round(max_leverage, 6),
        "n_unit_leverage_obs": int(np.sum(lev1_mask)),
        "hc3_undefined_predictors": hc3_undefined_predictors,
        "dropped_predictors": all_dropped,
        "coefficients": coef_summary,
    }
    return rows, model_meta


def run_inflation_regressions(
    features_df: pd.DataFrame,
    include_exons: bool,
    include_intervals: bool,
) -> tuple[pd.DataFrame, list[dict[str, Any]]]:
    """Run HC3-robust multivariate OLS models across core outcomes and cohorts."""
    all_rows: list[dict[str, Any]] = []
    model_summaries: list[dict[str, Any]] = []

    def _predictors_for(sub_df: pd.DataFrame) -> list[tuple[str, np.ndarray]]:
        specs: list[tuple[str, np.ndarray]] = [
            (
                "log1p(Protein_Length_aa)",
                np.log1p(
                    np.maximum(
                        pd.to_numeric(sub_df["Protein_Length_aa"], errors="coerce").to_numpy(
                            dtype=float
                        ),
                        0.0,
                    )
                ),
            )
        ]
        if include_exons:
            exons = pd.to_numeric(sub_df["Exon_Count"], errors="coerce").to_numpy(dtype=float)
            specs.append(("log1p(Exon_Count)", np.where(np.isfinite(exons) & (exons >= 0.0), np.log1p(np.maximum(exons, 0.0)), np.nan)))
        specs.extend(
            [
                (
                    "log1p(Total_FNIII_Ig_Repeats)",
                    np.log1p(
                        np.maximum(
                            pd.to_numeric(
                                sub_df["Total_FNIII_Ig_Repeats"], errors="coerce"
                            ).to_numpy(dtype=float),
                            0.0,
                        )
                    ),
                ),
                (
                    "Is_Sarcomeric_Signaling_FNIII_Ig",
                    sub_df["Is_Sarcomeric_Signaling_FNIII_Ig"].astype(float).to_numpy(),
                ),
                (
                    "Is_Tier1_Surface_Adhesin",
                    sub_df["Is_Tier1_Surface_Adhesin"].astype(float).to_numpy(),
                ),
            ]
        )
        return specs

    hom_pos_df = features_df[features_df["Homology_HSP_Count"] > 0].copy()
    target_df = features_df[features_df["Is_Target_Family"]].copy()

    jobs: list[tuple[str, pd.DataFrame, str, str, str]] = [
        (
            "All_Genes_Homology_HSP",
            features_df,
            "Homology_HSP_Count",
            "log1p(Homology_HSP_Count)",
            "All_Genes",
        ),
        (
            "Homology_Positive_HSP",
            hom_pos_df,
            "Homology_HSP_Count",
            "log1p(Homology_HSP_Count)",
            "Homology_Positive_Genes",
        ),
    ]

    if len(target_df) > 0:
        jobs.append(
            (
                "Target_Family_HSP",
                target_df,
                "Target_Family_HSP_Count",
                "log1p(Target_Family_HSP_Count)",
                "Target_Family_Genes",
            )
        )

    if include_intervals:
        jobs.append(
            (
                "All_Genes_Intervals",
                features_df,
                "Intervals_Per_Gene",
                "log1p(Intervals_Per_Gene)",
                "All_Genes",
            )
        )
        int_pos_df = features_df[
            pd.to_numeric(features_df["Intervals_Per_Gene"], errors="coerce").fillna(0) > 0
        ].copy()
        if len(int_pos_df) > 0:
            jobs.append(
                (
                    "Interval_Positive_Intervals",
                    int_pos_df,
                    "Intervals_Per_Gene",
                    "log1p(Intervals_Per_Gene)",
                    "Interval_Positive_Genes",
                )
            )

    for model_name, sub_df, col, outcome_label, cohort_label in jobs:
        rows, meta = fit_ols_hc3(
            df=sub_df,
            outcome_col=col,
            outcome_label=outcome_label,
            cohort_label=cohort_label,
            model_name=model_name,
            predictor_specs=_predictors_for(sub_df),
        )
        all_rows.extend(rows)
        model_summaries.append(meta)

    reg_df = pd.DataFrame(all_rows, columns=REGRESSION_COLUMNS)
    return reg_df, model_summaries


# ---------------------------------------------------------------------------
# Leave-giant-out sensitivity analysis with deterministic bootstrap CIs
# ---------------------------------------------------------------------------


def _pct_reduction(baseline: float, retained: float) -> float:
    if not math.isfinite(baseline) or baseline <= 0.0:
        return float("nan")
    return round(100.0 * (1.0 - (retained / baseline)), 4)


def run_leave_giant_out_sensitivity(
    features_df: pd.DataFrame,
    include_intervals: bool,
    bootstrap_iters: int = 500,
    seed: int = 42,
) -> pd.DataFrame:
    """Evaluate sensitivity of target-family and total adhesome counts across 5 cohorts."""
    n = len(features_df)
    if n == 0:
        return pd.DataFrame(columns=SENSITIVITY_COLUMNS)

    lengths = pd.to_numeric(features_df["Protein_Length_aa"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
    repeats = pd.to_numeric(features_df["Total_FNIII_Ig_Repeats"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
    is_sarc = features_df["Is_Sarcomeric_Signaling_FNIII_Ig"].to_numpy(dtype=bool)
    is_t1 = features_df["Is_Tier1_Surface_Adhesin"].to_numpy(dtype=bool)
    is_target = features_df["Is_Target_Family"].to_numpy(dtype=bool)
    adhesome_hsp_col = (
        "Adhesome_HSP_Count"
        if "Adhesome_HSP_Count" in features_df.columns
        else "Homology_HSP_Count"
    )
    all_hsps = (
        pd.to_numeric(features_df[adhesome_hsp_col], errors="coerce")
        .fillna(0.0)
        .to_numpy(dtype=float)
    )
    is_adhesome = (
        (features_df["Evidence_Tier"].astype(str) != "Non_Adhesin").to_numpy(dtype=bool)
        | (all_hsps > 0.0)
    )
    target_hsps = pd.to_numeric(features_df["Target_Family_HSP_Count"], errors="coerce").fillna(0.0).to_numpy(dtype=float)

    use_explicit_target_intervals = False
    if include_intervals:
        intervals = (
            pd.to_numeric(features_df["Intervals_Per_Gene"], errors="coerce")
            .fillna(0.0)
            .to_numpy(dtype=float)
        )
        if "Target_Family_Intervals_Per_Gene" in features_df.columns:
            raw_target_intervals = pd.to_numeric(
                features_df["Target_Family_Intervals_Per_Gene"], errors="coerce"
            ).to_numpy(dtype=float)
            if np.any(np.isfinite(raw_target_intervals)):
                use_explicit_target_intervals = True
                target_intervals = np.where(
                    np.isfinite(raw_target_intervals), raw_target_intervals, 0.0
                )
            else:
                target_intervals = np.full(n, np.nan, dtype=float)
        else:
            target_intervals = np.full(n, np.nan, dtype=float)
    else:
        intervals = np.full(n, np.nan, dtype=float)
        target_intervals = np.full(n, np.nan, dtype=float)

    q99 = float(np.quantile(lengths, 0.99))
    q95 = float(np.quantile(lengths, 0.95))

    cohorts: list[tuple[str, str, np.ndarray, float | None]] = [
        ("All_Genes", "None (full WBPS18 gene set)", np.ones(n, dtype=bool), None),
        (
            "Excl_Sarcomeric_Signaling_Tier2",
            "Exclude Evidence_Tier == Tier2_Sarcomeric_Signaling_FNIII_Ig",
            ~is_sarc,
            None,
        ),
        (
            "Excl_High_Repeats_GE5",
            "Exclude Total_FNIII_Ig_Repeats >= 5",
            repeats < 5,
            None,
        ),
        (
            "Excl_Top1Pct_Longest",
            f"Exclude top 1% longest genes (Protein_Length_aa > {q99:.1f} aa)",
            lengths <= q99,
            0.99,
        ),
        (
            "Excl_Top5Pct_Longest",
            f"Exclude top 5% longest genes (Protein_Length_aa > {q95:.1f} aa)",
            lengths <= q95,
            0.95,
        ),
    ]

    base_adhesome_hsps = float(all_hsps[is_adhesome].sum())
    base_target_genes = int(is_target.sum())
    base_target_hsps = float(target_hsps[is_target].sum())
    if include_intervals:
        base_target_intervals = (
            float(target_intervals.sum())
            if use_explicit_target_intervals
            else float(intervals[is_target].sum())
        )
    else:
        base_target_intervals = float("nan")

    # Pre-generate deterministic bootstrap gene indices once so cohorts share identical resamples
    rng = np.random.default_rng(seed)
    boot_indices: list[np.ndarray] = [
        rng.integers(0, n, size=n) for _ in range(max(0, bootstrap_iters))
    ]

    rows: list[dict[str, Any]] = []
    for cohort_name, rule_desc, keep_mask, length_quantile in cohorts:
        genes_ret = int(keep_mask.sum())
        genes_pct = round(100.0 * genes_ret / n, 4) if n > 0 else 0.0

        adh_mask = keep_mask & is_adhesome
        adh_genes = int(adh_mask.sum())
        adh_hsps = float(all_hsps[adh_mask].sum())

        t1_genes = int((keep_mask & is_t1).sum())

        tgt_mask = keep_mask & is_target
        tgt_genes = int(tgt_mask.sum())
        tgt_hsps = float(target_hsps[tgt_mask].sum())
        tgt_hsp_red = _pct_reduction(base_target_hsps, tgt_hsps)

        if include_intervals:
            tgt_ints = (
                float(target_intervals[keep_mask].sum())
                if use_explicit_target_intervals
                else float(intervals[tgt_mask].sum())
            )
            tgt_int_red = _pct_reduction(base_target_intervals, tgt_ints)
        else:
            tgt_ints = float("nan")
            tgt_int_red = float("nan")

        # Deterministic nonparametric bootstrap 95% CI on Target_Family_HSPs_Pct_Reduction
        if cohort_name == "All_Genes":
            ci_lo = 0.0 if base_target_hsps > 0.0 else float("nan")
            ci_hi = 0.0 if base_target_hsps > 0.0 else float("nan")
        elif bootstrap_iters > 0 and base_target_hsps > 0.0:
            boot_reds: list[float] = []
            for idx in boot_indices:
                b_is_tgt = is_target[idx]
                b_tgt_hsps = target_hsps[idx]
                b_base = float(b_tgt_hsps[b_is_tgt].sum())
                if b_base <= 0.0:
                    continue
                if length_quantile is not None:
                    b_len = lengths[idx]
                    b_keep = b_len <= float(np.quantile(b_len, length_quantile))
                else:
                    b_keep = keep_mask[idx]
                b_ret = float(b_tgt_hsps[b_keep & b_is_tgt].sum())
                boot_reds.append(100.0 * (1.0 - (b_ret / b_base)))
            if boot_reds:
                ci_lo = round(float(np.quantile(boot_reds, 0.025)), 4)
                ci_hi = round(float(np.quantile(boot_reds, 0.975)), 4)
            else:
                ci_lo = float("nan")
                ci_hi = float("nan")
        else:
            ci_lo = float("nan")
            ci_hi = float("nan")

        rows.append(
            {
                "Cohort": cohort_name,
                "Exclusion_Rule": rule_desc,
                "Genes_Retained": genes_ret,
                "Genes_Pct_Retained": genes_pct,
                "Total_Adhesome_Genes": adh_genes,
                "Total_Adhesome_HSPs": int(round(adh_hsps))
                if abs(adh_hsps - round(adh_hsps)) < 1e-9
                else round(adh_hsps, 4),
                "Total_Adhesome_HSPs_Pct_Reduction": _pct_reduction(
                    base_adhesome_hsps, adh_hsps
                ),
                "Tier1_Surface_Adhesin_Genes": t1_genes,
                "Target_Family_Genes": tgt_genes,
                "Target_Family_Genes_Pct_Reduction": _pct_reduction(
                    float(base_target_genes), float(tgt_genes)
                ),
                "Target_Family_HSPs": int(round(tgt_hsps))
                if abs(tgt_hsps - round(tgt_hsps)) < 1e-9
                else round(tgt_hsps, 4),
                "Target_Family_HSPs_Pct_Reduction": tgt_hsp_red,
                "Target_Family_HSPs_Pct_Reduction_CI95_Low": ci_lo,
                "Target_Family_HSPs_Pct_Reduction_CI95_High": ci_hi,
                "Target_Family_Intervals": (
                    int(round(tgt_ints)) if math.isfinite(tgt_ints) else float("nan")
                ),
                "Target_Family_Intervals_Pct_Reduction": tgt_int_red,
            }
        )

    return pd.DataFrame(rows, columns=SENSITIVITY_COLUMNS)


# ---------------------------------------------------------------------------
# End-to-end orchestration
# ---------------------------------------------------------------------------


def _sanitize_for_json(obj: Any) -> Any:
    """Recursively convert NaN/Inf floats and numpy scalars for strict RFC-8259 JSON."""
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


def analyze_fniii_inflation(
    gene_catalog_path: str | Path,
    gff3_path: str | Path | None = None,
    reconciliation_path: str | Path | None = None,
    target_family: str = "Fibronectin",
    bootstrap_iters: int = 500,
    seed: int = 42,
    output_dir: str | Path | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[str, Any]]:
    """Run complete FNIII/length/exon/sarcomeric inflation analysis."""
    features_df, feat_meta = build_gene_inflation_features(
        catalog_path=gene_catalog_path,
        target_family=target_family,
        gff3_path=gff3_path,
        reconciliation_path=reconciliation_path,
    )

    include_exons = (
        gff3_path is not None
        and int(features_df["Exon_Count"].notna().sum()) > 0
        and float(features_df["Exon_Count"].dropna().std(ddof=0)) > 1.0e-12
    )
    include_intervals = reconciliation_path is not None

    regression_df, reg_summaries = run_inflation_regressions(
        features_df=features_df,
        include_exons=include_exons,
        include_intervals=include_intervals,
    )

    sensitivity_df = run_leave_giant_out_sensitivity(
        features_df=features_df,
        include_intervals=include_intervals,
        bootstrap_iters=bootstrap_iters,
        seed=seed,
    )

    manifest: dict[str, Any] = _sanitize_for_json(
        {
            "analysis": "fniii_length_repeat_inflation",
            "generated_utc": datetime.now(timezone.utc).isoformat(),
            "inputs": {
                "gene_catalog": str(gene_catalog_path),
                "gff3": str(gff3_path) if gff3_path is not None else None,
                "reconciliation": (
                    str(reconciliation_path) if reconciliation_path is not None else None
                ),
                "target_family": target_family,
                "bootstrap_iters": int(bootstrap_iters),
                "seed": int(seed),
            },
            "cohort_summary": {
                **feat_meta,
                "homology_positive_genes": int((features_df["Homology_HSP_Count"] > 0).sum()),
                "target_family_genes": int(features_df["Is_Target_Family"].sum()),
                "sarcomeric_signaling_genes": int(
                    features_df["Is_Sarcomeric_Signaling_FNIII_Ig"].sum()
                ),
                "tier1_surface_adhesin_genes": int(
                    features_df["Is_Tier1_Surface_Adhesin"].sum()
                ),
            },
            "regression_models": reg_summaries,
            "leave_giant_out_sensitivity": sensitivity_df.to_dict(orient="records"),
            "interpretive_notes": [
                (
                    "Raw homology HSP counts and genomic homology interval counts can be "
                    "strongly inflated by protein length, exon splitting, and tandem FNIII/Ig "
                    "repeat arrays, including giant intracellular sarcomeric/signaling proteins "
                    "(e.g., twitchin/titin-like architectures)."
                ),
                (
                    "Multivariate OLS models use HC3 heteroskedasticity-consistent standard "
                    "errors and exact Student-t two-sided p-values; constant or collinear "
                    "predictors are dropped automatically and logged per model."
                ),
                (
                    "Leave-giant-out sensitivity quantifies how much apparent target-family "
                    "HSP and interval abundance collapses when giant, high-repeat, or "
                    "Tier2_Sarcomeric_Signaling_FNIII_Ig genes are excluded."
                ),
            ],
        }
    )

    if output_dir is not None:
        out_path = Path(output_dir)
        out_path.mkdir(parents=True, exist_ok=True)
        features_df.to_csv(out_path / "gene_inflation_features.csv", index=False)
        regression_df.to_csv(out_path / "fniii_inflation_regression.csv", index=False)
        sensitivity_df.to_csv(out_path / "fniii_leave_giant_out_sensitivity.csv", index=False)
        (out_path / "fniii_inflation_manifest.json").write_text(
            json.dumps(manifest, indent=2) + "\n",
            encoding="utf-8",
        )

    return features_df, regression_df, sensitivity_df, manifest


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser for FNIII/length/exon/sarcomeric inflation analysis."""
    parser = argparse.ArgumentParser(
        description=(
            "Quantify whether apparent Fibronectin (or target adhesin family) and "
            "overall adhesome HSP/interval abundance persists after controlling for "
            "protein length, exon count, tandem FNIII/Ig repeats, and giant "
            "intracellular sarcomeric/signaling confounders."
        )
    )
    parser.add_argument(
        "--gene-catalog",
        required=True,
        help="Path to adhesome_gene_catalog.csv produced by analysis/deconvolve_adhesome.py.",
    )
    parser.add_argument(
        "--gff3",
        default=None,
        help="Optional matched-build WBPS18 annotations GFF3 (.gff3 or .gff3.gz) for Exon_Count.",
    )
    parser.add_argument(
        "--reconciliation",
        default=None,
        help=(
            "Optional interval_gene_reconciliation.csv from analysis/reconcile_gff3_loci.py "
            "for Intervals_Per_Gene and Exonic_Intervals_Per_Gene."
        ),
    )
    parser.add_argument(
        "--target-family",
        default="Fibronectin",
        help="Target adhesin family name to evaluate (default: Fibronectin).",
    )
    parser.add_argument(
        "--bootstrap-iters",
        type=int,
        default=500,
        help=(
            "Number of deterministic bootstrap iterations for 95%% CIs on "
            "Target_Family_HSPs_Pct_Reduction (default: 500; pass 0 to disable)."
        ),
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=42,
        help="Random seed for deterministic bootstrap resampling (default: 42).",
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        default="data/analysis/fniii_inflation",
        help=(
            "Output directory for gene_inflation_features.csv, "
            "fniii_inflation_regression.csv, fniii_leave_giant_out_sensitivity.csv, "
            "and fniii_inflation_manifest.json."
        ),
    )
    return parser


def main(argv: Sequence[str] | None = None) -> None:
    """CLI entry point."""
    args = build_parser().parse_args(argv)
    features_df, regression_df, sensitivity_df, _manifest = analyze_fniii_inflation(
        gene_catalog_path=args.gene_catalog,
        gff3_path=args.gff3,
        reconciliation_path=args.reconciliation,
        target_family=args.target_family,
        bootstrap_iters=args.bootstrap_iters,
        seed=args.seed,
        output_dir=args.output_dir,
    )

    print(
        f"\nCompleted FNIII/length/repeat inflation analysis across {len(features_df)} "
        f"unique genes (target_family={args.target_family}) -> {args.output_dir}"
    )
    if not sensitivity_df.empty:
        print("\nLeave-giant-out sensitivity:")
        print(
            sensitivity_df[
                [
                    "Cohort",
                    "Genes_Retained",
                    "Target_Family_Genes",
                    "Target_Family_HSPs",
                    "Target_Family_HSPs_Pct_Reduction",
                ]
            ].to_string(index=False)
        )
    if not regression_df.empty:
        print(f"\nFitted {regression_df['Model_Name'].nunique()} HC3-robust OLS model(s).")
    print()


if __name__ == "__main__":
    main()
