"""Build the adhesome summary table reproducing Tables 3-8 of Landa et al. (2025).

Merges raw BLAST/MMseqs2 Hit IDs, raw total HSPs, filtered non-nested HSP
statistics, and optional UniProtKB reference database protein counts per family,
computes normalized hit densities (using ``NaN`` + warning rather than silent
``0.0`` when ``DB_Unique_Proteins`` is zero or missing), sorts by
``Total_Filtered_HSPs`` descending, and clearly separates:
- ``Category_Assignment_Sum``: sum across the per-family rows (reflecting
  multilabel protein descriptions matched to >1 family)
- ``Unique_Total`` (when ``--xml`` or ``unique_totals`` is provided): exact
  non-double-counted observations across all matched hits/HSPs with residue-
  weighted average identity.
"""

from __future__ import annotations

import argparse
import json
import sys
import warnings
from pathlib import Path
from typing import Any, Mapping, Sequence

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
import pandas as pd

from analysis.count_hits_and_hsps import count_hits_and_hsps_with_totals
from analysis.filter_hsps import filter_hsps_by_family_with_totals
from src.config import (
    DEFAULT_MATCH_MODE,
    DEFAULT_MAX_EVALUE,
    DEFAULT_MIN_ALIGN_LENGTH,
    DEFAULT_MIN_IDENTITY_PERCENT,
    load_config,
)
from src.families import FamilyMatcher, MatchMode, count_database_proteins_by_family

SUMMARY_COLUMNS: list[str] = [
    "Protein_Family",
    "Total_BLAST_Hits",
    "DB_Unique_Proteins",
    "Normalized_BLAST_Hits",
    "Total_HSPs",
    "Total_Filtered_HSPs",
    "Avg_Identity_Filtered_HSPs (%)",
    "Avg_Filtered_HSP_Align_Length",
]

SUMMARY_FOOTER_LABELS: frozenset[str] = frozenset(
    {"Total", "Category_Assignment_Sum", "Unique_Total"}
)

REQUIRED_UNIQUE_TOTAL_KEYS: tuple[str, ...] = (
    "Total_BLAST_Hits",
    "Total_HSPs",
    "Total_Filtered_HSPs",
    "Avg_Identity_Filtered_HSPs (%)",
    "Avg_Filtered_HSP_Align_Length",
)


def _count_unique_db_proteins_matching_any_family(
    fasta_path: str | Path,
    protein_families: Sequence[str],
    match_mode: MatchMode,
) -> int:
    matcher = FamilyMatcher(protein_families, match_mode=match_mode)
    seen_headers: set[str] = set()
    unique_matched = 0
    with Path(fasta_path).open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            header = line[1:].strip()
            if header in seen_headers:
                continue
            seen_headers.add(header)
            if matcher.match(header):
                unique_matched += 1
    return unique_matched


def build_adhesome_summary_table(
    hit_ids_df: pd.DataFrame,
    total_hsps_df: pd.DataFrame,
    filtered_hsps_df: pd.DataFrame,
    db_counts_df: pd.DataFrame | None = None,
    unique_totals: Mapping[str, Any] | None = None,
    require_complete_totals: bool = False,
) -> pd.DataFrame:
    """Merge per-family metrics into a sorted summary table with explicit footer rows.

    Appends ``Category_Assignment_Sum`` (sum of per-family rows, which can
    exceed unique observations when hits match multiple families) and, when
    ``unique_totals`` is provided, appends ``Unique_Total`` (exact deduplicated
    observations).
    """
    hits = hit_ids_df.rename(columns={"Hit_IDs": "Total_BLAST_Hits"})[
        ["Protein_Family", "Total_BLAST_Hits"]
    ].copy()
    hsps = total_hsps_df.rename(columns={"Hit_HSPs": "Total_HSPs"})[
        ["Protein_Family", "Total_HSPs"]
    ].copy()
    filtered = filtered_hsps_df[
        [
            "Protein_Family",
            "Total_Filtered_HSPs",
            "Avg_Identity_Filtered_HSPs (%)",
            "Avg_Filtered_HSP_Align_Length",
        ]
    ].copy()

    merged = hits.merge(hsps, on="Protein_Family", how="outer", sort=False)
    merged = merged.merge(filtered, on="Protein_Family", how="outer", sort=False)

    merged["Total_BLAST_Hits"] = merged["Total_BLAST_Hits"].fillna(0).astype(int)
    merged["Total_HSPs"] = merged["Total_HSPs"].fillna(0).astype(int)
    merged["Total_Filtered_HSPs"] = merged["Total_Filtered_HSPs"].fillna(0).astype(int)
    merged["Avg_Identity_Filtered_HSPs (%)"] = (
        merged["Avg_Identity_Filtered_HSPs (%)"].fillna(0.0).astype(float)
    )
    merged["Avg_Filtered_HSP_Align_Length"] = (
        merged["Avg_Filtered_HSP_Align_Length"].fillna(0.0).astype(float)
    )

    if db_counts_df is not None:
        db = db_counts_df[["Protein_Family", "DB_Unique_Proteins"]].copy()
        merged = merged.merge(db, on="Protein_Family", how="left", sort=False)
        missing_or_zero_mask = (
            merged["DB_Unique_Proteins"].isna() | (merged["DB_Unique_Proteins"] <= 0)
        )
        if bool(missing_or_zero_mask.any()):
            bad_families = merged.loc[missing_or_zero_mask, "Protein_Family"].tolist()
            warnings.warn(
                "Zero or missing DB_Unique_Proteins for protein family/families "
                f"{bad_families}; Normalized_BLAST_Hits set to NaN.",
                UserWarning,
                stacklevel=2,
            )
        merged["DB_Unique_Proteins"] = merged["DB_Unique_Proteins"].fillna(0).astype(int)
        merged["Normalized_BLAST_Hits"] = np.where(
            merged["DB_Unique_Proteins"] > 0,
            merged["Total_BLAST_Hits"] / merged["DB_Unique_Proteins"],
            np.nan,
        )
    else:
        merged["DB_Unique_Proteins"] = np.nan
        merged["Normalized_BLAST_Hits"] = np.nan

    merged = merged[SUMMARY_COLUMNS]
    merged = merged.sort_values(
        by="Total_Filtered_HSPs",
        ascending=False,
        kind="mergesort",
    ).reset_index(drop=True)

    sum_hits = int(merged["Total_BLAST_Hits"].sum())
    sum_hsps = int(merged["Total_HSPs"].sum())
    sum_filtered = int(merged["Total_Filtered_HSPs"].sum())

    if db_counts_df is not None:
        sum_db: int | float = int(merged["DB_Unique_Proteins"].sum())
        sum_norm: float = sum_hits / sum_db if sum_db > 0 else float("nan")
    else:
        sum_db = np.nan
        sum_norm = np.nan

    if sum_filtered > 0:
        family_aligned_residues = (
            merged["Total_Filtered_HSPs"] * merged["Avg_Filtered_HSP_Align_Length"]
        )
        total_aligned_residues = float(family_aligned_residues.sum())
        weighted_align_len = total_aligned_residues / sum_filtered
        if total_aligned_residues > 0.0:
            weighted_identity = float(
                (family_aligned_residues * merged["Avg_Identity_Filtered_HSPs (%)"]).sum()
                / total_aligned_residues
            )
        else:
            weighted_identity = 0.0
    else:
        weighted_identity = 0.0
        weighted_align_len = 0.0

    footer_rows: list[dict[str, object]] = [
        {
            "Protein_Family": "Category_Assignment_Sum",
            "Total_BLAST_Hits": sum_hits,
            "DB_Unique_Proteins": sum_db,
            "Normalized_BLAST_Hits": sum_norm,
            "Total_HSPs": sum_hsps,
            "Total_Filtered_HSPs": sum_filtered,
            "Avg_Identity_Filtered_HSPs (%)": weighted_identity,
            "Avg_Filtered_HSP_Align_Length": weighted_align_len,
        }
    ]

    if require_complete_totals and unique_totals is None:
        raise ValueError(
            "require_complete_totals=True requires unique_totals to be provided."
        )

    if unique_totals is not None:
        missing_keys = [
            key
            for key in REQUIRED_UNIQUE_TOTAL_KEYS
            if key not in unique_totals
            or unique_totals[key] is None
            or pd.isna(unique_totals[key])
        ]
        if require_complete_totals and missing_keys:
            raise ValueError(
                "unique_totals is missing required key(s): "
                + ", ".join(missing_keys)
                + ". Pass both raw and filtered unique-totals JSON files (or use --xml)."
            )

        def _opt_int(key: str) -> int | float:
            val = unique_totals.get(key)
            if val is None or pd.isna(val):
                return np.nan
            return int(val)

        def _opt_float(key: str) -> float:
            val = unique_totals.get(key)
            if val is None or pd.isna(val):
                return np.nan
            return float(val)

        u_hits = _opt_int("Total_BLAST_Hits")
        u_hsps = _opt_int("Total_HSPs")
        u_filtered = _opt_int("Total_Filtered_HSPs")
        u_ident = _opt_float("Avg_Identity_Filtered_HSPs (%)")
        u_len = _opt_float("Avg_Filtered_HSP_Align_Length")

        raw_u_db = unique_totals.get("DB_Unique_Proteins")
        if raw_u_db is not None and not pd.isna(raw_u_db):
            u_db: int | float = int(raw_u_db)
            u_norm: float = (
                float(u_hits) / u_db if (u_db > 0 and not pd.isna(u_hits)) else float("nan")
            )
        else:
            u_db = np.nan
            u_norm = np.nan

        footer_rows.append(
            {
                "Protein_Family": "Unique_Total",
                "Total_BLAST_Hits": u_hits,
                "DB_Unique_Proteins": u_db,
                "Normalized_BLAST_Hits": u_norm,
                "Total_HSPs": u_hsps,
                "Total_Filtered_HSPs": u_filtered,
                "Avg_Identity_Filtered_HSPs (%)": u_ident,
                "Avg_Filtered_HSP_Align_Length": u_len,
            }
        )

    footer_df = pd.DataFrame(footer_rows, columns=SUMMARY_COLUMNS)
    return pd.concat([merged, footer_df], ignore_index=True)


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Generate the combined adhesome summary table (Tables 3-8)."
    )
    parser.add_argument(
        "--xml",
        default=None,
        help="Input BLAST XML (-outfmt 5) or MMseqs2 TSV file to compute all metrics in one run.",
    )
    parser.add_argument(
        "--hit-ids",
        default=None,
        help="Precomputed Hit IDs CSV (columns: Protein_Family, Hit_IDs).",
    )
    parser.add_argument(
        "--total-hsps",
        default=None,
        help="Precomputed total HSPs CSV (columns: Protein_Family, Hit_HSPs).",
    )
    parser.add_argument(
        "--filtered-hsps",
        default=None,
        help="Precomputed filtered HSPs CSV from analysis/filter_hsps.py.",
    )
    parser.add_argument(
        "--unique-totals",
        nargs="+",
        default=None,
        help=(
            "One or more precomputed JSON files with exact deduplicated totals "
            "(merged in order, e.g. raw_unique_totals.json filtered_unique_totals.json)."
        ),
    )
    parser.add_argument(
        "--require-complete-totals",
        action="store_true",
        default=False,
        help=(
            "Raise ValueError if --unique-totals is missing any required raw or "
            "filtered deduplicated total key."
        ),
    )
    parser.add_argument(
        "--db-fasta",
        default=None,
        help="Optional reference protein FASTA to compute DB unique protein counts.",
    )
    parser.add_argument(
        "--db-counts",
        default=None,
        help="Optional precomputed DB protein counts CSV (Protein_Family, DB_Unique_Proteins).",
    )
    parser.add_argument(
        "-o",
        "--output",
        default="data/analysis/adhesome_summary.csv",
        help="Output CSV path (default: data/analysis/adhesome_summary.csv).",
    )
    parser.add_argument(
        "--profile",
        choices=("genome", "transcriptome", "transcriptome_strict_70"),
        default=None,
        help=(
            "Query-type threshold profile when using --xml: 'genome' (no qcov/scov cutoff), "
            "'transcriptome' (diagnostic coverage, no hard cutoff), or "
            "'transcriptome_strict_70' (sensitivity analysis: qcov >= 70%%, scov >= 70%%)."
        ),
    )
    parser.add_argument(
        "--min-align-len",
        type=int,
        default=None,
        help=f"Minimum HSP alignment length when using --xml (default: {DEFAULT_MIN_ALIGN_LENGTH}).",
    )
    parser.add_argument(
        "--max-evalue",
        type=float,
        default=None,
        help=f"Maximum HSP E-value when using --xml (default: {DEFAULT_MAX_EVALUE}).",
    )
    parser.add_argument(
        "--min-identity",
        type=float,
        default=None,
        help=f"Minimum HSP percent identity when using --xml (default: {DEFAULT_MIN_IDENTITY_PERCENT}).",
    )
    parser.add_argument(
        "--min-qcov",
        type=float,
        default=None,
        help="Minimum query HSP coverage %% when using --xml (overrides profile; pass 0 to disable).",
    )
    parser.add_argument(
        "--min-scov",
        type=float,
        default=None,
        help="Minimum subject HSP coverage %% when using --xml (overrides profile; pass 0 to disable).",
    )
    parser.add_argument(
        "--match-mode",
        choices=("word", "word_plural", "substring"),
        default=None,
        help=f"Unified protein family matching mode when using --xml/--db-fasta (default: {DEFAULT_MATCH_MODE}).",
    )
    parser.add_argument(
        "--config",
        default=None,
        help="Optional path to pipeline JSON configuration file.",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> None:
    """CLI entry point."""
    parser = build_parser()
    args = parser.parse_args(argv)
    cfg = load_config(args.config)
    thr = cfg.thresholds_for_profile(args.profile)
    match_mode = args.match_mode or cfg.default_match_mode

    precomputed_flags = (args.hit_ids, args.total_hsps, args.filtered_hsps)
    has_xml = args.xml is not None
    has_any_precomputed = any(flag is not None for flag in precomputed_flags)
    has_all_precomputed = all(flag is not None for flag in precomputed_flags)

    if has_xml and has_any_precomputed:
        parser.error("Provide either --xml OR (--hit-ids, --total-hsps, --filtered-hsps), not both.")
    if not has_xml and not has_all_precomputed:
        parser.error(
            "Provide either --xml OR all three of --hit-ids, --total-hsps, and --filtered-hsps."
        )
    if args.db_fasta is not None and args.db_counts is not None:
        parser.error("Provide at most one of --db-fasta or --db-counts.")

    unique_totals: dict[str, Any] | None = None
    if has_xml:
        min_qcov = args.min_qcov if args.min_qcov is not None else thr.min_qcovhsp
        min_scov = args.min_scov if args.min_scov is not None else thr.min_scovhsp
        hit_ids_df, total_hsps_df, raw_unique_totals = count_hits_and_hsps_with_totals(
            xml_path=args.xml,
            families=cfg.protein_families,
            match_mode=match_mode,  # type: ignore[arg-type]
        )
        filtered_hsps_df, filt_unique_totals = filter_hsps_by_family_with_totals(
            xml_path=args.xml,
            families=cfg.protein_families,
            min_align_length=(
                args.min_align_len if args.min_align_len is not None else thr.min_align_length
            ),
            max_evalue=args.max_evalue if args.max_evalue is not None else thr.max_evalue,
            min_identity_percent=(
                args.min_identity if args.min_identity is not None else thr.min_identity_percent
            ),
            match_mode=match_mode,  # type: ignore[arg-type]
            min_qcovhsp=min_qcov,
            min_scovhsp=min_scov,
        )
        unique_totals = {**raw_unique_totals, **filt_unique_totals}
    else:
        hit_ids_df = pd.read_csv(args.hit_ids)
        total_hsps_df = pd.read_csv(args.total_hsps)
        filtered_hsps_df = pd.read_csv(args.filtered_hsps)
        if args.unique_totals is not None:
            unique_totals = {}
            for ut_path in args.unique_totals:
                loaded = json.loads(Path(ut_path).read_text(encoding="utf-8"))
                if not isinstance(loaded, dict):
                    raise ValueError(
                        f"Expected a JSON object in {ut_path}, got {type(loaded).__name__}."
                    )
                unique_totals.update(loaded)

    db_counts_df: pd.DataFrame | None = None
    if args.db_fasta is not None:
        counts = count_database_proteins_by_family(
            args.db_fasta,
            protein_families=cfg.protein_families,
            match_mode=match_mode,  # type: ignore[arg-type]
        )
        db_counts_df = pd.DataFrame(
            list(counts.items()),
            columns=["Protein_Family", "DB_Unique_Proteins"],
        )
        if unique_totals is not None:
            unique_totals["DB_Unique_Proteins"] = _count_unique_db_proteins_matching_any_family(
                args.db_fasta,
                cfg.protein_families,
                match_mode,  # type: ignore[arg-type]
            )
    elif args.db_counts is not None:
        db_counts_df = pd.read_csv(args.db_counts)

    summary_df = build_adhesome_summary_table(
        hit_ids_df=hit_ids_df,
        total_hsps_df=total_hsps_df,
        filtered_hsps_df=filtered_hsps_df,
        db_counts_df=db_counts_df,
        unique_totals=unique_totals,
        require_complete_totals=args.require_complete_totals,
    )

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    summary_df.to_csv(out_path, index=False)

    print()
    print(summary_df.to_string(index=False))
    print()


if __name__ == "__main__":
    main()
