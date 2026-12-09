"""Build the adhesome summary table reproducing Tables 3-8 of Landa et al. (2025).

Merges raw BLAST Hit IDs, raw total HSPs, filtered non-nested HSP statistics,
and optional UniProtKB reference database protein counts per family, computes
normalized BLAST hits, sorts by ``Total_Filtered_HSPs`` descending, and appends
an overall ``Total`` summary row.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Sequence

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
import pandas as pd

from analysis.count_hits_and_hsps import count_hits_and_hsps
from analysis.filter_hsps import filter_hsps_by_family
from src.config import (
    DEFAULT_MAX_EVALUE,
    DEFAULT_MIN_ALIGN_LENGTH,
    DEFAULT_MIN_IDENTITY_PERCENT,
    load_config,
)
from src.families import count_database_proteins_by_family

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


def build_adhesome_summary_table(
    hit_ids_df: pd.DataFrame,
    total_hsps_df: pd.DataFrame,
    filtered_hsps_df: pd.DataFrame,
    db_counts_df: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Merge per-family metrics into a sorted summary table with a Total row."""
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
        merged["DB_Unique_Proteins"] = merged["DB_Unique_Proteins"].fillna(0).astype(int)
        merged["Normalized_BLAST_Hits"] = np.where(
            merged["DB_Unique_Proteins"] > 0,
            merged["Total_BLAST_Hits"] / merged["DB_Unique_Proteins"],
            0.0,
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

    total_hits = int(merged["Total_BLAST_Hits"].sum())
    total_hsps = int(merged["Total_HSPs"].sum())
    total_filtered = int(merged["Total_Filtered_HSPs"].sum())

    if db_counts_df is not None:
        total_db: int | float = int(merged["DB_Unique_Proteins"].sum())
        total_norm: float = total_hits / total_db if total_db > 0 else 0.0
    else:
        total_db = np.nan
        total_norm = np.nan

    if total_filtered > 0:
        weighted_identity = float(
            (merged["Total_Filtered_HSPs"] * merged["Avg_Identity_Filtered_HSPs (%)"]).sum()
            / total_filtered
        )
        weighted_align_len = float(
            (merged["Total_Filtered_HSPs"] * merged["Avg_Filtered_HSP_Align_Length"]).sum()
            / total_filtered
        )
    else:
        weighted_identity = 0.0
        weighted_align_len = 0.0

    total_row = pd.DataFrame(
        [
            {
                "Protein_Family": "Total",
                "Total_BLAST_Hits": total_hits,
                "DB_Unique_Proteins": total_db,
                "Normalized_BLAST_Hits": total_norm,
                "Total_HSPs": total_hsps,
                "Total_Filtered_HSPs": total_filtered,
                "Avg_Identity_Filtered_HSPs (%)": weighted_identity,
                "Avg_Filtered_HSP_Align_Length": weighted_align_len,
            }
        ],
        columns=SUMMARY_COLUMNS,
    )

    return pd.concat([merged, total_row], ignore_index=True)


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Generate the combined adhesome summary table (Tables 3-8)."
    )
    parser.add_argument(
        "--xml",
        default=None,
        help="Input BLAST XML (-outfmt 5) file to compute all metrics in one run.",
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
        help="Minimum query HSP coverage %% when using --xml (default: 70.0 from config; pass 0 to disable).",
    )
    parser.add_argument(
        "--min-scov",
        type=float,
        default=None,
        help="Minimum subject HSP coverage %% when using --xml (default: 70.0 from config; pass 0 to disable).",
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

    if has_xml:
        min_qcov = args.min_qcov if args.min_qcov is not None else cfg.min_qcovhsp
        min_scov = args.min_scov if args.min_scov is not None else cfg.min_scovhsp
        hit_ids_df, total_hsps_df = count_hits_and_hsps(
            xml_path=args.xml,
            families=cfg.protein_families,
            match_mode="word",
        )
        filtered_hsps_df = filter_hsps_by_family(
            xml_path=args.xml,
            families=cfg.protein_families,
            min_align_length=(
                args.min_align_len if args.min_align_len is not None else cfg.min_align_length
            ),
            max_evalue=args.max_evalue if args.max_evalue is not None else cfg.max_evalue,
            min_identity_percent=(
                args.min_identity if args.min_identity is not None else cfg.min_identity_percent
            ),
            match_mode="word_plural",
            min_qcovhsp=min_qcov,
            min_scovhsp=min_scov,
        )
    else:
        hit_ids_df = pd.read_csv(args.hit_ids)
        total_hsps_df = pd.read_csv(args.total_hsps)
        filtered_hsps_df = pd.read_csv(args.filtered_hsps)

    db_counts_df: pd.DataFrame | None = None
    if args.db_fasta is not None:
        counts = count_database_proteins_by_family(
            args.db_fasta,
            protein_families=cfg.protein_families,
            match_mode="word",
        )
        db_counts_df = pd.DataFrame(
            list(counts.items()),
            columns=["Protein_Family", "DB_Unique_Proteins"],
        )
    elif args.db_counts is not None:
        db_counts_df = pd.read_csv(args.db_counts)

    summary_df = build_adhesome_summary_table(
        hit_ids_df=hit_ids_df,
        total_hsps_df=total_hsps_df,
        filtered_hsps_df=filtered_hsps_df,
        db_counts_df=db_counts_df,
    )

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    summary_df.to_csv(out_path, index=False)

    print()
    print(summary_df.to_string(index=False))
    print()


if __name__ == "__main__":
    main()
