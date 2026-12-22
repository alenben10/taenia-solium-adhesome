"""Cross-reference genomic and transcriptomic hit tables to find shared homologs.

By default, intersects unique reference protein accessions (``Hit_ID``) when
both input CSVs contain the ``Hit_ID`` column—preventing distinct UniProt
entries sharing generic descriptions from colliding—and automatically falls
back to ``Hit_Name`` for legacy coordinate CSVs (or when requested explicitly
via ``--match-column Hit_Name``).
"""

from __future__ import annotations

import argparse
import sys
import warnings
from pathlib import Path
from typing import Literal, Sequence

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import pandas as pd

from src.config import PROTEIN_FAMILIES, sanitize_family_name

MatchColumn = Literal["auto", "Hit_ID", "Hit_Name"]

SUMMARY_COLUMNS: list[str] = [
    "Total Transcriptomic Hits",
    "Total Genomic Hits",
    "Total Common Hits",
]

_SLUG_TO_FAMILY: dict[str, str] = {
    sanitize_family_name(family): family for family in PROTEIN_FAMILIES
}


def _read_csv_safe(csv_path: str | Path) -> pd.DataFrame:
    path = Path(csv_path)
    try:
        return pd.read_csv(path)
    except pd.errors.EmptyDataError:
        return pd.DataFrame()


def _resolve_match_column(
    genomic_df: pd.DataFrame,
    transcriptomic_df: pd.DataFrame,
    match_column: MatchColumn,
    genomic_path: str | Path = "",
    transcriptomic_path: str | Path = "",
) -> str:
    if match_column == "auto":
        if "Hit_ID" in genomic_df.columns and "Hit_ID" in transcriptomic_df.columns:
            return "Hit_ID"
        return "Hit_Name"
    if match_column in ("Hit_ID", "Hit_Name"):
        for label, df, path in (
            ("genomic", genomic_df, genomic_path),
            ("transcriptomic", transcriptomic_df, transcriptomic_path),
        ):
            if (not df.empty or len(df.columns) > 0) and match_column not in df.columns:
                raise ValueError(
                    f"Requested match_column '{match_column}' not found in {label} CSV "
                    f"'{path}' (available columns: {list(df.columns)})."
                )
        return match_column
    raise ValueError(
        f"Unsupported match_column '{match_column}'. Choose 'auto', 'Hit_ID', or 'Hit_Name'."
    )


def _extract_unique_values(df: pd.DataFrame, column: str) -> set[str]:
    if df.empty or column not in df.columns:
        return set()
    return set(df[column].dropna().astype(str))


def find_common_hit_names(
    genomic_path: str | Path,
    transcriptomic_path: str | Path,
    output_dir: str | Path,
    prefix: str = "",
    match_column: MatchColumn = "auto",
) -> tuple[Path, Path, pd.DataFrame]:
    """Compare one genomic CSV and one transcriptomic CSV and export common hits."""
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    genomic_df = _read_csv_safe(genomic_path)
    transcriptomic_df = _read_csv_safe(transcriptomic_path)
    col = _resolve_match_column(
        genomic_df,
        transcriptomic_df,
        match_column,
        genomic_path=genomic_path,
        transcriptomic_path=transcriptomic_path,
    )

    genomic_hits = _extract_unique_values(genomic_df, col)
    transcriptomic_hits = _extract_unique_values(transcriptomic_df, col)
    common_hits = sorted(genomic_hits.intersection(transcriptomic_hits))

    common_hits_path = out_dir / f"{prefix}common_hits.txt"
    pd.Series(common_hits, dtype="object").to_csv(
        common_hits_path,
        index=False,
        header=[col],
    )

    summary_df = pd.DataFrame(
        {
            "Total Transcriptomic Hits": [len(transcriptomic_hits)],
            "Total Genomic Hits": [len(genomic_hits)],
            "Total Common Hits": [len(common_hits)],
        },
        columns=SUMMARY_COLUMNS,
    )

    summary_path = out_dir / f"{prefix}summary_table.csv"
    summary_df.to_csv(summary_path, index=False)

    return summary_path, common_hits_path, summary_df


def cross_coordinate_directories(
    genomic_dir: str | Path,
    transcriptomic_dir: str | Path,
    output_dir: str | Path,
    match_column: MatchColumn = "auto",
) -> pd.DataFrame:
    """Batch cross-reference all matching ``resultados_*_first_last.csv`` files."""
    gen_dir = Path(genomic_dir)
    trans_dir = Path(transcriptomic_dir)
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    genomic_files = {p.name: p for p in gen_dir.glob("resultados_*_first_last.csv")}
    transcriptomic_files = {p.name: p for p in trans_dir.glob("resultados_*_first_last.csv")}
    only_genomic = sorted(set(genomic_files) - set(transcriptomic_files))
    only_transcriptomic = sorted(set(transcriptomic_files) - set(genomic_files))
    if only_genomic or only_transcriptomic:
        warnings.warn(
            "Unmatched coordinate CSV(s) ignored during directory crossover: "
            f"only_in_genomic={only_genomic}, only_in_transcriptomic={only_transcriptomic}.",
            UserWarning,
            stacklevel=2,
        )
    shared_filenames = sorted(set(genomic_files).intersection(transcriptomic_files))

    rows: list[dict[str, object]] = []
    for filename in shared_filenames:
        family_slug = filename.removeprefix("resultados_").removesuffix("_first_last.csv")
        family_name = _SLUG_TO_FAMILY.get(family_slug, family_slug)

        _, _, summary_df = find_common_hit_names(
            genomic_path=genomic_files[filename],
            transcriptomic_path=transcriptomic_files[filename],
            output_dir=out_dir / family_slug,
            match_column=match_column,
        )
        rows.append(
            {
                "Protein_Family": family_name,
                "Total Transcriptomic Hits": int(summary_df["Total Transcriptomic Hits"].iloc[0]),
                "Total Genomic Hits": int(summary_df["Total Genomic Hits"].iloc[0]),
                "Total Common Hits": int(summary_df["Total Common Hits"].iloc[0]),
            }
        )

    combined_df = pd.DataFrame(
        rows,
        columns=["Protein_Family", *SUMMARY_COLUMNS],
    )
    combined_df.to_csv(out_dir / "crossover_summary_all_families.csv", index=False)
    return combined_df


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Cross-reference genomic and transcriptomic hit tables."
    )
    parser.add_argument(
        "--genomic",
        default=None,
        help="Path to a single genomic coordinate CSV (single-file mode).",
    )
    parser.add_argument(
        "--transcriptomic",
        default=None,
        help="Path to a single transcriptomic coordinate CSV (single-file mode).",
    )
    parser.add_argument(
        "--genomic-dir",
        default=None,
        help="Directory of genomic resultados_*_first_last.csv files (batch mode).",
    )
    parser.add_argument(
        "--transcriptomic-dir",
        default=None,
        help="Directory of transcriptomic resultados_*_first_last.csv files (batch mode).",
    )
    parser.add_argument(
        "--match-column",
        choices=("auto", "Hit_ID", "Hit_Name"),
        default="auto",
        help="Identifier column to intersect (default: auto -> Hit_ID if present, else Hit_Name).",
    )
    parser.add_argument(
        "--prefix",
        default="",
        help="Optional filename prefix for single-file mode outputs.",
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        default="data/analysis/crossover",
        help="Output directory for crossover results (default: data/analysis/crossover).",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> None:
    """CLI entry point."""
    parser = build_parser()
    args = parser.parse_args(argv)

    single_mode = args.genomic is not None or args.transcriptomic is not None
    batch_mode = args.genomic_dir is not None or args.transcriptomic_dir is not None

    if single_mode and batch_mode:
        parser.error(
            "Use either (--genomic and --transcriptomic) OR "
            "(--genomic-dir and --transcriptomic-dir), not both."
        )
    if not single_mode and not batch_mode:
        parser.error(
            "Provide either (--genomic and --transcriptomic) OR "
            "(--genomic-dir and --transcriptomic-dir)."
        )

    if single_mode:
        if args.genomic is None or args.transcriptomic is None:
            parser.error("Single-file mode requires both --genomic and --transcriptomic.")
        summary_path, common_hits_path, summary_df = find_common_hit_names(
            genomic_path=args.genomic,
            transcriptomic_path=args.transcriptomic,
            output_dir=args.output_dir,
            prefix=args.prefix,
            match_column=args.match_column,
        )
        print()
        print(summary_df.to_string(index=False))
        print(f"\nSaved summary: {summary_path}")
        print(f"Saved common hits: {common_hits_path}")
    else:
        if args.genomic_dir is None or args.transcriptomic_dir is None:
            parser.error("Batch mode requires both --genomic-dir and --transcriptomic-dir.")
        combined_df = cross_coordinate_directories(
            genomic_dir=args.genomic_dir,
            transcriptomic_dir=args.transcriptomic_dir,
            output_dir=args.output_dir,
            match_column=args.match_column,
        )
        print()
        print(combined_df.to_string(index=False))
        print()


if __name__ == "__main__":
    main()
