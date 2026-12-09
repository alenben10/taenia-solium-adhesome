"""Cross-reference genomic and transcriptomic BLAST hit tables to find shared hits.

Refactors the original ``trancript_genom_cruce.py`` script, supporting both
single-family CSV pair comparison and batch directory comparison across all
matching ``resultados_*_first_last.csv`` files.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Sequence

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import pandas as pd

from src.config import PROTEIN_FAMILIES, sanitize_family_name

SUMMARY_COLUMNS: list[str] = [
    "Total Transcriptomic Hits",
    "Total Genomic Hits",
    "Total Common Hits",
]

_SLUG_TO_FAMILY: dict[str, str] = {
    sanitize_family_name(family): family for family in PROTEIN_FAMILIES
}


def _read_hit_names(csv_path: str | Path) -> set[str]:
    """Read unique non-null ``Hit_Name`` entries from a CSV, handling empty files cleanly."""
    path = Path(csv_path)
    try:
        df = pd.read_csv(path)
    except pd.errors.EmptyDataError:
        return set()

    if df.empty or "Hit_Name" not in df.columns:
        return set()
    return set(df["Hit_Name"].dropna().astype(str))


def find_common_hit_names(
    genomic_path: str | Path,
    transcriptomic_path: str | Path,
    output_dir: str | Path,
    prefix: str = "",
) -> tuple[Path, Path, pd.DataFrame]:
    """Compare one genomic CSV and one transcriptomic CSV and export common hits."""
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    genomic_hits = _read_hit_names(genomic_path)
    transcriptomic_hits = _read_hit_names(transcriptomic_path)
    common_hits = sorted(genomic_hits.intersection(transcriptomic_hits))

    common_hits_path = out_dir / f"{prefix}common_hits.txt"
    pd.Series(common_hits, dtype="object").to_csv(
        common_hits_path,
        index=False,
        header=["Hit_Name"],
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
) -> pd.DataFrame:
    """Batch cross-reference all matching ``resultados_*_first_last.csv`` files."""
    gen_dir = Path(genomic_dir)
    trans_dir = Path(transcriptomic_dir)
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    genomic_files = {p.name: p for p in gen_dir.glob("resultados_*_first_last.csv")}
    transcriptomic_files = {p.name: p for p in trans_dir.glob("resultados_*_first_last.csv")}
    shared_filenames = sorted(set(genomic_files).intersection(transcriptomic_files))

    rows: list[dict[str, object]] = []
    for filename in shared_filenames:
        family_slug = filename.removeprefix("resultados_").removesuffix("_first_last.csv")
        family_name = _SLUG_TO_FAMILY.get(family_slug, family_slug)

        _, _, summary_df = find_common_hit_names(
            genomic_path=genomic_files[filename],
            transcriptomic_path=transcriptomic_files[filename],
            output_dir=out_dir / family_slug,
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
        )
        print()
        print(combined_df.to_string(index=False))
        print()


if __name__ == "__main__":
    main()
