"""Deduplicate a reference adhesin FASTA by header and summarize family counts.

Reproduces the reference library curation step described in the manuscript
(removing duplicate FASTA titles equivalent to ``unique_term`` on Linux and
enumerating unique protein counts across the 25 adhesin-related families,
corresponding to Table 2).

Writes curated outputs to ``data/raw/`` by default.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Sequence

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import pandas as pd

from src.config import PROTEIN_FAMILIES, load_config
from src.families import FamilyMatcher, MatchMode


def deduplicate_fasta_by_title(
    input_fastas: Sequence[str | Path],
    output_fasta: str | Path,
    counts_csv: str | Path | None = None,
    families: Sequence[str] = PROTEIN_FAMILIES,
    match_mode: MatchMode = "word",
) -> tuple[int, int, pd.DataFrame]:
    """Stream one or more FASTA files, remove identical headers, and count families.

    Returns ``(total_records_read, unique_records_written, family_counts_df)``.
    """
    matcher = FamilyMatcher(families, match_mode=match_mode)
    counts: dict[str, int] = {family: 0 for family in families}
    seen_headers: set[str] = set()

    out_path = Path(output_fasta)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    total_read = 0
    unique_written = 0

    with out_path.open("w", encoding="utf-8") as out_fh:
        needs_newline = False
        for fasta_path in input_fastas:
            keep_current = False
            with Path(fasta_path).open("r", encoding="utf-8", errors="replace") as in_fh:
                for line in in_fh:
                    if line.startswith(">"):
                        total_read += 1
                        header = line[1:].strip()
                        if header in seen_headers:
                            keep_current = False
                        else:
                            seen_headers.add(header)
                            keep_current = True
                            unique_written += 1
                            if needs_newline:
                                out_fh.write("\n")
                            out_fh.write(line)
                            needs_newline = not line.endswith("\n")
                            for family in matcher.match(header):
                                counts[family] += 1
                    elif keep_current:
                        out_fh.write(line)
                        needs_newline = not line.endswith("\n")

    rows = list(counts.items())
    df = pd.DataFrame(rows, columns=["Protein_Family", "DB_Unique_Proteins"])
    df = df.sort_values(
        by="DB_Unique_Proteins", ascending=False, kind="mergesort"
    ).reset_index(drop=True)

    if counts_csv is not None:
        csv_path = Path(counts_csv)
        csv_path.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(csv_path, index=False)

    return total_read, unique_written, df


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description=(
            "Deduplicate reference adhesin FASTA files by header title and "
            "generate per-family reference library counts (Table 2)."
        )
    )
    parser.add_argument(
        "-i",
        "--inputs",
        nargs="+",
        required=True,
        help="One or more input UniProtKB protein FASTA files.",
    )
    parser.add_argument(
        "-o",
        "--output-fasta",
        default="data/raw/adhesin_reference_unique.fasta",
        help="Output deduplicated FASTA path (default: data/raw/adhesin_reference_unique.fasta).",
    )
    parser.add_argument(
        "--counts-csv",
        default="data/raw/reference_library_table2.csv",
        help="Output per-family counts CSV path (default: data/raw/reference_library_table2.csv).",
    )
    parser.add_argument(
        "--match-mode",
        choices=("word", "word_plural", "substring"),
        default="word",
        help="Protein family matching mode (default: word).",
    )
    parser.add_argument(
        "--config",
        default=None,
        help="Optional path to pipeline JSON configuration file.",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> None:
    """CLI entry point."""
    args = build_parser().parse_args(argv)
    cfg = load_config(args.config)

    total_read, unique_written, df = deduplicate_fasta_by_title(
        input_fastas=args.inputs,
        output_fasta=args.output_fasta,
        counts_csv=args.counts_csv,
        families=cfg.protein_families,
        match_mode=args.match_mode,
    )

    print(f"\nRead {total_read} FASTA records -> wrote {unique_written} unique records to {args.output_fasta}")
    print()
    print(df.to_string(index=False))
    print()


if __name__ == "__main__":
    main()
