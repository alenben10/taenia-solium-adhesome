"""Extract raw BLAST hit/HSP counts and optional reference database protein counts.

Streams a BLAST XML (``-outfmt 5``) file in a single pass and writes raw
per-family metrics CSVs (``raw_hit_ids.csv``, ``raw_hsps.csv``, and optionally
``db_protein_counts.csv``) for downstream normalization and summary tables.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Sequence

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import pandas as pd

from src.blast_parser import iter_blast_hits
from src.config import PROTEIN_FAMILIES, load_config
from src.families import FamilyMatcher, MatchMode, count_database_proteins_by_family


def extract_raw_metrics(
    xml_path: str | Path,
    output_dir: str | Path,
    db_fasta: str | Path | None = None,
    families: Sequence[str] = PROTEIN_FAMILIES,
    match_mode: MatchMode = "word",
) -> dict[str, Path]:
    """Stream BLAST XML once to export raw Hit IDs, raw HSPs, and optional DB counts."""
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    matcher = FamilyMatcher(families, match_mode=match_mode)
    hit_id_counts: dict[str, int] = {family: 0 for family in families}
    hsp_counts: dict[str, int] = {family: 0 for family in families}

    for hit in iter_blast_hits(xml_path):
        matched_families = matcher.match(hit.hit_def)
        if not matched_families:
            continue
        num_hsps = len(hit.hsps)
        for family in matched_families:
            hit_id_counts[family] += 1
            hsp_counts[family] += num_hsps

    hit_ids_df = pd.DataFrame(
        list(hit_id_counts.items()),
        columns=["Protein_Family", "Hit_IDs"],
    )
    hsps_df = pd.DataFrame(
        list(hsp_counts.items()),
        columns=["Protein_Family", "Hit_HSPs"],
    )

    hit_ids_path = out_dir / "raw_hit_ids.csv"
    hsps_path = out_dir / "raw_hsps.csv"
    hit_ids_df.to_csv(hit_ids_path, index=False)
    hsps_df.to_csv(hsps_path, index=False)

    written: dict[str, Path] = {
        "raw_hit_ids": hit_ids_path,
        "raw_hsps": hsps_path,
    }

    if db_fasta is not None:
        db_counts = count_database_proteins_by_family(
            db_fasta,
            protein_families=families,
            match_mode=match_mode,
        )
        db_df = pd.DataFrame(
            list(db_counts.items()),
            columns=["Protein_Family", "DB_Unique_Proteins"],
        )
        db_counts_path = out_dir / "db_protein_counts.csv"
        db_df.to_csv(db_counts_path, index=False)
        written["db_protein_counts"] = db_counts_path

    return written


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Extract raw per-family BLAST Hit IDs, HSP counts, and optional DB protein counts."
    )
    parser.add_argument(
        "-i",
        "--input",
        required=True,
        help="Input BLAST XML (-outfmt 5) file.",
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        default="data/raw/metrics",
        help="Output directory for raw metric CSVs (default: data/raw/metrics).",
    )
    parser.add_argument(
        "--db-fasta",
        default=None,
        help="Optional reference protein FASTA file for DB unique protein counts.",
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
    written = extract_raw_metrics(
        xml_path=args.input,
        output_dir=args.output_dir,
        db_fasta=args.db_fasta,
        families=cfg.protein_families,
        match_mode=args.match_mode,
    )
    for label, path in written.items():
        print(f"Saved {label}: {path}")


if __name__ == "__main__":
    main()
