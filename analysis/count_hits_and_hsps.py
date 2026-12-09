"""Count total BLAST Hit IDs and total HSPs per adhesion protein family.

Refactors the original ``total_Hit_IDs.py`` and ``total_Hsps.py`` scripts into
a single streaming pass over BLAST XML (``-outfmt 5``).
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
from src.families import FamilyMatcher, MatchMode


def count_hits_and_hsps(
    xml_path: str | Path,
    families: Sequence[str] = PROTEIN_FAMILIES,
    match_mode: MatchMode = "word",
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Stream BLAST XML once and count Hit IDs and total HSPs per protein family."""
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
    total_hsps_df = pd.DataFrame(
        list(hsp_counts.items()),
        columns=["Protein_Family", "Hit_HSPs"],
    )
    return hit_ids_df, total_hsps_df


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Count total BLAST Hit IDs and total HSPs per protein family."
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
        default="data/analysis",
        help="Output directory for hit_ids.csv and total_hsps.csv (default: data/analysis).",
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

    hit_ids_df, total_hsps_df = count_hits_and_hsps(
        xml_path=args.input,
        families=cfg.protein_families,
        match_mode=args.match_mode,
    )

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    hit_ids_df.to_csv(out_dir / "hit_ids.csv", index=False)
    total_hsps_df.to_csv(out_dir / "total_hsps.csv", index=False)

    print()
    print(hit_ids_df.to_string(index=False))
    print()
    print(total_hsps_df.to_string(index=False))
    print()


if __name__ == "__main__":
    main()
