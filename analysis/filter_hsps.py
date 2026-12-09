"""Filter valid non-nested HSPs and summarize identity and length per protein family.

Refactors the attached ``filtrado_hsp_mish.py`` script, preserving its exact
HSP quality criteria, nested-HSP removal rule, family matching mode
(``word_plural``), residue-weighted average identity calculation, and output
column schema.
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
from src.config import (
    DEFAULT_MAX_EVALUE,
    DEFAULT_MIN_ALIGN_LENGTH,
    DEFAULT_MIN_IDENTITY_PERCENT,
    PROTEIN_FAMILIES,
    load_config,
)
from src.families import FamilyMatcher, MatchMode
from src.hsp_filters import filter_non_nested_by_length


def filter_hsps_by_family(
    xml_path: str | Path,
    families: Sequence[str] = PROTEIN_FAMILIES,
    min_align_length: int = DEFAULT_MIN_ALIGN_LENGTH,
    max_evalue: float = DEFAULT_MAX_EVALUE,
    min_identity_percent: float = DEFAULT_MIN_IDENTITY_PERCENT,
    match_mode: MatchMode = "word_plural",
    min_qcovhsp: float | None = None,
    min_scovhsp: float | None = None,
) -> pd.DataFrame:
    """Filter non-nested HSPs per hit and aggregate metrics by protein family."""
    matcher = FamilyMatcher(families, match_mode=match_mode)
    stats: dict[str, dict[str, int]] = {
        family: {"count": 0, "total_identity": 0, "total_align_len": 0}
        for family in families
    }

    for hit in iter_blast_hits(xml_path):
        matched_families = matcher.match(hit.hit_def)
        if not matched_families:
            continue

        filtered_hsps = filter_non_nested_by_length(
            hit.hsps,
            min_align_length=min_align_length,
            max_evalue=max_evalue,
            min_identity_percent=min_identity_percent,
            query_len=hit.query_len,
            hit_len=hit.hit_len,
            min_qcovhsp=min_qcovhsp,
            min_scovhsp=min_scovhsp,
        )
        if not filtered_hsps:
            continue

        for hsp in filtered_hsps:
            for family in matched_families:
                entry = stats[family]
                entry["count"] += 1
                entry["total_identity"] += hsp.identity
                entry["total_align_len"] += hsp.align_len

    rows: list[tuple[str, int, float, float]] = []
    for family in families:
        entry = stats[family]
        count = entry["count"]
        total_identity = entry["total_identity"]
        total_align_len = entry["total_align_len"]
        avg_identity_percent = (
            (total_identity / total_align_len) * 100.0 if total_align_len != 0 else 0.0
        )
        avg_align_len = total_align_len / count if count != 0 else 0.0
        rows.append((family, count, avg_identity_percent, avg_align_len))

    return pd.DataFrame(
        rows,
        columns=[
            "Protein_Family",
            "Total_Filtered_HSPs",
            "Avg_Identity_Filtered_HSPs (%)",
            "Avg_Filtered_HSP_Align_Length",
        ],
    )


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Filter valid non-nested BLAST HSPs and summarize by protein family."
    )
    parser.add_argument(
        "-i",
        "--input",
        required=True,
        help="Input BLAST XML (-outfmt 5) file.",
    )
    parser.add_argument(
        "-o",
        "--output",
        default="data/analysis/filtered_hsps.csv",
        help="Output CSV path (default: data/analysis/filtered_hsps.csv).",
    )
    parser.add_argument(
        "--min-align-len",
        type=int,
        default=None,
        help=f"Minimum HSP alignment length, strict > (default: {DEFAULT_MIN_ALIGN_LENGTH}).",
    )
    parser.add_argument(
        "--max-evalue",
        type=float,
        default=None,
        help=f"Maximum HSP E-value, <= (default: {DEFAULT_MAX_EVALUE}).",
    )
    parser.add_argument(
        "--min-identity",
        type=float,
        default=None,
        help=f"Minimum HSP percent identity, strict > (default: {DEFAULT_MIN_IDENTITY_PERCENT}).",
    )
    parser.add_argument(
        "--min-qcov",
        type=float,
        default=None,
        help="Optional minimum query HSP coverage %% (qcovhsp >= value; disabled by default).",
    )
    parser.add_argument(
        "--min-scov",
        type=float,
        default=None,
        help="Optional minimum subject HSP coverage %% (scovhsp >= value; disabled by default).",
    )
    parser.add_argument(
        "--match-mode",
        choices=("word", "word_plural", "substring"),
        default="word_plural",
        help="Protein family matching mode (default: word_plural).",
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

    df = filter_hsps_by_family(
        xml_path=args.input,
        families=cfg.protein_families,
        min_align_length=(
            args.min_align_len if args.min_align_len is not None else cfg.min_align_length
        ),
        max_evalue=args.max_evalue if args.max_evalue is not None else cfg.max_evalue,
        min_identity_percent=(
            args.min_identity if args.min_identity is not None else cfg.min_identity_percent
        ),
        match_mode=args.match_mode,
        min_qcovhsp=args.min_qcov,
        min_scovhsp=args.min_scov,
    )

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_path, index=False)

    print()
    print(df.to_string(index=False))
    print()


if __name__ == "__main__":
    main()
