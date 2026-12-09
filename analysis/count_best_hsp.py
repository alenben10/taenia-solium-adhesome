"""Select the single best valid HSP per BLAST hit and summarize by protein family.

Refactors the original ``Count_Best_Hsp.py`` script, preserving its exact HSP
selection rule, coverage/identity/E-value averages, and family inclusion
semantics (only families with at least one best HSP are included).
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
from src.hsp_filters import SelectionMode, select_best_hsp


def count_best_hsps(
    xml_path: str | Path,
    families: Sequence[str] = PROTEIN_FAMILIES,
    min_align_length: int = DEFAULT_MIN_ALIGN_LENGTH,
    max_evalue: float = DEFAULT_MAX_EVALUE,
    min_identity_percent: float = DEFAULT_MIN_IDENTITY_PERCENT,
    match_mode: MatchMode = "word",
    min_qcovhsp: float | None = None,
    min_scovhsp: float | None = None,
    selection_mode: SelectionMode = "original",
) -> pd.DataFrame:
    """Select one best valid HSP per hit and compute per-family averages."""
    matcher = FamilyMatcher(families, match_mode=match_mode)
    results: dict[str, dict[str, float | int]] = {}

    for hit in iter_blast_hits(xml_path):
        matched_families = matcher.match(hit.hit_def)
        if not matched_families:
            continue

        best_hsp = select_best_hsp(
            hit.hsps,
            min_align_length=min_align_length,
            max_evalue=max_evalue,
            min_identity_percent=min_identity_percent,
            query_len=hit.query_len,
            hit_len=hit.hit_len,
            min_qcovhsp=min_qcovhsp,
            min_scovhsp=min_scovhsp,
            selection_mode=selection_mode,
        )
        if best_hsp is None:
            continue

        identity_percent = best_hsp.identity_percent
        coverage = (best_hsp.align_len / hit.hit_len) * 100.0 if hit.hit_len != 0 else 0.0

        for family in matched_families:
            if family not in results:
                results[family] = {
                    "count": 0,
                    "sum_evalue": 0.0,
                    "sum_identity": 0.0,
                    "sum_coverage": 0.0,
                }
            entry = results[family]
            entry["count"] += 1
            entry["sum_evalue"] += best_hsp.evalue
            entry["sum_identity"] += identity_percent
            entry["sum_coverage"] += coverage

    rows: list[list[object]] = []
    for family, values in results.items():
        count = int(values["count"])
        avg_coverage = float(values["sum_coverage"]) / count
        avg_identity = float(values["sum_identity"]) / count
        avg_evalue = float(values["sum_evalue"]) / count
        rows.append([family, count, avg_coverage, avg_identity, avg_evalue])

    return pd.DataFrame(
        rows,
        columns=[
            "Protein_Family",
            "Best_HSPs_Count",
            "Avg_Coverage",
            "Avg_Identity",
            "Avg_EValue",
        ],
    )


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Count best valid HSP per BLAST hit and summarize by protein family."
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
        default="data/analysis/best_hsps.csv",
        help="Output CSV path (default: data/analysis/best_hsps.csv).",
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
        "--selection-mode",
        choices=("original", "bitscore"),
        default="original",
        help=(
            "Best-HSP ranking rule: 'original' preserves Count_Best_Hsp.py "
            "(align_len, -evalue); 'bitscore' selects highest bitscore then longest alignment."
        ),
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

    df = count_best_hsps(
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
        selection_mode=args.selection_mode,
    )

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_path, index=False)

    print()
    print(df.to_string(index=False))
    print()


if __name__ == "__main__":
    main()
