"""Filter valid non-nested HSPs and summarize identity and length per protein family.

Implements query-type-aware HSP quality-control criteria:
- Core thresholds: alignment length >= 50 aa, E-value <= 1e-10, identity >= 30%
- ``--profile genome`` (default): disables single-HSP ``qcovhsp``/``scovhsp``
  cutoffs so genuine exons/domains on multi-kb eukaryotic scaffolds are not
  discarded by scaffold length or intron-split alignments
- ``--profile transcriptome``: core thresholds with coverage reported
  diagnostically (no hard 70% cutoff that drops multi-domain adhesins)
- ``--profile transcriptome_strict_70``: sensitivity-analysis profile enforcing
  ``qcovhsp >= 70%`` and ``scovhsp >= 70%``
- Removal of nested and overlapping same-strand HSPs within each hit (ranked
  deterministically by bitscore, E-value, alignment length, and coordinates)
- Residue-weighted average identity and mean alignment length per family
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any, Sequence

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import pandas as pd

from src.blast_parser import iter_blast_hits
from src.config import (
    DEFAULT_MATCH_MODE,
    DEFAULT_MAX_EVALUE,
    DEFAULT_MIN_ALIGN_LENGTH,
    DEFAULT_MIN_IDENTITY_PERCENT,
    DEFAULT_MIN_QCOVHSP,
    DEFAULT_MIN_SCOVHSP,
    PROTEIN_FAMILIES,
    load_config,
)
from src.families import FamilyMatcher, MatchMode
from src.hsp_filters import filter_non_nested_by_length


def filter_hsps_by_family_with_totals(
    xml_path: str | Path,
    families: Sequence[str] = PROTEIN_FAMILIES,
    min_align_length: int = DEFAULT_MIN_ALIGN_LENGTH,
    max_evalue: float = DEFAULT_MAX_EVALUE,
    min_identity_percent: float = DEFAULT_MIN_IDENTITY_PERCENT,
    match_mode: MatchMode = DEFAULT_MATCH_MODE,  # type: ignore[assignment]
    min_qcovhsp: float | None = DEFAULT_MIN_QCOVHSP,
    min_scovhsp: float | None = DEFAULT_MIN_SCOVHSP,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Filter non-nested same-strand HSPs and return per-family stats plus exact deduplicated totals."""
    matcher = FamilyMatcher(families, match_mode=match_mode)
    stats: dict[str, dict[str, int]] = {
        family: {"count": 0, "total_identity": 0, "total_align_len": 0}
        for family in families
    }
    unique_count = 0
    unique_total_identity = 0
    unique_total_align_len = 0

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
            unique_count += 1
            unique_total_identity += hsp.identity
            unique_total_align_len += hsp.align_len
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

    df = pd.DataFrame(
        rows,
        columns=[
            "Protein_Family",
            "Total_Filtered_HSPs",
            "Avg_Identity_Filtered_HSPs (%)",
            "Avg_Filtered_HSP_Align_Length",
        ],
    )
    unique_totals: dict[str, Any] = {
        "Total_Filtered_HSPs": unique_count,
        "Avg_Identity_Filtered_HSPs (%)": (
            (unique_total_identity / unique_total_align_len) * 100.0
            if unique_total_align_len != 0
            else 0.0
        ),
        "Avg_Filtered_HSP_Align_Length": (
            unique_total_align_len / unique_count if unique_count != 0 else 0.0
        ),
    }
    return df, unique_totals


def filter_hsps_by_family(
    xml_path: str | Path,
    families: Sequence[str] = PROTEIN_FAMILIES,
    min_align_length: int = DEFAULT_MIN_ALIGN_LENGTH,
    max_evalue: float = DEFAULT_MAX_EVALUE,
    min_identity_percent: float = DEFAULT_MIN_IDENTITY_PERCENT,
    match_mode: MatchMode = DEFAULT_MATCH_MODE,  # type: ignore[assignment]
    min_qcovhsp: float | None = DEFAULT_MIN_QCOVHSP,
    min_scovhsp: float | None = DEFAULT_MIN_SCOVHSP,
) -> pd.DataFrame:
    """Filter non-nested, non-overlapping same-strand HSPs per hit and aggregate metrics by family."""
    df, _unique_totals = filter_hsps_by_family_with_totals(
        xml_path=xml_path,
        families=families,
        min_align_length=min_align_length,
        max_evalue=max_evalue,
        min_identity_percent=min_identity_percent,
        match_mode=match_mode,
        min_qcovhsp=min_qcovhsp,
        min_scovhsp=min_scovhsp,
    )
    return df


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Filter valid non-nested BLAST/MMseqs2 HSPs and summarize by protein family."
    )
    parser.add_argument(
        "-i",
        "--input",
        required=True,
        help="Input BLAST XML (-outfmt 5) or MMseqs2 TSV file.",
    )
    parser.add_argument(
        "-o",
        "--output",
        default="data/analysis/filtered_hsps.csv",
        help="Output CSV path (default: data/analysis/filtered_hsps.csv).",
    )
    parser.add_argument(
        "--unique-totals-output",
        default=None,
        help="Optional JSON output path for exact deduplicated filtered HSP totals.",
    )
    parser.add_argument(
        "--profile",
        choices=("genome", "transcriptome", "transcriptome_strict_70"),
        default=None,
        help=(
            "Query-type threshold profile: 'genome' (no qcov/scov cutoff for multi-kb scaffolds), "
            "'transcriptome' (diagnostic coverage, no hard cutoff), or "
            "'transcriptome_strict_70' (sensitivity analysis: qcov >= 70%%, scov >= 70%%)."
        ),
    )
    parser.add_argument(
        "--min-align-len",
        type=int,
        default=None,
        help=f"Minimum HSP alignment length, >= (default: {DEFAULT_MIN_ALIGN_LENGTH}).",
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
        help=f"Minimum HSP percent identity, >= (default: {DEFAULT_MIN_IDENTITY_PERCENT}).",
    )
    parser.add_argument(
        "--min-qcov",
        type=float,
        default=None,
        help="Minimum query HSP coverage %% (overrides profile; pass 0 to disable).",
    )
    parser.add_argument(
        "--min-scov",
        type=float,
        default=None,
        help="Minimum subject HSP coverage %% (overrides profile; pass 0 to disable).",
    )
    parser.add_argument(
        "--match-mode",
        choices=("word", "word_plural", "substring"),
        default=None,
        help=f"Protein family matching mode (default: {DEFAULT_MATCH_MODE}).",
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
    thr = cfg.thresholds_for_profile(args.profile)

    min_qcov = args.min_qcov if args.min_qcov is not None else thr.min_qcovhsp
    min_scov = args.min_scov if args.min_scov is not None else thr.min_scovhsp

    df, unique_totals = filter_hsps_by_family_with_totals(
        xml_path=args.input,
        families=cfg.protein_families,
        min_align_length=(
            args.min_align_len if args.min_align_len is not None else thr.min_align_length
        ),
        max_evalue=args.max_evalue if args.max_evalue is not None else thr.max_evalue,
        min_identity_percent=(
            args.min_identity if args.min_identity is not None else thr.min_identity_percent
        ),
        match_mode=(args.match_mode or cfg.default_match_mode),  # type: ignore[arg-type]
        min_qcovhsp=min_qcov,
        min_scovhsp=min_scov,
    )

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_path, index=False)

    if args.unique_totals_output is not None:
        totals_path = Path(args.unique_totals_output)
        totals_path.parent.mkdir(parents=True, exist_ok=True)
        totals_path.write_text(json.dumps(unique_totals, indent=2) + "\n", encoding="utf-8")

    print()
    print(df.to_string(index=False))
    print()


if __name__ == "__main__":
    main()
