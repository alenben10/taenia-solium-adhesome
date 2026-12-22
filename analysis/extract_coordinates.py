"""Extract per-family genomic coordinate tables (first and last non-nested HSPs).

Upgrades the coordinate extractor with:
- Explicit ``Query_Def`` (scaffold/contig/transcript ID), ``Hit_ID`` (UniProt
  accession), and ``Strand`` (``+``/``-``) columns so every coordinate row is
  unambiguously anchored to its locus and reference protein.
- Strand-normalized first/last HSP selection and window calculation so
  reverse-strand BLASTX/MMseqs2 alignments (``query_from > query_to``) are
  ordered and binned accurately.
- Unified ``word_plural`` family matching (preventing ``Protocadherin`` from
  being cross-counted as ``Cadherin``) and query-type-aware threshold profiles.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path
from typing import Sequence

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from src.blast_parser import iter_blast_hits
from src.config import (
    DEFAULT_MATCH_MODE,
    DEFAULT_MAX_EVALUE,
    DEFAULT_MIN_ALIGN_LENGTH,
    DEFAULT_MIN_IDENTITY_PERCENT,
    DEFAULT_MIN_QCOVHSP,
    DEFAULT_MIN_SCOVHSP,
    DEFAULT_WINDOW_SIZE,
    PROTEIN_FAMILIES,
    load_config,
    sanitize_family_name,
)
from src.families import FamilyMatcher, MatchMode, parse_family_list
from src.hsp_filters import compute_window_coords, filter_non_nested_overlapping

COORDINATE_COLUMNS: list[str] = [
    "Query_Def",
    "Hit_ID",
    "Hit_Name",
    "Strand",
    "Window_Coords",
    "Query_Start",
    "Query_End",
    "Sbjct_Start",
    "Sbjct_End",
]


def extract_genomic_coordinates(
    xml_path: str | Path,
    output_dir: str | Path,
    families: Sequence[str] = PROTEIN_FAMILIES,
    window_size: int = DEFAULT_WINDOW_SIZE,
    min_align_length: int = DEFAULT_MIN_ALIGN_LENGTH,
    max_evalue: float = DEFAULT_MAX_EVALUE,
    min_identity_percent: float = DEFAULT_MIN_IDENTITY_PERCENT,
    match_mode: MatchMode = DEFAULT_MATCH_MODE,  # type: ignore[assignment]
    min_qcovhsp: float | None = DEFAULT_MIN_QCOVHSP,
    min_scovhsp: float | None = DEFAULT_MIN_SCOVHSP,
) -> dict[str, Path]:
    """Extract strand-normalized first and last non-nested HSP coordinates per hit."""
    if window_size <= 0:
        raise ValueError("window_size must be a positive integer.")

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    matcher = FamilyMatcher(families, match_mode=match_mode)
    rows_by_family: dict[str, list[dict[str, object]]] = {family: [] for family in families}

    for hit in iter_blast_hits(xml_path):
        matched_families = matcher.match(hit.hit_def)
        if not matched_families:
            continue

        non_nested = filter_non_nested_overlapping(
            hit.hsps,
            min_align_length=min_align_length,
            max_evalue=max_evalue,
            min_identity_percent=min_identity_percent,
            query_len=hit.query_len,
            hit_len=hit.hit_len,
            min_qcovhsp=min_qcovhsp,
            min_scovhsp=min_scovhsp,
        )
        if not non_nested:
            continue

        by_strand: dict[str, list] = {}
        for hsp in non_nested:
            by_strand.setdefault(hsp.strand, []).append(hsp)

        selected_hsps = []
        strand_order = [s for s in ("+", "-") if s in by_strand] + [
            s for s in sorted(by_strand) if s not in ("+", "-")
        ]
        for strand in strand_order:
            strand_hsps = by_strand[strand]
            if len(strand_hsps) == 1:
                selected_hsps.append(strand_hsps[0])
            else:
                first_hsp = min(strand_hsps, key=lambda h: (h.query_start, h.query_end))
                last_hsp = max(strand_hsps, key=lambda h: (h.query_end, h.query_start))
                if first_hsp is last_hsp:
                    selected_hsps.append(first_hsp)
                else:
                    selected_hsps.extend([first_hsp, last_hsp])

        hit_rows = [
            {
                "Query_Def": hit.query_def,
                "Hit_ID": hit.hit_id,
                "Hit_Name": hit.hit_def,
                "Strand": hsp.strand,
                "Window_Coords": compute_window_coords(hsp.query_start, window_size),
                "Query_Start": hsp.query_start,
                "Query_End": hsp.query_end,
                "Sbjct_Start": hsp.hit_start,
                "Sbjct_End": hsp.hit_end,
            }
            for hsp in selected_hsps
        ]

        for family in matched_families:
            rows_by_family[family].extend(hit_rows)

    for stale_csv in out_dir.glob("resultados_*_first_last.csv"):
        if stale_csv.is_file():
            stale_csv.unlink()

    written: dict[str, Path] = {}
    for family in families:
        csv_path = out_dir / f"resultados_{sanitize_family_name(family)}_first_last.csv"
        with csv_path.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=COORDINATE_COLUMNS)
            writer.writeheader()
            writer.writerows(rows_by_family[family])
        written[family] = csv_path

    return written


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Extract per-family strand-normalized coordinate CSVs (first and last non-nested HSPs)."
    )
    parser.add_argument(
        "-i",
        "--input",
        required=True,
        help="Input BLAST XML (-outfmt 5) or MMseqs2 TSV file.",
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        default="data/analysis/coordinates",
        help="Output directory for coordinate CSV files (default: data/analysis/coordinates).",
    )
    parser.add_argument(
        "--families",
        nargs="+",
        default=None,
        help="Optional subset of protein families to process (default: all 25 families).",
    )
    parser.add_argument(
        "--profile",
        choices=("genome", "transcriptome", "transcriptome_strict_70"),
        default=None,
        help=(
            "Query-type threshold profile: 'genome' (no qcov/scov cutoff), "
            "'transcriptome' (diagnostic coverage, no hard cutoff), or "
            "'transcriptome_strict_70' (sensitivity analysis: qcov >= 70%%, scov >= 70%%)."
        ),
    )
    parser.add_argument(
        "--window-size",
        type=int,
        default=None,
        help=f"Genomic query window size in bp (default: {DEFAULT_WINDOW_SIZE}).",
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

    families = parse_family_list(args.families) if args.families else cfg.protein_families
    written = extract_genomic_coordinates(
        xml_path=args.input,
        output_dir=args.output_dir,
        families=families,
        window_size=args.window_size if args.window_size is not None else cfg.window_size,
        min_align_length=(
            args.min_align_len if args.min_align_len is not None else thr.min_align_length
        ),
        max_evalue=args.max_evalue if args.max_evalue is not None else thr.max_evalue,
        min_identity_percent=(
            args.min_identity if args.min_identity is not None else thr.min_identity_percent
        ),
        match_mode=(args.match_mode or cfg.default_match_mode),  # type: ignore[arg-type]
        min_qcovhsp=args.min_qcov if args.min_qcov is not None else thr.min_qcovhsp,
        min_scovhsp=args.min_scov if args.min_scov is not None else thr.min_scovhsp,
    )
    print(f"Saved coordinate tables for {len(written)} protein families to {args.output_dir}.")


if __name__ == "__main__":
    main()
