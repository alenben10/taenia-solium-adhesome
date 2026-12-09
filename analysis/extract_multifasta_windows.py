"""Extract windowed multifasta files of non-nested HSP subject sequences.

Refactors the original ``multifasta_window_2000.py`` script, preserving its
substring family matching, non-nested overlapping HSP filter, genomic position
limit, and fixed-size window binning.
"""

from __future__ import annotations

import argparse
import sys
from collections import defaultdict
from pathlib import Path
from typing import Sequence

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from src.blast_parser import HspRecord, iter_blast_hits
from src.config import (
    DEFAULT_GENOME_POSITION_LIMIT,
    DEFAULT_MAX_EVALUE,
    DEFAULT_MIN_ALIGN_LENGTH,
    DEFAULT_MIN_IDENTITY_PERCENT,
    DEFAULT_MIN_SCOVHSP,
    DEFAULT_WINDOW_SIZE,
    load_config,
    sanitize_family_name,
)
from src.families import FamilyMatcher, MatchMode, parse_family_list
from src.hsp_filters import filter_non_nested_overlapping


def extract_multifasta_windows(
    xml_path: str | Path,
    output_dir: str | Path,
    families: Sequence[str] = ("Fibronectin",),
    window_size: int = DEFAULT_WINDOW_SIZE,
    genome_position_limit: int | None = DEFAULT_GENOME_POSITION_LIMIT,
    min_align_length: int = DEFAULT_MIN_ALIGN_LENGTH,
    max_evalue: float = DEFAULT_MAX_EVALUE,
    min_identity_percent: float = DEFAULT_MIN_IDENTITY_PERCENT,
    match_mode: MatchMode = "substring",
    min_qcovhsp: float | None = None,
    min_scovhsp: float | None = DEFAULT_MIN_SCOVHSP,
) -> list[Path]:
    """Extract non-nested HSP subject sequences binned into genomic query windows."""
    if window_size <= 0:
        raise ValueError("window_size must be a positive integer.")

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    matcher = FamilyMatcher(families, match_mode=match_mode)
    hsps_by_family: dict[str, list[tuple[str, HspRecord]]] = {
        family: [] for family in families
    }

    for hit in iter_blast_hits(xml_path, include_sequences=True):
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
        for hsp in non_nested:
            if genome_position_limit is not None and hsp.query_from > genome_position_limit:
                continue
            for family in matched_families:
                hsps_by_family[family].append((hit.hit_def, hsp))

    written_files: list[Path] = []
    for family in families:
        entries = hsps_by_family[family]
        if not entries:
            continue

        limit = (
            genome_position_limit
            if genome_position_limit is not None
            else ((max(hsp.query_from for _, hsp in entries) // window_size) + 1) * window_size
        )
        if limit <= 0:
            continue

        buckets: dict[int, list[tuple[str, HspRecord]]] = defaultdict(list)
        for hit_def, hsp in entries:
            if 0 <= hsp.query_from < limit:
                start_pos = (hsp.query_from // window_size) * window_size
                buckets[start_pos].append((hit_def, hsp))

        family_slug = sanitize_family_name(family)
        for start_pos in range(0, limit, window_size):
            window_entries = buckets.get(start_pos)
            if not window_entries:
                continue
            end_pos = min(start_pos + window_size, limit)
            seq_records = [
                SeqRecord(Seq(hsp.hseq), id=hit_def, description="")
                for hit_def, hsp in window_entries
            ]
            fasta_path = out_dir / f"{family_slug}_{start_pos}_{end_pos}.fasta"
            SeqIO.write(seq_records, fasta_path, "fasta")
            written_files.append(fasta_path)

    return written_files


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Extract windowed multifasta files of filtered non-nested HSP sequences."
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
        default="data/analysis/multifasta_windows",
        help="Output directory for windowed FASTA files (default: data/analysis/multifasta_windows).",
    )
    parser.add_argument(
        "--families",
        nargs="+",
        default=None,
        help="Target protein families to extract (default: config default_multifasta_families, i.e. Fibronectin).",
    )
    parser.add_argument(
        "--window-size",
        type=int,
        default=None,
        help=f"Genomic query window size in bp (default: {DEFAULT_WINDOW_SIZE}).",
    )
    parser.add_argument(
        "--genome-limit",
        type=int,
        default=None,
        help=(
            f"Upper genomic query position limit in bp (default: {DEFAULT_GENOME_POSITION_LIMIT}; "
            "pass 0 for no upper limit)."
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
        help="Optional minimum query HSP coverage %% (disabled by default for multi-kb scaffolds).",
    )
    parser.add_argument(
        "--min-scov",
        type=float,
        default=None,
        help=(
            f"Minimum subject HSP coverage %% (scovhsp >= value; default: {DEFAULT_MIN_SCOVHSP}, "
            "pass 0 to disable)."
        ),
    )
    parser.add_argument(
        "--match-mode",
        choices=("word", "word_plural", "substring"),
        default="substring",
        help="Protein family matching mode (default: substring).",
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

    if args.genome_limit is None:
        genome_limit: int | None = cfg.genome_position_limit
    elif args.genome_limit <= 0:
        genome_limit = None
    else:
        genome_limit = args.genome_limit

    target_families = (
        parse_family_list(args.families)
        if args.families
        else cfg.default_multifasta_families
    )

    written_files = extract_multifasta_windows(
        xml_path=args.input,
        output_dir=args.output_dir,
        families=target_families,
        window_size=args.window_size if args.window_size is not None else cfg.window_size,
        genome_position_limit=genome_limit,
        min_align_length=(
            args.min_align_len if args.min_align_len is not None else cfg.min_align_length
        ),
        max_evalue=args.max_evalue if args.max_evalue is not None else cfg.max_evalue,
        min_identity_percent=(
            args.min_identity if args.min_identity is not None else cfg.min_identity_percent
        ),
        match_mode=args.match_mode,
        min_qcovhsp=args.min_qcov,
        min_scovhsp=args.min_scov if args.min_scov is not None else cfg.min_scovhsp,
    )
    print(f"Wrote {len(written_files)} multifasta window file(s) to {args.output_dir}.")


if __name__ == "__main__":
    main()
