"""Extract windowed multifasta files of filtered non-nested HSP protein sequences.

Scientific upgrades over the legacy window extractor:
- **No silent 180 kb truncation**: ``genome_position_limit`` defaults to ``None``
  (unbounded) so hits on full-length genomic scaffolds are never silently lost.
- **Per-scaffold window grouping** (default ``group_by_query=True``): prevents
  unrelated genomic scaffolds from being mixed into the same coordinate window
  (pass ``--pool-scaffolds`` to reproduce legacy pooled windows).
- **1-based inclusive strand-normalized binning**: uses
  ``compute_window_bounds(hsp.query_start, window_size)`` (``1-2000``,
  ``2001-4000``, ...) consistently across per-scaffold and pooled modes.
- **No silent query-to-subject fallback**: ``sequence_source="query"`` (default)
  extracts the degapped translated *T. solium* query peptide (``Hsp_qseq`` /
  ``qaln``) and raises ``ValueError`` if ``qseq`` is empty rather than silently
  substituting reference ``hseq``.
- **Stale-file hygiene**: removes preexisting ``<family_slug>_*.fasta`` files
  for the target families before writing fresh window FASTAs.
"""

from __future__ import annotations

import argparse
import sys
from collections import defaultdict
from pathlib import Path
from typing import Literal, Sequence

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from src.blast_parser import HitRecord, HspRecord, iter_blast_hits
from src.config import (
    DEFAULT_GENOME_POSITION_LIMIT,
    DEFAULT_MATCH_MODE,
    DEFAULT_MAX_EVALUE,
    DEFAULT_MIN_ALIGN_LENGTH,
    DEFAULT_MIN_IDENTITY_PERCENT,
    DEFAULT_MIN_QCOVHSP,
    DEFAULT_MIN_SCOVHSP,
    DEFAULT_SEQUENCE_SOURCE,
    DEFAULT_WINDOW_SIZE,
    load_config,
    sanitize_family_name,
    sanitize_identifier,
)
from src.families import FamilyMatcher, MatchMode, parse_family_list
from src.hsp_filters import compute_window_bounds, filter_non_nested_overlapping

SequenceSource = Literal["query", "subject"]


def _select_sequence(
    hsp: HspRecord,
    sequence_source: SequenceSource,
    degap: bool,
) -> str:
    if sequence_source == "query":
        if not hsp.qseq:
            raise ValueError(
                "Requested sequence_source='query', but HspRecord.qseq is empty. "
                "Provide alignment input containing query sequences (BLASTX XML "
                "<Hsp_qseq> or 16-column MMseqs2 TSV with 'qaln'), or explicitly "
                "pass --sequence-source subject."
            )
        raw = hsp.qseq
    elif sequence_source == "subject":
        if not hsp.hseq:
            raise ValueError(
                "Requested sequence_source='subject', but HspRecord.hseq is empty."
            )
        raw = hsp.hseq
    else:
        raise ValueError(
            f"Unsupported sequence_source '{sequence_source}'. Choose 'query' or 'subject'."
        )
    return raw.replace("-", "") if degap else raw


def extract_multifasta_windows(
    xml_path: str | Path,
    output_dir: str | Path,
    families: Sequence[str] = ("Fibronectin",),
    window_size: int = DEFAULT_WINDOW_SIZE,
    genome_position_limit: int | None = DEFAULT_GENOME_POSITION_LIMIT,
    min_align_length: int = DEFAULT_MIN_ALIGN_LENGTH,
    max_evalue: float = DEFAULT_MAX_EVALUE,
    min_identity_percent: float = DEFAULT_MIN_IDENTITY_PERCENT,
    match_mode: MatchMode = DEFAULT_MATCH_MODE,  # type: ignore[assignment]
    min_qcovhsp: float | None = DEFAULT_MIN_QCOVHSP,
    min_scovhsp: float | None = DEFAULT_MIN_SCOVHSP,
    sequence_source: SequenceSource = DEFAULT_SEQUENCE_SOURCE,  # type: ignore[assignment]
    degap: bool = True,
    group_by_query: bool = True,
) -> list[Path]:
    """Extract non-nested HSP sequences binned into 1-based inclusive genomic query windows."""
    if window_size <= 0:
        raise ValueError("window_size must be a positive integer.")
    if sequence_source not in ("query", "subject"):
        raise ValueError(
            f"Unsupported sequence_source '{sequence_source}'. Choose 'query' or 'subject'."
        )

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Remove stale window FASTA files for target families before writing fresh outputs
    for family in families:
        family_slug = sanitize_family_name(family)
        for stale_fasta in out_dir.glob(f"{family_slug}_*.fasta"):
            stale_fasta.unlink()

    matcher = FamilyMatcher(families, match_mode=match_mode)
    hsps_by_family: dict[str, list[tuple[HitRecord, HspRecord]]] = {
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
            q_start = hsp.query_start
            if genome_position_limit is not None and q_start > genome_position_limit:
                continue
            for family in matched_families:
                hsps_by_family[family].append((hit, hsp))

    written_files: list[Path] = []
    for family in families:
        entries = hsps_by_family[family]
        if not entries:
            continue

        family_slug = sanitize_family_name(family)

        if group_by_query:
            buckets_by_query: dict[
                tuple[str, int, int], list[tuple[HitRecord, HspRecord]]
            ] = defaultdict(list)
            for hit, hsp in entries:
                q_start = hsp.query_start
                if q_start < 0:
                    continue
                if genome_position_limit is not None and q_start > genome_position_limit:
                    continue
                win_start, win_end = compute_window_bounds(q_start, window_size=window_size)
                end_pos = (
                    min(win_end, genome_position_limit)
                    if genome_position_limit is not None
                    else win_end
                )
                query_slug = sanitize_identifier(hit.query_def)
                buckets_by_query[(query_slug, win_start, end_pos)].append((hit, hsp))

            for query_slug, start_pos, end_pos in sorted(buckets_by_query.keys()):
                window_entries = buckets_by_query[(query_slug, start_pos, end_pos)]
                seq_records = [
                    SeqRecord(
                        Seq(_select_sequence(hsp, sequence_source, degap)),
                        id=f"{query_slug}|{hsp.query_start}-{hsp.query_end}({hsp.strand})|{hit.hit_id}",
                        description=hit.hit_def,
                    )
                    for hit, hsp in window_entries
                ]
                fasta_path = out_dir / f"{family_slug}_{query_slug}_{start_pos}_{end_pos}.fasta"
                SeqIO.write(seq_records, fasta_path, "fasta")
                written_files.append(fasta_path)
        else:
            buckets: dict[tuple[int, int], list[tuple[HitRecord, HspRecord]]] = defaultdict(
                list
            )
            for hit, hsp in entries:
                q_start = hsp.query_start
                if q_start < 0:
                    continue
                if genome_position_limit is not None and q_start > genome_position_limit:
                    continue
                win_start, win_end = compute_window_bounds(q_start, window_size=window_size)
                end_pos = (
                    min(win_end, genome_position_limit)
                    if genome_position_limit is not None
                    else win_end
                )
                buckets[(win_start, end_pos)].append((hit, hsp))

            for start_pos, end_pos in sorted(buckets.keys()):
                window_entries = buckets[(start_pos, end_pos)]
                seq_records = [
                    SeqRecord(
                        Seq(_select_sequence(hsp, sequence_source, degap)),
                        id=f"{sanitize_identifier(hit.query_def)}|{hsp.query_start}-{hsp.query_end}({hsp.strand})|{hit.hit_id}",
                        description=hit.hit_def,
                    )
                    for hit, hsp in window_entries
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
        help="Input BLAST XML (-outfmt 5) or MMseqs2 TSV file.",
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
        "--genome-limit",
        type=int,
        default=None,
        help="Optional upper genomic query position limit in bp (default: 0 = no limit).",
    )
    parser.add_argument(
        "--sequence-source",
        choices=("query", "subject"),
        default=None,
        help="Aligned sequence to write: 'query' (translated parasite peptide, default) or 'subject' (UniProt reference).",
    )
    parser.add_argument(
        "--keep-gaps",
        action="store_true",
        help="Retain alignment gap characters ('-') in extracted FASTA sequences (degapped by default).",
    )
    parser.add_argument(
        "--pool-scaffolds",
        action="store_true",
        help="Legacy mode: pool windows across all scaffolds instead of grouping by scaffold/query ID.",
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
    sequence_source = args.sequence_source or cfg.sequence_source
    group_by_query = False if args.pool_scaffolds else cfg.group_windows_by_query

    written_files = extract_multifasta_windows(
        xml_path=args.input,
        output_dir=args.output_dir,
        families=target_families,
        window_size=args.window_size if args.window_size is not None else cfg.window_size,
        genome_position_limit=genome_limit,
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
        sequence_source=sequence_source,  # type: ignore[arg-type]
        degap=not args.keep_gaps,
        group_by_query=group_by_query,
    )
    print(f"Wrote {len(written_files)} multifasta window file(s) to {args.output_dir}.")


if __name__ == "__main__":
    main()
