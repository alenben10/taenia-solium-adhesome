"""Select the single best valid HSP per query-family (or hit-family) combination.

Supports query-type-aware threshold profiles:
- ``--profile genome`` (default): E-value <= 1e-10, identity >= 30%,
  alignment length >= 50 aa (coverage cutoffs disabled for multi-kb scaffolds)
- ``--profile transcriptome``: core thresholds with ``qcovhsp``/``scovhsp``
  reported diagnostically (no hard 70% cutoff that drops multi-domain adhesins)
- ``--profile transcriptome_strict_70``: sensitivity-analysis profile enforcing
  ``qcovhsp >= 70%`` and ``scovhsp >= 70%`` for spliced CDS/mRNA transcripts

Extracts one best HSP per ``(query, protein_family)`` combination ranked by
highest ``bit_score`` with ties resolved by lowest ``evalue``, longest
``align_len``, and coordinates, retaining
strand-normalized coordinates, ``qcovhsp``, ``scovhsp``, identity, bitscore,
and E-value. Note that on long multi-gene genomic scaffolds, use
``analysis/cluster_loci.py`` to preserve distinct non-overlapping loci per
scaffold rather than collapsing an entire scaffold to a single HSP per family.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Literal, Sequence

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import pandas as pd

from src.blast_parser import HspRecord, iter_blast_hits
from src.config import (
    DEFAULT_BEST_HSP_GROUP_BY,
    DEFAULT_MATCH_MODE,
    DEFAULT_MAX_EVALUE,
    DEFAULT_MIN_ALIGN_LENGTH,
    DEFAULT_MIN_IDENTITY_PERCENT,
    DEFAULT_MIN_QCOVHSP,
    DEFAULT_MIN_SCOVHSP,
    DEFAULT_SELECTION_MODE,
    PROTEIN_FAMILIES,
    load_config,
)
from src.families import FamilyMatcher, MatchMode
from src.hsp_filters import (
    SelectionMode,
    compute_qcovhsp,
    compute_scovhsp,
    select_best_hsp,
)

GroupByMode = Literal["query_family", "hit_family"]

BEST_HSP_SUMMARY_COLUMNS: list[str] = [
    "Protein_Family",
    "Best_HSPs_Count",
    "Avg_QCovHSP",
    "Avg_SCovHSP",
    "Avg_Identity",
    "Avg_Align_Length",
    "Avg_BitScore",
    "Avg_EValue",
]

BEST_HSP_RECORD_COLUMNS: list[str] = [
    "Query_Def",
    "Protein_Family",
    "Hit_ID",
    "Hit_Def",
    "Strand",
    "Query_Start",
    "Query_End",
    "BitScore",
    "Align_Length",
    "Identity (%)",
    "EValue",
    "QCovHSP (%)",
    "SCovHSP (%)",
]


def _is_better_hsp(
    candidate: HspRecord, incumbent: HspRecord, selection_mode: SelectionMode
) -> bool:
    if selection_mode == "bitscore":
        return (
            -candidate.bit_score,
            candidate.evalue,
            -candidate.align_len,
            candidate.query_start,
            candidate.query_end,
        ) < (
            -incumbent.bit_score,
            incumbent.evalue,
            -incumbent.align_len,
            incumbent.query_start,
            incumbent.query_end,
        )
    if selection_mode == "original":
        return (candidate.align_len, -candidate.evalue) < (
            incumbent.align_len,
            -incumbent.evalue,
        )
    raise ValueError(
        f"Unsupported selection_mode '{selection_mode}'. Choose 'bitscore' or 'original'."
    )


def count_best_hsps(
    xml_path: str | Path,
    families: Sequence[str] = PROTEIN_FAMILIES,
    min_align_length: int = DEFAULT_MIN_ALIGN_LENGTH,
    max_evalue: float = DEFAULT_MAX_EVALUE,
    min_identity_percent: float = DEFAULT_MIN_IDENTITY_PERCENT,
    match_mode: MatchMode = DEFAULT_MATCH_MODE,  # type: ignore[assignment]
    min_qcovhsp: float | None = DEFAULT_MIN_QCOVHSP,
    min_scovhsp: float | None = DEFAULT_MIN_SCOVHSP,
    selection_mode: SelectionMode = DEFAULT_SELECTION_MODE,  # type: ignore[assignment]
    group_by: GroupByMode = DEFAULT_BEST_HSP_GROUP_BY,  # type: ignore[assignment]
    records_output: str | Path | None = None,
) -> pd.DataFrame:
    """Select one best valid HSP per query-family (or hit-family) and summarize."""
    if group_by not in ("query_family", "hit_family"):
        raise ValueError(
            f"Unsupported group_by '{group_by}'. Choose 'query_family' or 'hit_family'."
        )

    matcher = FamilyMatcher(families, match_mode=match_mode)
    # Retained records: (query_def, family, hit_id, hit_def, hsp, qcov, scov)
    selected_records: list[tuple[str, str, str, str, HspRecord, float, float]] = []
    best_by_query_family: dict[
        tuple[str, str], tuple[str, str, str, str, HspRecord, float, float]
    ] = {}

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

        qcov = compute_qcovhsp(best_hsp, hit.query_len)
        scov = compute_scovhsp(best_hsp, hit.hit_len)

        for family in matched_families:
            record = (hit.query_def, family, hit.hit_id, hit.hit_def, best_hsp, qcov, scov)
            if group_by == "query_family":
                key = (hit.query_def, family)
                incumbent = best_by_query_family.get(key)
                if incumbent is None or _is_better_hsp(best_hsp, incumbent[4], selection_mode):
                    best_by_query_family[key] = record
            else:
                selected_records.append(record)

    final_records = (
        list(best_by_query_family.values())
        if group_by == "query_family"
        else selected_records
    )

    if records_output is not None:
        rec_rows = [
            [
                query_def,
                family,
                hit_id,
                hit_def,
                hsp.strand,
                hsp.query_start,
                hsp.query_end,
                hsp.bit_score,
                hsp.align_len,
                hsp.identity_percent,
                hsp.evalue,
                qcov,
                scov,
            ]
            for query_def, family, hit_id, hit_def, hsp, qcov, scov in final_records
        ]
        rec_df = pd.DataFrame(rec_rows, columns=BEST_HSP_RECORD_COLUMNS)
        rec_path = Path(records_output)
        rec_path.parent.mkdir(parents=True, exist_ok=True)
        rec_df.to_csv(rec_path, index=False)

    results: dict[str, dict[str, float | int]] = {}
    for _query_def, family, _hit_id, _hit_def, hsp, qcov, scov in final_records:
        if family not in results:
            results[family] = {
                "count": 0,
                "sum_qcov": 0.0,
                "sum_scov": 0.0,
                "sum_identity": 0.0,
                "sum_align_len": 0.0,
                "sum_bitscore": 0.0,
                "sum_evalue": 0.0,
            }
        entry = results[family]
        entry["count"] += 1
        entry["sum_qcov"] += qcov
        entry["sum_scov"] += scov
        entry["sum_identity"] += hsp.identity_percent
        entry["sum_align_len"] += hsp.align_len
        entry["sum_bitscore"] += hsp.bit_score
        entry["sum_evalue"] += hsp.evalue

    rows: list[list[object]] = []
    for family, values in results.items():
        count = int(values["count"])
        rows.append(
            [
                family,
                count,
                float(values["sum_qcov"]) / count,
                float(values["sum_scov"]) / count,
                float(values["sum_identity"]) / count,
                float(values["sum_align_len"]) / count,
                float(values["sum_bitscore"]) / count,
                float(values["sum_evalue"]) / count,
            ]
        )

    return pd.DataFrame(rows, columns=BEST_HSP_SUMMARY_COLUMNS)


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description=(
            "Select the best valid HSP per query-family (or hit-family) combination "
            "and summarize coverage (qcovhsp/scovhsp), identity, bitscore, and E-value."
        )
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
        default="data/analysis/best_hsps.csv",
        help="Output summary CSV path (default: data/analysis/best_hsps.csv).",
    )
    parser.add_argument(
        "--records-output",
        default=None,
        help="Optional CSV path to save individual retained best-HSP records.",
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
        "--selection-mode",
        choices=("bitscore", "original"),
        default=None,
        help=(
            "Best-HSP ranking rule: 'bitscore' (default; highest bitscore, ties by longest alignment) "
            "or 'original' (legacy ascending (align_len, -evalue))."
        ),
    )
    parser.add_argument(
        "--group-by",
        choices=("query_family", "hit_family"),
        default=None,
        help=(
            "Deduplication scope: 'query_family' (default; one best HSP per query-family pair) "
            "or 'hit_family' (legacy one best HSP per hit-family pair)."
        ),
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
    selection_mode = args.selection_mode if args.selection_mode is not None else cfg.selection_mode
    group_by = args.group_by if args.group_by is not None else cfg.best_hsp_group_by

    df = count_best_hsps(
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
        selection_mode=selection_mode,  # type: ignore[arg-type]
        group_by=group_by,  # type: ignore[arg-type]
        records_output=args.records_output,
    )

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_path, index=False)

    print()
    print(df.to_string(index=False))
    print()


if __name__ == "__main__":
    main()
