"""Cluster overlapping valid HSPs across all target hits into non-redundant homology intervals.

Addresses a core limitation of per-hit BLAST/MMseqs2 HSP counting: when a single
*T. solium* genomic region (or transcript) aligns to hundreds of homologous
UniProt entries, per-hit HSP counts inflate abundance by reference database
density, whereas per-query collapsing merges distinct loci sitting on the same
multi-kb scaffold.

This module clusters all valid HSPs per ``(query_def, strand)`` across *all*
reference proteins using O(N log N) sweep-line interval clustering, producing
**non-redundant homology intervals** (which can be reconciled to annotated gene
models using ``analysis/reconcile_gff3_loci.py``):
- ``loci.csv``: one row per non-redundant homology interval with 1-based
  inclusive coordinates, strand (``+``, ``-``, or ``.`` when unstranded merging
  combines opposite strands), primary family (preferring specific non-umbrella
  families over generic ``Adhesion``/``Adhesin``), all matched families,
  representative best-hit metrics, and supporting target hit counts.
- ``loci.bed``: standard 0-based half-open BED6 intervals ready for IGV / ``bedtools``.
- ``loci_summary.csv``: per-family non-redundant homology interval counts and
  exact non-double-counted overall ``Total`` row.
"""

from __future__ import annotations

import argparse
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Sequence

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
import pandas as pd

from src.blast_parser import HspRecord, iter_blast_hits
from src.config import (
    DEFAULT_LOCUS_MERGE_DISTANCE,
    DEFAULT_LOCUS_STRAND_SPECIFIC,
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
from src.hsp_filters import compute_qcovhsp, compute_scovhsp, is_hsp_valid

LOCI_COLUMNS: list[str] = [
    "Locus_ID",
    "Query_Def",
    "Strand",
    "Locus_Start",
    "Locus_End",
    "Locus_Span_nt",
    "Primary_Family",
    "All_Matched_Families",
    "Best_Hit_ID",
    "Best_Hit_Def",
    "Best_BitScore",
    "Best_EValue",
    "Best_Identity (%)",
    "Best_Align_Length",
    "Best_QCovHSP (%)",
    "Best_SCovHSP (%)",
    "Supporting_Hits_Count",
    "Supporting_HSPs_Count",
]

LOCI_SUMMARY_COLUMNS: list[str] = [
    "Protein_Family",
    "Non_Redundant_Loci",
    "Avg_Best_Identity (%)",
    "Avg_Best_Align_Length",
    "Avg_Best_BitScore",
    "Median_Supporting_Hits",
]


UMBRELLA_FAMILIES: frozenset[str] = frozenset({"adhesion", "adhesin"})


@dataclass(frozen=True)
class _CandidateHsp:
    query_def: str
    query_len: int
    hit_id: str
    hit_def: str
    hit_len: int
    hsp: HspRecord
    matched_families: tuple[str, ...]


def _select_primary_family(
    families: Sequence[str],
    canonical_order: Sequence[str] = PROTEIN_FAMILIES,
) -> str:
    """Choose one deterministic primary family via explicit biological specificity.

    Prefers specific non-umbrella families over generic umbrella terms
    (``Adhesion``, ``Adhesin``), breaking ties by canonical family order in
    ``canonical_order`` (never by arbitrary string length).
    """
    order_rank = {name.lower(): idx for idx, name in enumerate(canonical_order)}
    fallback_rank = len(order_rank)
    return min(
        families,
        key=lambda name: (
            1 if name.lower() in UMBRELLA_FAMILIES else 0,
            order_rank.get(name.lower(), fallback_rank),
            name.lower(),
        ),
    )


def _candidate_rank_key(cand: _CandidateHsp) -> tuple[float, float, int, str]:
    """Deterministic best-hit ranking: highest bitscore, lowest evalue, longest align_len."""
    return (-cand.hsp.bit_score, cand.hsp.evalue, -cand.hsp.align_len, cand.hit_id)


def cluster_adhesin_loci(
    xml_path: str | Path,
    families: Sequence[str] = PROTEIN_FAMILIES,
    min_align_length: int = DEFAULT_MIN_ALIGN_LENGTH,
    max_evalue: float = DEFAULT_MAX_EVALUE,
    min_identity_percent: float = DEFAULT_MIN_IDENTITY_PERCENT,
    match_mode: MatchMode = DEFAULT_MATCH_MODE,  # type: ignore[assignment]
    min_qcovhsp: float | None = DEFAULT_MIN_QCOVHSP,
    min_scovhsp: float | None = DEFAULT_MIN_SCOVHSP,
    merge_distance: int = DEFAULT_LOCUS_MERGE_DISTANCE,
    strand_specific: bool = DEFAULT_LOCUS_STRAND_SPECIFIC,
    output_dir: str | Path | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Cluster overlapping valid HSPs across all hits into non-redundant loci.

    Returns ``(loci_df, loci_summary_df)``. When ``output_dir`` is provided,
    writes ``loci.csv``, ``loci.bed`` (BED6), and ``loci_summary.csv``.
    """
    if merge_distance < 0:
        raise ValueError("merge_distance must be >= 0.")

    matcher = FamilyMatcher(families, match_mode=match_mode)
    grouped: dict[tuple[str, str], list[_CandidateHsp]] = defaultdict(list)

    for hit in iter_blast_hits(xml_path):
        matched = tuple(matcher.match(hit.hit_def))
        if not matched:
            continue
        for hsp in hit.hsps:
            if not is_hsp_valid(
                hsp,
                min_align_length=min_align_length,
                max_evalue=max_evalue,
                min_identity_percent=min_identity_percent,
                query_len=hit.query_len,
                hit_len=hit.hit_len,
                min_qcovhsp=min_qcovhsp,
                min_scovhsp=min_scovhsp,
            ):
                continue
            strand_key = hsp.strand if strand_specific else "*"
            grouped[(hit.query_def, strand_key)].append(
                _CandidateHsp(
                    query_def=hit.query_def,
                    query_len=hit.query_len,
                    hit_id=hit.hit_id,
                    hit_def=hit.hit_def,
                    hit_len=hit.hit_len,
                    hsp=hsp,
                    matched_families=matched,
                )
            )

    raw_loci: list[dict[str, object]] = []
    for (query_def, strand_key), candidates in sorted(grouped.items()):
        candidates.sort(key=lambda c: (c.hsp.query_start, c.hsp.query_end, c.hit_id))

        clusters: list[tuple[int, int, list[_CandidateHsp]]] = []
        cur_start = candidates[0].hsp.query_start
        cur_end = candidates[0].hsp.query_end
        cur_members: list[_CandidateHsp] = [candidates[0]]

        for cand in candidates[1:]:
            # 1-based inclusive intervals [a, b] and [c, d] have (c - b - 1) intervening
            # bases; merge_distance=0 merges overlapping (c <= b) and directly abutting
            # (c == b + 1) intervals.
            if cand.hsp.query_start <= cur_end + merge_distance + 1:
                cur_end = max(cur_end, cand.hsp.query_end)
                cur_members.append(cand)
            else:
                clusters.append((cur_start, cur_end, cur_members))
                cur_start = cand.hsp.query_start
                cur_end = cand.hsp.query_end
                cur_members = [cand]
        clusters.append((cur_start, cur_end, cur_members))

        for locus_start, locus_end, members in clusters:
            rep = min(members, key=_candidate_rank_key)
            primary_family = _select_primary_family(
                rep.matched_families, canonical_order=families
            )
            all_fams_ordered = [
                f for f in families if any(f in m.matched_families for m in members)
            ]
            supporting_hit_ids = {m.hit_id for m in members}
            if strand_specific:
                locus_strand = strand_key
            else:
                member_strands = {m.hsp.strand for m in members}
                locus_strand = (
                    next(iter(member_strands)) if len(member_strands) == 1 else "."
                )

            raw_loci.append(
                {
                    "Query_Def": query_def,
                    "Strand": locus_strand,
                    "Locus_Start": locus_start,
                    "Locus_End": locus_end,
                    "Locus_Span_nt": (locus_end - locus_start) + 1,
                    "Primary_Family": primary_family,
                    "All_Matched_Families": ";".join(all_fams_ordered),
                    "Best_Hit_ID": rep.hit_id,
                    "Best_Hit_Def": rep.hit_def,
                    "Best_BitScore": rep.hsp.bit_score,
                    "Best_EValue": rep.hsp.evalue,
                    "Best_Identity (%)": rep.hsp.identity_percent,
                    "Best_Align_Length": rep.hsp.align_len,
                    "Best_Identity_Residues": rep.hsp.identity,
                    "Best_QCovHSP (%)": compute_qcovhsp(rep.hsp, rep.query_len),
                    "Best_SCovHSP (%)": compute_scovhsp(rep.hsp, rep.hit_len),
                    "Supporting_Hits_Count": len(supporting_hit_ids),
                    "Supporting_HSPs_Count": len(members),
                }
            )

    raw_loci.sort(
        key=lambda r: (
            str(r["Query_Def"]),
            int(r["Locus_Start"]),
            int(r["Locus_End"]),
            str(r["Strand"]),
        )
    )
    for idx, row in enumerate(raw_loci, start=1):
        row["Locus_ID"] = f"LOCUS_{idx:06d}"

    loci_df = pd.DataFrame(raw_loci, columns=LOCI_COLUMNS)

    # Build per-family summary (each locus has exactly one Primary_Family -> zero double counting)
    by_family: dict[str, list[dict[str, object]]] = {family: [] for family in families}
    for row in raw_loci:
        fam = str(row["Primary_Family"])
        if fam in by_family:
            by_family[fam].append(row)

    summary_rows: list[dict[str, object]] = []
    for family in families:
        members = by_family[family]
        count = len(members)
        if count == 0:
            summary_rows.append(
                {
                    "Protein_Family": family,
                    "Non_Redundant_Loci": 0,
                    "Avg_Best_Identity (%)": 0.0,
                    "Avg_Best_Align_Length": 0.0,
                    "Avg_Best_BitScore": 0.0,
                    "Median_Supporting_Hits": 0.0,
                }
            )
            continue

        total_id = sum(int(m["Best_Identity_Residues"]) for m in members)
        total_len = sum(int(m["Best_Align_Length"]) for m in members)
        avg_ident = (total_id / total_len) * 100.0 if total_len > 0 else 0.0
        avg_len = total_len / count
        avg_bits = sum(float(m["Best_BitScore"]) for m in members) / count
        med_support = float(np.median([int(m["Supporting_Hits_Count"]) for m in members]))
        summary_rows.append(
            {
                "Protein_Family": family,
                "Non_Redundant_Loci": count,
                "Avg_Best_Identity (%)": avg_ident,
                "Avg_Best_Align_Length": avg_len,
                "Avg_Best_BitScore": avg_bits,
                "Median_Supporting_Hits": med_support,
            }
        )

    summary_df = pd.DataFrame(summary_rows, columns=LOCI_SUMMARY_COLUMNS)
    summary_df = summary_df.sort_values(
        by="Non_Redundant_Loci", ascending=False, kind="mergesort"
    ).reset_index(drop=True)

    total_loci = len(raw_loci)
    if total_loci > 0:
        all_id = sum(int(m["Best_Identity_Residues"]) for m in raw_loci)
        all_len = sum(int(m["Best_Align_Length"]) for m in raw_loci)
        total_avg_ident = (all_id / all_len) * 100.0 if all_len > 0 else 0.0
        total_avg_len = all_len / total_loci
        total_avg_bits = sum(float(m["Best_BitScore"]) for m in raw_loci) / total_loci
        total_med_support = float(np.median([int(m["Supporting_Hits_Count"]) for m in raw_loci]))
    else:
        total_avg_ident = 0.0
        total_avg_len = 0.0
        total_avg_bits = 0.0
        total_med_support = 0.0

    total_row = pd.DataFrame(
        [
            {
                "Protein_Family": "Total",
                "Non_Redundant_Loci": total_loci,
                "Avg_Best_Identity (%)": total_avg_ident,
                "Avg_Best_Align_Length": total_avg_len,
                "Avg_Best_BitScore": total_avg_bits,
                "Median_Supporting_Hits": total_med_support,
            }
        ],
        columns=LOCI_SUMMARY_COLUMNS,
    )
    summary_df = pd.concat([summary_df, total_row], ignore_index=True)

    if output_dir is not None:
        out_dir = Path(output_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        loci_df.to_csv(out_dir / "loci.csv", index=False)
        summary_df.to_csv(out_dir / "loci_summary.csv", index=False)
        _write_bed6(raw_loci, out_dir / "loci.bed")

    return loci_df, summary_df


def _write_bed6(rows: Sequence[dict[str, object]], bed_path: Path) -> None:
    """Write standard 0-based, half-open BED6 intervals."""
    with bed_path.open("w", encoding="utf-8") as fh:
        for row in rows:
            chrom = str(row["Query_Def"]).split()[0] if str(row["Query_Def"]).strip() else "unknown"
            bed_start = max(int(row["Locus_Start"]) - 1, 0)
            bed_end = int(row["Locus_End"])
            fam_token = str(row["Primary_Family"]).replace(" ", "_")
            name = f"{row['Locus_ID']}|{fam_token}|{row['Best_Hit_ID']}"
            score = min(1000, max(0, int(round(float(row["Best_BitScore"])))))
            strand = str(row["Strand"])
            fh.write(f"{chrom}\t{bed_start}\t{bed_end}\t{name}\t{score}\t{strand}\n")


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description=(
            "Cluster overlapping valid HSPs across all target proteins into "
            "non-redundant homology intervals (CSV + BED6 + summary; reconcile "
            "to annotated genes via analysis/reconcile_gff3_loci.py)."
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
        "--output-dir",
        default="data/analysis/loci",
        help="Output directory for loci.csv, loci.bed, and loci_summary.csv.",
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
        "--merge-distance",
        type=int,
        default=None,
        help=(
            f"Maximum number of intervening nt between 1-based inclusive HSP intervals "
            f"to merge into one interval (default: {DEFAULT_LOCUS_MERGE_DISTANCE} = "
            "overlapping or directly abutting intervals)."
        ),
    )
    parser.add_argument(
        "--merge-strands",
        action="store_true",
        help="Merge overlapping HSPs regardless of strand (strand-specific by default).",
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

    merge_distance = (
        args.merge_distance if args.merge_distance is not None else cfg.locus_merge_distance
    )
    strand_specific = False if args.merge_strands else cfg.locus_strand_specific

    loci_df, summary_df = cluster_adhesin_loci(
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
        min_qcovhsp=args.min_qcov if args.min_qcov is not None else thr.min_qcovhsp,
        min_scovhsp=args.min_scov if args.min_scov is not None else thr.min_scovhsp,
        merge_distance=merge_distance,
        strand_specific=strand_specific,
        output_dir=args.output_dir,
    )

    print(
        f"\nClustered {len(loci_df)} non-redundant homology intervals -> {args.output_dir}"
    )
    print()
    print(summary_df.to_string(index=False))
    print()


if __name__ == "__main__":
    main()
