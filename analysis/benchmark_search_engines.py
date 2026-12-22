"""Benchmark concordance between two homology search outputs (e.g. BLASTX vs. MMseqs2-GPU).

Before substituting MMseqs2-GPU for NCBI BLASTX on full genome assemblies,
reviewers require quantitative validation showing how closely the faster search
engine reproduces BLASTX results on the same queries (e.g. the larval CDS
transcriptome or a genomic scaffold subset).

This module evaluates two hit files under identical thresholds and reports:
1. Per-family filtered HSP and non-redundant homology interval count correlations
   (Pearson r and Spearman rho).
2. Base-pair coordinate concordance (exact nucleotide ``bp_precision``,
   ``bp_recall``, ``bp_f1``, ``bp_jaccard`` over merged per-``(query_def, strand)``
   intervals).
3. True 1-to-1 greedy maximum-IoU interval matching at ``--min-iou`` (default
   0.5), reporting ``interval_precision``, ``interval_recall``, ``interval_f1``,
   ``interval_jaccard``, primary-family agreement over 1-to-1 matched pairs, and
   explicit diagnostics for split reference loci, merged candidate loci, and
   opposite-strand mismatches.
4. Canonical valid reference protein accession (``Hit_ID``) Jaccard similarity.
"""

from __future__ import annotations

import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Sequence

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
import pandas as pd

from analysis.cluster_loci import cluster_adhesin_loci
from analysis.count_hits_and_hsps import count_hits_and_hsps
from analysis.filter_hsps import filter_hsps_by_family
from src.blast_parser import extract_canonical_accession, iter_blast_hits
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
from src.hsp_filters import is_hsp_valid


def _pearson(x: pd.Series, y: pd.Series) -> float | None:
    if len(x) < 2 or float(x.std(ddof=0)) == 0.0 or float(y.std(ddof=0)) == 0.0:
        return None
    return float(np.corrcoef(x.to_numpy(dtype=float), y.to_numpy(dtype=float))[0, 1])


def _spearman(x: pd.Series, y: pd.Series) -> float | None:
    rx = x.rank(method="average")
    ry = y.rank(method="average")
    return _pearson(rx, ry)


def _valid_hit_ids(
    hits_path: str | Path,
    families: Sequence[str],
    match_mode: MatchMode,
    min_align_length: int,
    max_evalue: float,
    min_identity_percent: float,
    min_qcovhsp: float | None,
    min_scovhsp: float | None,
) -> set[str]:
    matcher = FamilyMatcher(families, match_mode=match_mode)
    found: set[str] = set()
    for hit in iter_blast_hits(hits_path):
        if not matcher.match(hit.hit_def):
            continue
        if any(
            is_hsp_valid(
                hsp,
                min_align_length=min_align_length,
                max_evalue=max_evalue,
                min_identity_percent=min_identity_percent,
                query_len=hit.query_len,
                hit_len=hit.hit_len,
                min_qcovhsp=min_qcovhsp,
                min_scovhsp=min_scovhsp,
            )
            for hsp in hit.hsps
        ):
            acc = extract_canonical_accession(hit.hit_id)
            if acc:
                found.add(acc)
    return found


def _merge_inclusive_intervals(intervals: Sequence[tuple[int, int]]) -> list[tuple[int, int]]:
    """Merge overlapping or directly abutting 1-based inclusive intervals."""
    if not intervals:
        return []
    ordered = sorted(intervals)
    merged: list[tuple[int, int]] = [ordered[0]]
    for start, end in ordered[1:]:
        prev_start, prev_end = merged[-1]
        if start <= prev_end + 1:
            merged[-1] = (prev_start, max(prev_end, end))
        else:
            merged.append((start, end))
    return merged


def _bp_intersection(
    ref_merged: Sequence[tuple[int, int]],
    cand_merged: Sequence[tuple[int, int]],
) -> int:
    """Compute exact 1-based inclusive nucleotide intersection between two sorted merged lists."""
    i = 0
    j = 0
    overlap = 0
    while i < len(ref_merged) and j < len(cand_merged):
        r_start, r_end = ref_merged[i]
        c_start, c_end = cand_merged[j]
        inter_start = max(r_start, c_start)
        inter_end = min(r_end, c_end)
        if inter_start <= inter_end:
            overlap += (inter_end - inter_start) + 1
        if r_end <= c_end:
            i += 1
        else:
            j += 1
    return overlap


def _locus_overlap_metrics(
    ref_loci: pd.DataFrame,
    cand_loci: pd.DataFrame,
    min_iou: float = 0.5,
    min_split_merge_overlap: float = 0.10,
) -> dict[str, Any]:
    """Compute base-pair overlap and true 1-to-1 greedy max-IoU interval concordance."""
    if not (0.0 < min_iou <= 1.0):
        raise ValueError(f"min_iou must be in (0, 1], got {min_iou}.")
    if not (0.0 <= min_split_merge_overlap <= 1.0):
        raise ValueError(
            f"min_split_merge_overlap must be in [0, 1], got {min_split_merge_overlap}."
        )

    ref_by_key: dict[tuple[str, str], list[tuple[int, int, str, int]]] = defaultdict(list)
    ref_by_query: dict[str, list[tuple[int, int, str, int]]] = defaultdict(list)
    ref_fam_by_idx: dict[int, str] = {}

    for r_idx, (_, row) in enumerate(ref_loci.iterrows()):
        qdef = str(row["Query_Def"])
        strand = str(row["Strand"])
        start = int(row["Locus_Start"])
        end = int(row["Locus_End"])
        fam = str(row["Primary_Family"])
        ref_by_key[(qdef, strand)].append((start, end, fam, r_idx))
        ref_by_query[qdef].append((start, end, strand, r_idx))
        ref_fam_by_idx[r_idx] = fam

    cand_by_key: dict[tuple[str, str], list[tuple[int, int, str, int]]] = defaultdict(list)
    cand_fam_by_idx: dict[int, str] = {}

    for c_idx, (_, crow) in enumerate(cand_loci.iterrows()):
        qdef = str(crow["Query_Def"])
        strand = str(crow["Strand"])
        start = int(crow["Locus_Start"])
        end = int(crow["Locus_End"])
        fam = str(crow["Primary_Family"])
        cand_by_key[(qdef, strand)].append((start, end, fam, c_idx))
        cand_fam_by_idx[c_idx] = fam

    # 1. Exact base-pair overlap over merged intervals per (Query_Def, Strand)
    all_keys = set(ref_by_key) | set(cand_by_key)
    ref_bp_total = 0
    cand_bp_total = 0
    overlap_bp_total = 0

    for key in all_keys:
        ref_merged = _merge_inclusive_intervals([(s, e) for s, e, _, _ in ref_by_key.get(key, ())])
        cand_merged = _merge_inclusive_intervals(
            [(s, e) for s, e, _, _ in cand_by_key.get(key, ())]
        )
        ref_bp_total += sum((e - s) + 1 for s, e in ref_merged)
        cand_bp_total += sum((e - s) + 1 for s, e in cand_merged)
        overlap_bp_total += _bp_intersection(ref_merged, cand_merged)

    union_bp_total = ref_bp_total + cand_bp_total - overlap_bp_total
    if ref_bp_total == 0 and cand_bp_total == 0:
        bp_recall: float | None = None
        bp_precision: float | None = None
        bp_f1: float | None = None
        bp_jaccard: float | None = None
    else:
        bp_recall = (overlap_bp_total / ref_bp_total) if ref_bp_total > 0 else None
        bp_precision = (overlap_bp_total / cand_bp_total) if cand_bp_total > 0 else None
        bp_f1 = (2 * overlap_bp_total) / (ref_bp_total + cand_bp_total)
        bp_jaccard = overlap_bp_total / union_bp_total if union_bp_total > 0 else None

    # 2. Same-strand positive overlaps -> 1-to-1 greedy max-IoU matching + split/merge counts
    ref_overlapped_by_cands: dict[int, set[int]] = defaultdict(set)
    cand_overlapped_refs: dict[int, set[int]] = defaultdict(set)
    matchable_pairs: list[tuple[float, int, int, int]] = []  # (-iou, -inter, r_idx, c_idx)

    for key in set(ref_by_key) & set(cand_by_key):
        r_list = ref_by_key[key]
        c_list = cand_by_key[key]
        for r_start, r_end, _r_fam, r_idx in r_list:
            r_len = (r_end - r_start) + 1
            for c_start, c_end, _c_fam, c_idx in c_list:
                inter_start = max(r_start, c_start)
                inter_end = min(r_end, c_end)
                if inter_start <= inter_end:
                    inter = (inter_end - inter_start) + 1
                    c_len = (c_end - c_start) + 1
                    if inter >= min_split_merge_overlap * min(r_len, c_len):
                        ref_overlapped_by_cands[r_idx].add(c_idx)
                        cand_overlapped_refs[c_idx].add(r_idx)
                    union = r_len + c_len - inter
                    iou = inter / union
                    if iou >= min_iou:
                        matchable_pairs.append((-iou, -inter, r_idx, c_idx))

    matchable_pairs.sort()
    matched_refs: set[int] = set()
    matched_cands: set[int] = set()
    matched_pairs: list[tuple[int, int]] = []
    for _neg_iou, _neg_inter, r_idx, c_idx in matchable_pairs:
        if r_idx not in matched_refs and c_idx not in matched_cands:
            matched_refs.add(r_idx)
            matched_cands.add(c_idx)
            matched_pairs.append((r_idx, c_idx))

    # 3. Opposite-strand overlap mismatches (over UNMATCHED candidate intervals only)
    strand_mismatch_cands: set[int] = set()
    for (qdef, c_strand), c_list in cand_by_key.items():
        if c_strand not in ("+", "-"):
            continue
        r_entries = ref_by_query.get(qdef, ())
        for c_start, c_end, _c_fam, c_idx in c_list:
            if c_idx in matched_cands:
                continue
            for r_start, r_end, r_strand, _r_idx in r_entries:
                if r_strand in ("+", "-") and r_strand != c_strand:
                    if c_start <= r_end and r_start <= c_end:
                        strand_mismatch_cands.add(c_idx)
                        break

    n_ref = len(ref_loci)
    n_cand = len(cand_loci)
    n_matched = len(matched_pairs)

    if n_ref == 0 and n_cand == 0:
        interval_recall: float | None = None
        interval_precision: float | None = None
        interval_f1: float | None = None
        interval_jaccard: float | None = None
    else:
        interval_recall = (n_matched / n_ref) if n_ref > 0 else None
        interval_precision = (n_matched / n_cand) if n_cand > 0 else None
        interval_f1 = (2 * n_matched) / (n_ref + n_cand)
        interval_union = n_ref + n_cand - n_matched
        interval_jaccard = (n_matched / interval_union) if interval_union > 0 else None

    if n_matched > 0:
        fam_agree: float | None = (
            sum(1 for r_idx, c_idx in matched_pairs if ref_fam_by_idx[r_idx] == cand_fam_by_idx[c_idx])
            / n_matched
        )
    else:
        fam_agree = None

    split_reference_count = sum(
        1 for cands in ref_overlapped_by_cands.values() if len(cands) >= 2
    )
    merged_candidate_count = sum(
        1 for refs in cand_overlapped_refs.values() if len(refs) >= 2
    )

    return {
        "min_iou": min_iou,
        "min_split_merge_overlap": min_split_merge_overlap,
        "reference_loci": n_ref,
        "candidate_loci": n_cand,
        "matched_interval_pairs": n_matched,
        "interval_recall": interval_recall,
        "interval_precision": interval_precision,
        "interval_f1": interval_f1,
        "interval_jaccard": interval_jaccard,
        "reference_bp": ref_bp_total,
        "candidate_bp": cand_bp_total,
        "overlap_bp": overlap_bp_total,
        "union_bp": union_bp_total,
        "bp_recall": bp_recall,
        "bp_precision": bp_precision,
        "bp_f1": bp_f1,
        "bp_jaccard": bp_jaccard,
        "split_reference_count": split_reference_count,
        "merged_candidate_count": merged_candidate_count,
        "strand_mismatch_count": len(strand_mismatch_cands),
        "primary_family_agreement": fam_agree,
    }


def benchmark_search_engines(
    reference_hits: str | Path,
    candidate_hits: str | Path,
    reference_label: str = "blastx",
    candidate_label: str = "mmseqs2",
    families: Sequence[str] = PROTEIN_FAMILIES,
    min_align_length: int = DEFAULT_MIN_ALIGN_LENGTH,
    max_evalue: float = DEFAULT_MAX_EVALUE,
    min_identity_percent: float = DEFAULT_MIN_IDENTITY_PERCENT,
    match_mode: MatchMode = DEFAULT_MATCH_MODE,  # type: ignore[assignment]
    min_qcovhsp: float | None = DEFAULT_MIN_QCOVHSP,
    min_scovhsp: float | None = DEFAULT_MIN_SCOVHSP,
    min_iou: float = 0.5,
    min_split_merge_overlap: float = 0.10,
    merge_distance: int = DEFAULT_LOCUS_MERGE_DISTANCE,
    strand_specific: bool = DEFAULT_LOCUS_STRAND_SPECIFIC,
    output_dir: str | Path | None = None,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Compare two search outputs on the same queries under identical QC thresholds."""
    ref_hit_ids_df, ref_raw_hsps_df = count_hits_and_hsps(
        reference_hits, families=families, match_mode=match_mode
    )
    cand_hit_ids_df, cand_raw_hsps_df = count_hits_and_hsps(
        candidate_hits, families=families, match_mode=match_mode
    )

    ref_filt = filter_hsps_by_family(
        reference_hits,
        families=families,
        min_align_length=min_align_length,
        max_evalue=max_evalue,
        min_identity_percent=min_identity_percent,
        match_mode=match_mode,
        min_qcovhsp=min_qcovhsp,
        min_scovhsp=min_scovhsp,
    )
    cand_filt = filter_hsps_by_family(
        candidate_hits,
        families=families,
        min_align_length=min_align_length,
        max_evalue=max_evalue,
        min_identity_percent=min_identity_percent,
        match_mode=match_mode,
        min_qcovhsp=min_qcovhsp,
        min_scovhsp=min_scovhsp,
    )

    ref_loci_df, ref_loci_sum = cluster_adhesin_loci(
        reference_hits,
        families=families,
        min_align_length=min_align_length,
        max_evalue=max_evalue,
        min_identity_percent=min_identity_percent,
        match_mode=match_mode,
        min_qcovhsp=min_qcovhsp,
        min_scovhsp=min_scovhsp,
        merge_distance=merge_distance,
        strand_specific=strand_specific,
    )
    cand_loci_df, cand_loci_sum = cluster_adhesin_loci(
        candidate_hits,
        families=families,
        min_align_length=min_align_length,
        max_evalue=max_evalue,
        min_identity_percent=min_identity_percent,
        match_mode=match_mode,
        min_qcovhsp=min_qcovhsp,
        min_scovhsp=min_scovhsp,
        merge_distance=merge_distance,
        strand_specific=strand_specific,
    )

    ref_loci_per_fam = ref_loci_sum[ref_loci_sum["Protein_Family"] != "Total"][
        ["Protein_Family", "Non_Redundant_Loci"]
    ]
    cand_loci_per_fam = cand_loci_sum[cand_loci_sum["Protein_Family"] != "Total"][
        ["Protein_Family", "Non_Redundant_Loci"]
    ]

    comp = (
        ref_hit_ids_df[["Protein_Family", "Hit_IDs"]]
        .rename(columns={"Hit_IDs": f"{reference_label}_Raw_Hits"})
        .merge(
            cand_hit_ids_df[["Protein_Family", "Hit_IDs"]].rename(
                columns={"Hit_IDs": f"{candidate_label}_Raw_Hits"}
            ),
            on="Protein_Family",
            how="outer",
        )
        .merge(
            ref_raw_hsps_df.rename(columns={"Hit_HSPs": f"{reference_label}_Raw_HSPs"}),
            on="Protein_Family",
            how="outer",
        )
        .merge(
            cand_raw_hsps_df.rename(columns={"Hit_HSPs": f"{candidate_label}_Raw_HSPs"}),
            on="Protein_Family",
            how="outer",
        )
        .merge(
            ref_filt[["Protein_Family", "Total_Filtered_HSPs"]].rename(
                columns={"Total_Filtered_HSPs": f"{reference_label}_Filtered_HSPs"}
            ),
            on="Protein_Family",
            how="outer",
        )
        .merge(
            cand_filt[["Protein_Family", "Total_Filtered_HSPs"]].rename(
                columns={"Total_Filtered_HSPs": f"{candidate_label}_Filtered_HSPs"}
            ),
            on="Protein_Family",
            how="outer",
        )
        .merge(
            ref_loci_per_fam.rename(
                columns={"Non_Redundant_Loci": f"{reference_label}_Loci"}
            ),
            on="Protein_Family",
            how="outer",
        )
        .merge(
            cand_loci_per_fam.rename(
                columns={"Non_Redundant_Loci": f"{candidate_label}_Loci"}
            ),
            on="Protein_Family",
            how="outer",
        )
    )
    comp = comp.sort_values(
        by=f"{reference_label}_Loci", ascending=False, kind="mergesort"
    ).reset_index(drop=True)

    ref_valid_ids = _valid_hit_ids(
        reference_hits,
        families,
        match_mode,
        min_align_length,
        max_evalue,
        min_identity_percent,
        min_qcovhsp,
        min_scovhsp,
    )
    cand_valid_ids = _valid_hit_ids(
        candidate_hits,
        families,
        match_mode,
        min_align_length,
        max_evalue,
        min_identity_percent,
        min_qcovhsp,
        min_scovhsp,
    )
    id_union = ref_valid_ids | cand_valid_ids
    id_inter = ref_valid_ids & cand_valid_ids

    metrics: dict[str, Any] = {
        "reference_label": reference_label,
        "candidate_label": candidate_label,
        "merge_distance": merge_distance,
        "strand_specific": strand_specific,
        "filtered_hsps_pearson_r": _pearson(
            comp[f"{reference_label}_Filtered_HSPs"], comp[f"{candidate_label}_Filtered_HSPs"]
        ),
        "filtered_hsps_spearman_rho": _spearman(
            comp[f"{reference_label}_Filtered_HSPs"], comp[f"{candidate_label}_Filtered_HSPs"]
        ),
        "loci_pearson_r": _pearson(
            comp[f"{reference_label}_Loci"], comp[f"{candidate_label}_Loci"]
        ),
        "loci_spearman_rho": _spearman(
            comp[f"{reference_label}_Loci"], comp[f"{candidate_label}_Loci"]
        ),
        "valid_hit_id_reference_count": len(ref_valid_ids),
        "valid_hit_id_candidate_count": len(cand_valid_ids),
        "valid_hit_id_shared_count": len(id_inter),
        "valid_hit_id_jaccard": (len(id_inter) / len(id_union)) if id_union else None,
        "locus_overlap": _locus_overlap_metrics(
            ref_loci_df,
            cand_loci_df,
            min_iou=min_iou,
            min_split_merge_overlap=min_split_merge_overlap,
        ),
    }

    if output_dir is not None:
        out_dir = Path(output_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        comp.to_csv(out_dir / "benchmark_family_comparison.csv", index=False)
        (out_dir / "benchmark_metrics.json").write_text(
            json.dumps(metrics, indent=2) + "\n", encoding="utf-8"
        )

    return comp, metrics


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser."""
    parser = argparse.ArgumentParser(
        description=(
            "Quantitatively benchmark two search outputs (e.g., BLASTX XML vs. "
            "MMseqs2-GPU TSV) on the same queries using base-pair overlap and "
            "1-to-1 greedy max-IoU interval matching."
        )
    )
    parser.add_argument(
        "--reference",
        required=True,
        help="Reference search output (typically BLASTX XML -outfmt 5).",
    )
    parser.add_argument(
        "--candidate",
        required=True,
        help="Candidate search output (typically MMseqs2-GPU TSV).",
    )
    parser.add_argument(
        "--reference-label",
        default="blastx",
        help="Column prefix label for reference engine (default: blastx).",
    )
    parser.add_argument(
        "--candidate-label",
        default="mmseqs2",
        help="Column prefix label for candidate engine (default: mmseqs2).",
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        default="data/analysis/benchmark",
        help="Output directory for benchmark_family_comparison.csv and benchmark_metrics.json.",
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
        "--min-iou",
        type=float,
        default=0.5,
        help="Minimum Intersection-over-Union (IoU) in (0, 1] for 1-to-1 interval matching (default: 0.5).",
    )
    parser.add_argument(
        "--min-split-merge-overlap",
        type=float,
        default=0.10,
        help=(
            "Minimum fractional overlap relative to min(len_ref, len_cand) in [0, 1] "
            "before counting an overlap toward split_reference_count or "
            "merged_candidate_count (default: 0.10)."
        ),
    )
    parser.add_argument(
        "--merge-distance",
        type=int,
        default=None,
        help=(
            f"Maximum intervening nt forwarded to cluster_loci "
            f"(default: {DEFAULT_LOCUS_MERGE_DISTANCE})."
        ),
    )
    parser.add_argument(
        "--merge-strands",
        action="store_true",
        help="Forward unstranded merging to cluster_loci (strand-specific by default).",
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

    comp, metrics = benchmark_search_engines(
        reference_hits=args.reference,
        candidate_hits=args.candidate,
        reference_label=args.reference_label,
        candidate_label=args.candidate_label,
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
        min_iou=args.min_iou,
        min_split_merge_overlap=args.min_split_merge_overlap,
        merge_distance=merge_distance,
        strand_specific=strand_specific,
        output_dir=args.output_dir,
    )

    print()
    print(comp.to_string(index=False))
    print("\nConcordance Metrics:")
    print(json.dumps(metrics, indent=2))


if __name__ == "__main__":
    main()
