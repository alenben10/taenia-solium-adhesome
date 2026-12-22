"""Phase B2: Matched-build WBPS18 GFF3 gene-model reconciliation.

Maps non-redundant homology intervals (``loci.csv`` or ``loci.bed`` from
``analysis/cluster_loci.py``) onto matched-build WormBase ParaSite WBPS18 GFF3
gene models (``gene``, ``mRNA``/``transcript``, ``exon``, ``CDS``) to solve the
intron/exon splitting inflation problem in genomic BLASTX/MMseqs2 searches.

Each homology interval is reconciled with exact base-pair overlap against
annotated gene spans, merged exons, and merged CDS intervals into one of five
mutually exclusive classes:
- ``Annotated_Exonic``: overlaps exactly 1 gene and >= min(15 bp, interval span) of its exon/CDS.
- ``Annotated_Intronic``: overlaps exactly 1 gene, exclusively intronic.
- ``Ambiguous_Multi_Gene``: overlaps >= 2 distinct annotated genes.
- ``Opposite_Strand_Gene``: no same-strand gene overlap, but overlaps >= 1 gene
  on the opposite strand (under strand-specific reconciliation).
- ``Unannotated_Intergenic``: no overlapping annotated gene on either strand.

Outputs written to ``--output-dir``:
- ``interval_gene_reconciliation.csv``: per-interval reconciliation table with
  exact gene/exon/CDS base-pair overlaps and assigned gene IDs.
- ``gene_level_adhesome_summary.csv``: gene-centric summary per ``Primary_Family``
  reporting ``Annotated_Genes``, ``Overlapping_Intervals``,
  ``Exon_Splitting_Ratio``, ``Unannotated_Intergenic_Intervals``, and
  ``Ambiguous_Multi_Gene_Intervals``, plus an exact deduplicated ``Total`` row.
"""

from __future__ import annotations

import argparse
import bisect
import gzip
import sys
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence, TextIO
from urllib.parse import unquote

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
import pandas as pd

RECONCILIATION_COLUMNS: list[str] = [
    "Locus_ID",
    "SeqID",
    "Strand",
    "Locus_Start",
    "Locus_End",
    "Locus_Span_nt",
    "Primary_Family",
    "All_Matched_Families",
    "Best_Hit_ID",
    "Best_BitScore",
    "Best_EValue",
    "Reconciliation_Class",
    "Assigned_Gene_ID",
    "Overlapping_Gene_Count",
    "Overlapping_Gene_IDs",
    "Gene_Overlap_bp",
    "Exon_Overlap_bp",
    "CDS_Overlap_bp",
    "Overlapping_Exons_Count",
    "Opposite_Strand_Gene_IDs",
    "Opposite_Strand_Overlap_bp",
]

GENE_SUMMARY_COLUMNS: list[str] = [
    "Protein_Family",
    "Annotated_Genes",
    "Annotated_Exonic_Genes",
    "Overlapping_Intervals",
    "Exon_Splitting_Ratio",
    "Annotated_Exonic_Intervals",
    "Annotated_Intronic_Intervals",
    "Opposite_Strand_Gene_Intervals",
    "Unannotated_Intergenic_Intervals",
    "Ambiguous_Multi_Gene_Intervals",
    "Unknown_SeqID_Mismatch_Intervals",
    "Total_Intervals",
]

_GENE_FEATURE_TYPES: frozenset[str] = frozenset(
    {"gene", "pseudogene", "ncrna_gene", "protein_coding_gene"}
)
_TRANSCRIPT_FEATURE_TYPES: frozenset[str] = frozenset(
    {
        "mrna",
        "transcript",
        "pseudogenic_transcript",
        "ncrna",
        "lnc_rna",
        "primary_transcript",
        "nontranslating_cds",
    }
)


@dataclass(frozen=True)
class LocusInterval:
    """Single 1-based inclusive homology locus interval."""

    locus_id: str
    seqid: str
    strand: str
    start: int
    end: int
    primary_family: str
    all_matched_families: str = ""
    best_hit_id: str = ""
    best_bitscore: float = 0.0
    best_evalue: float = 1.0


@dataclass
class GeneModel:
    """Annotated WBPS18 gene with merged exon and CDS coordinate intervals."""

    gene_id: str
    raw_id: str
    seqid: str
    strand: str
    start: int
    end: int
    exons: list[tuple[int, int]] = field(default_factory=list)
    cds: list[tuple[int, int]] = field(default_factory=list)
    merged_exons: list[tuple[int, int]] = field(default_factory=list)
    merged_cds: list[tuple[int, int]] = field(default_factory=list)

    def finalize_intervals(self) -> None:
        """Merge overlapping exon/CDS coordinates across isoforms for exact bp accounting."""
        self.merged_exons = merge_intervals(self.exons)
        self.merged_cds = merge_intervals(self.cds)


def _open_text(path: Path) -> TextIO:
    """Open plain text or ``.gz`` compressed files transparently."""
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def merge_intervals(intervals: Sequence[tuple[int, int]]) -> list[tuple[int, int]]:
    """Merge overlapping or adjacent 1-based inclusive intervals."""
    if not intervals:
        return []
    ordered = sorted(intervals)
    merged: list[tuple[int, int]] = [ordered[0]]
    for s, e in ordered[1:]:
        prev_s, prev_e = merged[-1]
        if s <= prev_e + 1:
            merged[-1] = (prev_s, max(prev_e, e))
        else:
            merged.append((s, e))
    return merged


def interval_overlap_bp(a_start: int, a_end: int, b_start: int, b_end: int) -> int:
    """Return exact 1-based inclusive base-pair overlap between two intervals."""
    ov = min(a_end, b_end) - max(a_start, b_start) + 1
    return ov if ov > 0 else 0


def sum_overlap_bp(
    query_start: int,
    query_end: int,
    merged_targets: Sequence[tuple[int, int]],
) -> tuple[int, int]:
    """Return ``(total_overlap_bp, overlapping_segments_count)`` against merged targets."""
    total_bp = 0
    seg_count = 0
    for s, e in merged_targets:
        if e < query_start:
            continue
        if s > query_end:
            break
        ov = interval_overlap_bp(query_start, query_end, s, e)
        if ov > 0:
            total_bp += ov
            seg_count += 1
    return total_bp, seg_count


# ---------------------------------------------------------------------------
# GFF3 streaming parser
# ---------------------------------------------------------------------------


def _parse_gff3_attributes(attr_str: str) -> dict[str, str]:
    """Parse column 9 of a GFF3 record into an unquoted key -> value dictionary."""
    attrs: dict[str, str] = {}
    for item in attr_str.split(";"):
        item = item.strip()
        if not item or "=" not in item:
            continue
        key, val = item.split("=", 1)
        attrs[key.strip()] = unquote(val.strip())
    return attrs


def _clean_gene_id(raw_id: str) -> str:
    """Strip common GFF3 type prefixes (e.g. ``gene:TsM_000000100`` -> ``TsM_000000100``)."""
    for prefix in ("gene:", "pseudogene:", "ncRNA_gene:"):
        if raw_id.startswith(prefix):
            return raw_id[len(prefix) :]
    return raw_id


def parse_gff3_with_regions(
    gff3_path: str | Path,
) -> tuple[dict[str, list[GeneModel]], dict[str, tuple[int, int]]]:
    """Stream WBPS18 GFF3 (plain or ``.gz``) returning ``(genes_by_seqid, declared_regions)``."""
    path = Path(gff3_path)

    genes_by_raw_id: dict[str, GeneModel] = {}
    declared_regions: dict[str, tuple[int, int]] = {}
    transcript_to_genes: dict[str, list[str]] = defaultdict(list)
    deferred_exons: list[tuple[list[str], int, int, str, str]] = []
    deferred_cds: list[tuple[list[str], int, int, str, str]] = []
    deferred_transcripts: list[tuple[str, list[str], str, str, int, int]] = []

    with _open_text(path) as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line:
                continue
            if line == "##FASTA":
                break
            if line.startswith("##sequence-region"):
                parts = line.split()
                if len(parts) >= 4:
                    reg_seqid = parts[1].strip()
                    try:
                        reg_start = int(parts[2])
                        reg_end = int(parts[3])
                        declared_regions[reg_seqid] = (
                            min(reg_start, reg_end),
                            max(reg_start, reg_end),
                        )
                    except ValueError:
                        pass
                continue
            if line.startswith("#"):
                continue

            fields = line.split("\t")
            if len(fields) < 9:
                continue

            seqid = fields[0].strip()
            ftype = fields[2].strip().lower()
            try:
                start = int(fields[3])
                end = int(fields[4])
            except ValueError:
                continue
            if start > end:
                start, end = end, start
            strand = fields[6].strip() if fields[6].strip() in {"+", "-"} else "."
            attrs = _parse_gff3_attributes(fields[8])

            feat_id = attrs.get("ID", "")
            parent_str = attrs.get("Parent", "")
            parents = [p.strip() for p in parent_str.split(",") if p.strip()]

            if ftype in _GENE_FEATURE_TYPES:
                raw_gid = feat_id or attrs.get("Name", "") or f"{seqid}:{start}-{end}:{strand}"
                gene = genes_by_raw_id.get(raw_gid)
                if gene is None:
                    genes_by_raw_id[raw_gid] = GeneModel(
                        gene_id=_clean_gene_id(raw_gid),
                        raw_id=raw_gid,
                        seqid=seqid,
                        strand=strand,
                        start=start,
                        end=end,
                    )
                else:
                    gene.start = min(gene.start, start)
                    gene.end = max(gene.end, end)
            elif ftype in _TRANSCRIPT_FEATURE_TYPES:
                if feat_id:
                    deferred_transcripts.append((feat_id, parents, seqid, strand, start, end))
                    for parent_id in parents:
                        if parent_id not in transcript_to_genes[feat_id]:
                            transcript_to_genes[feat_id].append(parent_id)
            elif ftype == "exon":
                if parents:
                    deferred_exons.append((parents, start, end, seqid, strand))
            elif ftype == "cds":
                if parents:
                    deferred_cds.append((parents, start, end, seqid, strand))

    # Synthesize parent GeneModel if a transcript references a missing gene ID
    for tid, parents, seqid, strand, start, end in deferred_transcripts:
        if not parents:
            synthetic_gid = f"gene:{tid}"
            transcript_to_genes[tid].append(synthetic_gid)
            parents = [synthetic_gid]
        for pid in parents:
            if pid not in genes_by_raw_id:
                genes_by_raw_id[pid] = GeneModel(
                    gene_id=_clean_gene_id(pid),
                    raw_id=pid,
                    seqid=seqid,
                    strand=strand,
                    start=start,
                    end=end,
                )
            else:
                g = genes_by_raw_id[pid]
                g.start = min(g.start, start)
                g.end = max(g.end, end)

    def _resolve_parent_genes(parents: Sequence[str]) -> set[str]:
        resolved: set[str] = set()
        for pid in parents:
            if pid in genes_by_raw_id:
                resolved.add(pid)
            elif pid in transcript_to_genes:
                for gid in transcript_to_genes[pid]:
                    if gid in genes_by_raw_id:
                        resolved.add(gid)
        return resolved

    for parents, start, end, _seqid, _strand in deferred_exons:
        for gid in _resolve_parent_genes(parents):
            gene = genes_by_raw_id[gid]
            gene.exons.append((start, end))
            gene.start = min(gene.start, start)
            gene.end = max(gene.end, end)

    for parents, start, end, _seqid, _strand in deferred_cds:
        for gid in _resolve_parent_genes(parents):
            gene = genes_by_raw_id[gid]
            gene.cds.append((start, end))
            gene.start = min(gene.start, start)
            gene.end = max(gene.end, end)

    by_seqid: dict[str, list[GeneModel]] = defaultdict(list)
    for gene in genes_by_raw_id.values():
        gene.finalize_intervals()
        by_seqid[gene.seqid].append(gene)

    for seq_genes in by_seqid.values():
        seq_genes.sort(key=lambda g: (g.start, g.end, g.gene_id))

    return dict(by_seqid), declared_regions


def parse_gff3_genes(gff3_path: str | Path) -> dict[str, list[GeneModel]]:
    """Stream WBPS18 GFF3 (plain or ``.gz``) and return ``seqid -> sorted[GeneModel]``."""
    by_seqid, _declared_regions = parse_gff3_with_regions(gff3_path)
    return by_seqid


# ---------------------------------------------------------------------------
# Loci input loader (loci.csv or loci.bed)
# ---------------------------------------------------------------------------


def _parse_optional_float(value: object, default: float) -> float:
    """Parse an optional float without clobbering legitimate ``0.0`` values."""
    if value is None or pd.isna(value):
        return default
    if isinstance(value, str) and not value.strip():
        return default
    return float(value)


def _parse_optional_str(value: object) -> str:
    """Parse an optional string field while mapping None/NaN to empty string."""
    if value is None or pd.isna(value):
        return ""
    return str(value)


def _load_loci_csv(path: Path) -> list[LocusInterval]:
    df = pd.read_csv(path)
    required = {"Locus_ID", "Query_Def", "Locus_Start", "Locus_End", "Primary_Family"}
    missing = sorted(required - set(df.columns))
    if missing:
        raise ValueError(
            f"Loci CSV '{path}' is missing required column(s): {', '.join(missing)}"
        )

    loci: list[LocusInterval] = []
    for row in df.to_dict(orient="records"):
        qdef = str(row["Query_Def"]).strip()
        seqid = qdef.split()[0] if qdef else "unknown"
        start = int(row["Locus_Start"])
        end = int(row["Locus_End"])
        if start > end:
            start, end = end, start
        strand = str(row.get("Strand", ".")).strip()
        if strand not in {"+", "-"}:
            strand = "."
        loci.append(
            LocusInterval(
                locus_id=str(row["Locus_ID"]),
                seqid=seqid,
                strand=strand,
                start=start,
                end=end,
                primary_family=str(row["Primary_Family"]),
                all_matched_families=_parse_optional_str(row.get("All_Matched_Families")),
                best_hit_id=_parse_optional_str(row.get("Best_Hit_ID")),
                best_bitscore=_parse_optional_float(row.get("Best_BitScore"), 0.0),
                best_evalue=_parse_optional_float(row.get("Best_EValue"), 1.0),
            )
        )
    return loci


def _load_loci_bed(path: Path) -> list[LocusInterval]:
    loci: list[LocusInterval] = []
    with _open_text(path) as fh:
        for idx, raw_line in enumerate(fh, start=1):
            line = raw_line.strip()
            if not line or line.startswith("#") or line.startswith(("track ", "browser ")):
                continue
            fields = line.split("\t")
            if len(fields) < 3:
                continue
            seqid = fields[0].strip()
            # Convert 0-based half-open BED to 1-based inclusive coordinates
            start = int(fields[1]) + 1
            end = int(fields[2])
            if start > end:
                start, end = end, start
            name = fields[3].strip() if len(fields) >= 4 else f"LOCUS_{idx:06d}"
            score = float(fields[4]) if len(fields) >= 5 and fields[4] != "." else 0.0
            strand = fields[5].strip() if len(fields) >= 6 else "."
            if strand not in {"+", "-"}:
                strand = "."

            parts = name.split("|", 2)
            if len(parts) >= 3:
                locus_id = parts[0]
                primary_family = parts[1].replace("_", " ")
                best_hit_id = parts[2]
            elif len(parts) == 2:
                locus_id = parts[0]
                primary_family = parts[1].replace("_", " ")
                best_hit_id = ""
            else:
                locus_id = name
                primary_family = "Unknown"
                best_hit_id = ""

            loci.append(
                LocusInterval(
                    locus_id=locus_id,
                    seqid=seqid,
                    strand=strand,
                    start=start,
                    end=end,
                    primary_family=primary_family,
                    all_matched_families=primary_family,
                    best_hit_id=best_hit_id,
                    best_bitscore=score,
                    best_evalue=1.0,
                )
            )
    return loci


def load_loci(loci_path: str | Path) -> list[LocusInterval]:
    """Load homology loci from either ``loci.csv`` or ``loci.bed``."""
    path = Path(loci_path)
    suffixes = [s.lower() for s in path.suffixes]
    if ".bed" in suffixes:
        return _load_loci_bed(path)
    if ".csv" in suffixes:
        return _load_loci_csv(path)

    # Peek first non-empty line to distinguish CSV header vs BED
    with _open_text(path) as fh:
        for line in fh:
            stripped = line.strip()
            if not stripped:
                continue
            if "Locus_ID" in stripped and "," in stripped:
                return _load_loci_csv(path)
            return _load_loci_bed(path)
    return []


# ---------------------------------------------------------------------------
# Fast indexed interval query
# ---------------------------------------------------------------------------


class _SeqGeneIndex:
    """Sorted-start + prefix-max-end interval index for O(log G + k) overlap queries."""

    def __init__(self, genes: Sequence[GeneModel]) -> None:
        self.genes: list[GeneModel] = list(genes)
        self.starts: list[int] = [g.start for g in self.genes]
        self.prefix_max_end: list[int] = []
        running_max = -1
        for g in self.genes:
            if g.end > running_max:
                running_max = g.end
            self.prefix_max_end.append(running_max)

    def query(self, q_start: int, q_end: int) -> list[GeneModel]:
        """Return all genes on this sequence overlapping ``[q_start, q_end]``."""
        if not self.genes:
            return []
        # All overlapping genes must have g.start <= q_end
        right = bisect.bisect_right(self.starts, q_end)
        hits: list[GeneModel] = []
        idx = right - 1
        while idx >= 0 and self.prefix_max_end[idx] >= q_start:
            gene = self.genes[idx]
            if gene.end >= q_start:
                hits.append(gene)
            idx -= 1
        hits.reverse()
        return hits


# ---------------------------------------------------------------------------
# Core reconciliation logic
# ---------------------------------------------------------------------------


def reconcile_gff3_loci(
    loci_path: str | Path,
    gff3_path: str | Path,
    strand_specific: bool = True,
    strict_seqids: bool = True,
    min_exon_overlap_bp: int = 15,
    output_dir: str | Path | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Reconcile homology intervals against WBPS18 GFF3 gene models.

    Returns ``(reconciliation_df, gene_summary_df)``. When ``output_dir`` is
    provided, writes ``interval_gene_reconciliation.csv`` and
    ``gene_level_adhesome_summary.csv``.
    """
    if min_exon_overlap_bp < 1:
        raise ValueError(f"min_exon_overlap_bp must be >= 1, got {min_exon_overlap_bp}.")

    loci = load_loci(loci_path)
    genes_by_seqid, declared_regions = parse_gff3_with_regions(gff3_path)

    if declared_regions and strict_seqids:
        unknown_seqids = sorted({loc.seqid for loc in loci if loc.seqid not in declared_regions})
        if unknown_seqids:
            preview = ", ".join(unknown_seqids[:5])
            extra = f" (+{len(unknown_seqids) - 5} more)" if len(unknown_seqids) > 5 else ""
            raise ValueError(
                f"Loci contain {len(unknown_seqids)} SeqID(s) absent from GFF3 "
                f"##sequence-region headers ({preview}{extra}). Verify that loci and "
                f"GFF3 come from the same genome build, or pass --allow-unknown-seqids."
            )

    indices: dict[str, _SeqGeneIndex] = {
        seqid: _SeqGeneIndex(seq_genes) for seqid, seq_genes in genes_by_seqid.items()
    }

    reconciled_rows: list[dict[str, object]] = []

    for locus in loci:
        interval_span = (locus.end - locus.start) + 1
        effective_min_exon_ov = min(min_exon_overlap_bp, interval_span)

        if declared_regions and locus.seqid not in declared_regions:
            reconciled_rows.append(
                {
                    "Locus_ID": locus.locus_id,
                    "SeqID": locus.seqid,
                    "Strand": locus.strand,
                    "Locus_Start": locus.start,
                    "Locus_End": locus.end,
                    "Locus_Span_nt": interval_span,
                    "Primary_Family": locus.primary_family,
                    "All_Matched_Families": locus.all_matched_families,
                    "Best_Hit_ID": locus.best_hit_id,
                    "Best_BitScore": locus.best_bitscore,
                    "Best_EValue": locus.best_evalue,
                    "Reconciliation_Class": "Unknown_SeqID_Mismatch",
                    "Assigned_Gene_ID": "",
                    "Overlapping_Gene_Count": 0,
                    "Overlapping_Gene_IDs": "",
                    "Gene_Overlap_bp": 0,
                    "Exon_Overlap_bp": 0,
                    "CDS_Overlap_bp": 0,
                    "Overlapping_Exons_Count": 0,
                    "Opposite_Strand_Gene_IDs": "",
                    "Opposite_Strand_Overlap_bp": 0,
                }
            )
            continue

        index = indices.get(locus.seqid)
        all_overlapping = index.query(locus.start, locus.end) if index is not None else []

        if strand_specific and locus.strand in {"+", "-"}:
            primary_genes = [
                g for g in all_overlapping if g.strand == locus.strand or g.strand == "."
            ]
            opp_genes = [
                g for g in all_overlapping if g.strand in {"+", "-"} and g.strand != locus.strand
            ]
        else:
            primary_genes = list(all_overlapping)
            opp_genes = []

        opp_gene_ids = ";".join(g.gene_id for g in opp_genes)
        opp_overlap_bp = (
            max(interval_overlap_bp(locus.start, locus.end, g.start, g.end) for g in opp_genes)
            if opp_genes
            else 0
        )

        if len(primary_genes) == 1:
            gene = primary_genes[0]
            gene_ov = interval_overlap_bp(locus.start, locus.end, gene.start, gene.end)
            exon_ov, exon_cnt = sum_overlap_bp(locus.start, locus.end, gene.merged_exons)
            cds_ov, cds_cnt = sum_overlap_bp(locus.start, locus.end, gene.merged_cds)
            overlap_exons = exon_cnt if exon_cnt > 0 else cds_cnt

            if max(exon_ov, cds_ov) >= effective_min_exon_ov:
                rec_class = "Annotated_Exonic"
            else:
                rec_class = "Annotated_Intronic"

            assigned_gene_id = gene.gene_id
            overlapping_gene_ids = gene.gene_id
            overlapping_gene_count = 1
        elif len(primary_genes) >= 2:
            rec_class = "Ambiguous_Multi_Gene"
            assigned_gene_id = ""
            overlapping_gene_ids = ";".join(g.gene_id for g in primary_genes)
            overlapping_gene_count = len(primary_genes)
            gene_ov = max(
                interval_overlap_bp(locus.start, locus.end, g.start, g.end) for g in primary_genes
            )
            exon_ov = max(
                sum_overlap_bp(locus.start, locus.end, g.merged_exons)[0] for g in primary_genes
            )
            cds_ov = max(
                sum_overlap_bp(locus.start, locus.end, g.merged_cds)[0] for g in primary_genes
            )
            overlap_exons = sum(
                sum_overlap_bp(locus.start, locus.end, g.merged_exons)[1] for g in primary_genes
            )
        else:
            assigned_gene_id = ""
            overlapping_gene_ids = ""
            overlapping_gene_count = 0
            gene_ov = 0
            exon_ov = 0
            cds_ov = 0
            overlap_exons = 0
            if opp_genes:
                rec_class = "Opposite_Strand_Gene"
            else:
                rec_class = "Unannotated_Intergenic"

        reconciled_rows.append(
            {
                "Locus_ID": locus.locus_id,
                "SeqID": locus.seqid,
                "Strand": locus.strand,
                "Locus_Start": locus.start,
                "Locus_End": locus.end,
                "Locus_Span_nt": (locus.end - locus.start) + 1,
                "Primary_Family": locus.primary_family,
                "All_Matched_Families": locus.all_matched_families,
                "Best_Hit_ID": locus.best_hit_id,
                "Best_BitScore": locus.best_bitscore,
                "Best_EValue": locus.best_evalue,
                "Reconciliation_Class": rec_class,
                "Assigned_Gene_ID": assigned_gene_id,
                "Overlapping_Gene_Count": overlapping_gene_count,
                "Overlapping_Gene_IDs": overlapping_gene_ids,
                "Gene_Overlap_bp": gene_ov,
                "Exon_Overlap_bp": exon_ov,
                "CDS_Overlap_bp": cds_ov,
                "Overlapping_Exons_Count": overlap_exons,
                "Opposite_Strand_Gene_IDs": opp_gene_ids,
                "Opposite_Strand_Overlap_bp": opp_overlap_bp,
            }
        )

    reconciliation_df = pd.DataFrame(reconciled_rows, columns=RECONCILIATION_COLUMNS)

    # Aggregate gene-centric summary per Primary_Family
    by_family: dict[str, list[dict[str, object]]] = defaultdict(list)
    for row in reconciled_rows:
        by_family[str(row["Primary_Family"])].append(row)

    def _build_summary_row(family_label: str, rows: Sequence[dict[str, object]]) -> dict[str, object]:
        annotated_genes: set[str] = set()
        exonic_genes: set[str] = set()
        exonic_intervals = 0
        intronic_intervals = 0
        opp_intervals = 0
        intergenic_intervals = 0
        ambiguous_intervals = 0
        unknown_seqid_intervals = 0

        for r in rows:
            cls = str(r["Reconciliation_Class"])
            gid = str(r["Assigned_Gene_ID"])
            if cls == "Annotated_Exonic":
                exonic_intervals += 1
                if gid:
                    annotated_genes.add(gid)
                    exonic_genes.add(gid)
            elif cls == "Annotated_Intronic":
                intronic_intervals += 1
                if gid:
                    annotated_genes.add(gid)
            elif cls == "Opposite_Strand_Gene":
                opp_intervals += 1
            elif cls == "Unannotated_Intergenic":
                intergenic_intervals += 1
            elif cls == "Ambiguous_Multi_Gene":
                ambiguous_intervals += 1
            elif cls == "Unknown_SeqID_Mismatch":
                unknown_seqid_intervals += 1

        overlapping_intervals = exonic_intervals + intronic_intervals
        gene_count = len(annotated_genes)
        exonic_gene_count = len(exonic_genes)
        splitting_ratio: float = (
            round(exonic_intervals / exonic_gene_count, 4)
            if exonic_gene_count > 0
            else float("nan")
        )

        return {
            "Protein_Family": family_label,
            "Annotated_Genes": gene_count,
            "Annotated_Exonic_Genes": exonic_gene_count,
            "Overlapping_Intervals": overlapping_intervals,
            "Exon_Splitting_Ratio": splitting_ratio,
            "Annotated_Exonic_Intervals": exonic_intervals,
            "Annotated_Intronic_Intervals": intronic_intervals,
            "Opposite_Strand_Gene_Intervals": opp_intervals,
            "Unannotated_Intergenic_Intervals": intergenic_intervals,
            "Ambiguous_Multi_Gene_Intervals": ambiguous_intervals,
            "Unknown_SeqID_Mismatch_Intervals": unknown_seqid_intervals,
            "Total_Intervals": len(rows),
        }

    family_rows = [_build_summary_row(fam, fam_rows) for fam, fam_rows in by_family.items()]
    family_rows.sort(
        key=lambda r: (
            -int(r["Annotated_Genes"]),
            -int(r["Total_Intervals"]),
            str(r["Protein_Family"]),
        )
    )
    # Exact deduplicated Total row across all families
    family_rows.append(_build_summary_row("Total", reconciled_rows))
    gene_summary_df = pd.DataFrame(family_rows, columns=GENE_SUMMARY_COLUMNS)

    if output_dir is not None:
        out_path = Path(output_dir)
        out_path.mkdir(parents=True, exist_ok=True)
        reconciliation_df.to_csv(out_path / "interval_gene_reconciliation.csv", index=False)
        gene_summary_df.to_csv(out_path / "gene_level_adhesome_summary.csv", index=False)

    return reconciliation_df, gene_summary_df


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser for Phase B2 GFF3 locus reconciliation."""
    parser = argparse.ArgumentParser(
        description=(
            "Phase B2: Reconcile clustered genomic homology intervals (loci.csv or "
            "loci.bed) against matched-build WBPS18 GFF3 gene models to quantify "
            "unique annotated adhesome genes and exon-splitting inflation."
        )
    )
    parser.add_argument(
        "--loci",
        required=True,
        help="Input loci.csv or loci.bed produced by analysis/cluster_loci.py.",
    )
    parser.add_argument(
        "--gff3",
        required=True,
        help="Matched-build WBPS18 annotations GFF3 file (.gff3 or .gff3.gz).",
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        default="data/analysis/gff3_reconciliation",
        help=(
            "Output directory for interval_gene_reconciliation.csv and "
            "gene_level_adhesome_summary.csv."
        ),
    )
    strand_group = parser.add_mutually_exclusive_group()
    strand_group.add_argument(
        "--strand-specific",
        dest="strand_specific",
        action="store_true",
        default=True,
        help="Require matching strand when assigning intervals to genes (default: True).",
    )
    strand_group.add_argument(
        "--ignore-strand",
        dest="strand_specific",
        action="store_false",
        help="Reconcile intervals against overlapping genes regardless of strand.",
    )
    parser.add_argument(
        "--allow-unknown-seqids",
        action="store_true",
        default=False,
        help=(
            "Do not raise ValueError when a locus SeqID is absent from GFF3 "
            "##sequence-region directives; classify such intervals as Unknown_SeqID_Mismatch."
        ),
    )
    parser.add_argument(
        "--min-exon-overlap-bp",
        type=int,
        default=15,
        help=(
            "Minimum exon/CDS base-pair overlap to assign Annotated_Exonic "
            "(effective threshold = min(min_exon_overlap_bp, interval_span), default: 15)."
        ),
    )
    return parser


def main(argv: Sequence[str] | None = None) -> None:
    """CLI entry point."""
    args = build_parser().parse_args(argv)
    rec_df, summary_df = reconcile_gff3_loci(
        loci_path=args.loci,
        gff3_path=args.gff3,
        strand_specific=args.strand_specific,
        strict_seqids=not args.allow_unknown_seqids,
        min_exon_overlap_bp=args.min_exon_overlap_bp,
        output_dir=args.output_dir,
    )

    print(
        f"\nReconciled {len(rec_df)} homology intervals against WBPS18 GFF3 "
        f"(strand_specific={args.strand_specific}) -> {args.output_dir}"
    )
    print()
    print(summary_df.to_string(index=False))
    print()


if __name__ == "__main__":
    main()
