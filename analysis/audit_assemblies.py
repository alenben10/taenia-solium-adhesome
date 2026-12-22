"""Phase B3: Assembly QC and ``miniprot`` cross-assembly gene completeness audit.

Separates genuine biological copy-number/isolate differences across *Taenia solium*
genome assemblies (e.g., Mexico PRJNA170813 vs. Huancayo vs. Puno/Huancayo) from
assembly fragmentation and contig-edge truncation artifacts.

Provides two integrated analyses (run individually or together):

1. **Assembly QC** (``--assemblies LABEL=PATH ...``):
   Streams FASTA/FASTA.GZ files in constant sequence memory, separates nuclear
   vs. mitochondrial contigs (detecting ``mitochondr``, ``MT``, ``chrM``,
   ``NC_004022``, or optional NCBI assembly-report non-nuclear accessions), and
   writes ``assembly_qc_summary.csv``.

2. **Cross-Assembly ``miniprot`` Gene Audit** (``--miniprot LABEL=GFF_PATH ...``
   + ``--proteome-fasta`` + optional ``--assembly-fastas LABEL=FASTA_PATH ...``):
   Parses ``miniprot --gff`` protein-to-genome spliced alignments and classifies
   every curated adhesome protein in each assembly as:
   - ``Complete`` (>= 85%% protein coverage, single contig, no internal stops/frameshifts)
   - ``Intact_Frameshift_Or_Stop`` (>= 85%% coverage, but contains frameshift or internal stop)
   - ``Edge_Truncated_ContigBoundary`` (< 85%% coverage and within 500 bp of contig start/end)
   - ``Partial_Internal`` (< 85%% coverage and away from contig ends)
   - ``Multi_Contig_Split`` (mapped in complementary fragments across >= 2 contigs)
   - ``Multi_Copy_Candidate`` (>= 2 distinct complete alignments)
   - ``Unmapped`` (no ``miniprot`` alignment)

   Writes ``cross_assembly_gene_matrix.csv`` and ``cross_assembly_summary.csv``.
"""

from __future__ import annotations

import argparse
import gzip
import re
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

QC_COLUMNS: list[str] = [
    "Assembly",
    "Total_Sequences",
    "Nuclear_Sequences",
    "MtDNA_Sequences",
    "Total_bp",
    "Nuclear_bp",
    "MtDNA_bp",
    "Contig_N50",
    "Contig_L50",
    "Longest_Contig_bp",
    "N_Count",
    "N_Percent",
    "GC_Percent",
]

AUDIT_STATUSES: tuple[str, ...] = (
    "Complete",
    "Intact_Frameshift_Or_Stop",
    "Edge_Truncated_ContigBoundary",
    "Partial_Internal",
    "Multi_Contig_Split",
    "Multi_Copy_Candidate",
    "Unmapped",
)

AUDIT_SUMMARY_COLUMNS: list[str] = [
    "Assembly",
    "Total_Proteins_Evaluated",
    "Complete",
    "Intact_Frameshift_Or_Stop",
    "Edge_Truncated_ContigBoundary",
    "Partial_Internal",
    "Multi_Contig_Split",
    "Multi_Copy_Candidate",
    "Unmapped",
    "Excluded_NonNuclear_Alignments",
    "Complete_Pct",
    "Fragmented_Pct",
    "Median_Best_Coverage_Pct",
    "Median_Best_Identity_Pct",
]

_MITO_HEADER_RE = re.compile(
    r"(?:mitochondr|mitogenome|\bmtDNA\b|\bchrM\b|\bchrMT\b|NC_004022|AB086256)",
    re.IGNORECASE,
)
_MITO_ID_TOKENS: frozenset[str] = frozenset({"MT", "CHRM", "CHRMT", "MTDNA", "MITO"})
_GENE_ATTR_RE = re.compile(r"\bgene[=:]\s*([^\s;|,]+)", re.IGNORECASE)
_TRANSCRIPT_SUFFIX_RE = re.compile(r"(?:\.(?:t|p)?\d+|-(?:t|p)\d+(?:_\d+)?)$", re.IGNORECASE)


def _open_text(path: Path) -> TextIO:
    """Open plain text or ``.gz`` compressed files transparently."""
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def parse_labeled_paths(items: Sequence[str] | None) -> dict[str, Path]:
    """Parse CLI ``LABEL=PATH`` pairs into an ordered ``label -> Path`` mapping."""
    result: dict[str, Path] = {}
    if not items:
        return result
    for item in items:
        if "=" not in item:
            raise ValueError(
                f"Expected 'LABEL=PATH' format, got '{item}'."
            )
        label, raw_path = item.split("=", 1)
        label = label.strip()
        raw_path = raw_path.strip()
        if not label or not raw_path:
            raise ValueError(f"Invalid empty label or path in '{item}'.")
        if label in result:
            raise ValueError(f"Duplicate assembly label '{label}'.")
        result[label] = Path(raw_path)
    return result


# ---------------------------------------------------------------------------
# Part 1: Assembly QC (streaming FASTA/FASTA.GZ)
# ---------------------------------------------------------------------------


def parse_ncbi_assembly_report_non_nuclear(report_path: str | Path) -> set[str]:
    """Extract non-nuclear/mitochondrial sequence identifiers from an NCBI assembly report."""
    non_nuclear: set[str] = set()
    path = Path(report_path)
    with _open_text(path) as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 7:
                continue
            seq_name = fields[0].strip()
            seq_role = fields[1].strip().lower()
            assigned_mol = fields[2].strip().upper()
            mol_type = fields[3].strip().lower()
            genbank_acc = fields[4].strip()
            refseq_acc = fields[6].strip()

            is_non_nuclear = (
                "non-nuclear" in seq_role
                or assigned_mol in {"MT", "CHRM", "MITO"}
                or "mitochondr" in mol_type
                or "plasmid" in mol_type
                or "chloroplast" in mol_type
                or "apicoplast" in mol_type
            )
            if is_non_nuclear:
                for token in (seq_name, genbank_acc, refseq_acc):
                    if token and token.lower() != "na":
                        non_nuclear.add(token)
                        non_nuclear.add(token.split(".", 1)[0])
    return non_nuclear


def is_mitochondrial_header(header: str, non_nuclear_ids: set[str] | None = None) -> bool:
    """Return True if a FASTA header represents a mitochondrial/non-nuclear sequence."""
    stripped = header.strip()
    if not stripped:
        return False
    seq_id = stripped.split()[0]
    seq_id_base = seq_id.split(".", 1)[0]

    if non_nuclear_ids and (seq_id in non_nuclear_ids or seq_id_base in non_nuclear_ids):
        return True
    if seq_id.upper() in _MITO_ID_TOKENS:
        return True
    if _MITO_HEADER_RE.search(stripped):
        return True
    return False


def compute_n50_l50(lengths: Sequence[int]) -> tuple[int, int]:
    """Compute exact Contig N50 and L50 from a collection of sequence lengths."""
    if not lengths:
        return 0, 0
    ordered = sorted((int(x) for x in lengths if x > 0), reverse=True)
    if not ordered:
        return 0, 0
    total = sum(ordered)
    threshold = total / 2.0
    running = 0
    for idx, length in enumerate(ordered, start=1):
        running += length
        if running >= threshold:
            return length, idx
    return ordered[-1], len(ordered)


def scan_assembly_contigs(
    fasta_path: str | Path,
    non_nuclear_ids: set[str] | None = None,
) -> tuple[dict[str, object], dict[str, int], set[str]]:
    """Stream an assembly FASTA/FASTA.GZ and compute QC stats, contig lengths, and mito contig IDs."""
    path = Path(fasta_path)
    contig_lengths: dict[str, int] = {}
    mito_contigs: set[str] = set()

    nuclear_lengths: list[int] = []
    mito_lengths: list[int] = []
    nuclear_gc = 0
    nuclear_atgc = 0
    nuclear_n = 0
    all_gc = 0
    all_atgc = 0
    all_n = 0

    cur_id: str | None = None
    cur_is_mito = False
    cur_len = 0
    cur_gc = 0
    cur_atgc = 0
    cur_n = 0

    def _flush() -> None:
        nonlocal nuclear_gc, nuclear_atgc, nuclear_n, all_gc, all_atgc, all_n
        if cur_id is None:
            return
        contig_lengths[cur_id] = cur_len
        all_gc += cur_gc
        all_atgc += cur_atgc
        all_n += cur_n
        if cur_is_mito:
            mito_lengths.append(cur_len)
            mito_contigs.add(cur_id)
        else:
            nuclear_lengths.append(cur_len)
            nuclear_gc += cur_gc
            nuclear_atgc += cur_atgc
            nuclear_n += cur_n

    with _open_text(path) as fh:
        for line in fh:
            if line.startswith(">"):
                _flush()
                header = line[1:].strip()
                cur_id = header.split()[0] if header else "unknown"
                cur_is_mito = is_mitochondrial_header(header, non_nuclear_ids)
                cur_len = 0
                cur_gc = 0
                cur_atgc = 0
                cur_n = 0
            else:
                s = line.strip().upper()
                if not s:
                    continue
                cur_len += len(s)
                g_cnt = s.count("G")
                c_cnt = s.count("C")
                a_cnt = s.count("A")
                t_cnt = s.count("T")
                n_cnt = s.count("N")
                cur_gc += g_cnt + c_cnt
                cur_atgc += a_cnt + t_cnt + g_cnt + c_cnt
                cur_n += n_cnt
        _flush()

    nuclear_bp = sum(nuclear_lengths)
    mito_bp = sum(mito_lengths)
    total_bp = nuclear_bp + mito_bp

    # Use nuclear contigs for structural QC when present (prevents mitogenome distortion)
    eval_lengths = nuclear_lengths if nuclear_lengths else mito_lengths
    eval_bp = nuclear_bp if nuclear_lengths else total_bp
    eval_n = nuclear_n if nuclear_lengths else all_n
    eval_gc = nuclear_gc if nuclear_lengths else all_gc
    eval_atgc = nuclear_atgc if nuclear_lengths else all_atgc

    n50, l50 = compute_n50_l50(eval_lengths)
    longest = max(eval_lengths) if eval_lengths else 0
    n_pct = round((eval_n / eval_bp) * 100.0, 4) if eval_bp > 0 else 0.0
    gc_pct = round((eval_gc / eval_atgc) * 100.0, 4) if eval_atgc > 0 else 0.0

    stats: dict[str, object] = {
        "Total_Sequences": len(nuclear_lengths) + len(mito_lengths),
        "Nuclear_Sequences": len(nuclear_lengths),
        "MtDNA_Sequences": len(mito_lengths),
        "Total_bp": total_bp,
        "Nuclear_bp": nuclear_bp,
        "MtDNA_bp": mito_bp,
        "Contig_N50": n50,
        "Contig_L50": l50,
        "Longest_Contig_bp": longest,
        "N_Count": eval_n,
        "N_Percent": n_pct,
        "GC_Percent": gc_pct,
    }
    return stats, contig_lengths, mito_contigs


def scan_assembly_fasta(
    fasta_path: str | Path,
    non_nuclear_ids: set[str] | None = None,
) -> tuple[dict[str, object], dict[str, int]]:
    """Stream an assembly FASTA/FASTA.GZ and compute QC stats + contig length map."""
    stats, contig_lengths, _mito_contigs = scan_assembly_contigs(
        fasta_path, non_nuclear_ids=non_nuclear_ids
    )
    return stats, contig_lengths


def run_assembly_qc(
    assemblies: dict[str, Path],
    assembly_reports: dict[str, Path] | None = None,
    output_dir: str | Path | None = None,
    return_mito_contigs: bool = False,
) -> (
    tuple[pd.DataFrame, dict[str, dict[str, int]]]
    | tuple[pd.DataFrame, dict[str, dict[str, int]], dict[str, set[str]]]
):
    """Compute QC statistics for each labeled genome assembly."""
    reports = assembly_reports or {}
    rows: list[dict[str, object]] = []
    contig_length_maps: dict[str, dict[str, int]] = {}
    mito_contigs_map: dict[str, set[str]] = {}

    for label, fasta_path in assemblies.items():
        non_nuclear_ids = (
            parse_ncbi_assembly_report_non_nuclear(reports[label])
            if label in reports
            else None
        )
        stats, lengths, mito_contigs = scan_assembly_contigs(
            fasta_path, non_nuclear_ids=non_nuclear_ids
        )
        stats["Assembly"] = label
        rows.append(stats)
        contig_length_maps[label] = lengths
        mito_contigs_map[label] = mito_contigs

    qc_df = pd.DataFrame(rows, columns=QC_COLUMNS)
    qc_df.attrs["mito_contigs_map"] = mito_contigs_map

    if output_dir is not None:
        out_path = Path(output_dir)
        out_path.mkdir(parents=True, exist_ok=True)
        qc_df.to_csv(out_path / "assembly_qc_summary.csv", index=False)

    if return_mito_contigs:
        return qc_df, contig_length_maps, mito_contigs_map
    return qc_df, contig_length_maps


# ---------------------------------------------------------------------------
# Part 2: Cross-assembly miniprot gene completeness & fragmentation audit
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class ProteomeEntry:
    """Minimal proteome reference entry for miniprot coverage computation."""

    protein_id: str
    gene_id: str
    length_aa: int


@dataclass
class MiniprotAlignment:
    """Single spliced ``mRNA`` alignment parsed from ``miniprot --gff``."""

    aln_id: str
    protein_id: str
    contig: str
    start: int
    end: int
    strand: str
    score: float
    rank: int
    identity: float
    positive: float
    frameshift: int
    stop_codon: int
    target_start: int
    target_end: int
    cds_target_intervals: list[tuple[int, int]] = field(default_factory=list)

    def protein_intervals(self) -> list[tuple[int, int]]:
        """Return merged 1-based inclusive amino-acid intervals covered on the protein."""
        raw = self.cds_target_intervals if self.cds_target_intervals else [
            (self.target_start, self.target_end)
        ]
        valid = [(min(s, e), max(s, e)) for s, e in raw if s > 0 and e > 0]
        return _merge_intervals(valid)

    def covered_aa(self) -> int:
        """Return non-redundant amino-acid span covered by this alignment."""
        return sum((e - s) + 1 for s, e in self.protein_intervals())


def _merge_intervals(intervals: Sequence[tuple[int, int]]) -> list[tuple[int, int]]:
    if not intervals:
        return []
    ordered = sorted(intervals)
    merged: list[tuple[int, int]] = [ordered[0]]
    for s, e in ordered[1:]:
        ps, pe = merged[-1]
        if s <= pe + 1:
            merged[-1] = (ps, max(pe, e))
        else:
            merged.append((s, e))
    return merged


def _covered_length(intervals: Sequence[tuple[int, int]]) -> int:
    return sum((e - s) + 1 for s, e in _merge_intervals(intervals))


def _interval_list_overlap(
    ivs_a: Sequence[tuple[int, int]],
    ivs_b: Sequence[tuple[int, int]],
) -> int:
    """Compute exact 1-based inclusive overlap between two sorted merged interval lists."""
    i = 0
    j = 0
    overlap = 0
    while i < len(ivs_a) and j < len(ivs_b):
        a_start, a_end = ivs_a[i]
        b_start, b_end = ivs_b[j]
        lo = max(a_start, b_start)
        hi = min(a_end, b_end)
        if lo <= hi:
            overlap += (hi - lo) + 1
        if a_end <= b_end:
            i += 1
        else:
            j += 1
    return overlap


def _norm_identity(identity: float) -> float:
    """Normalize miniprot identity to [0, 1] fraction (accepting either 0-1 or 0-100)."""
    return identity / 100.0 if identity > 1.0 else identity


def _load_proteome_lengths(fasta_path: str | Path) -> list[ProteomeEntry]:
    """Read protein IDs, gene IDs, and lengths from a FASTA/FASTA.GZ file."""
    path = Path(fasta_path)
    entries: list[ProteomeEntry] = []
    cur_header: str | None = None
    seq_chunks: list[str] = []

    def _flush() -> None:
        if cur_header is None:
            return
        header = cur_header.strip()
        pid = header.split()[0] if header else "unknown"
        m = _GENE_ATTR_RE.search(header)
        if m:
            gid = m.group(1).strip()
            if gid.lower().startswith("gene:"):
                gid = gid[5:]
        else:
            gid = _TRANSCRIPT_SUFFIX_RE.sub("", pid) or pid
        raw_seq = "".join(seq_chunks).replace(" ", "")
        clean_seq = raw_seq[:-1] if raw_seq.endswith("*") else raw_seq
        entries.append(ProteomeEntry(protein_id=pid, gene_id=gid, length_aa=len(clean_seq)))

    with _open_text(path) as fh:
        for line in fh:
            if line.startswith(">"):
                _flush()
                cur_header = line[1:].strip()
                seq_chunks = []
            else:
                stripped = line.strip()
                if stripped:
                    seq_chunks.append(stripped)
        _flush()
    return entries


def _parse_gff_attrs(attr_str: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for item in attr_str.split(";"):
        item = item.strip()
        if not item or "=" not in item:
            continue
        k, v = item.split("=", 1)
        attrs[k.strip()] = unquote(v.strip())
    return attrs


def _parse_target_attr(target_val: str) -> tuple[str, int, int]:
    """Parse GFF3 ``Target=<protein_id> <start> <end>`` attribute."""
    parts = target_val.strip().split()
    if len(parts) < 3:
        return (parts[0] if parts else ""), 0, 0
    try:
        s = int(parts[1])
        e = int(parts[2])
    except ValueError:
        return parts[0], 0, 0
    return parts[0], min(s, e), max(s, e)


def parse_miniprot_gff(gff_path: str | Path) -> dict[str, list[MiniprotAlignment]]:
    """Parse ``miniprot --gff`` output into ``protein_id -> list[MiniprotAlignment]``."""
    path = Path(gff_path)
    alignments_by_id: dict[str, MiniprotAlignment] = {}
    alignments_by_protein: dict[str, list[MiniprotAlignment]] = defaultdict(list)

    with _open_text(path) as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 9:
                continue

            contig = fields[0].strip()
            ftype = fields[2].strip()
            try:
                start = int(fields[3])
                end = int(fields[4])
            except ValueError:
                continue
            if start > end:
                start, end = end, start
            score = 0.0
            if fields[5] != ".":
                try:
                    score = float(fields[5])
                except ValueError:
                    score = 0.0
            strand = fields[6].strip() if fields[6].strip() in {"+", "-"} else "."
            attrs = _parse_gff_attrs(fields[8])

            if ftype == "mRNA":
                aln_id = attrs.get("ID", f"{contig}:{start}-{end}:{len(alignments_by_id)}")
                prot_id, t_start, t_end = _parse_target_attr(attrs.get("Target", ""))
                if not prot_id:
                    continue
                rank = int(attrs["Rank"]) if "Rank" in attrs and attrs["Rank"].isdigit() else 1
                identity = float(attrs.get("Identity", "0.0") or 0.0)
                positive = float(attrs.get("Positive", "0.0") or 0.0)
                frameshift = int(attrs.get("Frameshift", "0") or 0)
                stop_codon = int(attrs.get("StopCodon", "0") or 0)

                aln = MiniprotAlignment(
                    aln_id=aln_id,
                    protein_id=prot_id,
                    contig=contig,
                    start=start,
                    end=end,
                    strand=strand,
                    score=score,
                    rank=rank,
                    identity=identity,
                    positive=positive,
                    frameshift=frameshift,
                    stop_codon=stop_codon,
                    target_start=t_start,
                    target_end=t_end,
                )
                alignments_by_id[aln_id] = aln
                alignments_by_protein[prot_id].append(aln)
            elif ftype == "CDS":
                parent_id = attrs.get("Parent", "")
                if parent_id in alignments_by_id:
                    _pid, t_start, t_end = _parse_target_attr(attrs.get("Target", ""))
                    if t_start > 0 and t_end > 0:
                        alignments_by_id[parent_id].cds_target_intervals.append((t_start, t_end))

    return dict(alignments_by_protein)


def _select_distinct_alignments(
    alignments: Sequence[MiniprotAlignment],
) -> list[MiniprotAlignment]:
    """Deduplicate substantially overlapping alignments on the same contig."""
    kept: list[MiniprotAlignment] = []
    for cand in alignments:
        is_dup = False
        cand_span = max(1, (cand.end - cand.start) + 1)
        for prev in kept:
            if cand.contig != prev.contig:
                continue
            ov = min(cand.end, prev.end) - max(cand.start, prev.start) + 1
            if ov > 0:
                prev_span = max(1, (prev.end - prev.start) + 1)
                if (ov / min(cand_span, prev_span)) >= 0.5:
                    is_dup = True
                    break
        if not is_dup:
            kept.append(cand)
    return kept


def classify_protein_in_assembly(
    protein_len: int,
    alignments: Sequence[MiniprotAlignment],
    contig_lengths: dict[str, int] | None = None,
    complete_coverage: float = 0.85,
    edge_margin_bp: int = 500,
    min_split_gain: float = 0.15,
    min_copy_identity: float = 0.70,
    min_split_identity: float = 0.70,
    max_split_target_overlap: float = 0.25,
) -> tuple[str, float, float, str, int]:
    """Classify one protein's mapping status in one assembly.

    Returns ``(status, best_coverage_pct, best_identity_pct, best_contig, alignment_count)``.
    """
    if not (0.0 <= min_copy_identity <= 1.0):
        raise ValueError(f"min_copy_identity must be in [0, 1], got {min_copy_identity}.")
    if not (0.0 <= min_split_identity <= 1.0):
        raise ValueError(f"min_split_identity must be in [0, 1], got {min_split_identity}.")
    if not (0.0 <= max_split_target_overlap <= 1.0):
        raise ValueError(
            f"max_split_target_overlap must be in [0, 1], got {max_split_target_overlap}."
        )

    if not alignments or protein_len <= 0:
        return "Unmapped", 0.0, 0.0, "", 0

    def _cov(aln: MiniprotAlignment) -> float:
        return min(aln.covered_aa() / protein_len, 1.0)

    def _id_pct(aln: MiniprotAlignment) -> float:
        return round(_norm_identity(aln.identity) * 100.0, 2)

    ordered = sorted(
        alignments,
        key=lambda a: (-_cov(a), -a.score, -_norm_identity(a.identity), a.rank, a.contig, a.start),
    )
    best = ordered[0]
    best_cov = _cov(best)
    best_cov_pct = round(best_cov * 100.0, 2)
    best_id_pct = _id_pct(best)
    distinct_all = _select_distinct_alignments(ordered)

    # Check full-span alignments (>= complete_coverage) and high-identity alignments (>= min_copy_identity)
    full_span_alns = [a for a in distinct_all if _cov(a) >= complete_coverage]
    high_id_alns = [
        a for a in distinct_all if _norm_identity(a.identity) >= min_copy_identity
    ]
    high_id_full_span_alns = [
        a for a in full_span_alns if _norm_identity(a.identity) >= min_copy_identity
    ]
    intact_complete_alns = [
        a
        for a in high_id_full_span_alns
        if a.frameshift == 0 and a.stop_codon == 0
    ]
    if len(intact_complete_alns) >= 2:
        top = intact_complete_alns[0]
        return (
            "Multi_Copy_Candidate",
            round(_cov(top) * 100.0, 2),
            _id_pct(top),
            top.contig,
            len(distinct_all),
        )

    if len(intact_complete_alns) == 1:
        comp = intact_complete_alns[0]
        return (
            "Complete",
            round(_cov(comp) * 100.0, 2),
            _id_pct(comp),
            comp.contig,
            len(distinct_all),
        )

    # Restrict early Intact_Frameshift_Or_Stop check to high-identity full-span alignments
    # so a distant low-identity paralog cannot mask genuine high-identity splits or edge truncations
    disrupted_high_id_full_span_alns = [
        a for a in high_id_full_span_alns if a.frameshift > 0 or a.stop_codon > 0
    ]
    if disrupted_high_id_full_span_alns:
        top_disrupted = disrupted_high_id_full_span_alns[0]
        return (
            "Intact_Frameshift_Or_Stop",
            round(_cov(top_disrupted) * 100.0, 2),
            _id_pct(top_disrupted),
            top_disrupted.contig,
            len(distinct_all),
        )

    # Check Multi_Contig_Split on high-identity fragments (>= min_split_identity)
    # requiring mutually non-redundant complementary target spans
    split_candidates = [
        a for a in distinct_all if _norm_identity(a.identity) >= min_split_identity
    ]
    by_contig_intervals: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for aln in split_candidates:
        by_contig_intervals[aln.contig].extend(aln.protein_intervals())

    if len(by_contig_intervals) >= 2:
        contig_fragments: list[tuple[str, list[tuple[int, int]], int]] = []
        for ctg, ivs in by_contig_intervals.items():
            merged_ivs = _merge_intervals(ivs)
            cov_len = sum((e - s) + 1 for s, e in merged_ivs)
            if cov_len > 0:
                contig_fragments.append((ctg, merged_ivs, cov_len))

        contig_fragments.sort(key=lambda item: (-item[2], item[0]))
        selected_fragments: list[tuple[str, list[tuple[int, int]], int]] = []
        for ctg, ivs, cov_len in contig_fragments:
            compatible = True
            for _sel_ctg, sel_ivs, sel_len in selected_fragments:
                ov = _interval_list_overlap(ivs, sel_ivs)
                min_len = min(cov_len, sel_len)
                if min_len > 0 and (ov / min_len) >= max_split_target_overlap:
                    compatible = False
                    break
            if compatible:
                selected_fragments.append((ctg, ivs, cov_len))

        if len(selected_fragments) >= 2:
            combined_intervals: list[tuple[int, int]] = []
            for _ctg, ivs, _cov_len in selected_fragments:
                combined_intervals.extend(ivs)
            combined_cov = min(_covered_length(combined_intervals) / protein_len, 1.0)
            best_split_cov = max(_cov(a) for a in split_candidates)
            gain = combined_cov - best_split_cov
            if gain >= min_split_gain:
                top_split = split_candidates[0]
                return (
                    "Multi_Contig_Split",
                    round(_cov(top_split) * 100.0, 2),
                    _id_pct(top_split),
                    top_split.contig,
                    len(distinct_all),
                )

    # Check Edge_Truncated_ContigBoundary on the best high-identity alignment if any exist.
    # If NO high-identity alignments exist and low-identity full-span alignments exist,
    # classify disrupted ones as Intact_Frameshift_Or_Stop and intact ones as Partial_Internal
    # (never classifying a low-identity full-span paralog as Edge_Truncated_ContigBoundary).
    if high_id_alns:
        edge_cand = high_id_alns[0]
    elif full_span_alns:
        disrupted_low_id_full_span = [
            a for a in full_span_alns if a.frameshift > 0 or a.stop_codon > 0
        ]
        if disrupted_low_id_full_span:
            top_disrupted = disrupted_low_id_full_span[0]
            return (
                "Intact_Frameshift_Or_Stop",
                round(_cov(top_disrupted) * 100.0, 2),
                _id_pct(top_disrupted),
                top_disrupted.contig,
                len(distinct_all),
            )
        return "Partial_Internal", best_cov_pct, best_id_pct, best.contig, len(distinct_all)
    else:
        edge_cand = best

    near_start = edge_cand.start <= edge_margin_bp
    near_end = False
    if contig_lengths is not None and edge_cand.contig in contig_lengths:
        near_end = (contig_lengths[edge_cand.contig] - edge_cand.end) <= edge_margin_bp

    if near_start or near_end:
        return (
            "Edge_Truncated_ContigBoundary",
            round(_cov(edge_cand) * 100.0, 2),
            _id_pct(edge_cand),
            edge_cand.contig,
            len(distinct_all),
        )

    return (
        "Partial_Internal",
        round(_cov(edge_cand) * 100.0, 2),
        _id_pct(edge_cand),
        edge_cand.contig,
        len(distinct_all),
    )


def run_miniprot_audit(
    proteome_fasta: str | Path,
    miniprot_gffs: dict[str, Path],
    contig_length_maps: dict[str, dict[str, int]] | None = None,
    excluded_contigs_maps: dict[str, set[str]] | None = None,
    protein_ids_filter: set[str] | None = None,
    complete_coverage: float = 0.85,
    edge_margin_bp: int = 500,
    min_copy_identity: float = 0.70,
    min_split_identity: float = 0.70,
    output_dir: str | Path | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Run cross-assembly ``miniprot`` gene completeness and fragmentation audit."""
    entries = _load_proteome_lengths(proteome_fasta)
    if protein_ids_filter is not None:
        entries = [e for e in entries if e.protein_id in protein_ids_filter]

    assembly_labels = list(miniprot_gffs.keys())
    parsed_gffs: dict[str, dict[str, list[MiniprotAlignment]]] = {
        label: parse_miniprot_gff(gff_path) for label, gff_path in miniprot_gffs.items()
    }
    length_maps = contig_length_maps or {}
    excluded_maps = excluded_contigs_maps or {}

    matrix_rows: list[dict[str, object]] = []
    status_counts: dict[str, dict[str, int]] = {
        label: {st: 0 for st in AUDIT_STATUSES} for label in assembly_labels
    }
    excluded_aln_counts: dict[str, int] = {label: 0 for label in assembly_labels}
    mapped_covs: dict[str, list[float]] = {label: [] for label in assembly_labels}
    mapped_ids: dict[str, list[float]] = {label: [] for label in assembly_labels}

    for entry in entries:
        row: dict[str, object] = {
            "Protein_ID": entry.protein_id,
            "Gene_ID": entry.gene_id,
            "Protein_Length_aa": entry.length_aa,
        }
        complete_in = 0
        present_in = 0
        fragmented_in = 0

        for label in assembly_labels:
            raw_alns = parsed_gffs[label].get(entry.protein_id, [])
            excluded = excluded_maps.get(label)
            if excluded:
                alns = [a for a in raw_alns if a.contig not in excluded]
                excluded_aln_counts[label] += len(raw_alns) - len(alns)
            else:
                alns = raw_alns

            status, cov_pct, id_pct, best_contig, aln_cnt = classify_protein_in_assembly(
                protein_len=entry.length_aa,
                alignments=alns,
                contig_lengths=length_maps.get(label),
                complete_coverage=complete_coverage,
                edge_margin_bp=edge_margin_bp,
                min_copy_identity=min_copy_identity,
                min_split_identity=min_split_identity,
            )
            row[f"{label}_Status"] = status
            row[f"{label}_Best_Coverage_Pct"] = cov_pct
            row[f"{label}_Best_Identity_Pct"] = id_pct
            row[f"{label}_Best_Contig"] = best_contig
            row[f"{label}_Alignment_Count"] = aln_cnt

            status_counts[label][status] += 1
            if status != "Unmapped":
                present_in += 1
                mapped_covs[label].append(cov_pct)
                mapped_ids[label].append(id_pct)
            if status in {"Complete", "Multi_Copy_Candidate"}:
                complete_in += 1
            if status in {"Edge_Truncated_ContigBoundary", "Multi_Contig_Split"}:
                fragmented_in += 1

        n_assemblies = len(assembly_labels)
        if present_in == 0:
            consistency = "Unmapped_All"
        elif complete_in == n_assemblies:
            consistency = "Conserved_Complete_All"
        elif present_in == n_assemblies and fragmented_in > 0:
            consistency = "Fragmented_In_Subset"
        elif present_in == n_assemblies:
            consistency = "Present_All_Partial_Or_Frameshift"
        else:
            consistency = "Variable_Presence"

        row["Assemblies_Complete"] = complete_in
        row["Assemblies_Present"] = present_in
        row["Cross_Assembly_Consistency"] = consistency
        matrix_rows.append(row)

    matrix_cols = ["Protein_ID", "Gene_ID", "Protein_Length_aa"]
    for label in assembly_labels:
        matrix_cols.extend(
            [
                f"{label}_Status",
                f"{label}_Best_Coverage_Pct",
                f"{label}_Best_Identity_Pct",
                f"{label}_Best_Contig",
                f"{label}_Alignment_Count",
            ]
        )
    matrix_cols.extend(
        ["Assemblies_Complete", "Assemblies_Present", "Cross_Assembly_Consistency"]
    )
    matrix_df = pd.DataFrame(matrix_rows, columns=matrix_cols)

    total_proteins = len(entries)
    summary_rows: list[dict[str, object]] = []
    for label in assembly_labels:
        counts = status_counts[label]
        complete_n = counts["Complete"] + counts["Multi_Copy_Candidate"]
        frag_n = counts["Edge_Truncated_ContigBoundary"] + counts["Multi_Contig_Split"]
        summary_rows.append(
            {
                "Assembly": label,
                "Total_Proteins_Evaluated": total_proteins,
                "Complete": counts["Complete"],
                "Intact_Frameshift_Or_Stop": counts["Intact_Frameshift_Or_Stop"],
                "Edge_Truncated_ContigBoundary": counts["Edge_Truncated_ContigBoundary"],
                "Partial_Internal": counts["Partial_Internal"],
                "Multi_Contig_Split": counts["Multi_Contig_Split"],
                "Multi_Copy_Candidate": counts["Multi_Copy_Candidate"],
                "Unmapped": counts["Unmapped"],
                "Excluded_NonNuclear_Alignments": excluded_aln_counts[label],
                "Complete_Pct": (
                    round((complete_n / total_proteins) * 100.0, 2) if total_proteins > 0 else 0.0
                ),
                "Fragmented_Pct": (
                    round((frag_n / total_proteins) * 100.0, 2) if total_proteins > 0 else 0.0
                ),
                "Median_Best_Coverage_Pct": (
                    round(float(np.median(mapped_covs[label])), 2) if mapped_covs[label] else 0.0
                ),
                "Median_Best_Identity_Pct": (
                    round(float(np.median(mapped_ids[label])), 2) if mapped_ids[label] else 0.0
                ),
            }
        )

    summary_df = pd.DataFrame(summary_rows, columns=AUDIT_SUMMARY_COLUMNS)

    if output_dir is not None:
        out_path = Path(output_dir)
        out_path.mkdir(parents=True, exist_ok=True)
        matrix_df.to_csv(out_path / "cross_assembly_gene_matrix.csv", index=False)
        summary_df.to_csv(out_path / "cross_assembly_summary.csv", index=False)

    return matrix_df, summary_df


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser for Phase B3 assembly QC and miniprot audit."""
    parser = argparse.ArgumentParser(
        description=(
            "Phase B3: Compute nuclear/mitochondrial genome assembly QC metrics "
            "and audit WBPS18 adhesome gene completeness/fragmentation across "
            "assemblies using miniprot --gff alignments."
        )
    )
    parser.add_argument(
        "--assemblies",
        nargs="+",
        default=None,
        metavar="LABEL=PATH",
        help=(
            "One or more labeled genome assemblies (FASTA or FASTA.GZ) for QC, "
            "e.g. mexico=data/raw/genomes/mexico.fna huancayo=data/raw/genomes/huancayo.fna."
        ),
    )
    parser.add_argument(
        "--assembly-reports",
        nargs="+",
        default=None,
        metavar="LABEL=PATH",
        help=(
            "Optional NCBI assembly_report.txt files per assembly label to identify "
            "non-nuclear/mitochondrial accessions."
        ),
    )
    parser.add_argument(
        "--miniprot",
        nargs="+",
        default=None,
        metavar="LABEL=GFF_PATH",
        help=(
            "One or more labeled miniprot --gff outputs (.gff or .gff.gz) for "
            "cross-assembly gene completeness auditing."
        ),
    )
    parser.add_argument(
        "--proteome-fasta",
        default=None,
        help=(
            "WBPS18 adhesome protein FASTA (.fa or .fa.gz) used as miniprot query "
            "(required when --miniprot is specified)."
        ),
    )
    parser.add_argument(
        "--assembly-fastas",
        nargs="+",
        default=None,
        metavar="LABEL=FASTA_PATH",
        help=(
            "Optional labeled genome FASTA paths for contig-edge truncation checks "
            "during --miniprot auditing (automatically inherits --assemblies if omitted)."
        ),
    )
    parser.add_argument(
        "--protein-ids",
        default=None,
        help=(
            "Optional newline-delimited list of Protein_IDs to restrict the "
            "cross-assembly miniprot audit (e.g., curated Tier 1/2 adhesome IDs)."
        ),
    )
    parser.add_argument(
        "--complete-coverage",
        type=float,
        default=0.85,
        help=(
            "Minimum fractional protein coverage for 'Complete' status "
            "(default: 0.85 = 85%%)."
        ),
    )
    parser.add_argument(
        "--edge-margin",
        type=int,
        default=500,
        help=(
            "Distance in bp from contig start or end to flag partial alignments as "
            "Edge_Truncated_ContigBoundary (default: 500)."
        ),
    )
    parser.add_argument(
        "--min-copy-identity",
        type=float,
        default=0.70,
        help=(
            "Minimum fractional amino-acid identity in [0, 1] required for an intact "
            "full-span alignment to count as Complete or Multi_Copy_Candidate (default: 0.70)."
        ),
    )
    parser.add_argument(
        "--min-split-identity",
        type=float,
        default=0.70,
        help=(
            "Minimum fractional amino-acid identity in [0, 1] required for fragments "
            "to qualify for Multi_Contig_Split classification (default: 0.70)."
        ),
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        default="data/analysis/assembly_audit",
        help="Output directory for QC and cross-assembly audit CSV tables.",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> None:
    """CLI entry point."""
    args = build_parser().parse_args(argv)
    if not args.assemblies and not args.miniprot:
        raise SystemExit("Error: Specify at least one of --assemblies or --miniprot.")
    if args.miniprot and not args.proteome_fasta:
        raise SystemExit("Error: --proteome-fasta is required when --miniprot is used.")

    assemblies_map = parse_labeled_paths(args.assemblies)
    reports_map = parse_labeled_paths(args.assembly_reports)
    miniprot_map = parse_labeled_paths(args.miniprot)
    audit_fastas_map = dict(assemblies_map)
    audit_fastas_map.update(parse_labeled_paths(args.assembly_fastas))

    contig_length_maps: dict[str, dict[str, int]] = {}
    mito_contigs_map: dict[str, set[str]] = {}

    if assemblies_map:
        qc_df, contig_length_maps, mito_contigs_map = run_assembly_qc(
            assemblies=assemblies_map,
            assembly_reports=reports_map,
            output_dir=args.output_dir,
            return_mito_contigs=True,
        )
        print(f"\nComputed assembly QC for {len(qc_df)} assemblies -> {args.output_dir}")
        print()
        print(qc_df.to_string(index=False))
        print()

    if miniprot_map:
        # Compute contig lengths and mitochondrial contig sets for any assembly
        # provided only via --assembly-fastas
        for label, fasta_path in audit_fastas_map.items():
            if label in miniprot_map and label not in contig_length_maps:
                non_nuclear_ids = (
                    parse_ncbi_assembly_report_non_nuclear(reports_map[label])
                    if label in reports_map
                    else None
                )
                _stats, lengths, mito_ids = scan_assembly_contigs(
                    fasta_path, non_nuclear_ids=non_nuclear_ids
                )
                contig_length_maps[label] = lengths
                mito_contigs_map[label] = mito_ids

        protein_ids_filter: set[str] | None = None
        if args.protein_ids:
            with Path(args.protein_ids).open("r", encoding="utf-8") as fh:
                protein_ids_filter = {
                    line.strip().split()[0]
                    for line in fh
                    if line.strip() and not line.startswith("#")
                }

        matrix_df, summary_df = run_miniprot_audit(
            proteome_fasta=args.proteome_fasta,
            miniprot_gffs=miniprot_map,
            contig_length_maps=contig_length_maps,
            excluded_contigs_maps=mito_contigs_map,
            protein_ids_filter=protein_ids_filter,
            complete_coverage=args.complete_coverage,
            edge_margin_bp=args.edge_margin,
            min_copy_identity=args.min_copy_identity,
            min_split_identity=args.min_split_identity,
            output_dir=args.output_dir,
        )
        print(
            f"\nAudited {len(matrix_df)} proteins across {len(miniprot_map)} assemblies "
            f"-> {args.output_dir}"
        )
        print()
        print(summary_df.to_string(index=False))
        print()


if __name__ == "__main__":
    main()
