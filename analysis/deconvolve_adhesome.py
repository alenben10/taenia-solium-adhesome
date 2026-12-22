"""Phase B1: Annotation bias, Pfam domain architecture & surface/secretory topology deconvolution.

Deconvolves raw homology-based *Taenia solium* adhesome candidates at the
WBPS18 proteome level by separating four explicit, non-circular evidence layers:

1. **Gene-model completeness** from the WBPS18 protein FASTA (``Has_Start_Met``,
   ``Has_Internal_Stop``, ``Model_Completeness``).
2. **Homology & legacy 25-family regex hits** from BLAST XML or MMseqs2 TSV
   (parsed via :func:`src.blast_parser.iter_blast_hits`).
3. **Independent Pfam domain architecture** from ``hmmsearch --domtblout`` or
   ``hmmscan --domtblout``, distinguishing canonical extracellular adhesion/ECM
   domains from intracellular plaque/cytoskeletal linkers and sarcomeric or
   kinase/phosphatase FNIII+Ig confounders (e.g., twitchin/titin-like repeats).
4. **Independent surface/secretory topology** from ``tmbed`` (signal peptides,
   TM alpha-helices, TM beta-strands) and ``deepsig`` (eukaryotic signal
   peptides only in GFF3 output), preserving explicit ``Ambiguous``,
   ``No_SP_TM_Unknown``, and ``Unknown`` classes rather than forcing uncertain
   predictions into a single bucket.

All four layers are evaluated strictly independently (Pfam architecture
classification is 100%% domain-only without topology feedback) and combined only
in ``_assign_evidence_tier``.

Outputs written to ``--output-dir``:
- ``adhesome_gene_catalog.csv``: one row per WBPS18 protein with all explicit layers
  and non-circular ``Evidence_Tier`` classification.
- ``deconvolution_summary.csv``: exact protein/gene counts per ``Evidence_Tier``
  overall and stratified by each legacy 25-family regex label.
"""

from __future__ import annotations

import argparse
import gzip
import json
import logging
import re
import sys
import warnings
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterator, Literal, Sequence, TextIO

if __package__ in (None, ""):
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import numpy as np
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
from src.hsp_filters import is_hsp_valid

DomtblType = Literal["auto", "hmmsearch", "hmmscan"]

logger = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Curated Pfam domain sets (version-stripped canonical PFxxxxx accessions)
# ---------------------------------------------------------------------------

FNIII_PFAMS: frozenset[str] = frozenset({"PF00041"})

IG_PFAMS: frozenset[str] = frozenset(
    {
        "PF00047",  # ig
        "PF07679",  # I-set
        "PF07686",  # V-set
        "PF08205",  # C2-set_2
        "PF13895",  # Ig_2
        "PF13927",  # Ig_3
    }
)

CANONICAL_ADHESION_ECM_PFAMS: frozenset[str] = frozenset(
    {
        # Fibronectin Type I / II / III
        "PF00039",  # fn1
        "PF00040",  # fn2
        "PF00041",  # fn3
        # Cadherin / Protocadherin
        "PF00028",  # Cadherin
        "PF01049",  # Cadherin_C
        "PF08266",  # Cadherin_pro
        "PF08374",  # Cadherin_C_2 / Protocadherin
        # Lectins
        "PF00059",  # Lectin_C
        "PF00139",  # Lectin_legB
        "PF00337",  # Gal-bind_lectin
        "PF00652",  # Ricin_B_lectin
        "PF01419",  # Jacalin
        "PF03388",  # Lectin_leg-like
        # Laminins
        "PF00052",  # Laminin_B
        "PF00053",  # Laminin_EGF
        "PF00054",  # Laminin_G_1
        "PF00055",  # Laminin_N
        "PF02210",  # Laminin_G_2
        "PF06008",  # Laminin_I
        # Integrins
        "PF00357",  # Integrin_alpha
        "PF00362",  # Integrin_beta
        "PF01839",  # FG-GAP
        "PF07965",  # Integrin_B_tail
        "PF08441",  # Integrin_alpha2
        "PF17205",  # PSI_integrin
        # Immunoglobulin superfamily
        "PF00047",  # ig
        "PF07679",  # I-set
        "PF07686",  # V-set
        "PF08205",  # C2-set_2
        "PF13895",  # Ig_2
        "PF13927",  # Ig_3
        # Adhesion GPCR / GAIN (bare 7tm_2 / PF00002 excluded to prevent Class B hormone GPCR false positives)
        "PF01825",  # GPS
        "PF16489",  # GAIN
        # Claudin / tight junction
        "PF00822",  # PMP22_Claudin
        # Collagen / ECM structural repeats
        "PF01391",  # Collagen
        "PF00084",  # Sushi (Selectin/complement control)
        "PF00090",  # TSP_1 (Thrombospondin)
        "PF00092",  # VWA (von Willebrand factor type A)
        "PF00193",  # Xlink (Aggrecan / hyaluronan-binding)
    }
)

# Supportive / co-occurring GPCR domain: co-occurs with GAIN/GPS in Adhesion GPCRs,
# but is also shared by non-adhesion Class B peptide-hormone GPCRs and therefore
# MUST NOT alone promote a protein to Tier1_Surface_Secreted_Adhesin.
SUPPORTIVE_GPCR_PFAMS: frozenset[str] = frozenset(
    {
        "PF00002",  # 7tm_2
    }
)

INTRACELLULAR_PLAQUE_PFAMS: frozenset[str] = frozenset(
    {
        "PF00169",  # PH (Pleckstrin homology)
        "PF00514",  # Arm (Armadillo / beta-catenin)
        "PF01044",  # Vinculin / alpha-catenin
        "PF00038",  # Filament (Vimentin / intermediate filament)
        "PF00435",  # Spectrin (Dystrophin / spectrin repeats)
        "PF00307",  # CH (Calponin homology)
        "PF00569",  # ZZ (Dystrophin ZZ)
        "PF00373",  # FERM_M
        "PF09379",  # FERM_N
        "PF09380",  # FERM_C
    }
)

KINASE_PFAMS: frozenset[str] = frozenset(
    {
        "PF00069",  # Pkinase
        "PF07714",  # PK_Tyr_Ser-Thr
        "PF00433",  # Pkinase_C
        "PF00454",  # PI3_PI4_kinase
    }
)

PHOSPHATASE_PFAMS: frozenset[str] = frozenset(
    {
        "PF00102",  # Y_phosphatase
        "PF00782",  # DSPc
    }
)

SARCOMERIC_MARKER_PFAMS: frozenset[str] = frozenset(
    {
        "PF00063",  # Myosin_head
        "PF01576",  # Myosin_tail_1
        "PF00612",  # IQ
    }
)

EVIDENCE_TIERS: tuple[str, ...] = (
    "Tier1_Surface_Secreted_Adhesin",
    "Tier2_Intracellular_Adhesome_Linker",
    "Tier2_Sarcomeric_Signaling_FNIII_Ig",
    "Tier3_Homology_Only_Unconfirmed",
    "Ambiguous_Incomplete",
    "Non_Adhesin",
)

CATALOG_COLUMNS: list[str] = [
    # Layer 1: Identifiers & gene-model completeness
    "Protein_ID",
    "Gene_ID",
    "Protein_Length_aa",
    "Has_Start_Met",
    "Has_Internal_Stop",
    "Model_Completeness",
    # Layer 2: Homology & legacy regex layer
    "Best_Hit_ID",
    "Best_Hit_Def",
    "Best_BitScore",
    "Best_EValue",
    "Best_Identity",
    "Legacy_Regex_Families",
    "Homology_HSP_Count",
    "Unique_Adhesome_HSPs",
    "Family_HSP_Counts_JSON",
    # Layer 3: Independent Pfam domain architecture layer
    "Pfam_Accessions",
    "Pfam_Names",
    "Domain_Architecture",
    "FNIII_Count",
    "Ig_Count",
    "Kinase_Domain_Flag",
    "Sarcomeric_Repeat_Flag",
    "Adhesion_Pfam_Class",
    # Layer 4: Independent predicted localization/topology layer
    "Signal_Peptide",
    "TM_Helix_Count",
    "TM_Beta_Count",
    "Topology_Agreement",
    "Topology_Class",
    # Explicit non-circular evidence tier
    "Evidence_Tier",
]

SUMMARY_COLUMNS: list[str] = [
    "Category_Type",
    "Category_Name",
    "Total_Proteins",
    "Unique_Genes",
    "Tier1_Surface_Secreted_Adhesin",
    "Tier2_Intracellular_Adhesome_Linker",
    "Tier2_Sarcomeric_Signaling_FNIII_Ig",
    "Tier3_Homology_Only_Unconfirmed",
    "Ambiguous_Incomplete",
    "Non_Adhesin",
    "Pct_Tier1_Surface_Secreted",
    "Pct_Sarcomeric_Signaling_FNIII_Ig",
    "Total_Family_HSPs",
]

_GENE_ATTR_RE = re.compile(r"\bgene[=:]\s*([^\s;|,]+)", re.IGNORECASE)
_TRANSCRIPT_SUFFIX_RE = re.compile(r"(?:\.(?:t|p)?\d+|-(?:t|p)\d+(?:_\d+)?)$", re.IGNORECASE)
_PFAM_ACC_RE = re.compile(r"^PF\d{5}(?:\.\d+)?$", re.IGNORECASE)


# ---------------------------------------------------------------------------
# Lightweight records & file helpers
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class ProteinModel:
    """WBPS18 proteome entry with gene-model completeness annotations."""

    protein_id: str
    gene_id: str
    length_aa: int
    has_start_met: bool
    has_internal_stop: bool
    model_completeness: str


@dataclass(frozen=True)
class PfamDomainHit:
    """Single domain hit parsed from HMMER3 ``--domtblout``."""

    protein_id: str
    pfam_acc: str
    pfam_name: str
    ievalue: float
    domain_score: float
    env_from: int
    env_to: int


@dataclass(frozen=True)
class TopologyPrediction:
    """Per-protein topology prediction from a single predictor."""

    has_signal_peptide: bool
    tm_helix_count: int
    tm_beta_count: int


def _open_text(path: Path) -> TextIO:
    """Open plain text or ``.gz`` compressed files transparently."""
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


def _extract_gene_id(protein_id: str, header: str) -> str:
    """Extract canonical Gene_ID from FASTA header ``gene=`` tag or transcript suffix."""
    match = _GENE_ATTR_RE.search(header)
    if match:
        gene_token = match.group(1).strip()
        if gene_token.lower().startswith("gene:"):
            gene_token = gene_token[5:]
        if gene_token:
            return gene_token
    stripped = _TRANSCRIPT_SUFFIX_RE.sub("", protein_id)
    return stripped or protein_id


def parse_proteome_fasta(fasta_path: str | Path) -> list[ProteinModel]:
    """Stream WBPS18 protein FASTA (plain or ``.gz``) and assess completeness."""
    path = Path(fasta_path)
    models: list[ProteinModel] = []

    current_header: str | None = None
    seq_chunks: list[str] = []

    def _flush() -> None:
        if current_header is None:
            return
        header = current_header.strip()
        protein_id = header.split()[0] if header else "unknown"
        gene_id = _extract_gene_id(protein_id, header)
        raw_seq = "".join(seq_chunks).replace(" ", "").upper()
        has_internal_stop = "*" in raw_seq[:-1] if len(raw_seq) > 1 else False
        clean_seq = raw_seq[:-1] if raw_seq.endswith("*") else raw_seq
        length_aa = len(clean_seq)
        has_start_met = clean_seq.startswith("M")

        if has_internal_stop:
            completeness = "Internal_Stop"
        elif has_start_met:
            completeness = "Complete_Start"
        else:
            completeness = "Partial_NoStart"

        models.append(
            ProteinModel(
                protein_id=protein_id,
                gene_id=gene_id,
                length_aa=length_aa,
                has_start_met=has_start_met,
                has_internal_stop=has_internal_stop,
                model_completeness=completeness,
            )
        )

    with _open_text(path) as fh:
        for line in fh:
            if line.startswith(">"):
                _flush()
                current_header = line[1:].strip()
                seq_chunks = []
            else:
                stripped = line.strip()
                if stripped:
                    seq_chunks.append(stripped)
        _flush()

    return models


# ---------------------------------------------------------------------------
# Layer 2: Homology & legacy regex parser
# ---------------------------------------------------------------------------


@dataclass
class _HomologyAccumulator:
    best_rank: tuple[float, float, int, str] | None = None
    best_hit_id: str = ""
    best_hit_def: str = ""
    best_bitscore: float = float("nan")
    best_evalue: float = float("nan")
    best_identity: float = float("nan")
    matched_families: set[str] = field(default_factory=set)
    hsp_count: int = 0
    unique_adhesome_hsps: int = 0
    family_hsp_counts: dict[str, int] = field(default_factory=dict)


def _resolve_protein_id(
    raw_query_def: str,
    known_protein_ids: set[str],
    gene_to_proteins: dict[str, list[str]],
) -> list[str]:
    """Map a BLAST/MMseqs2 query header to one or more WBPS18 Protein_IDs."""
    token = raw_query_def.strip().split()[0] if raw_query_def.strip() else ""
    if not token:
        return []
    if token in known_protein_ids:
        return [token]
    gene_candidate = _extract_gene_id(token, raw_query_def)
    if gene_candidate in known_protein_ids:
        return [gene_candidate]
    if gene_candidate in gene_to_proteins:
        return gene_to_proteins[gene_candidate]
    return []


def collect_homology_layer(
    hits_path: str | Path,
    known_protein_ids: set[str],
    gene_to_proteins: dict[str, list[str]],
    families: Sequence[str] = PROTEIN_FAMILIES,
    min_align_length: int = DEFAULT_MIN_ALIGN_LENGTH,
    max_evalue: float = DEFAULT_MAX_EVALUE,
    min_identity_percent: float = DEFAULT_MIN_IDENTITY_PERCENT,
    match_mode: MatchMode = DEFAULT_MATCH_MODE,  # type: ignore[assignment]
    min_qcovhsp: float | None = DEFAULT_MIN_QCOVHSP,
    min_scovhsp: float | None = DEFAULT_MIN_SCOVHSP,
) -> dict[str, _HomologyAccumulator]:
    """Aggregate valid homology HSPs and legacy 25-family regex hits per WBPS18 protein."""
    matcher = FamilyMatcher(families, match_mode=match_mode)
    accumulators: dict[str, _HomologyAccumulator] = defaultdict(_HomologyAccumulator)
    total_hit_queries: set[str] = set()
    matched_hit_queries: set[str] = set()

    for hit in iter_blast_hits(hits_path):
        query_token = hit.query_def.strip().split()[0] if hit.query_def.strip() else hit.query_def
        total_hit_queries.add(query_token)
        target_proteins = _resolve_protein_id(
            hit.query_def, known_protein_ids, gene_to_proteins
        )
        if not target_proteins:
            continue
        matched_hit_queries.add(query_token)

        valid_hsps = [
            hsp
            for hsp in hit.hsps
            if is_hsp_valid(
                hsp,
                min_align_length=min_align_length,
                max_evalue=max_evalue,
                min_identity_percent=min_identity_percent,
                query_len=hit.query_len,
                hit_len=hit.hit_len,
                min_qcovhsp=min_qcovhsp,
                min_scovhsp=min_scovhsp,
            )
        ]
        if not valid_hsps:
            continue

        hit_families = matcher.match(hit.hit_def)
        best_hsp = min(
            valid_hsps,
            key=lambda h: (-h.bit_score, h.evalue, -h.align_len),
        )
        rank_key = (-best_hsp.bit_score, best_hsp.evalue, -best_hsp.align_len, hit.hit_id)

        n_valid = len(valid_hsps)
        for pid in target_proteins:
            acc = accumulators[pid]
            acc.hsp_count += n_valid
            if hit_families:
                acc.unique_adhesome_hsps += n_valid
                acc.matched_families.update(hit_families)
                for fam in hit_families:
                    acc.family_hsp_counts[fam] = acc.family_hsp_counts.get(fam, 0) + n_valid
            if acc.best_rank is None or rank_key < acc.best_rank:
                acc.best_rank = rank_key
                acc.best_hit_id = hit.hit_id
                acc.best_hit_def = hit.hit_def
                acc.best_bitscore = best_hsp.bit_score
                acc.best_evalue = best_hsp.evalue
                acc.best_identity = best_hsp.identity_percent

    n_total_q = len(total_hit_queries)
    n_matched_q = len(matched_hit_queries)
    join_pct = (n_matched_q / n_total_q) * 100.0 if n_total_q > 0 else 0.0
    logger.info(
        "Homology query-join coverage against proteome: %d/%d queries matched (%.2f%%).",
        n_matched_q,
        n_total_q,
        join_pct,
    )
    if n_total_q > 0 and n_matched_q == 0:
        warnings.warn(
            f"Zero homology queries matched proteome FASTA IDs (0/{n_total_q}); "
            "verify that --hits queries correspond to --proteome-fasta identifiers.",
            UserWarning,
            stacklevel=2,
        )

    return dict(accumulators)


# ---------------------------------------------------------------------------
# Layer 3: Independent Pfam HMMER3 domtblout parser
# ---------------------------------------------------------------------------


def _normalize_pfam_acc(raw_acc: str) -> str:
    """Strip Pfam version suffix (e.g. ``PF00041.24`` -> ``PF00041``)."""
    token = raw_acc.strip()
    if not token or token == "-":
        return ""
    return token.split(".", 1)[0].upper()


def _detect_domtbl_type(
    lines_preview: Sequence[str],
    known_protein_ids: set[str],
) -> Literal["hmmsearch", "hmmscan"]:
    """Auto-detect ``hmmsearch`` vs ``hmmscan`` from HMMER3 domtblout comments/columns."""
    for line in lines_preview:
        lower = line.lower()
        if lower.startswith("# program:"):
            if "hmmscan" in lower:
                return "hmmscan"
            if "hmmsearch" in lower:
                return "hmmsearch"

    search_votes = 0
    scan_votes = 0
    for line in lines_preview:
        if not line or line.startswith("#"):
            continue
        fields = line.split()
        if len(fields) < 22:
            continue
        t_name, t_acc, q_name, q_acc = fields[0], fields[1], fields[3], fields[4]
        if _PFAM_ACC_RE.match(q_acc):
            search_votes += 2
        if _PFAM_ACC_RE.match(t_acc):
            scan_votes += 2
        if t_name in known_protein_ids and q_name not in known_protein_ids:
            search_votes += 1
        elif q_name in known_protein_ids and t_name not in known_protein_ids:
            scan_votes += 1

    if scan_votes > search_votes:
        return "hmmscan"
    return "hmmsearch"


def _resolve_overlapping_domains(
    hits: Sequence[PfamDomainHit],
    max_overlap_fraction: float = 0.5,
) -> list[PfamDomainHit]:
    """Keep non-overlapping best-scoring Pfam domain envelopes per protein.

    Prevents a single FNIII or Ig repeat from being counted multiple times by
    closely related Pfam models (e.g. ``PF00047``, ``PF07679``, ``PF13927``).
    """
    if not hits:
        return []
    ranked = sorted(
        hits,
        key=lambda h: (h.ievalue, -h.domain_score, h.env_from, h.pfam_acc),
    )
    kept: list[PfamDomainHit] = []
    for cand in ranked:
        cand_len = max(1, cand.env_to - cand.env_from + 1)
        overlaps = False
        for prev in kept:
            ov = min(cand.env_to, prev.env_to) - max(cand.env_from, prev.env_from) + 1
            if ov > 0:
                prev_len = max(1, prev.env_to - prev.env_from + 1)
                min_len = min(cand_len, prev_len)
                if (ov / min_len) >= max_overlap_fraction:
                    overlaps = True
                    break
        if not overlaps:
            kept.append(cand)
    kept.sort(key=lambda h: (h.env_from, h.env_to, h.pfam_acc))
    return kept


def parse_pfam_domtbl(
    domtbl_path: str | Path,
    known_protein_ids: set[str],
    domtbl_type: DomtblType = "auto",
    max_ievalue: float = 1e-5,
    min_domain_score: float = 0.0,
    max_overlap_fraction: float = 0.5,
) -> dict[str, list[PfamDomainHit]]:
    """Parse HMMER3 ``hmmsearch`` or ``hmmscan`` ``--domtblout`` output."""
    path = Path(domtbl_path)
    resolved_type: Literal["hmmsearch", "hmmscan"]

    if domtbl_type == "auto":
        preview: list[str] = []
        with _open_text(path) as fh:
            for line in fh:
                preview.append(line.strip())
                if len(preview) >= 200:
                    break
        resolved_type = _detect_domtbl_type(preview, known_protein_ids)
    else:
        resolved_type = domtbl_type

    raw_by_protein: dict[str, list[PfamDomainHit]] = defaultdict(list)

    with _open_text(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split()
            if len(fields) < 22:
                continue

            if resolved_type == "hmmsearch":
                protein_id = fields[0]
                pfam_name = fields[3]
                pfam_acc = _normalize_pfam_acc(fields[4]) or pfam_name
            else:
                pfam_name = fields[0]
                pfam_acc = _normalize_pfam_acc(fields[1]) or pfam_name
                protein_id = fields[3]

            try:
                ievalue = float(fields[12])
                dom_score = float(fields[13])
                env_from = int(fields[19])
                env_to = int(fields[20])
            except ValueError:
                continue

            if ievalue > max_ievalue or dom_score < min_domain_score:
                continue

            raw_by_protein[protein_id].append(
                PfamDomainHit(
                    protein_id=protein_id,
                    pfam_acc=pfam_acc,
                    pfam_name=pfam_name,
                    ievalue=ievalue,
                    domain_score=dom_score,
                    env_from=min(env_from, env_to),
                    env_to=max(env_from, env_to),
                )
            )

    if max_overlap_fraction <= 0.0 or max_overlap_fraction > 1.0:
        return {
            pid: sorted(hits, key=lambda h: (h.env_from, h.env_to, h.pfam_acc))
            for pid, hits in raw_by_protein.items()
        }

    return {
        pid: _resolve_overlapping_domains(hits, max_overlap_fraction=max_overlap_fraction)
        for pid, hits in raw_by_protein.items()
    }


def _format_domain_architecture(domains: Sequence[PfamDomainHit]) -> str:
    """Format N-to-C ordered domain architecture collapsing consecutive repeats."""
    if not domains:
        return ""
    runs: list[tuple[str, int]] = []
    for dom in domains:
        label = dom.pfam_name or dom.pfam_acc
        if runs and runs[-1][0] == label:
            runs[-1] = (label, runs[-1][1] + 1)
        else:
            runs.append((label, 1))
    return "-".join(f"{name}({cnt})" if cnt > 1 else name for name, cnt in runs)


# ---------------------------------------------------------------------------
# Layer 4: Independent topology parsers (TMbed & DeepSig)
# ---------------------------------------------------------------------------


def _count_runs(labels: str, chars: set[str], min_len: int) -> int:
    """Count contiguous topology segments belonging to ``chars`` of length >= ``min_len``."""
    count = 0
    run_len = 0
    for ch in labels:
        if ch in chars:
            run_len += 1
        else:
            if run_len >= min_len:
                count += 1
            run_len = 0
    if run_len >= min_len:
        count += 1
    return count


def _iter_tmbed_entries(path: Path) -> Iterator[tuple[str, str]]:
    """Yield ``(protein_id, topology_string)`` from TMbed 3-line FASTA-like output."""
    with _open_text(path) as fh:
        lines = [line.strip() for line in fh if line.strip()]

    idx = 0
    n = len(lines)
    while idx < n:
        line = lines[idx]
        if not line.startswith(">"):
            idx += 1
            continue
        protein_id = line[1:].strip().split()[0]
        # Standard TMbed output is 3 lines per record: >id, sequence, prediction.
        # Also tolerate wrapped sequence/prediction blocks by splitting the body in half.
        idx += 1
        body: list[str] = []
        while idx < n and not lines[idx].startswith(">"):
            body.append(lines[idx])
            idx += 1
        if len(body) >= 2:
            if len(body) == 2:
                topo = body[1]
            else:
                joined = "".join(body)
                half = len(joined) // 2
                topo = joined[half:]
            yield protein_id, topo


def parse_tmbed(
    tmbed_path: str | Path,
    min_sp_len: int = 5,
    min_helix_len: int = 5,
    min_beta_len: int = 3,
) -> dict[str, TopologyPrediction]:
    """Parse ``tmbed`` per-residue topology predictions (``S``, ``H/h``, ``B/b``, ``.``)."""
    path = Path(tmbed_path)
    preds: dict[str, TopologyPrediction] = {}
    for protein_id, topo in _iter_tmbed_entries(path):
        has_sp = _count_runs(topo, {"S", "s"}, min_len=min_sp_len) > 0
        tm_helix = _count_runs(topo, {"H", "h"}, min_len=min_helix_len)
        tm_beta = _count_runs(topo, {"B", "b"}, min_len=min_beta_len)
        preds[protein_id] = TopologyPrediction(
            has_signal_peptide=has_sp,
            tm_helix_count=tm_helix,
            tm_beta_count=tm_beta,
        )
    return preds


def parse_deepsig(deepsig_path: str | Path) -> dict[str, TopologyPrediction]:
    """Parse ``deepsig`` tabular/GFF-like output into per-protein SP/TM predictions."""
    path = Path(deepsig_path)
    sp_map: dict[str, bool] = {}
    tm_map: dict[str, int] = defaultdict(int)
    seen_ids: set[str] = set()

    with _open_text(path) as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 3:
                continue
            # Skip optional header row
            if fields[0].lower() in {"id", "seqid", "protein_id"} and fields[2].lower() in {
                "feature",
                "type",
            }:
                continue
            protein_id = fields[0].strip().split()[0]
            feature = fields[2].strip().lower()
            seen_ids.add(protein_id)

            if "signal" in feature:
                sp_map[protein_id] = True
            elif "transmembrane" in feature or feature in {"tm", "tm_helix", "tmhelix"}:
                tm_map[protein_id] += 1

    preds: dict[str, TopologyPrediction] = {}
    for pid in seen_ids:
        preds[pid] = TopologyPrediction(
            has_signal_peptide=sp_map.get(pid, False),
            tm_helix_count=tm_map.get(pid, 0),
            tm_beta_count=0,
        )
    return preds


def _reconcile_topology(
    tmbed_pred: TopologyPrediction | None,
    deepsig_pred: TopologyPrediction | None,
) -> tuple[str, int, int, str, str]:
    """Combine TMbed (SP + TM) and DeepSig (SP-only in GFF3) without hiding disagreement.

    Returns ``(signal_peptide_str, tm_helix_count, tm_beta_count, agreement, topology_class)``.
    Because DeepSig GFF3 reports Signal Peptide predictions only (not general
    transmembrane helices), agreement reflects Signal Peptide concordance
    (``SP_Agree`` / ``SP_Disagree`` / ``Single_Tool_TMbed`` /
    ``Single_Tool_DeepSig_SP_Only`` / ``Not_Evaluated``), and when DeepSig is
    the sole tool and detects no SP, ``topology_class`` is ``No_SP_TM_Unknown``
    (never ``Intracellular``).
    """
    if tmbed_pred is None and deepsig_pred is None:
        return "Unknown", 0, 0, "Not_Evaluated", "Unknown"

    if tmbed_pred is not None and deepsig_pred is None:
        sp = tmbed_pred.has_signal_peptide
        tm_h = tmbed_pred.tm_helix_count
        tm_b = tmbed_pred.tm_beta_count
        has_tm = (tm_h + tm_b) > 0
        topo_cls = _classify_topology_state(sp, has_tm)
        return ("Yes" if sp else "No"), tm_h, tm_b, "Single_Tool_TMbed", topo_cls

    if tmbed_pred is None and deepsig_pred is not None:
        sp = deepsig_pred.has_signal_peptide
        tm_h = deepsig_pred.tm_helix_count
        if sp:
            topo_cls = "Secreted_TM" if tm_h > 0 else "Secreted"
        else:
            topo_cls = "Transmembrane" if tm_h > 0 else "No_SP_TM_Unknown"
        return ("Yes" if sp else "No"), tm_h, 0, "Single_Tool_DeepSig_SP_Only", topo_cls

    # Both predictors evaluated this protein: TMbed supplies TM counts;
    # compare Signal Peptide predictions between TMbed and DeepSig.
    assert tmbed_pred is not None and deepsig_pred is not None
    tm_h = tmbed_pred.tm_helix_count
    tm_b = tmbed_pred.tm_beta_count
    sp_agree = tmbed_pred.has_signal_peptide == deepsig_pred.has_signal_peptide

    if not sp_agree:
        return "Ambiguous", tm_h, tm_b, "SP_Disagree", "Ambiguous"

    sp = tmbed_pred.has_signal_peptide
    has_tm = (tm_h + tm_b) > 0
    topo_cls = _classify_topology_state(sp, has_tm)
    return ("Yes" if sp else "No"), tm_h, tm_b, "SP_Agree", topo_cls


def _classify_topology_state(has_sp: bool, has_tm: bool) -> str:
    if has_sp and has_tm:
        return "Secreted_TM"
    if has_sp:
        return "Secreted"
    if has_tm:
        return "Transmembrane"
    return "Intracellular"


# ---------------------------------------------------------------------------
# Pfam architectural classification & non-circular Evidence Tier assignment
# ---------------------------------------------------------------------------


def _classify_pfam_architecture(
    domains: Sequence[PfamDomainHit],
    pfam_evaluated: bool,
    sarcomeric_repeat_threshold: int = 5,
) -> tuple[int, int, bool, bool, str]:
    """Classify Pfam domain architecture strictly from domains (100% domain-only, no topology)."""
    if not pfam_evaluated:
        return 0, 0, False, False, "Not_Evaluated"

    if not domains:
        return 0, 0, False, False, "No_Pfam_Hit"

    accs = {d.pfam_acc for d in domains}
    fniii_count = sum(1 for d in domains if d.pfam_acc in FNIII_PFAMS)
    ig_count = sum(1 for d in domains if d.pfam_acc in IG_PFAMS)
    fniii_ig_total = fniii_count + ig_count

    kinase_flag = bool(accs & KINASE_PFAMS)
    phosphatase_flag = bool(accs & PHOSPHATASE_PFAMS)
    sarcomeric_marker = bool(accs & SARCOMERIC_MARKER_PFAMS)

    sarcomeric_repeat_flag = (
        fniii_ig_total >= sarcomeric_repeat_threshold
        or (fniii_ig_total >= 1 and sarcomeric_marker)
    )

    if fniii_ig_total >= 1 and (kinase_flag or phosphatase_flag):
        pfam_class = "FNIII_Ig_Kinase_Phosphatase"
    elif fniii_ig_total >= 1 and sarcomeric_marker:
        pfam_class = "Sarcomeric_FNIII_Ig"
    elif fniii_ig_total >= sarcomeric_repeat_threshold:
        pfam_class = "High_Repeat_FNIII_Ig"
    elif accs & CANONICAL_ADHESION_ECM_PFAMS:
        pfam_class = "Canonical_Adhesion_ECM"
    elif accs & INTRACELLULAR_PLAQUE_PFAMS:
        pfam_class = "Intracellular_Plaque_Cytoskeletal"
    else:
        pfam_class = "Other_Non_Adhesion_Pfam"

    return fniii_count, ig_count, kinase_flag, sarcomeric_repeat_flag, pfam_class


def _assign_evidence_tier(
    model_completeness: str,
    has_legacy_homology: bool,
    adhesion_pfam_class: str,
    topology_class: str,
) -> str:
    """Assign explicit non-circular evidence tier from orthogonal Pfam + topology + completeness + homology."""
    is_surface_or_secreted = topology_class in {"Secreted", "Transmembrane", "Secreted_TM"}
    is_topo_ambiguous_or_unknown = topology_class in {
        "Ambiguous",
        "Unknown",
        "No_SP_TM_Unknown",
    }
    is_incomplete = model_completeness in {"Partial_NoStart", "Internal_Stop"}

    if adhesion_pfam_class in {"FNIII_Ig_Kinase_Phosphatase", "Sarcomeric_FNIII_Ig"}:
        return "Tier2_Sarcomeric_Signaling_FNIII_Ig"

    if adhesion_pfam_class == "High_Repeat_FNIII_Ig":
        if is_surface_or_secreted:
            if model_completeness == "Internal_Stop":
                return "Ambiguous_Incomplete"
            return "Tier1_Surface_Secreted_Adhesin"
        if is_topo_ambiguous_or_unknown or is_incomplete:
            return "Ambiguous_Incomplete"
        return "Tier2_Sarcomeric_Signaling_FNIII_Ig"

    if adhesion_pfam_class == "Canonical_Adhesion_ECM":
        if is_surface_or_secreted:
            if model_completeness == "Internal_Stop":
                return "Ambiguous_Incomplete"
            return "Tier1_Surface_Secreted_Adhesin"
        if is_topo_ambiguous_or_unknown or is_incomplete:
            return "Ambiguous_Incomplete"
        return "Tier2_Intracellular_Adhesome_Linker"

    if adhesion_pfam_class == "Intracellular_Plaque_Cytoskeletal":
        if model_completeness == "Internal_Stop":
            return "Ambiguous_Incomplete"
        return "Tier2_Intracellular_Adhesome_Linker"

    if has_legacy_homology:
        if model_completeness == "Internal_Stop" or topology_class == "Ambiguous":
            return "Ambiguous_Incomplete"
        return "Tier3_Homology_Only_Unconfirmed"

    return "Non_Adhesin"


# ---------------------------------------------------------------------------
# Main deconvolution pipeline
# ---------------------------------------------------------------------------


def deconvolve_adhesome(
    proteome_fasta: str | Path,
    hits_path: str | Path | None = None,
    pfam_domtbl: str | Path | None = None,
    domtbl_type: DomtblType = "auto",
    tmbed_path: str | Path | None = None,
    deepsig_path: str | Path | None = None,
    families: Sequence[str] = PROTEIN_FAMILIES,
    min_align_length: int = DEFAULT_MIN_ALIGN_LENGTH,
    max_evalue: float = DEFAULT_MAX_EVALUE,
    min_identity_percent: float = DEFAULT_MIN_IDENTITY_PERCENT,
    match_mode: MatchMode = DEFAULT_MATCH_MODE,  # type: ignore[assignment]
    min_qcovhsp: float | None = DEFAULT_MIN_QCOVHSP,
    min_scovhsp: float | None = DEFAULT_MIN_SCOVHSP,
    pfam_max_ievalue: float = 1e-5,
    pfam_min_score: float = 0.0,
    pfam_max_overlap: float = 0.5,
    sarcomeric_repeat_threshold: int = 5,
    output_dir: str | Path | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Run Phase B1 multi-layer deconvolution across the full WBPS18 proteome.

    Returns ``(catalog_df, summary_df)``. When ``output_dir`` is provided, writes
    ``adhesome_gene_catalog.csv`` and ``deconvolution_summary.csv``.
    """
    models = parse_proteome_fasta(proteome_fasta)
    known_protein_ids = {m.protein_id for m in models}
    gene_to_proteins: dict[str, list[str]] = defaultdict(list)
    for model in models:
        gene_to_proteins[model.gene_id].append(model.protein_id)

    homology_map: dict[str, _HomologyAccumulator] = {}
    if hits_path is not None:
        homology_map = collect_homology_layer(
            hits_path=hits_path,
            known_protein_ids=known_protein_ids,
            gene_to_proteins=gene_to_proteins,
            families=families,
            min_align_length=min_align_length,
            max_evalue=max_evalue,
            min_identity_percent=min_identity_percent,
            match_mode=match_mode,
            min_qcovhsp=min_qcovhsp,
            min_scovhsp=min_scovhsp,
        )

    pfam_evaluated = pfam_domtbl is not None
    pfam_map: dict[str, list[PfamDomainHit]] = {}
    if pfam_domtbl is not None:
        pfam_map = parse_pfam_domtbl(
            domtbl_path=pfam_domtbl,
            known_protein_ids=known_protein_ids,
            domtbl_type=domtbl_type,
            max_ievalue=pfam_max_ievalue,
            min_domain_score=pfam_min_score,
            max_overlap_fraction=pfam_max_overlap,
        )

    tmbed_map: dict[str, TopologyPrediction] = (
        parse_tmbed(tmbed_path) if tmbed_path is not None else {}
    )
    deepsig_map: dict[str, TopologyPrediction] = (
        parse_deepsig(deepsig_path) if deepsig_path is not None else {}
    )

    catalog_rows: list[dict[str, object]] = []
    family_protein_sets: dict[str, list[dict[str, object]]] = {fam: [] for fam in families}
    family_hsp_by_protein: dict[str, dict[str, int]] = {}

    for model in models:
        hom = homology_map.get(model.protein_id)
        if hom is not None:
            ordered_fams = [f for f in families if f in hom.matched_families]
            best_hit_id = hom.best_hit_id
            best_hit_def = hom.best_hit_def
            best_bitscore = hom.best_bitscore
            best_evalue = hom.best_evalue
            best_identity = hom.best_identity
            hsp_count = hom.hsp_count
            unique_adhesome_hsps = hom.unique_adhesome_hsps
            ordered_fam_hsps = {
                f: hom.family_hsp_counts[f]
                for f in ordered_fams
                if hom.family_hsp_counts.get(f, 0) > 0
            }
        else:
            ordered_fams = []
            best_hit_id = ""
            best_hit_def = ""
            best_bitscore = np.nan
            best_evalue = np.nan
            best_identity = np.nan
            hsp_count = 0
            unique_adhesome_hsps = 0
            ordered_fam_hsps = {}

        family_hsp_by_protein[model.protein_id] = ordered_fam_hsps

        sp_str, tm_h, tm_b, topo_agree, topo_class = _reconcile_topology(
            tmbed_map.get(model.protein_id),
            deepsig_map.get(model.protein_id),
        )

        domains = pfam_map.get(model.protein_id, [])
        fniii_cnt, ig_cnt, kinase_flag, sarcomeric_flag, pfam_class = (
            _classify_pfam_architecture(
                domains=domains,
                pfam_evaluated=pfam_evaluated,
                sarcomeric_repeat_threshold=sarcomeric_repeat_threshold,
            )
        )

        pfam_accs = ";".join(sorted({d.pfam_acc for d in domains}))
        pfam_names = ";".join(sorted({d.pfam_name for d in domains}))
        dom_arch = _format_domain_architecture(domains)

        tier = _assign_evidence_tier(
            model_completeness=model.model_completeness,
            has_legacy_homology=bool(ordered_fams),
            adhesion_pfam_class=pfam_class,
            topology_class=topo_class,
        )

        row: dict[str, object] = {
            "Protein_ID": model.protein_id,
            "Gene_ID": model.gene_id,
            "Protein_Length_aa": model.length_aa,
            "Has_Start_Met": model.has_start_met,
            "Has_Internal_Stop": model.has_internal_stop,
            "Model_Completeness": model.model_completeness,
            "Best_Hit_ID": best_hit_id,
            "Best_Hit_Def": best_hit_def,
            "Best_BitScore": best_bitscore,
            "Best_EValue": best_evalue,
            "Best_Identity": best_identity,
            "Legacy_Regex_Families": ";".join(ordered_fams),
            "Homology_HSP_Count": hsp_count,
            "Unique_Adhesome_HSPs": unique_adhesome_hsps,
            "Family_HSP_Counts_JSON": json.dumps(ordered_fam_hsps, sort_keys=True),
            "Pfam_Accessions": pfam_accs,
            "Pfam_Names": pfam_names,
            "Domain_Architecture": dom_arch,
            "FNIII_Count": fniii_cnt,
            "Ig_Count": ig_cnt,
            "Kinase_Domain_Flag": kinase_flag,
            "Sarcomeric_Repeat_Flag": sarcomeric_flag,
            "Adhesion_Pfam_Class": pfam_class,
            "Signal_Peptide": sp_str,
            "TM_Helix_Count": tm_h,
            "TM_Beta_Count": tm_b,
            "Topology_Agreement": topo_agree,
            "Topology_Class": topo_class,
            "Evidence_Tier": tier,
        }
        catalog_rows.append(row)

        for fam in ordered_fams:
            family_protein_sets[fam].append(row)

    catalog_df = pd.DataFrame(catalog_rows, columns=CATALOG_COLUMNS)

    def _summarize_rows(
        category_type: str,
        category_name: str,
        rows: Sequence[dict[str, object]],
        target_family: str | None = None,
    ) -> dict[str, object]:
        total = len(rows)
        unique_genes = len({str(r["Gene_ID"]) for r in rows})
        tier_counts = {tier_name: 0 for tier_name in EVIDENCE_TIERS}
        family_hsps = 0
        for r in rows:
            tier_counts[str(r["Evidence_Tier"])] += 1
            if target_family is not None:
                pid = str(r["Protein_ID"])
                family_hsps += family_hsp_by_protein.get(pid, {}).get(target_family, 0)
            else:
                family_hsps += int(r["Unique_Adhesome_HSPs"])
        t1 = tier_counts["Tier1_Surface_Secreted_Adhesin"]
        sarc = tier_counts["Tier2_Sarcomeric_Signaling_FNIII_Ig"]
        return {
            "Category_Type": category_type,
            "Category_Name": category_name,
            "Total_Proteins": total,
            "Unique_Genes": unique_genes,
            "Tier1_Surface_Secreted_Adhesin": t1,
            "Tier2_Intracellular_Adhesome_Linker": tier_counts[
                "Tier2_Intracellular_Adhesome_Linker"
            ],
            "Tier2_Sarcomeric_Signaling_FNIII_Ig": sarc,
            "Tier3_Homology_Only_Unconfirmed": tier_counts["Tier3_Homology_Only_Unconfirmed"],
            "Ambiguous_Incomplete": tier_counts["Ambiguous_Incomplete"],
            "Non_Adhesin": tier_counts["Non_Adhesin"],
            "Pct_Tier1_Surface_Secreted": round((t1 / total) * 100.0, 2) if total > 0 else 0.0,
            "Pct_Sarcomeric_Signaling_FNIII_Ig": (
                round((sarc / total) * 100.0, 2) if total > 0 else 0.0
            ),
            "Total_Family_HSPs": family_hsps,
        }

    summary_rows: list[dict[str, object]] = [
        _summarize_rows("Overall_Proteome", "All_WBPS18_Proteins", catalog_rows),
        _summarize_rows(
            "Overall_Homology_Positive",
            "Any_Legacy_Regex_Family",
            [r for r in catalog_rows if str(r["Legacy_Regex_Families"])],
        ),
    ]

    family_summaries = [
        _summarize_rows("Legacy_Family", fam, family_protein_sets[fam], target_family=fam)
        for fam in families
    ]
    family_summaries.sort(
        key=lambda r: (
            -int(r["Total_Proteins"]),
            -int(r["Total_Family_HSPs"]),
            str(r["Category_Name"]),
        )
    )
    summary_rows.extend(family_summaries)

    summary_df = pd.DataFrame(summary_rows, columns=SUMMARY_COLUMNS)

    if output_dir is not None:
        out_path = Path(output_dir)
        out_path.mkdir(parents=True, exist_ok=True)
        catalog_df.to_csv(out_path / "adhesome_gene_catalog.csv", index=False)
        summary_df.to_csv(out_path / "deconvolution_summary.csv", index=False)

    return catalog_df, summary_df


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def build_parser() -> argparse.ArgumentParser:
    """Create CLI argument parser for Phase B1 adhesome deconvolution."""
    parser = argparse.ArgumentParser(
        description=(
            "Phase B1: Deconvolve WBPS18 adhesome candidates across independent "
            "completeness, homology, Pfam domain architecture, and surface/secretory "
            "topology layers."
        )
    )
    parser.add_argument(
        "--proteome-fasta",
        required=True,
        help="Path to complete WBPS18 protein FASTA (.fa or .fa.gz).",
    )
    parser.add_argument(
        "--hits",
        default=None,
        help="Optional homology output (BLAST XML -outfmt 5 or MMseqs2 TSV).",
    )
    parser.add_argument(
        "--pfam-domtbl",
        default=None,
        help="Optional HMMER3 hmmsearch/hmmscan --domtblout file (.txt or .gz).",
    )
    parser.add_argument(
        "--domtbl-type",
        choices=("auto", "hmmsearch", "hmmscan"),
        default="auto",
        help="HMMER3 domtblout orientation (default: auto).",
    )
    parser.add_argument(
        "--tmbed",
        default=None,
        help="Optional tmbed 3-line FASTA-like topology prediction output.",
    )
    parser.add_argument(
        "--deepsig",
        default=None,
        help="Optional deepsig TSV/GFF-like signal peptide & TM prediction output.",
    )
    parser.add_argument(
        "-o",
        "--output-dir",
        default="data/analysis/deconvolution",
        help="Output directory for adhesome_gene_catalog.csv and deconvolution_summary.csv.",
    )
    parser.add_argument(
        "--profile",
        choices=("genome", "transcriptome", "transcriptome_strict_70"),
        default=None,
        help=(
            "Optional HSP threshold profile for --hits: 'genome' (no qcov/scov cutoff), "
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
        help=f"Minimum HSP percent identity %%, >= (default: {DEFAULT_MIN_IDENTITY_PERCENT}).",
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
        help=f"Legacy protein family regex matching mode (default: {DEFAULT_MATCH_MODE}).",
    )
    parser.add_argument(
        "--pfam-max-ievalue",
        type=float,
        default=1e-5,
        help="Maximum Pfam independent domain E-value (i-Evalue, default: 1e-5).",
    )
    parser.add_argument(
        "--pfam-min-score",
        type=float,
        default=0.0,
        help="Minimum Pfam domain bitscore (default: 0.0).",
    )
    parser.add_argument(
        "--pfam-max-overlap",
        type=float,
        default=0.5,
        help=(
            "Maximum fractional envelope overlap allowed between distinct Pfam "
            "domains on the same protein before best-scoring deduplication (default: 0.5)."
        ),
    )
    parser.add_argument(
        "--sarcomeric-repeat-threshold",
        type=int,
        default=5,
        help=(
            "Minimum intracellular FNIII+Ig repeat count to flag putative sarcomeric "
            "repeat proteins (default: 5)."
        ),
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

    catalog_df, summary_df = deconvolve_adhesome(
        proteome_fasta=args.proteome_fasta,
        hits_path=args.hits,
        pfam_domtbl=args.pfam_domtbl,
        domtbl_type=args.domtbl_type,
        tmbed_path=args.tmbed,
        deepsig_path=args.deepsig,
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
        pfam_max_ievalue=args.pfam_max_ievalue,
        pfam_min_score=args.pfam_min_score,
        pfam_max_overlap=args.pfam_max_overlap,
        sarcomeric_repeat_threshold=args.sarcomeric_repeat_threshold,
        output_dir=args.output_dir,
    )

    print(
        f"\nDeconvolved {len(catalog_df)} WBPS18 proteins "
        f"({catalog_df['Gene_ID'].nunique()} unique genes) -> {args.output_dir}"
    )
    print()
    print(summary_df.head(15).to_string(index=False))
    print()


if __name__ == "__main__":
    main()
