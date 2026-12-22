"""Central configuration and default parameters for the T. solium adhesome pipeline.

Provides scientifically validated, query-type-aware HSP filtering profiles:
- ``genome`` profile (default for multi-kb unspliced eukaryotic scaffolds/contigs):
  E-value <= 1e-10, identity >= 30%, alignment length >= 50 aa, with single-HSP
  qcovhsp/scovhsp cutoffs disabled (because exons on multi-kb scaffolds span <5%
  of the scaffold and introns split multi-exon genes across separate HSPs).
- ``transcriptome`` profile (default for spliced CDS/mRNA transcripts):
  E-value <= 1e-10, identity >= 30%, alignment length >= 50 aa, with coverage
  reported diagnostically rather than hard-filtering out multi-domain adhesins
  (e.g., giant fibronectins/cadherins/laminins where a single conserved domain
  covers <70% of the full reference protein).
- ``transcriptome_strict_70`` profile (sensitivity analysis only):
  E-value <= 1e-10, identity >= 30%, alignment length >= 50 aa, qcovhsp >= 70%,
  scovhsp >= 70%.

All thresholds, engine parameters (``blast``, ``mmseqs``), and family matching
modes remain overridable via CLI flags or ``config/parameters.json``.
"""

from __future__ import annotations

import json
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal

FilterProfile = Literal["genome", "transcriptome", "transcriptome_strict_70"]

# Canonical 25 adhesion-related protein families (Table 2; corrects "Plekstrin" -> "Pleckstrin")
PROTEIN_FAMILIES: tuple[str, ...] = (
    "Adhesin",
    "Cadherin",
    "Catenin",
    "Collagen",
    "Fibronectin",
    "Alpha catulin",
    "Adhesion",
    "Claudin",
    "GAIN domain",
    "Immunoglobulin",
    "Integrin",
    "Intercellular adhesion molecule",
    "Invasin",
    "Laminin",
    "Lectin",
    "Pleckstrin Homology Domain",
    "Selectin",
    "Triple Helix Repeat",
    "Vimentin",
    "Protocadherin",
    "Dystrophin",
    "Cell-cell adhesion",
    "Bacteria adhesin",
    "Aggrecan",
    "Adhesion GPCr",
)

# Standardized core HSP filtering thresholds (Landa et al., 2025)
DEFAULT_MIN_ALIGN_LENGTH: int = 50           # >= 50 aa
DEFAULT_MAX_EVALUE: float = 1e-10            # <= 1e-10
DEFAULT_MIN_IDENTITY_PERCENT: float = 30.0   # >= 30%

# Coverage cutoffs: disabled by default for genome and transcriptome profiles
# (reported diagnostically); 70% retained exclusively under transcriptome_strict_70
# for sensitivity analysis.
DEFAULT_MIN_QCOVHSP: float | None = None
DEFAULT_MIN_SCOVHSP: float | None = None
TRANSCRIPTOME_MIN_QCOVHSP: float | None = None
TRANSCRIPTOME_MIN_SCOVHSP: float | None = None
TRANSCRIPTOME_STRICT_70_MIN_QCOVHSP: float = 70.0
TRANSCRIPTOME_STRICT_70_MIN_SCOVHSP: float = 70.0

# Unified default family matching mode (whole-word with optional plural 's')
DEFAULT_MATCH_MODE: str = "word_plural"

# Best-HSP selection defaults
DEFAULT_SELECTION_MODE: str = "bitscore"     # highest bitscore, tie-break by evalue & align_len
DEFAULT_BEST_HSP_GROUP_BY: str = "query_family"

# Genomic locus clustering defaults
DEFAULT_LOCUS_MERGE_DISTANCE: int = 0
DEFAULT_LOCUS_STRAND_SPECIFIC: bool = True

# Default genomic windowing parameters (0 / None = no upper position truncation)
DEFAULT_WINDOW_SIZE: int = 2000
DEFAULT_GENOME_POSITION_LIMIT: int | None = None
DEFAULT_MULTIFASTA_FAMILIES: tuple[str, ...] = ("Fibronectin",)
DEFAULT_SEQUENCE_SOURCE: str = "query"

# Default search engine configuration values
DEFAULT_MMSEQS_FORMAT_OUTPUT: str = (
    "query,target,nident,alnlen,evalue,qstart,qend,tstart,tend,bits,"
    "qlen,tlen,qheader,theader,qaln,taln"
)

# Repository root helper
REPO_ROOT: Path = Path(__file__).resolve().parent.parent
DEFAULT_CONFIG_PATH: Path = REPO_ROOT / "config" / "parameters.json"


@dataclass(frozen=True)
class BlastConfig:
    """NCBI BLASTX execution parameters loaded from config/parameters.json."""

    outfmt: int = 5
    num_threads: int = 7
    dbtype: str = "prot"
    max_target_seqs: int | None = None


@dataclass(frozen=True)
class MmseqsConfig:
    """MMseqs2-GPU execution parameters loaded from config/parameters.json."""

    gpu: int = 1
    search_type: int = 2
    translation_mode: int = 0
    alt_ali: int = 0
    format_mode: int = 4
    format_output: str = DEFAULT_MMSEQS_FORMAT_OUTPUT
    evalue: float = 0.001
    max_seqs: int = 300
    threads: int = 8
    padded_db: bool = True


@dataclass(frozen=True)
class FilterThresholds:
    """HSP quality-control thresholds for a specific query profile."""

    min_align_length: int = DEFAULT_MIN_ALIGN_LENGTH
    max_evalue: float = DEFAULT_MAX_EVALUE
    min_identity_percent: float = DEFAULT_MIN_IDENTITY_PERCENT
    min_qcovhsp: float | None = DEFAULT_MIN_QCOVHSP
    min_scovhsp: float | None = DEFAULT_MIN_SCOVHSP


DEFAULT_GENOME_THRESHOLDS = FilterThresholds(
    min_align_length=DEFAULT_MIN_ALIGN_LENGTH,
    max_evalue=DEFAULT_MAX_EVALUE,
    min_identity_percent=DEFAULT_MIN_IDENTITY_PERCENT,
    min_qcovhsp=None,
    min_scovhsp=None,
)

DEFAULT_TRANSCRIPTOME_THRESHOLDS = FilterThresholds(
    min_align_length=DEFAULT_MIN_ALIGN_LENGTH,
    max_evalue=DEFAULT_MAX_EVALUE,
    min_identity_percent=DEFAULT_MIN_IDENTITY_PERCENT,
    min_qcovhsp=TRANSCRIPTOME_MIN_QCOVHSP,
    min_scovhsp=TRANSCRIPTOME_MIN_SCOVHSP,
)

DEFAULT_TRANSCRIPTOME_STRICT_70_THRESHOLDS = FilterThresholds(
    min_align_length=DEFAULT_MIN_ALIGN_LENGTH,
    max_evalue=DEFAULT_MAX_EVALUE,
    min_identity_percent=DEFAULT_MIN_IDENTITY_PERCENT,
    min_qcovhsp=TRANSCRIPTOME_STRICT_70_MIN_QCOVHSP,
    min_scovhsp=TRANSCRIPTOME_STRICT_70_MIN_SCOVHSP,
)


def _optional_float(value: object) -> float | None:
    if value is None:
        return None
    fval = float(value)
    return fval if fval > 0.0 else None


def _optional_positive_int(value: object) -> int | None:
    if value is None:
        return None
    ival = int(value)
    return ival if ival > 0 else None


@dataclass(frozen=True)
class PipelineConfig:
    """Immutable parameter container for BLAST/MMseqs2 parsing and downstream analysis."""

    blast: BlastConfig = field(default_factory=BlastConfig)
    mmseqs: MmseqsConfig = field(default_factory=MmseqsConfig)
    min_align_length: int = DEFAULT_MIN_ALIGN_LENGTH
    max_evalue: float = DEFAULT_MAX_EVALUE
    min_identity_percent: float = DEFAULT_MIN_IDENTITY_PERCENT
    min_qcovhsp: float | None = DEFAULT_MIN_QCOVHSP
    min_scovhsp: float | None = DEFAULT_MIN_SCOVHSP
    genome_thresholds: FilterThresholds = DEFAULT_GENOME_THRESHOLDS
    transcriptome_thresholds: FilterThresholds = DEFAULT_TRANSCRIPTOME_THRESHOLDS
    transcriptome_strict_70_thresholds: FilterThresholds = (
        DEFAULT_TRANSCRIPTOME_STRICT_70_THRESHOLDS
    )
    default_match_mode: str = DEFAULT_MATCH_MODE
    selection_mode: str = DEFAULT_SELECTION_MODE
    best_hsp_group_by: str = DEFAULT_BEST_HSP_GROUP_BY
    locus_merge_distance: int = DEFAULT_LOCUS_MERGE_DISTANCE
    locus_strand_specific: bool = DEFAULT_LOCUS_STRAND_SPECIFIC
    window_size: int = DEFAULT_WINDOW_SIZE
    genome_position_limit: int | None = DEFAULT_GENOME_POSITION_LIMIT
    default_multifasta_families: tuple[str, ...] = field(
        default_factory=lambda: DEFAULT_MULTIFASTA_FAMILIES
    )
    sequence_source: str = DEFAULT_SEQUENCE_SOURCE
    group_windows_by_query: bool = True
    protein_families: tuple[str, ...] = field(default_factory=lambda: PROTEIN_FAMILIES)

    def thresholds_for_profile(self, profile: FilterProfile | None) -> FilterThresholds:
        """Return thresholds for ``genome``, ``transcriptome``, or ``transcriptome_strict_70``."""
        if profile is None:
            return FilterThresholds(
                min_align_length=self.min_align_length,
                max_evalue=self.max_evalue,
                min_identity_percent=self.min_identity_percent,
                min_qcovhsp=self.min_qcovhsp,
                min_scovhsp=self.min_scovhsp,
            )
        if profile == "genome":
            return self.genome_thresholds
        if profile == "transcriptome":
            return self.transcriptome_thresholds
        if profile == "transcriptome_strict_70":
            return self.transcriptome_strict_70_thresholds
        raise ValueError(
            f"Unsupported profile '{profile}'. "
            "Choose 'genome', 'transcriptome', or 'transcriptome_strict_70'."
        )


def _parse_thresholds(raw: dict[str, object], fallback: FilterThresholds) -> FilterThresholds:
    raw_qcov = raw["min_qcovhsp"] if "min_qcovhsp" in raw else fallback.min_qcovhsp
    raw_scov = raw["min_scovhsp"] if "min_scovhsp" in raw else fallback.min_scovhsp
    return FilterThresholds(
        min_align_length=int(raw.get("min_align_length", fallback.min_align_length)),
        max_evalue=float(raw.get("max_evalue", fallback.max_evalue)),
        min_identity_percent=float(
            raw.get("min_identity_percent", fallback.min_identity_percent)
        ),
        min_qcovhsp=_optional_float(raw_qcov),
        min_scovhsp=_optional_float(raw_scov),
    )


def _parse_blast_config(raw: dict[str, object]) -> BlastConfig:
    return BlastConfig(
        outfmt=int(raw.get("outfmt", 5)),
        num_threads=int(raw.get("num_threads", 7)),
        dbtype=str(raw.get("dbtype", "prot")),
        max_target_seqs=_optional_positive_int(raw.get("max_target_seqs")),
    )


def _parse_mmseqs_config(raw: dict[str, object]) -> MmseqsConfig:
    return MmseqsConfig(
        gpu=int(raw.get("gpu", 1)),
        search_type=int(raw.get("search_type", 2)),
        translation_mode=int(raw.get("translation_mode", 0)),
        alt_ali=int(raw.get("alt_ali", 0)),
        format_mode=int(raw.get("format_mode", 4)),
        format_output=str(raw.get("format_output", DEFAULT_MMSEQS_FORMAT_OUTPUT)),
        evalue=float(raw.get("evalue", 0.001)),
        max_seqs=int(raw.get("max_seqs", 300)),
        threads=int(raw.get("threads", 8)),
        padded_db=bool(raw.get("padded_db", True)),
    )


def load_config(config_path: str | Path | None = None) -> PipelineConfig:
    """Load pipeline parameters from a JSON config file, or return defaults."""
    if config_path is None:
        return PipelineConfig()

    path = Path(config_path)
    with path.open("r", encoding="utf-8") as fh:
        raw = json.load(fh)

    blast_cfg = _parse_blast_config(raw.get("blast", {}))
    mmseqs_cfg = _parse_mmseqs_config(raw.get("mmseqs", {}))
    hsp_cfg = raw.get("hsp_filter", {})
    profiles_cfg = raw.get("profiles", {})
    match_cfg = raw.get("matching", {})
    best_cfg = raw.get("best_hsp", {})
    loci_cfg = raw.get("loci", {})
    win_cfg = raw.get("windows", {})
    families = raw.get("protein_families", list(PROTEIN_FAMILIES))

    base_thresholds = _parse_thresholds(hsp_cfg, DEFAULT_GENOME_THRESHOLDS)
    genome_thresholds = _parse_thresholds(
        profiles_cfg.get("genome", hsp_cfg), DEFAULT_GENOME_THRESHOLDS
    )
    transcriptome_thresholds = _parse_thresholds(
        profiles_cfg.get("transcriptome", {}), DEFAULT_TRANSCRIPTOME_THRESHOLDS
    )
    transcriptome_strict_70_thresholds = _parse_thresholds(
        profiles_cfg.get("transcriptome_strict_70", {}),
        DEFAULT_TRANSCRIPTOME_STRICT_70_THRESHOLDS,
    )

    raw_limit = win_cfg.get("genome_position_limit", 0)
    genome_limit = int(raw_limit) if raw_limit is not None and int(raw_limit) > 0 else None

    return PipelineConfig(
        blast=blast_cfg,
        mmseqs=mmseqs_cfg,
        min_align_length=base_thresholds.min_align_length,
        max_evalue=base_thresholds.max_evalue,
        min_identity_percent=base_thresholds.min_identity_percent,
        min_qcovhsp=base_thresholds.min_qcovhsp,
        min_scovhsp=base_thresholds.min_scovhsp,
        genome_thresholds=genome_thresholds,
        transcriptome_thresholds=transcriptome_thresholds,
        transcriptome_strict_70_thresholds=transcriptome_strict_70_thresholds,
        default_match_mode=str(match_cfg.get("default_match_mode", DEFAULT_MATCH_MODE)),
        selection_mode=str(best_cfg.get("selection_mode", DEFAULT_SELECTION_MODE)),
        best_hsp_group_by=str(best_cfg.get("group_by", DEFAULT_BEST_HSP_GROUP_BY)),
        locus_merge_distance=int(loci_cfg.get("merge_distance", DEFAULT_LOCUS_MERGE_DISTANCE)),
        locus_strand_specific=bool(
            loci_cfg.get("strand_specific", DEFAULT_LOCUS_STRAND_SPECIFIC)
        ),
        window_size=int(win_cfg.get("window_size", DEFAULT_WINDOW_SIZE)),
        genome_position_limit=genome_limit,
        default_multifasta_families=tuple(
            win_cfg.get("default_multifasta_families", list(DEFAULT_MULTIFASTA_FAMILIES))
        ),
        sequence_source=str(win_cfg.get("sequence_source", DEFAULT_SEQUENCE_SOURCE)),
        group_windows_by_query=bool(win_cfg.get("group_by_query", True)),
        protein_families=tuple(families),
    )


def sanitize_family_name(family: str) -> str:
    """Convert a protein family name to a filesystem-safe lowercase token."""
    return family.replace(" ", "_").lower()


def sanitize_identifier(identifier: str, max_len: int = 64) -> str:
    """Convert a scaffold/query identifier to a safe, compact filename token."""
    token = identifier.strip().split()[0] if identifier.strip() else "unknown"
    safe = re.sub(r"[^A-Za-z0-9._-]+", "_", token).strip("._-")
    return (safe or "unknown")[:max_len]
