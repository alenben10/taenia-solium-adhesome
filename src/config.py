"""Central configuration and default parameters for the T. solium adhesome pipeline.

All default thresholds and protein family definitions match the Methods section
of Landa et al. (2025):
- E-value <= 1e-10
- Identity >= 30%
- Alignment length >= 50 aa
- Query & subject HSP coverage (qcovhsp & scovhsp) >= 70%
- Best HSP selected per query-family by highest bitscore (ties by longest alignment)
- Genomic window size = 2000 nt, default multifasta position limit = 180000 nt
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

# Canonical 25 adhesion-related protein families (Table 2)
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
    "Plekstrin Homology Domain",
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

# Standardized HSP filtering thresholds (Landa et al., 2025 Methods)
DEFAULT_MIN_ALIGN_LENGTH: int = 50           # >= 50 aa
DEFAULT_MAX_EVALUE: float = 1e-10            # <= 1e-10
DEFAULT_MIN_IDENTITY_PERCENT: float = 30.0   # >= 30%
DEFAULT_MIN_QCOVHSP: float = 70.0            # >= 70%
DEFAULT_MIN_SCOVHSP: float = 70.0            # >= 70%

# Best-HSP selection defaults (Landa et al., 2025 Methods)
DEFAULT_SELECTION_MODE: str = "bitscore"     # highest bitscore, tie-break by align_len
DEFAULT_BEST_HSP_GROUP_BY: str = "query_family"

# Default genomic windowing parameters
DEFAULT_WINDOW_SIZE: int = 2000
DEFAULT_GENOME_POSITION_LIMIT: int = 180000
DEFAULT_MULTIFASTA_FAMILIES: tuple[str, ...] = ("Fibronectin",)

# Repository root helper
REPO_ROOT: Path = Path(__file__).resolve().parent.parent
DEFAULT_CONFIG_PATH: Path = REPO_ROOT / "config" / "parameters.json"


@dataclass(frozen=True)
class PipelineConfig:
    """Immutable parameter container for BLAST parsing and downstream analysis."""

    min_align_length: int = DEFAULT_MIN_ALIGN_LENGTH
    max_evalue: float = DEFAULT_MAX_EVALUE
    min_identity_percent: float = DEFAULT_MIN_IDENTITY_PERCENT
    min_qcovhsp: float | None = DEFAULT_MIN_QCOVHSP
    min_scovhsp: float | None = DEFAULT_MIN_SCOVHSP
    selection_mode: str = DEFAULT_SELECTION_MODE
    best_hsp_group_by: str = DEFAULT_BEST_HSP_GROUP_BY
    window_size: int = DEFAULT_WINDOW_SIZE
    genome_position_limit: int = DEFAULT_GENOME_POSITION_LIMIT
    default_multifasta_families: tuple[str, ...] = field(
        default_factory=lambda: DEFAULT_MULTIFASTA_FAMILIES
    )
    protein_families: tuple[str, ...] = field(default_factory=lambda: PROTEIN_FAMILIES)


def load_config(config_path: str | Path | None = None) -> PipelineConfig:
    """Load pipeline parameters from a JSON config file, or return defaults."""
    if config_path is None:
        return PipelineConfig()

    path = Path(config_path)
    with path.open("r", encoding="utf-8") as fh:
        raw = json.load(fh)

    hsp_cfg = raw.get("hsp_filter", {})
    best_cfg = raw.get("best_hsp", {})
    win_cfg = raw.get("windows", {})
    families = raw.get("protein_families", list(PROTEIN_FAMILIES))

    raw_qcov = hsp_cfg.get("min_qcovhsp", DEFAULT_MIN_QCOVHSP)
    raw_scov = hsp_cfg.get("min_scovhsp", DEFAULT_MIN_SCOVHSP)

    return PipelineConfig(
        min_align_length=int(hsp_cfg.get("min_align_length", DEFAULT_MIN_ALIGN_LENGTH)),
        max_evalue=float(hsp_cfg.get("max_evalue", DEFAULT_MAX_EVALUE)),
        min_identity_percent=float(
            hsp_cfg.get("min_identity_percent", DEFAULT_MIN_IDENTITY_PERCENT)
        ),
        min_qcovhsp=float(raw_qcov) if raw_qcov is not None else None,
        min_scovhsp=float(raw_scov) if raw_scov is not None else None,
        selection_mode=str(best_cfg.get("selection_mode", DEFAULT_SELECTION_MODE)),
        best_hsp_group_by=str(best_cfg.get("group_by", DEFAULT_BEST_HSP_GROUP_BY)),
        window_size=int(win_cfg.get("window_size", DEFAULT_WINDOW_SIZE)),
        genome_position_limit=int(
            win_cfg.get("genome_position_limit", DEFAULT_GENOME_POSITION_LIMIT)
        ),
        default_multifasta_families=tuple(
            win_cfg.get("default_multifasta_families", list(DEFAULT_MULTIFASTA_FAMILIES))
        ),
        protein_families=tuple(families),
    )


def sanitize_family_name(family: str) -> str:
    """Convert a protein family name to a filesystem-safe lowercase token."""
    return family.replace(" ", "_").lower()
