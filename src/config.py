"""Central configuration and default parameters for the T. solium adhesome pipeline.

All default thresholds and protein family definitions preserve the exact
parameters reported in Landa et al. (2025) and the original analysis scripts.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

# Canonical 25 adhesion-related protein families (preserving exact naming & order)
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

# Default HSP filtering thresholds (exact original values)
DEFAULT_MIN_ALIGN_LENGTH: int = 50       # strict > 50 aa
DEFAULT_MAX_EVALUE: float = 1e-10        # <= 1e-10
DEFAULT_MIN_IDENTITY_PERCENT: float = 30.0  # strict > 30%

# Default genomic windowing parameters (exact original values)
DEFAULT_WINDOW_SIZE: int = 2000
DEFAULT_GENOME_POSITION_LIMIT: int = 180000

# Repository root helper
REPO_ROOT: Path = Path(__file__).resolve().parent.parent
DEFAULT_CONFIG_PATH: Path = REPO_ROOT / "config" / "parameters.json"


@dataclass(frozen=True)
class PipelineConfig:
    """Immutable parameter container for BLAST parsing and downstream analysis."""

    min_align_length: int = DEFAULT_MIN_ALIGN_LENGTH
    max_evalue: float = DEFAULT_MAX_EVALUE
    min_identity_percent: float = DEFAULT_MIN_IDENTITY_PERCENT
    window_size: int = DEFAULT_WINDOW_SIZE
    genome_position_limit: int = DEFAULT_GENOME_POSITION_LIMIT
    protein_families: tuple[str, ...] = field(default_factory=lambda: PROTEIN_FAMILIES)


def load_config(config_path: str | Path | None = None) -> PipelineConfig:
    """Load pipeline parameters from a JSON config file, or return defaults."""
    if config_path is None:
        return PipelineConfig()

    path = Path(config_path)
    with path.open("r", encoding="utf-8") as fh:
        raw = json.load(fh)

    hsp_cfg = raw.get("hsp_filter", {})
    win_cfg = raw.get("windows", {})
    families = raw.get("protein_families", list(PROTEIN_FAMILIES))

    return PipelineConfig(
        min_align_length=int(hsp_cfg.get("min_align_length", DEFAULT_MIN_ALIGN_LENGTH)),
        max_evalue=float(hsp_cfg.get("max_evalue", DEFAULT_MAX_EVALUE)),
        min_identity_percent=float(
            hsp_cfg.get("min_identity_percent", DEFAULT_MIN_IDENTITY_PERCENT)
        ),
        window_size=int(win_cfg.get("window_size", DEFAULT_WINDOW_SIZE)),
        genome_position_limit=int(
            win_cfg.get("genome_position_limit", DEFAULT_GENOME_POSITION_LIMIT)
        ),
        protein_families=tuple(families),
    )


def sanitize_family_name(family: str) -> str:
    """Convert a protein family name to a filesystem-safe lowercase token."""
    return family.replace(" ", "_").lower()
