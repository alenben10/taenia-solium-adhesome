"""Core library for the Taenia solium adhesome mapping pipeline."""

from src.config import (
    DEFAULT_GENOME_POSITION_LIMIT,
    DEFAULT_MAX_EVALUE,
    DEFAULT_MIN_ALIGN_LENGTH,
    DEFAULT_MIN_IDENTITY_PERCENT,
    DEFAULT_WINDOW_SIZE,
    PROTEIN_FAMILIES,
    PipelineConfig,
    load_config,
)

__all__ = [
    "DEFAULT_GENOME_POSITION_LIMIT",
    "DEFAULT_MAX_EVALUE",
    "DEFAULT_MIN_ALIGN_LENGTH",
    "DEFAULT_MIN_IDENTITY_PERCENT",
    "DEFAULT_WINDOW_SIZE",
    "PROTEIN_FAMILIES",
    "PipelineConfig",
    "load_config",
]
