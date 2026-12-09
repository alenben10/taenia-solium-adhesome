"""Protein family classification and reference FASTA counting utilities.

Preserves the exact matching modes used across the original scripts:
- ``"word"``: whole-word regex match, allowing optional trailing ``s`` for
  ``"Adhesion"`` (used in ``total_Hit_IDs.py``, ``total_Hsps.py``,
  ``Count_Best_Hsp.py``).
- ``"word_plural"``: whole-word regex match with optional trailing ``s`` for
  all families (used in the attached ``filtrado_hsp_mish.py``).
- ``"substring"``: case-insensitive substring check (used in
  ``multifasta_window_2000.py`` and ``Genomica_coordenadas.py``).
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Iterable, Literal, Sequence

from src.config import PROTEIN_FAMILIES

MatchMode = Literal["word", "word_plural", "substring"]


class FamilyMatcher:
    """Pre-compiled matcher for classifying protein descriptions into families."""

    def __init__(
        self,
        protein_families: Sequence[str] = PROTEIN_FAMILIES,
        match_mode: MatchMode = "word",
    ) -> None:
        if match_mode not in ("word", "word_plural", "substring"):
            raise ValueError(
                f"Unsupported match_mode '{match_mode}'. "
                "Choose from 'word', 'word_plural', or 'substring'."
            )
        self.protein_families: tuple[str, ...] = tuple(protein_families)
        self.match_mode: MatchMode = match_mode
        self._compiled: list[tuple[str, re.Pattern[str] | str]] = []

        for family in self.protein_families:
            fam_lower = family.lower()
            if match_mode == "substring":
                self._compiled.append((family, fam_lower))
            elif match_mode == "word_plural":
                pattern = re.compile(r"\b" + re.escape(fam_lower) + r"s?\b")
                self._compiled.append((family, pattern))
            else:  # "word"
                if family == "Adhesion":
                    pattern = re.compile(rf"\b{fam_lower}s?\b")
                else:
                    pattern = re.compile(r"\b" + re.escape(fam_lower) + r"\b")
                self._compiled.append((family, pattern))

    def match(self, description: str) -> list[str]:
        """Return all matching protein families for a BLAST Hit_def or FASTA header."""
        desc_lower = description.lower()
        found: list[str] = []
        if self.match_mode == "substring":
            for family, needle in self._compiled:
                if needle in desc_lower:  # type: ignore[operator]
                    found.append(family)
        else:
            for family, pattern in self._compiled:
                if pattern.search(desc_lower):  # type: ignore[union-attr]
                    found.append(family)
        return found


def get_protein_families(
    hit_description: str,
    protein_families: Sequence[str] = PROTEIN_FAMILIES,
    match_mode: MatchMode = "word",
) -> list[str]:
    """Convenience wrapper returning all protein families matching ``hit_description``."""
    return FamilyMatcher(protein_families, match_mode=match_mode).match(hit_description)


def count_database_proteins_by_family(
    fasta_path: str | Path,
    protein_families: Sequence[str] = PROTEIN_FAMILIES,
    match_mode: MatchMode = "word",
) -> dict[str, int]:
    """Count unique FASTA records per protein family in a reference protein database.

    Streams the FASTA file line-by-line (inspecting ``>`` headers) so million-sequence
    UniProtKB FASTA files can be counted with constant memory.
    """
    matcher = FamilyMatcher(protein_families, match_mode=match_mode)
    counts: dict[str, int] = {family: 0 for family in protein_families}
    seen_headers: set[str] = set()

    path = Path(fasta_path)
    with path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            header = line[1:].strip()
            if header in seen_headers:
                continue
            seen_headers.add(header)
            for family in matcher.match(header):
                counts[family] += 1

    return counts


def parse_family_list(families: Iterable[str] | None) -> tuple[str, ...]:
    """Normalize an optional CLI family iterable into a tuple of family names."""
    if not families:
        return PROTEIN_FAMILIES
    return tuple(f.strip() for f in families if f.strip())
