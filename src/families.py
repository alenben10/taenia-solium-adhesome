"""Protein family classification and reference FASTA counting utilities.

Supports three whole-word / substring matching modes:
- ``"word_plural"`` (unified default across all pipeline stages): whole-word
  regex match with optional trailing ``s`` for all families, preventing
  substring cross-contamination (e.g., ``Protocadherin`` will NOT match
  ``Cadherin``) while matching both singular and plural UniProt descriptions.
- ``"word"`` (legacy): whole-word regex match, allowing optional trailing ``s``
  only for ``"Adhesion"``.
- ``"substring"`` (legacy): case-insensitive substring check.

Includes canonical synonym/alias resolution so UniProt nomenclature variants
and historical manuscript spelling variants are captured cleanly:
- ``"Pleckstrin Homology Domain"`` also matches legacy ``"Plekstrin Homology Domain"``
  and ``"Pleckstrin homology"``.
- ``"Alpha catulin"`` also matches ``"Alpha-catulin"``, ``"Catulin alpha"``,
  and legacy ``"Cantulin alpha"``.
- ``"Adhesion GPCr"`` also matches ``"Adhesion G-protein coupled receptor"``
  and ``"Adhesion G protein-coupled receptor"``.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Iterable, Literal, Sequence

from src.config import DEFAULT_MATCH_MODE, PROTEIN_FAMILIES

MatchMode = Literal["word", "word_plural", "substring"]

# Synonyms/aliases mapped from lowercase canonical family name -> additional search phrases
FAMILY_ALIASES: dict[str, tuple[str, ...]] = {
    "pleckstrin homology domain": (
        "plekstrin homology domain",
        "pleckstrin homology",
    ),
    "plekstrin homology domain": (
        "pleckstrin homology domain",
        "pleckstrin homology",
    ),
    "alpha catulin": (
        "alpha-catulin",
        "catulin alpha",
        "catulin-alpha",
        "cantulin alpha",
    ),
    "adhesion gpcr": (
        "adhesion g-protein coupled receptor",
        "adhesion g protein-coupled receptor",
        "adhesion g-protein-coupled receptor",
    ),
    "bacteria adhesin": (
        "bacterial adhesin",
    ),
}


class FamilyMatcher:
    """Pre-compiled matcher for classifying protein descriptions into families."""

    def __init__(
        self,
        protein_families: Sequence[str] = PROTEIN_FAMILIES,
        match_mode: MatchMode = DEFAULT_MATCH_MODE,  # type: ignore[assignment]
        use_aliases: bool = True,
    ) -> None:
        if match_mode not in ("word", "word_plural", "substring"):
            raise ValueError(
                f"Unsupported match_mode '{match_mode}'. "
                "Choose from 'word', 'word_plural', or 'substring'."
            )
        self.protein_families: tuple[str, ...] = tuple(protein_families)
        self.match_mode: MatchMode = match_mode
        self.use_aliases: bool = use_aliases
        self._compiled: list[tuple[str, re.Pattern[str] | tuple[str, ...]]] = []

        for family in self.protein_families:
            fam_lower = family.lower()
            terms: list[str] = [fam_lower]
            if use_aliases:
                for alias in FAMILY_ALIASES.get(fam_lower, ()):
                    if alias not in terms:
                        terms.append(alias)

            if match_mode == "substring":
                self._compiled.append((family, tuple(terms)))
            elif match_mode == "word_plural":
                branches = [r"\b" + re.escape(t) + r"s?\b" for t in terms]
                self._compiled.append((family, re.compile("|".join(branches))))
            else:  # "word"
                branches = []
                for t in terms:
                    if family == "Adhesion" and t == fam_lower:
                        branches.append(rf"\b{re.escape(t)}s?\b")
                    else:
                        branches.append(r"\b" + re.escape(t) + r"\b")
                self._compiled.append((family, re.compile("|".join(branches))))

    def match(self, description: str) -> list[str]:
        """Return all matching protein families for a BLAST Hit_def or FASTA header."""
        desc_lower = description.lower()
        found: list[str] = []
        if self.match_mode == "substring":
            for family, needles in self._compiled:
                if any(needle in desc_lower for needle in needles):  # type: ignore[union-attr]
                    found.append(family)
        else:
            for family, pattern in self._compiled:
                if pattern.search(desc_lower):  # type: ignore[union-attr]
                    found.append(family)
        return found


def get_protein_families(
    hit_description: str,
    protein_families: Sequence[str] = PROTEIN_FAMILIES,
    match_mode: MatchMode = DEFAULT_MATCH_MODE,  # type: ignore[assignment]
    use_aliases: bool = True,
) -> list[str]:
    """Convenience wrapper returning all protein families matching ``hit_description``."""
    return FamilyMatcher(
        protein_families, match_mode=match_mode, use_aliases=use_aliases
    ).match(hit_description)


def count_database_proteins_by_family(
    fasta_path: str | Path,
    protein_families: Sequence[str] = PROTEIN_FAMILIES,
    match_mode: MatchMode = DEFAULT_MATCH_MODE,  # type: ignore[assignment]
    use_aliases: bool = True,
) -> dict[str, int]:
    """Count unique FASTA records per protein family in a reference protein database.

    Streams the FASTA file line-by-line (inspecting ``>`` headers) so million-sequence
    UniProtKB FASTA files can be counted with constant memory.
    """
    matcher = FamilyMatcher(
        protein_families, match_mode=match_mode, use_aliases=use_aliases
    )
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
