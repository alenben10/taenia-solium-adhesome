"""Tests for protein family classification and reference FASTA counting."""

from __future__ import annotations

from pathlib import Path

import pytest

from src.config import PROTEIN_FAMILIES
from src.families import (
    FamilyMatcher,
    count_database_proteins_by_family,
    get_protein_families,
    parse_family_list,
)

EXPECTED_CANONICAL_FAMILIES = (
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


def test_canonical_families_exact_25_and_order() -> None:
    """Verify the exact 25 canonical family names and order from Landa et al. (2025)."""
    assert len(PROTEIN_FAMILIES) == 25
    assert PROTEIN_FAMILIES == EXPECTED_CANONICAL_FAMILIES


@pytest.mark.parametrize("match_mode", ["word", "word_plural", "substring"])
@pytest.mark.parametrize("family", EXPECTED_CANONICAL_FAMILIES)
def test_every_canonical_family_matches_itself_in_all_modes(
    match_mode: str,
    family: str,
) -> None:
    """Every canonical family matches a case-varied description containing its exact name."""
    matcher = FamilyMatcher(PROTEIN_FAMILIES, match_mode=match_mode)  # type: ignore[arg-type]
    description = f"Putative {family.upper()} homolog"
    matched = matcher.match(description)
    assert family in matched


def test_family_aliases_and_spelling_fixes() -> None:
    """Verify Pleckstrin/Plekstrin, Catulin/Cantulin, and Adhesion GPCR aliases."""
    matcher = FamilyMatcher(PROTEIN_FAMILIES, match_mode="word_plural")
    assert matcher.match("Pleckstrin homology domain-containing protein") == [
        "Pleckstrin Homology Domain"
    ]
    assert matcher.match("Legacy Plekstrin Homology Domain entry") == [
        "Pleckstrin Homology Domain"
    ]
    assert matcher.match("Catulin alpha-like protein") == ["Alpha catulin"]
    assert matcher.match("Legacy Cantulin alpha entry") == ["Alpha catulin"]
    assert matcher.match("Adhesion G-protein coupled receptor L1") == [
        "Adhesion",
        "Adhesion GPCr",
    ]
    assert matcher.match("Bacterial adhesin YadA") == ["Adhesin", "Bacteria adhesin"]


def test_word_mode_adhesion_plural_and_cadherin_boundary() -> None:
    """In 'word' mode, Adhesion allows trailing 's' while Cadherin enforces word boundaries."""
    matcher = FamilyMatcher(PROTEIN_FAMILIES, match_mode="word")

    # Adhesion matches both singular and plural
    assert matcher.match("Cell adhesion protein") == ["Adhesion"]
    assert matcher.match("Focal adhesions regulator") == ["Adhesion"]

    # Other families do NOT allow trailing 's' in 'word' mode
    assert matcher.match("Extracellular fibronectins precursor") == []
    assert matcher.match("Fibronectin type III domain") == ["Fibronectin"]

    # Cadherin does NOT match Protocadherin due to word boundaries
    assert matcher.match("Protocadherin alpha-1") == ["Protocadherin"]
    assert "Cadherin" not in matcher.match("Protocadherin alpha-1")
    assert matcher.match("E-cadherin precursor") == ["Cadherin"]

    # Adhesin and Adhesion remain distinct
    assert matcher.match("Surface adhesin B") == ["Adhesin"]
    assert "Adhesion" not in matcher.match("Surface adhesin B")


def test_word_plural_mode_matches_plurals_with_word_boundaries() -> None:
    """In 'word_plural' mode (filtrado_hsp_mish.py), all families accept optional trailing 's'."""
    matcher = FamilyMatcher(PROTEIN_FAMILIES, match_mode="word_plural")

    assert matcher.match("Focal adhesions regulator") == ["Adhesion"]
    assert matcher.match("Extracellular fibronectins precursor") == ["Fibronectin"]
    assert matcher.match("Classical cadherins family") == ["Cadherin"]
    assert matcher.match("Surface adhesins precursor") == ["Adhesin"]

    # Still respects leading word boundary: Protocadherin does NOT match Cadherin
    assert matcher.match("Protocadherin alpha-1") == ["Protocadherin"]
    assert matcher.match("Protocadherins cluster") == ["Protocadherin"]


def test_substring_mode_matches_original_genomica_coordenadas_behavior() -> None:
    """In 'substring' mode, Cadherin matches inside Protocadherin (exact original behavior)."""
    matcher = FamilyMatcher(PROTEIN_FAMILIES, match_mode="substring")

    # Protocadherin contains the substring 'cadherin'
    matched = matcher.match("Protocadherin alpha-1")
    assert matched == ["Cadherin", "Protocadherin"]

    # Plural forms match via substring as well
    assert matcher.match("Extracellular fibronectins precursor") == ["Fibronectin"]
    assert matcher.match("Focal adhesions regulator") == ["Adhesion"]

    # Adhesin does NOT contain 'adhesion'
    assert matcher.match("Surface adhesin B") == ["Adhesin"]


def test_multi_family_descriptions() -> None:
    """Descriptions containing overlapping multi-word family names match all applicable families."""
    desc_gpcr = "GAIN domain containing Adhesion GPCr receptor"
    for mode in ("word", "word_plural", "substring"):
        matched = get_protein_families(desc_gpcr, match_mode=mode)  # type: ignore[arg-type]
        assert matched == ["Adhesion", "GAIN domain", "Adhesion GPCr"]

    desc_icam = "Intercellular adhesion molecule 1"
    for mode in ("word", "word_plural", "substring"):
        matched = get_protein_families(desc_icam, match_mode=mode)  # type: ignore[arg-type]
        assert matched == ["Adhesion", "Intercellular adhesion molecule"]

    desc_cell_cell = "Cell-cell adhesion mediator"
    for mode in ("word", "word_plural", "substring"):
        matched = get_protein_families(desc_cell_cell, match_mode=mode)  # type: ignore[arg-type]
        assert matched == ["Adhesion", "Cell-cell adhesion"]

    desc_bac = "Bacteria adhesin outer membrane factor"
    for mode in ("word", "word_plural", "substring"):
        matched = get_protein_families(desc_bac, match_mode=mode)  # type: ignore[arg-type]
        assert matched == ["Adhesin", "Bacteria adhesin"]


def test_invalid_match_mode_raises_value_error() -> None:
    """Unsupported match_mode values raise ValueError."""
    with pytest.raises(ValueError, match="Unsupported match_mode"):
        FamilyMatcher(PROTEIN_FAMILIES, match_mode="fuzzy")  # type: ignore[arg-type]


def test_parse_family_list() -> None:
    """parse_family_list returns canonical tuple for empty/None and strips whitespace otherwise."""
    assert parse_family_list(None) == PROTEIN_FAMILIES
    assert parse_family_list([]) == PROTEIN_FAMILIES
    assert parse_family_list([" Fibronectin ", "", "Cadherin  "]) == ("Fibronectin", "Cadherin")


def test_count_database_proteins_by_family_deduplicates_headers_word_mode(
    mini_reference_fasta: Path,
) -> None:
    """Duplicate FASTA headers are counted only once per family in 'word' mode."""
    counts = count_database_proteins_by_family(mini_reference_fasta, match_mode="word")

    assert len(counts) == 25
    # FN1_HUMAN appears twice in FASTA -> counted once; FNS_MOUSE ('fibronectins') skipped in word mode
    assert counts["Fibronectin"] == 1
    # ADHESIN_BAC appears twice -> counted once
    assert counts["Adhesin"] == 1
    # CADH_HUMAN only (Protocadherin does not match Cadherin in word mode)
    assert counts["Cadherin"] == 1
    assert counts["Protocadherin"] == 1
    # CADH_HUMAN ('adhesion') + ADH_PLURAL ('adhesions') + ADGR_HUMAN ('Adhesion GPCr') = 3
    assert counts["Adhesion"] == 3
    assert counts["GAIN domain"] == 1
    assert counts["Adhesion GPCr"] == 1
    # Unrepresented families remain 0
    assert counts["Collagen"] == 0
    assert counts["Alpha catulin"] == 0


def test_count_database_proteins_by_family_word_plural_and_substring(
    mini_reference_fasta: Path,
) -> None:
    """Verify FASTA counting reflects match_mode differences while still deduplicating headers."""
    counts_plural = count_database_proteins_by_family(
        mini_reference_fasta,
        match_mode="word_plural",
    )
    # Both FN1_HUMAN (deduplicated) and FNS_MOUSE ('fibronectins') match
    assert counts_plural["Fibronectin"] == 2
    assert counts_plural["Cadherin"] == 1
    assert counts_plural["Protocadherin"] == 1
    assert counts_plural["Adhesin"] == 1

    counts_sub = count_database_proteins_by_family(
        mini_reference_fasta,
        match_mode="substring",
    )
    assert counts_sub["Fibronectin"] == 2
    # Protocadherin ALSO increments Cadherin in substring mode
    assert counts_sub["Cadherin"] == 2
    assert counts_sub["Protocadherin"] == 1
    assert counts_sub["Adhesin"] == 1
