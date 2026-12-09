"""Direct side-by-side parity tests against the original Notion analysis scripts.

Each reference helper reproduces the exact algorithm from the original scripts:
- ``total_Hit_IDs.py``
- ``total_Hsps.py``
- ``filtrado_hsp_mish.py`` (attached version)
- ``Count_Best_Hsp.py``
- ``multifasta_window_2000.py``
- ``Genomica_coordenadas.py``
- ``trancript_genom_cruce.py``

All refactored modules in ``analysis/`` and ``src/`` are asserted to produce
identical numerical values, column names, coordinates, FASTA sequences, and
common-hit intersections.
"""

from __future__ import annotations

import csv
import re
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Sequence

import numpy as np
import pandas as pd
import pytest
from Bio import SeqIO
from Bio.Blast import NCBIXML
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from analysis.count_best_hsp import count_best_hsps
from analysis.count_hits_and_hsps import count_hits_and_hsps
from analysis.cross_genomic_transcriptomic import (
    cross_coordinate_directories,
    find_common_hit_names,
)
from analysis.extract_coordinates import extract_genomic_coordinates
from analysis.extract_multifasta_windows import extract_multifasta_windows
from analysis.filter_hsps import filter_hsps_by_family
from analysis.summarize_adhesome import build_adhesome_summary_table
from src.config import PROTEIN_FAMILIES, REPO_ROOT
from src.families import count_database_proteins_by_family
from src.prepare_raw_metrics import extract_raw_metrics

ORIGINAL_FAMILIES: list[str] = [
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
]

DEMO_DIR: Path = REPO_ROOT / "data" / "demo"


# ---------------------------------------------------------------------------
# Reference implementations of the exact original Notion scripts
# ---------------------------------------------------------------------------


def _orig_get_protein_family_word(
    hit_description: str,
    protein_families: Sequence[str] = ORIGINAL_FAMILIES,
) -> list[str]:
    """Exact ``get_protein_family`` from total_Hit_IDs.py, total_Hsps.py, Count_Best_Hsp.py."""
    families_found: list[str] = []
    for family in protein_families:
        if family == "Adhesion":
            pattern = rf"\b{family.lower()}s?\b"
        else:
            pattern = r"\b" + re.escape(family.lower()) + r"\b"
        if re.search(pattern, hit_description.lower()):
            families_found.append(family)
    return families_found


def _orig_get_protein_family_plural(
    hit_description: str,
    protein_families: Sequence[str] = ORIGINAL_FAMILIES,
) -> list[str]:
    """Exact ``get_protein_family`` from attached ``filtrado_hsp_mish.py``."""
    families_found: list[str] = []
    for family in protein_families:
        if family.lower() == "adhesion":
            pattern = rf"\b{family.lower()}s?\b"
        else:
            pattern = r"\b" + re.escape(family.lower()) + r"s?\b"
        if re.search(pattern, hit_description.lower()):
            families_found.append(family)
    return families_found


def _orig_is_hsp_valid_et(hsp: ET.Element) -> bool:
    align_len = int(hsp.find("Hsp_align-len").text)  # type: ignore[union-attr, arg-type]
    evalue = float(hsp.find("Hsp_evalue").text)  # type: ignore[union-attr, arg-type]
    identity_percent = (int(hsp.find("Hsp_identity").text) / align_len) * 100  # type: ignore[union-attr, arg-type]
    return align_len > 50 and evalue <= 1e-10 and identity_percent > 30


def _orig_total_hit_ids(xml_path: Path) -> pd.DataFrame:
    """Reference implementation of ``total_Hit_IDs.py``."""
    tree = ET.parse(xml_path)
    root = tree.getroot()
    hit_id_counts = {family: 0 for family in ORIGINAL_FAMILIES}
    for hit in root.findall(".//Hit"):
        hit_def = hit.find("Hit_def").text or ""  # type: ignore[union-attr]
        for family in _orig_get_protein_family_word(hit_def, ORIGINAL_FAMILIES):
            if family in hit_id_counts:
                hit_id_counts[family] += 1
    return pd.DataFrame(list(hit_id_counts.items()), columns=["Protein_Family", "Hit_IDs"])


def _orig_total_hsps(xml_path: Path) -> pd.DataFrame:
    """Reference implementation of ``total_Hsps.py``."""
    tree = ET.parse(xml_path)
    root = tree.getroot()
    hit_hsps_counts = {family: 0 for family in ORIGINAL_FAMILIES}
    for hit in root.findall(".//Hit"):
        hit_def = hit.find("Hit_def").text or ""  # type: ignore[union-attr]
        for family in _orig_get_protein_family_word(hit_def, ORIGINAL_FAMILIES):
            if family in hit_hsps_counts:
                hit_hsps_counts[family] += len(hit.findall(".//Hsp"))
    return pd.DataFrame(list(hit_hsps_counts.items()), columns=["Protein_Family", "Hit_HSPs"])


def _orig_filtrado_hsp_mish(xml_path: Path) -> pd.DataFrame:
    """Reference implementation of the attached ``filtrado_hsp_mish.py``."""

    def get_filtered_hsps(hsps: list[ET.Element]) -> list[ET.Element]:
        filtered_hsps = [hsp for hsp in hsps if _orig_is_hsp_valid_et(hsp)]
        filtered_hsps.sort(
            key=lambda x: int(x.find("Hsp_align-len").text),  # type: ignore[union-attr, arg-type]
            reverse=True,
        )
        non_nested_hsps: list[ET.Element] = []
        for i, hsp in enumerate(filtered_hsps):
            query_from = int(hsp.find("Hsp_query-from").text)  # type: ignore[union-attr, arg-type]
            query_to = int(hsp.find("Hsp_query-to").text)  # type: ignore[union-attr, arg-type]
            if not any(
                int(h.find("Hsp_query-from").text) <= query_from  # type: ignore[union-attr, arg-type]
                and int(h.find("Hsp_query-to").text) >= query_to  # type: ignore[union-attr, arg-type]
                for h in filtered_hsps[i + 1 :]
            ):
                non_nested_hsps.append(hsp)
        return non_nested_hsps

    tree = ET.parse(xml_path)
    root = tree.getroot()
    hit_hsps_counts = {
        family: {"count": 0, "total_identity": 0, "total_align_len": 0}
        for family in ORIGINAL_FAMILIES
    }
    for hit in root.findall(".//Hit"):
        hit_def = hit.find("Hit_def").text or ""  # type: ignore[union-attr]
        protein_families = _orig_get_protein_family_plural(hit_def, ORIGINAL_FAMILIES)
        for family in protein_families:
            filtered_hsps = get_filtered_hsps(hit.findall(".//Hsp"))
            for hsp in filtered_hsps:
                hit_hsps_counts[family]["count"] += 1
                hit_hsps_counts[family]["total_identity"] += int(hsp.find("Hsp_identity").text)  # type: ignore[union-attr, arg-type]
                hit_hsps_counts[family]["total_align_len"] += int(hsp.find("Hsp_align-len").text)  # type: ignore[union-attr, arg-type]

    final_data = []
    for family in hit_hsps_counts:
        count = hit_hsps_counts[family]["count"]
        total_identity = hit_hsps_counts[family]["total_identity"]
        total_align_len = hit_hsps_counts[family]["total_align_len"]
        avg_identity_percent = (
            (total_identity / total_align_len) * 100 if total_align_len != 0 else 0
        )
        avg_align_len = total_align_len / count if count != 0 else 0
        final_data.append((family, count, float(avg_identity_percent), float(avg_align_len)))

    return pd.DataFrame(
        final_data,
        columns=[
            "Protein_Family",
            "Total_Filtered_HSPs",
            "Avg_Identity_Filtered_HSPs (%)",
            "Avg_Filtered_HSP_Align_Length",
        ],
    )


def _orig_count_best_hsp(xml_path: Path) -> pd.DataFrame:
    """Reference implementation of ``Count_Best_Hsp.py``."""

    def get_best_hsp(hsps: list[ET.Element]) -> ET.Element | None:
        valid_hsps = [hsp for hsp in hsps if _orig_is_hsp_valid_et(hsp)]
        valid_hsps.sort(
            key=lambda x: (
                int(x.find("Hsp_align-len").text),  # type: ignore[union-attr, arg-type]
                -float(x.find("Hsp_evalue").text),  # type: ignore[union-attr, arg-type]
            )
        )
        return valid_hsps[0] if valid_hsps else None

    tree = ET.parse(xml_path)
    root = tree.getroot()
    results: dict[str, dict[str, object]] = {}

    for hit in root.findall(".//Hit"):
        hit_def = hit.find("Hit_def").text or ""  # type: ignore[union-attr]
        for family in _orig_get_protein_family_word(hit_def, ORIGINAL_FAMILIES):
            best_hsp = get_best_hsp(hit.findall(".//Hsp"))
            if best_hsp is not None:
                align_len = int(best_hsp.find("Hsp_align-len").text)  # type: ignore[union-attr, arg-type]
                evalue = float(best_hsp.find("Hsp_evalue").text)  # type: ignore[union-attr, arg-type]
                identity_percent = (int(best_hsp.find("Hsp_identity").text) / align_len) * 100  # type: ignore[union-attr, arg-type]
                coverage = align_len / int(hit.find("Hit_len").text) * 100  # type: ignore[union-attr, arg-type]

                if family not in results:
                    results[family] = {
                        "count": 0,
                        "evalues": [],
                        "identities": [],
                        "coverages": [],
                    }
                results[family]["count"] = int(results[family]["count"]) + 1  # type: ignore[arg-type]
                results[family]["evalues"].append(evalue)  # type: ignore[union-attr]
                results[family]["identities"].append(identity_percent)  # type: ignore[union-attr]
                results[family]["coverages"].append(coverage)  # type: ignore[union-attr]

    data = []
    for family, values in results.items():
        evalues = values["evalues"]
        identities = values["identities"]
        coverages = values["coverages"]
        data.append(
            [
                family,
                values["count"],
                sum(coverages) / len(coverages),  # type: ignore[arg-type]
                sum(identities) / len(identities),  # type: ignore[arg-type]
                sum(evalues) / len(evalues),  # type: ignore[arg-type]
            ]
        )

    return pd.DataFrame(
        data,
        columns=["Protein_Family", "Best_HSPs_Count", "Avg_Coverage", "Avg_Identity", "Avg_EValue"],
    )


def _orig_multifasta_window_2000(
    xml_path: Path,
    output_dir: Path,
    families: Sequence[str] = ("Fibronectin",),
    seq_window_size: int = 2000,
    genome_position_limit: int = 180000,
) -> list[Path]:
    """Reference implementation of ``multifasta_window_2000.py`` using Biopython NCBIXML."""
    output_dir.mkdir(parents=True, exist_ok=True)
    hsps_by_family: dict[str, list[tuple[object, object]]] = {family: [] for family in families}

    with xml_path.open("r", encoding="utf-8") as blast_file:
        for blast_record in NCBIXML.parse(blast_file):
            for alignment in blast_record.alignments:
                found_families = [
                    family for family in families if family.lower() in alignment.hit_def.lower()
                ]
                if not found_families:
                    continue

                filtered_hsps = []
                for hsp in alignment.hsps:
                    identity_percent = (hsp.identities / hsp.align_length) * 100
                    if hsp.align_length > 50 and hsp.expect <= 1e-10 and identity_percent > 30:
                        filtered_hsps.append(hsp)

                non_nested_hsps = []
                for hsp in filtered_hsps:
                    is_nested = any(
                        other_hsp.query_start < hsp.query_start < other_hsp.query_end
                        or other_hsp.query_start < hsp.query_end < other_hsp.query_end
                        for other_hsp in non_nested_hsps
                    )
                    if not is_nested:
                        non_nested_hsps.append(hsp)

                for hsp in non_nested_hsps:
                    if hsp.query_start <= genome_position_limit:
                        for family in found_families:
                            hsps_by_family[family].append((alignment, hsp))

    written: list[Path] = []
    for family, data in hsps_by_family.items():
        for start_pos in range(0, genome_position_limit, seq_window_size):
            end_pos = min(start_pos + seq_window_size, genome_position_limit)
            seq_records = []
            for alignment, hsp in data:
                if start_pos <= hsp.query_start < end_pos:  # type: ignore[attr-defined]
                    seq_records.append(
                        SeqRecord(
                            Seq(hsp.sbjct),  # type: ignore[attr-defined]
                            id=alignment.hit_def,  # type: ignore[attr-defined]
                            description="",
                        )
                    )
            if seq_records:
                filename = output_dir / f"{family.replace(' ', '_').lower()}_{start_pos}_{end_pos}.fasta"
                SeqIO.write(seq_records, filename, "fasta")
                written.append(filename)
    return written


def _orig_genomica_coordenadas(xml_path: Path, output_dir: Path) -> dict[str, Path]:
    """Reference implementation of ``Genomica_coordenadas.py`` using Biopython NCBIXML."""
    output_dir.mkdir(parents=True, exist_ok=True)
    hsps_by_family: dict[str, list[tuple[object, ...]]] = {family: [] for family in ORIGINAL_FAMILIES}

    with xml_path.open("r", encoding="utf-8") as blast_file:
        for blast_record in NCBIXML.parse(blast_file):
            for alignment in blast_record.alignments:
                found_families = [
                    family
                    for family in ORIGINAL_FAMILIES
                    if family.lower() in alignment.hit_def.lower()
                ]
                if not found_families:
                    continue

                filtered_hsps = []
                for hsp in alignment.hsps:
                    identity_percent = (hsp.identities / hsp.align_length) * 100
                    if hsp.align_length > 50 and hsp.expect <= 1e-10 and identity_percent > 30:
                        filtered_hsps.append(hsp)

                non_nested_hsps = []
                for hsp in filtered_hsps:
                    is_nested = any(
                        other_hsp.query_start < hsp.query_start < other_hsp.query_end
                        or other_hsp.query_start < hsp.query_end < other_hsp.query_end
                        for other_hsp in non_nested_hsps
                    )
                    if not is_nested:
                        non_nested_hsps.append(hsp)

                if non_nested_hsps:
                    if len(non_nested_hsps) == 1:
                        hsp_info: tuple[object, ...] = (alignment.hit_def, non_nested_hsps[0])
                    else:
                        first_hsp = min(non_nested_hsps, key=lambda x: x.query_start)
                        last_hsp = max(non_nested_hsps, key=lambda x: x.query_end)
                        hsp_info = (alignment.hit_def, first_hsp, last_hsp)

                    for family in found_families:
                        hsps_by_family[family].append(hsp_info)

    written: dict[str, Path] = {}
    fieldnames = [
        "Hit_Name",
        "Window_Coords",
        "Query_Start",
        "Query_End",
        "Sbjct_Start",
        "Sbjct_End",
    ]
    for family in ORIGINAL_FAMILIES:
        filename = output_dir / f"resultados_{family.replace(' ', '_').lower()}_first_last.csv"
        with filename.open("w", newline="", encoding="utf-8") as csvfile:
            writer = csv.DictWriter(csvfile, fieldnames=fieldnames)
            writer.writeheader()
            for entry in hsps_by_family[family]:
                if len(entry) == 2:
                    hit_name, hsp = entry
                    hsp_list = [hsp]
                else:
                    hit_name, first_hsp, last_hsp = entry
                    hsp_list = [first_hsp, last_hsp]

                for hsp in hsp_list:
                    win_start = (hsp.query_start // 2000) * 2000  # type: ignore[attr-defined]
                    writer.writerow(
                        {
                            "Hit_Name": hit_name,
                            "Window_Coords": f"{win_start}-{win_start + 2000}",
                            "Query_Start": hsp.query_start,  # type: ignore[attr-defined]
                            "Query_End": hsp.query_end,  # type: ignore[attr-defined]
                            "Sbjct_Start": hsp.sbjct_start,  # type: ignore[attr-defined]
                            "Sbjct_End": hsp.sbjct_end,  # type: ignore[attr-defined]
                        }
                    )
        written[family] = filename
    return written


def _orig_trancript_genom_cruce(
    genomic_path: Path,
    transcriptomic_path: Path,
    output_dir: Path,
) -> tuple[Path, Path, pd.DataFrame, set[str]]:
    """Reference implementation of ``trancript_genom_cruce.py``."""
    output_dir.mkdir(parents=True, exist_ok=True)
    genomic_data = pd.read_csv(genomic_path)
    transcriptomic_data = pd.read_csv(transcriptomic_path)

    common_set = set(genomic_data["Hit_Name"]).intersection(transcriptomic_data["Hit_Name"])
    common_hits = pd.Series(list(common_set), dtype="object")

    common_hits_filename = output_dir / "common_hits.txt"
    common_hits.to_csv(common_hits_filename, index=False, header=["Hit_Name"])

    summary_df = pd.DataFrame(
        {
            "Total Transcriptomic Hits": [transcriptomic_data["Hit_Name"].nunique()],
            "Total Genomic Hits": [genomic_data["Hit_Name"].nunique()],
            "Total Common Hits": [len(common_hits)],
        }
    )
    summary_filename = output_dir / "summary_table.csv"
    summary_df.to_csv(summary_filename, index=False)
    return summary_filename, common_hits_filename, summary_df, common_set


def _read_fasta_records(fasta_path: Path) -> list[tuple[str, str]]:
    """Parse a FASTA file into (full_header, sequence_str) tuples."""
    return [(rec.description, str(rec.seq)) for rec in SeqIO.parse(fasta_path, "fasta")]


# ---------------------------------------------------------------------------
# Side-by-side parity tests on synthetic fixtures
# ---------------------------------------------------------------------------


def test_parity_count_hits_and_hsps(
    comprehensive_blast_xml: Path,
    boundary_blast_xml: Path,
) -> None:
    """count_hits_and_hsps matches original total_Hit_IDs.py and total_Hsps.py exactly."""
    for xml_path in (comprehensive_blast_xml, boundary_blast_xml):
        expected_hits = _orig_total_hit_ids(xml_path)
        expected_hsps = _orig_total_hsps(xml_path)

        actual_hits, actual_hsps = count_hits_and_hsps(xml_path)

        assert list(actual_hits.columns) == ["Protein_Family", "Hit_IDs"]
        assert list(actual_hsps.columns) == ["Protein_Family", "Hit_HSPs"]
        pd.testing.assert_frame_equal(actual_hits, expected_hits)
        pd.testing.assert_frame_equal(actual_hsps, expected_hsps)


def test_parity_filter_hsps_by_family(
    comprehensive_blast_xml: Path,
    boundary_blast_xml: Path,
) -> None:
    """filter_hsps_by_family matches attached filtrado_hsp_mish.py exactly."""
    for xml_path in (comprehensive_blast_xml, boundary_blast_xml):
        expected = _orig_filtrado_hsp_mish(xml_path)
        actual = filter_hsps_by_family(xml_path)

        assert list(actual.columns) == [
            "Protein_Family",
            "Total_Filtered_HSPs",
            "Avg_Identity_Filtered_HSPs (%)",
            "Avg_Filtered_HSP_Align_Length",
        ]
        pd.testing.assert_frame_equal(actual, expected, check_exact=False, rtol=1e-12, atol=1e-12)


def test_parity_count_best_hsps(
    comprehensive_blast_xml: Path,
    boundary_blast_xml: Path,
) -> None:
    """count_best_hsps matches original Count_Best_Hsp.py exactly."""
    for xml_path in (comprehensive_blast_xml, boundary_blast_xml):
        expected = _orig_count_best_hsp(xml_path)
        actual = count_best_hsps(xml_path)

        assert list(actual.columns) == [
            "Protein_Family",
            "Best_HSPs_Count",
            "Avg_Coverage",
            "Avg_Identity",
            "Avg_EValue",
        ]
        pd.testing.assert_frame_equal(actual, expected, check_exact=False, rtol=1e-12, atol=1e-12)


def test_parity_extract_multifasta_windows(
    comprehensive_blast_xml: Path,
    tmp_path: Path,
) -> None:
    """extract_multifasta_windows matches original multifasta_window_2000.py exactly."""
    orig_dir = tmp_path / "orig_multifasta"
    new_dir = tmp_path / "new_multifasta"

    orig_files = _orig_multifasta_window_2000(
        comprehensive_blast_xml,
        orig_dir,
        families=("Fibronectin", "Cadherin"),
    )
    new_files = extract_multifasta_windows(
        comprehensive_blast_xml,
        new_dir,
        families=("Fibronectin", "Cadherin"),
    )

    assert [p.name for p in new_files] == [p.name for p in orig_files]
    assert len(new_files) > 0
    # Position 185000 exceeds genome_position_limit=180000 and must NOT produce a window file
    assert not any("184000" in p.name for p in new_files)

    for orig_path, new_path in zip(orig_files, new_files, strict=True):
        assert _read_fasta_records(new_path) == _read_fasta_records(orig_path)


def test_parity_extract_genomic_coordinates(
    comprehensive_blast_xml: Path,
    tmp_path: Path,
) -> None:
    """extract_genomic_coordinates matches original Genomica_coordenadas.py across all 25 families."""
    orig_dir = tmp_path / "orig_coords"
    new_dir = tmp_path / "new_coords"

    orig_map = _orig_genomica_coordenadas(comprehensive_blast_xml, orig_dir)
    new_map = extract_genomic_coordinates(comprehensive_blast_xml, new_dir)

    assert list(new_map.keys()) == ORIGINAL_FAMILIES
    assert [p.name for p in new_map.values()] == [p.name for p in orig_map.values()]

    for family in ORIGINAL_FAMILIES:
        orig_text = orig_map[family].read_text(encoding="utf-8")
        new_text = new_map[family].read_text(encoding="utf-8")
        assert new_text == orig_text, f"Mismatch for family '{family}'"

    # Substring parity check: Protocadherin hit appears in BOTH Cadherin and Protocadherin CSVs
    cad_df = pd.read_csv(new_map["Cadherin"])
    assert "Protocadherin alpha-1" in set(cad_df["Hit_Name"])
    # Multi-HSP Fibronectin hit produces exactly 2 rows (first_hsp at 100 and last_hsp at 185000)
    fib_df = pd.read_csv(new_map["Fibronectin"])
    fn1_rows = fib_df[fib_df["Hit_Name"] == "Fibronectin type III domain protein"]
    assert list(fn1_rows["Query_Start"]) == [100, 185000]
    assert list(fn1_rows["Window_Coords"]) == ["0-2000", "184000-186000"]


def test_parity_cross_genomic_transcriptomic(
    mini_crossover_csvs: tuple[Path, Path],
    tmp_path: Path,
) -> None:
    """find_common_hit_names matches original trancript_genom_cruce.py exactly."""
    genomic_csv, transcriptomic_csv = mini_crossover_csvs

    _, _, orig_summary, orig_common_set = _orig_trancript_genom_cruce(
        genomic_csv,
        transcriptomic_csv,
        tmp_path / "orig_cross",
    )
    new_summary_path, new_common_path, new_summary = find_common_hit_names(
        genomic_csv,
        transcriptomic_csv,
        tmp_path / "new_cross",
    )

    pd.testing.assert_frame_equal(new_summary, orig_summary)
    pd.testing.assert_frame_equal(pd.read_csv(new_summary_path), orig_summary)

    actual_common_df = pd.read_csv(new_common_path)
    assert list(actual_common_df.columns) == ["Hit_Name"]
    assert set(actual_common_df["Hit_Name"]) == orig_common_set
    assert orig_common_set == {"Fibronectin shared hit A", "Fibronectin shared hit B"}
    assert int(new_summary["Total Genomic Hits"].iloc[0]) == 3
    assert int(new_summary["Total Transcriptomic Hits"].iloc[0]) == 4
    assert int(new_summary["Total Common Hits"].iloc[0]) == 2


def test_parity_extract_raw_metrics(
    comprehensive_blast_xml: Path,
    mini_reference_fasta: Path,
    tmp_path: Path,
) -> None:
    """extract_raw_metrics matches original Hit IDs, HSP counts, and unique DB counts."""
    written = extract_raw_metrics(
        xml_path=comprehensive_blast_xml,
        output_dir=tmp_path / "raw_metrics",
        db_fasta=mini_reference_fasta,
    )

    assert set(written.keys()) == {"raw_hit_ids", "raw_hsps", "db_protein_counts"}

    expected_hits = _orig_total_hit_ids(comprehensive_blast_xml)
    expected_hsps = _orig_total_hsps(comprehensive_blast_xml)
    expected_db = pd.DataFrame(
        list(count_database_proteins_by_family(mini_reference_fasta, match_mode="word").items()),
        columns=["Protein_Family", "DB_Unique_Proteins"],
    )

    pd.testing.assert_frame_equal(pd.read_csv(written["raw_hit_ids"]), expected_hits)
    pd.testing.assert_frame_equal(pd.read_csv(written["raw_hsps"]), expected_hsps)
    pd.testing.assert_frame_equal(pd.read_csv(written["db_protein_counts"]), expected_db)


def test_build_adhesome_summary_table_parity_and_totals(
    comprehensive_blast_xml: Path,
    mini_reference_fasta: Path,
) -> None:
    """build_adhesome_summary_table accurately merges metrics, normalizes hits, sorts, and totals."""
    hit_ids_df = _orig_total_hit_ids(comprehensive_blast_xml)
    total_hsps_df = _orig_total_hsps(comprehensive_blast_xml)
    filtered_df = _orig_filtrado_hsp_mish(comprehensive_blast_xml)
    db_counts_df = pd.DataFrame(
        list(count_database_proteins_by_family(mini_reference_fasta, match_mode="word").items()),
        columns=["Protein_Family", "DB_Unique_Proteins"],
    )

    summary = build_adhesome_summary_table(
        hit_ids_df=hit_ids_df,
        total_hsps_df=total_hsps_df,
        filtered_hsps_df=filtered_df,
        db_counts_df=db_counts_df,
    )

    expected_cols = [
        "Protein_Family",
        "Total_BLAST_Hits",
        "DB_Unique_Proteins",
        "Normalized_BLAST_Hits",
        "Total_HSPs",
        "Total_Filtered_HSPs",
        "Avg_Identity_Filtered_HSPs (%)",
        "Avg_Filtered_HSP_Align_Length",
    ]
    assert list(summary.columns) == expected_cols
    assert len(summary) == len(PROTEIN_FAMILIES) + 1
    assert summary["Protein_Family"].iloc[-1] == "Total"

    family_rows = summary.iloc[:-1]
    total_row = summary.iloc[-1]

    # Verify descending sort by Total_Filtered_HSPs
    assert family_rows["Total_Filtered_HSPs"].is_monotonic_decreasing

    # Verify exact Total row sums and weighted averages
    assert int(total_row["Total_BLAST_Hits"]) == int(hit_ids_df["Hit_IDs"].sum())
    assert int(total_row["Total_HSPs"]) == int(total_hsps_df["Hit_HSPs"].sum())
    assert int(total_row["Total_Filtered_HSPs"]) == int(filtered_df["Total_Filtered_HSPs"].sum())
    assert int(total_row["DB_Unique_Proteins"]) == int(db_counts_df["DB_Unique_Proteins"].sum())

    # Verify per-family normalization matches Total_BLAST_Hits / DB_Unique_Proteins
    for _, row in family_rows.iterrows():
        expected_norm = (
            row["Total_BLAST_Hits"] / row["DB_Unique_Proteins"]
            if row["DB_Unique_Proteins"] > 0
            else 0.0
        )
        assert row["Normalized_BLAST_Hits"] == pytest.approx(expected_norm)

    # Without db_counts_df, DB columns are NaN while all BLAST counts remain identical
    summary_no_db = build_adhesome_summary_table(
        hit_ids_df=hit_ids_df,
        total_hsps_df=total_hsps_df,
        filtered_hsps_df=filtered_df,
        db_counts_df=None,
    )
    assert summary_no_db["DB_Unique_Proteins"].isna().all()
    assert summary_no_db["Normalized_BLAST_Hits"].isna().all()
    assert int(summary_no_db.iloc[-1]["Total_Filtered_HSPs"]) == int(
        total_row["Total_Filtered_HSPs"]
    )


# ---------------------------------------------------------------------------
# End-to-end integration test against data/demo/
# ---------------------------------------------------------------------------


@pytest.mark.skipif(
    not (DEMO_DIR / "blastx_genome_demo.xml").exists(),
    reason="data/demo dataset not yet present",
)
def test_demo_dataset_end_to_end_pipeline_and_original_parity(tmp_path: Path) -> None:
    """Run every pipeline stage on data/demo/ and verify 100% parity with original scripts."""
    genome_xml = DEMO_DIR / "blastx_genome_demo.xml"
    transcriptome_xml = DEMO_DIR / "blastx_transcriptome_demo.xml"
    ref_fasta = DEMO_DIR / "reference_adhesins_demo.fasta"

    # 1. Raw metrics extraction
    raw_written = extract_raw_metrics(
        xml_path=genome_xml,
        output_dir=tmp_path / "raw_metrics",
        db_fasta=ref_fasta,
    )
    assert all(path.exists() for path in raw_written.values())

    # 2. Hit IDs & total HSPs parity
    hit_ids_df, total_hsps_df = count_hits_and_hsps(genome_xml)
    pd.testing.assert_frame_equal(hit_ids_df, _orig_total_hit_ids(genome_xml))
    pd.testing.assert_frame_equal(total_hsps_df, _orig_total_hsps(genome_xml))
    assert int(hit_ids_df["Hit_IDs"].sum()) > 0
    assert int(total_hsps_df["Hit_HSPs"].sum()) >= int(hit_ids_df["Hit_IDs"].sum())

    # 3. Filtered HSPs parity
    filtered_df = filter_hsps_by_family(genome_xml)
    pd.testing.assert_frame_equal(
        filtered_df,
        _orig_filtrado_hsp_mish(genome_xml),
        check_exact=False,
        rtol=1e-12,
        atol=1e-12,
    )
    assert int(filtered_df["Total_Filtered_HSPs"].sum()) > 0

    # 4. Best HSP parity
    best_df = count_best_hsps(genome_xml)
    pd.testing.assert_frame_equal(
        best_df,
        _orig_count_best_hsp(genome_xml),
        check_exact=False,
        rtol=1e-12,
        atol=1e-12,
    )
    assert int(best_df["Best_HSPs_Count"].sum()) > 0

    # 5. Adhesome summary table
    db_counts_df = pd.read_csv(raw_written["db_protein_counts"])
    summary_df = build_adhesome_summary_table(
        hit_ids_df=hit_ids_df,
        total_hsps_df=total_hsps_df,
        filtered_hsps_df=filtered_df,
        db_counts_df=db_counts_df,
    )
    assert len(summary_df) == 26
    assert summary_df["Protein_Family"].iloc[-1] == "Total"
    assert np.isfinite(summary_df["Normalized_BLAST_Hits"]).all()

    # 6. Multifasta windows parity (Fibronectin)
    orig_mf = _orig_multifasta_window_2000(genome_xml, tmp_path / "demo_orig_mf")
    new_mf = extract_multifasta_windows(genome_xml, tmp_path / "demo_new_mf")
    assert len(new_mf) > 0
    assert [p.name for p in new_mf] == [p.name for p in orig_mf]
    for orig_p, new_p in zip(orig_mf, new_mf, strict=True):
        assert _read_fasta_records(new_p) == _read_fasta_records(orig_p)

    # 7. Genomic & transcriptomic coordinates parity
    orig_gen_coords = _orig_genomica_coordenadas(genome_xml, tmp_path / "demo_orig_gen_coords")
    new_gen_coords = extract_genomic_coordinates(genome_xml, tmp_path / "demo_new_gen_coords")
    for family in ORIGINAL_FAMILIES:
        assert new_gen_coords[family].read_text(encoding="utf-8") == orig_gen_coords[
            family
        ].read_text(encoding="utf-8")

    new_trans_coords = extract_genomic_coordinates(
        transcriptome_xml,
        tmp_path / "demo_new_trans_coords",
    )

    # 8. Genomic vs transcriptomic crossover (single-family & batch directory)
    combined_cross = cross_coordinate_directories(
        genomic_dir=tmp_path / "demo_new_gen_coords",
        transcriptomic_dir=tmp_path / "demo_new_trans_coords",
        output_dir=tmp_path / "demo_crossover",
    )
    assert len(combined_cross) == 25
    assert int(combined_cross["Total Common Hits"].sum()) > 0

    # Verify single-family parity on Fibronectin
    _, _, orig_fib_cross, orig_fib_set = _orig_trancript_genom_cruce(
        new_gen_coords["Fibronectin"],
        new_trans_coords["Fibronectin"],
        tmp_path / "demo_orig_fib_cross",
    )
    _, new_fib_common_path, new_fib_cross = find_common_hit_names(
        new_gen_coords["Fibronectin"],
        new_trans_coords["Fibronectin"],
        tmp_path / "demo_new_fib_cross",
    )
    pd.testing.assert_frame_equal(new_fib_cross, orig_fib_cross)
    assert set(pd.read_csv(new_fib_common_path)["Hit_Name"]) == orig_fib_set
