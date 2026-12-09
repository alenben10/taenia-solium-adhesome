"""Integration and Methods-compliance tests across all pipeline modules and data/demo/.

Verifies:
1. Exact count parity for raw BLAST Hit IDs, raw HSPs, reference DB counts, and crossover.
2. Exact Landa et al. (2025) Methods compliance for HSP filtering (E <= 1e-10,
   identity >= 30%, align_len >= 50 aa, qcovhsp & scovhsp >= 70%, non-overlapping
   HSP removal), best-HSP selection (highest bitscore, ties by longest alignment,
   one per query-family retaining qcovhsp & scovhsp), and normalized summary tables.
3. End-to-end execution of every pipeline stage on the reduced data/demo/ dataset.
"""

from __future__ import annotations

import re
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Sequence

import numpy as np
import pandas as pd
import pytest
from Bio import SeqIO

from analysis.compare_datasets import compare_adhesome_summaries
from analysis.count_best_hsp import BEST_HSP_RECORD_COLUMNS, BEST_HSP_SUMMARY_COLUMNS, count_best_hsps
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

DEMO_DIR: Path = REPO_ROOT / "data" / "demo"


def _orig_get_protein_family_word(
    hit_description: str,
    protein_families: Sequence[str] = PROTEIN_FAMILIES,
) -> list[str]:
    families_found: list[str] = []
    for family in protein_families:
        if family == "Adhesion":
            pattern = rf"\b{family.lower()}s?\b"
        else:
            pattern = r"\b" + re.escape(family.lower()) + r"\b"
        if re.search(pattern, hit_description.lower()):
            families_found.append(family)
    return families_found


def _orig_total_hit_ids(xml_path: Path) -> pd.DataFrame:
    tree = ET.parse(xml_path)
    root = tree.getroot()
    counts = {family: 0 for family in PROTEIN_FAMILIES}
    for hit in root.findall(".//Hit"):
        hit_def = hit.find("Hit_def").text or ""  # type: ignore[union-attr]
        for family in _orig_get_protein_family_word(hit_def, PROTEIN_FAMILIES):
            counts[family] += 1
    return pd.DataFrame(list(counts.items()), columns=["Protein_Family", "Hit_IDs"])


def _orig_total_hsps(xml_path: Path) -> pd.DataFrame:
    tree = ET.parse(xml_path)
    root = tree.getroot()
    counts = {family: 0 for family in PROTEIN_FAMILIES}
    for hit in root.findall(".//Hit"):
        hit_def = hit.find("Hit_def").text or ""  # type: ignore[union-attr]
        for family in _orig_get_protein_family_word(hit_def, PROTEIN_FAMILIES):
            counts[family] += len(hit.findall(".//Hsp"))
    return pd.DataFrame(list(counts.items()), columns=["Protein_Family", "Hit_HSPs"])


def test_parity_count_hits_and_hsps(
    comprehensive_blast_xml: Path,
    boundary_blast_xml: Path,
) -> None:
    """count_hits_and_hsps matches original total_Hit_IDs.py and total_Hsps.py exactly."""
    for xml_path in (comprehensive_blast_xml, boundary_blast_xml):
        actual_hits, actual_hsps = count_hits_and_hsps(xml_path)
        pd.testing.assert_frame_equal(actual_hits, _orig_total_hit_ids(xml_path))
        pd.testing.assert_frame_equal(actual_hsps, _orig_total_hsps(xml_path))


def test_parity_extract_raw_metrics(
    comprehensive_blast_xml: Path,
    mini_reference_fasta: Path,
    tmp_path: Path,
) -> None:
    """extract_raw_metrics writes exact Hit IDs, HSP counts, and deduplicated DB counts."""
    written = extract_raw_metrics(
        xml_path=comprehensive_blast_xml,
        output_dir=tmp_path / "raw_metrics",
        db_fasta=mini_reference_fasta,
    )
    assert set(written.keys()) == {"raw_hit_ids", "raw_hsps", "db_protein_counts"}

    expected_db = pd.DataFrame(
        list(count_database_proteins_by_family(mini_reference_fasta, match_mode="word").items()),
        columns=["Protein_Family", "DB_Unique_Proteins"],
    )
    pd.testing.assert_frame_equal(pd.read_csv(written["raw_hit_ids"]), _orig_total_hit_ids(comprehensive_blast_xml))
    pd.testing.assert_frame_equal(pd.read_csv(written["raw_hsps"]), _orig_total_hsps(comprehensive_blast_xml))
    pd.testing.assert_frame_equal(pd.read_csv(written["db_protein_counts"]), expected_db)


def test_parity_cross_genomic_transcriptomic(
    mini_crossover_csvs: tuple[Path, Path],
    tmp_path: Path,
) -> None:
    """find_common_hit_names computes exact set intersection and summary counts."""
    genomic_csv, transcriptomic_csv = mini_crossover_csvs
    summary_path, common_path, summary_df = find_common_hit_names(
        genomic_csv,
        transcriptomic_csv,
        tmp_path / "crossover",
    )

    assert summary_path.exists()
    assert common_path.exists()
    assert int(summary_df["Total Genomic Hits"].iloc[0]) == 3
    assert int(summary_df["Total Transcriptomic Hits"].iloc[0]) == 4
    assert int(summary_df["Total Common Hits"].iloc[0]) == 2
    assert set(pd.read_csv(common_path)["Hit_Name"]) == {
        "Fibronectin shared hit A",
        "Fibronectin shared hit B",
    }


def test_filter_hsps_and_best_hsp_paper_methods(tmp_path: Path) -> None:
    """Verify paper Methods defaults: qcov/scov >= 70%, bitscore best-HSP per query-family."""
    genome_xml = DEMO_DIR / "blastx_genome_demo.xml"
    if not genome_xml.exists():
        pytest.skip("data/demo dataset not present")

    filtered_df = filter_hsps_by_family(genome_xml)
    counts = dict(zip(filtered_df["Protein_Family"], filtered_df["Total_Filtered_HSPs"]))

    # Low-coverage Immunoglobulin and low-identity Claudin negative controls must be filtered out
    assert counts["Immunoglobulin"] == 0
    assert counts["Claudin"] == 0
    # Valid locus hits passing >= 70% qcov & scov must survive
    assert counts["Fibronectin"] >= 4
    assert counts["Lectin"] == 2
    assert counts["Cadherin"] == 1
    assert counts["Dystrophin"] == 1

    # Disabling coverage cutoffs recovers the multi-kb scaffold & low-cov Ig hits
    filtered_no_cov = filter_hsps_by_family(genome_xml, min_qcovhsp=0.0, min_scovhsp=0.0)
    assert int(filtered_no_cov["Total_Filtered_HSPs"].sum()) > int(filtered_df["Total_Filtered_HSPs"].sum())

    # Best HSP per query-family retains both Avg_QCovHSP and Avg_SCovHSP >= 70%
    records_csv = tmp_path / "best_records.csv"
    best_df = count_best_hsps(genome_xml, records_output=records_csv)
    assert list(best_df.columns) == BEST_HSP_SUMMARY_COLUMNS
    assert (best_df["Avg_QCovHSP"] >= 70.0).all()
    assert (best_df["Avg_SCovHSP"] >= 70.0).all()

    rec_df = pd.read_csv(records_csv)
    assert list(rec_df.columns) == BEST_HSP_RECORD_COLUMNS
    # Tsol_locus_001_FN had 2 valid Fibronectin hits (bitscores 225.4 & 198.2) -> only 225.4 kept!
    locus1_fn = rec_df[(rec_df["Query_Def"] == "Tsol_locus_001_FN") & (rec_df["Protein_Family"] == "Fibronectin")]
    assert len(locus1_fn) == 1
    assert float(locus1_fn["BitScore"].iloc[0]) == pytest.approx(225.4)


@pytest.mark.skipif(
    not (DEMO_DIR / "blastx_genome_demo.xml").exists(),
    reason="data/demo dataset not present",
)
def test_demo_dataset_end_to_end_pipeline(tmp_path: Path) -> None:
    """Run every pipeline stage end-to-end on data/demo/ under default paper Methods."""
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

    # 2. Raw hits & HSPs
    hit_ids_df, total_hsps_df = count_hits_and_hsps(genome_xml)
    pd.testing.assert_frame_equal(hit_ids_df, _orig_total_hit_ids(genome_xml))
    pd.testing.assert_frame_equal(total_hsps_df, _orig_total_hsps(genome_xml))

    # 3. Filtered HSPs (paper Methods defaults: qcov & scov >= 70%)
    filtered_df = filter_hsps_by_family(genome_xml)
    assert int(filtered_df["Total_Filtered_HSPs"].sum()) > 0

    # 4. Best HSP per query-family (bitscore default)
    best_df = count_best_hsps(genome_xml)
    assert int(best_df["Best_HSPs_Count"].sum()) > 0
    assert (best_df["Avg_QCovHSP"] >= 70.0).all()
    assert (best_df["Avg_SCovHSP"] >= 70.0).all()

    # 5. Summary tables (genome & transcriptome) + cross-dataset comparison
    db_counts_df = pd.read_csv(raw_written["db_protein_counts"])
    genome_summary = build_adhesome_summary_table(
        hit_ids_df=hit_ids_df,
        total_hsps_df=total_hsps_df,
        filtered_hsps_df=filtered_df,
        db_counts_df=db_counts_df,
    )
    assert len(genome_summary) == 26
    assert genome_summary["Protein_Family"].iloc[-1] == "Total"
    assert np.isfinite(genome_summary["Normalized_BLAST_Hits"]).all()

    tx_hits, tx_hsps = count_hits_and_hsps(transcriptome_xml)
    tx_filt = filter_hsps_by_family(transcriptome_xml)
    tx_summary = build_adhesome_summary_table(tx_hits, tx_hsps, tx_filt, db_counts_df)

    hsp_cmp, norm_cmp = compare_adhesome_summaries(
        {"genome": genome_summary, "transcriptome": tx_summary},
        output_dir=tmp_path / "comparison",
    )
    assert int(hsp_cmp.iloc[-1]["Combined_Filtered_HSPs"]) > 0
    assert len(norm_cmp) == 25

    # 6. Multifasta windows (4 distinct 2kb Fibronectin windows from Tsol_scaffold_FN_cluster + loci)
    mf_files = extract_multifasta_windows(genome_xml, tmp_path / "multifasta")
    assert [p.name for p in mf_files] == [
        "fibronectin_0_2000.fasta",
        "fibronectin_2000_4000.fasta",
        "fibronectin_4000_6000.fasta",
        "fibronectin_6000_8000.fasta",
    ]
    for path in mf_files:
        assert len(list(SeqIO.parse(path, "fasta"))) >= 1

    # 7. Genomic & transcriptomic coordinates + crossover
    gen_coords = extract_genomic_coordinates(genome_xml, tmp_path / "gen_coords")
    tx_coords = extract_genomic_coordinates(transcriptome_xml, tmp_path / "tx_coords")
    assert len(gen_coords) == 25
    assert len(tx_coords) == 25

    # Multi-HSP scaffold hit (A0A0R3V102_TAESO) should yield 2 rows (first & last window)
    fn_coords_df = pd.read_csv(gen_coords["Fibronectin"])
    multi_rows = fn_coords_df[fn_coords_df["Hit_Name"].str.contains("adhesion-like factor B")]
    assert list(multi_rows["Window_Coords"]) == ["0-2000", "4000-6000"]

    combined_cross = cross_coordinate_directories(
        genomic_dir=tmp_path / "gen_coords",
        transcriptomic_dir=tmp_path / "tx_coords",
        output_dir=tmp_path / "crossover",
    )
    assert len(combined_cross) == 25
    assert int(combined_cross["Total Common Hits"].sum()) >= 8
