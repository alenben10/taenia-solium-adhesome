"""Tests for reference DB deduplication, optional coverage/bitscore modes, and dataset comparison."""

from __future__ import annotations

from pathlib import Path

import pandas as pd
import pytest

from analysis.compare_datasets import compare_adhesome_summaries
from analysis.count_best_hsp import count_best_hsps
from analysis.filter_hsps import filter_hsps_by_family
from src.blast_parser import HspRecord
from src.hsp_filters import compute_qcovhsp, compute_scovhsp, is_hsp_valid, select_best_hsp
from src.prepare_reference_db import deduplicate_fasta_by_title
from tests.conftest import build_blast_xml, make_hsp


def test_deduplicate_fasta_by_title_removes_duplicates_and_counts(tmp_path: Path) -> None:
    fasta_a = tmp_path / "part_a.fasta"
    fasta_b = tmp_path / "part_b.fasta"
    fasta_a.write_text(
        ">sp|P1|FINC_1 Fibronectin protein\nAAAA\n"
        ">sp|P1|FINC_1 Fibronectin protein\nAAAA\n"
        ">sp|P2|LEC_1 C-type lectin\nCCCC",  # intentionally omit trailing newline
        encoding="utf-8",
    )
    fasta_b.write_text(
        ">sp|P2|LEC_1 C-type lectin\nCCCC\n"
        ">sp|P3|CAD_1 Cadherin domain protein\nGGGG\n",
        encoding="utf-8",
    )

    out_fasta = tmp_path / "unique.fasta"
    counts_csv = tmp_path / "counts.csv"
    total_read, unique_written, df = deduplicate_fasta_by_title(
        [fasta_a, fasta_b], out_fasta, counts_csv=counts_csv
    )

    assert total_read == 5
    assert unique_written == 3
    out_text = out_fasta.read_text(encoding="utf-8")
    assert out_text.count(">") == 3
    assert "CCCC>" not in out_text
    assert counts_csv.exists()

    counts = dict(zip(df["Protein_Family"], df["DB_Unique_Proteins"]))
    assert counts["Fibronectin"] == 1
    assert counts["Lectin"] == 1
    assert counts["Cadherin"] == 1


def test_optional_qcov_and_scov_filtering() -> None:
    hsp_high_cov = HspRecord(
        align_len=100,
        identity=50,
        evalue=1e-20,
        query_from=1,
        query_to=300,
        hit_from=1,
        hit_to=100,
        bit_score=180.0,
    )
    hsp_low_cov = HspRecord(
        align_len=60,
        identity=30,
        evalue=1e-15,
        query_from=1,
        query_to=180,
        hit_from=1,
        hit_to=60,
        bit_score=95.0,
    )

    # Query length 350 nt -> high_cov qcov = 300/350 = 85.7%, low_cov = 180/350 = 51.4%
    # Hit length 120 aa -> high_cov scov = 100/120 = 83.3%, low_cov = 60/120 = 50.0%
    assert compute_qcovhsp(hsp_high_cov, 350) == pytest.approx(300 / 350 * 100)
    assert compute_scovhsp(hsp_high_cov, 120) == pytest.approx(100 / 120 * 100)

    # Without coverage cutoffs (default), both are valid
    assert is_hsp_valid(hsp_high_cov, query_len=350, hit_len=120)
    assert is_hsp_valid(hsp_low_cov, query_len=350, hit_len=120)

    # With >= 70% qcov and scov cutoffs, only high_cov passes
    assert is_hsp_valid(
        hsp_high_cov, query_len=350, hit_len=120, min_qcovhsp=70.0, min_scovhsp=70.0
    )
    assert not is_hsp_valid(
        hsp_low_cov, query_len=350, hit_len=120, min_qcovhsp=70.0, min_scovhsp=70.0
    )


def test_select_best_hsp_bitscore_mode_and_cli_integration(tmp_path: Path) -> None:
    hsp_short = HspRecord(
        align_len=60,
        identity=40,
        evalue=1e-15,
        query_from=1,
        query_to=180,
        hit_from=1,
        hit_to=60,
        bit_score=110.0,
    )
    hsp_high_bit = HspRecord(
        align_len=120,
        identity=80,
        evalue=1e-40,
        query_from=200,
        query_to=559,
        hit_from=1,
        hit_to=120,
        bit_score=250.0,
    )
    hsp_same_bit_longer = HspRecord(
        align_len=140,
        identity=82,
        evalue=1e-42,
        query_from=600,
        query_to=1019,
        hit_from=1,
        hit_to=140,
        bit_score=250.0,
    )

    assert select_best_hsp([hsp_short, hsp_high_bit], selection_mode="original") == hsp_short
    assert select_best_hsp([hsp_short, hsp_high_bit], selection_mode="bitscore") == hsp_high_bit
    assert (
        select_best_hsp([hsp_high_bit, hsp_same_bit_longer], selection_mode="bitscore")
        == hsp_same_bit_longer
    )

    xml_path = tmp_path / "cov_test.xml"
    xml_path.write_text(
        build_blast_xml(
            [
                {
                    "query_def": "contig_1",
                    "query_len": 400,
                    "hits": [
                        {
                            "hit_id": "sp|1|FN",
                            "hit_def": "Fibronectin domain protein",
                            "hit_len": 120,
                            "hsps": [
                                make_hsp(
                                    align_len=100,
                                    identity=60,
                                    evalue=1e-30,
                                    query_from=1,
                                    query_to=300,
                                    hit_from=1,
                                    hit_to=100,
                                    bit_score=220.0,
                                ),
                                make_hsp(
                                    align_len=60,
                                    identity=35,
                                    evalue=1e-12,
                                    query_from=1,
                                    query_to=180,
                                    hit_from=1,
                                    hit_to=60,
                                    bit_score=90.0,
                                ),
                            ],
                        }
                    ],
                }
            ]
        ),
        encoding="utf-8",
    )

    filtered_strict = filter_hsps_by_family(xml_path, min_qcovhsp=70.0, min_scovhsp=70.0)
    fn_row = filtered_strict[filtered_strict["Protein_Family"] == "Fibronectin"].iloc[0]
    assert fn_row["Total_Filtered_HSPs"] == 1
    assert fn_row["Avg_Filtered_HSP_Align_Length"] == pytest.approx(100.0)

    best_bit = count_best_hsps(xml_path, selection_mode="bitscore", min_qcovhsp=0.0, min_scovhsp=0.0)
    assert best_bit.loc[0, "Avg_Identity"] == pytest.approx(60.0)


def test_compare_adhesome_summaries(tmp_path: Path) -> None:
    df_mex = pd.DataFrame(
        [
            {"Protein_Family": "Fibronectin", "Total_Filtered_HSPs": 16206, "Normalized_BLAST_Hits": 0.218},
            {"Protein_Family": "Lectin", "Total_Filtered_HSPs": 7039, "Normalized_BLAST_Hits": 0.278},
            {"Protein_Family": "Total", "Total_Filtered_HSPs": 23245, "Normalized_BLAST_Hits": 0.25},
        ]
    )
    df_hua = pd.DataFrame(
        [
            {"Protein_Family": "Fibronectin", "Total_Filtered_HSPs": 16827, "Normalized_BLAST_Hits": 0.268},
            {"Protein_Family": "Lectin", "Total_Filtered_HSPs": 7611, "Normalized_BLAST_Hits": 0.333},
            {"Protein_Family": "Total", "Total_Filtered_HSPs": 24438, "Normalized_BLAST_Hits": 0.30},
        ]
    )

    hsp_mat, norm_mat = compare_adhesome_summaries(
        {"mexico": df_mex, "huancayo": df_hua}, output_dir=tmp_path
    )

    assert (tmp_path / "filtered_hsps_comparison.csv").exists()
    assert (tmp_path / "normalized_hits_comparison.csv").exists()
    assert hsp_mat.loc[0, "Protein_Family"] == "Fibronectin"
    assert hsp_mat.loc[0, "Combined_Filtered_HSPs"] == 16206 + 16827
    assert hsp_mat.iloc[-1]["Protein_Family"] == "Category_Assignment_Sum"
    assert hsp_mat.iloc[-1]["Combined_Filtered_HSPs"] == 16206 + 16827 + 7039 + 7611
    assert list(norm_mat["Protein_Family"]) == ["Fibronectin", "Lectin"]
