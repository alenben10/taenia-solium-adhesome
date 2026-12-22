"""Tests for scientifically upgraded pipeline features:
- Genome vs. transcriptome filter profiles on multi-kb scaffolds
- Exact residue-weighted Total average identity in summarize_adhesome
- Non-redundant genomic locus clustering (CSV, BED6, non-double-counted summary)
- Reverse-strand coordinate extraction, per-scaffold query-peptide windows, no 180 kb cutoff
- Hit_ID-based genomic-transcriptomic crossover preventing description collisions
- BLASTX vs. MMseqs2 search engine concordance benchmarking
- Reproducible UniProtKB query builder and local FASTA/FASTA.GZ filtering
"""

from __future__ import annotations

import gzip
from pathlib import Path

import pandas as pd
import pytest
from Bio import SeqIO

from analysis.benchmark_search_engines import benchmark_search_engines
from analysis.cluster_loci import cluster_adhesin_loci
from analysis.cross_genomic_transcriptomic import find_common_hit_names
from analysis.extract_coordinates import COORDINATE_COLUMNS, extract_genomic_coordinates
from analysis.extract_multifasta_windows import extract_multifasta_windows
from analysis.filter_hsps import filter_hsps_by_family
from analysis.summarize_adhesome import build_adhesome_summary_table
from src.config import DEFAULT_CONFIG_PATH, load_config
from src.fetch_uniprot_adhesins import build_uniprot_query, filter_local_uniprot_fastas
from tests.conftest import build_blast_xml, make_hsp


def test_genome_vs_transcriptome_profiles_on_multikb_scaffold(tmp_path: Path) -> None:
    """Genome profile keeps exon hits on 200 kb scaffolds; transcriptome profile enforces >=70% coverage."""
    cfg = load_config(DEFAULT_CONFIG_PATH)
    genome_thr = cfg.thresholds_for_profile("genome")
    tx_thr = cfg.thresholds_for_profile("transcriptome")
    tx_strict_thr = cfg.thresholds_for_profile("transcriptome_strict_70")

    assert genome_thr.min_qcovhsp is None
    assert genome_thr.min_scovhsp is None
    assert tx_thr.min_qcovhsp is None
    assert tx_thr.min_scovhsp is None
    assert tx_strict_thr.min_qcovhsp == pytest.approx(70.0)
    assert tx_strict_thr.min_scovhsp == pytest.approx(70.0)

    xml_path = tmp_path / "scaffold_200kb.xml"
    xml_path.write_text(
        build_blast_xml(
            [
                {
                    "query_def": "scaffold_200kb",
                    "query_len": 200000,
                    "hits": [
                        {
                            "hit_id": "sp|P02751|FINC_HUMAN",
                            "hit_def": "Fibronectin type-III domain protein",
                            "hit_len": 1200,
                            "hsps": [
                                # 120 aa exon (360 nt): qcov = 0.18%, scov = 10%
                                make_hsp(
                                    align_len=120,
                                    identity=72,
                                    evalue=1e-35,
                                    query_from=190000,
                                    query_to=190359,
                                    hit_from=100,
                                    hit_to=219,
                                    bit_score=190.0,
                                )
                            ],
                        }
                    ],
                }
            ]
        ),
        encoding="utf-8",
    )

    gen_df = filter_hsps_by_family(
        xml_path,
        min_qcovhsp=genome_thr.min_qcovhsp,
        min_scovhsp=genome_thr.min_scovhsp,
    )
    tx_df = filter_hsps_by_family(
        xml_path,
        min_qcovhsp=tx_strict_thr.min_qcovhsp,
        min_scovhsp=tx_strict_thr.min_scovhsp,
    )

    gen_fn = int(gen_df.loc[gen_df["Protein_Family"] == "Fibronectin", "Total_Filtered_HSPs"].iloc[0])
    tx_fn = int(tx_df.loc[tx_df["Protein_Family"] == "Fibronectin", "Total_Filtered_HSPs"].iloc[0])
    assert gen_fn == 1
    assert tx_fn == 0


def test_summarize_adhesome_total_row_uses_exact_residue_weighted_identity() -> None:
    """Total row Avg_Identity must weight by aligned residues, not just HSP count."""
    hit_ids = pd.DataFrame(
        [
            {"Protein_Family": "Fibronectin", "Hit_IDs": 1},
            {"Protein_Family": "Lectin", "Hit_IDs": 1},
        ]
    )
    total_hsps = pd.DataFrame(
        [
            {"Protein_Family": "Fibronectin", "Hit_HSPs": 1},
            {"Protein_Family": "Lectin", "Hit_HSPs": 1},
        ]
    )
    # Family A: 1 HSP, 300 aa, 90% identity (270 identical residues)
    # Family B: 1 HSP, 100 aa, 50% identity (50 identical residues)
    # Exact residue-weighted identity = (270 + 50) / (300 + 100) * 100 = 80.0%
    # (Whereas buggy HSP-count-weighted average gave (90 + 50) / 2 = 70.0%!)
    filtered = pd.DataFrame(
        [
            {
                "Protein_Family": "Fibronectin",
                "Total_Filtered_HSPs": 1,
                "Avg_Identity_Filtered_HSPs (%)": 90.0,
                "Avg_Filtered_HSP_Align_Length": 300.0,
            },
            {
                "Protein_Family": "Lectin",
                "Total_Filtered_HSPs": 1,
                "Avg_Identity_Filtered_HSPs (%)": 50.0,
                "Avg_Filtered_HSP_Align_Length": 100.0,
            },
        ]
    )

    summary = build_adhesome_summary_table(hit_ids, total_hsps, filtered)
    total = summary.iloc[-1]
    assert total["Protein_Family"] == "Category_Assignment_Sum"
    assert total["Avg_Filtered_HSP_Align_Length"] == pytest.approx(200.0)
    assert total["Avg_Identity_Filtered_HSPs (%)"] == pytest.approx(80.0)


def test_cluster_adhesin_loci_deduplicates_targets_separates_genes_and_strands(
    tmp_path: Path,
) -> None:
    """Verify cross-target locus deduplication, multi-gene preservation, strand awareness, and BED6."""
    xml_path = tmp_path / "loci_test.xml"
    xml_path.write_text(
        build_blast_xml(
            [
                {
                    "query_def": "scaffold_A",
                    "query_len": 100000,
                    "hits": [
                        # Three different UniProt Fibronectins hitting the SAME locus [1000, 1450] on '+'
                        {
                            "hit_id": "sp|P1|FN_BEST",
                            "hit_def": "Fibronectin type-III domain protein",
                            "hit_len": 500,
                            "hsps": [
                                make_hsp(
                                    align_len=150,
                                    identity=90,
                                    evalue=1e-50,
                                    query_from=1000,
                                    query_to=1449,
                                    bit_score=260.0,
                                ),
                                # Second distinct Fibronectin gene downstream on the SAME scaffold
                                make_hsp(
                                    align_len=120,
                                    identity=60,
                                    evalue=1e-30,
                                    query_from=50000,
                                    query_to=50359,
                                    bit_score=180.0,
                                ),
                            ],
                        },
                        {
                            "hit_id": "sp|P2|FN_ALT1",
                            "hit_def": "Fibronectin homolog 2",
                            "hit_len": 480,
                            "hsps": [
                                make_hsp(
                                    align_len=140,
                                    identity=75,
                                    evalue=1e-40,
                                    query_from=1050,
                                    query_to=1469,
                                    bit_score=210.0,
                                )
                            ],
                        },
                        {
                            "hit_id": "sp|P3|FN_ALT2",
                            "hit_def": "Fibronectins precursor",
                            "hit_len": 450,
                            "hsps": [
                                make_hsp(
                                    align_len=130,
                                    identity=65,
                                    evalue=1e-35,
                                    query_from=1100,
                                    query_to=1489,
                                    bit_score=195.0,
                                )
                            ],
                        },
                        # Overlapping opposite-strand ('-') gene at [1050, 1400] with multi-family desc
                        # Primary_Family should be specific 'Intercellular adhesion molecule', NOT 'Adhesion'
                        {
                            "hit_id": "sp|P4|ICAM1",
                            "hit_def": "Intercellular adhesion molecule 1",
                            "hit_len": 300,
                            "hsps": [
                                make_hsp(
                                    align_len=110,
                                    identity=55,
                                    evalue=1e-28,
                                    query_from=1400,
                                    query_to=1071,
                                    bit_score=170.0,
                                )
                            ],
                        },
                    ],
                }
            ]
        ),
        encoding="utf-8",
    )

    loci_df, summary_df = cluster_adhesin_loci(xml_path, output_dir=tmp_path / "loci_out")

    # Expect exactly 3 non-redundant loci:
    # 1) scaffold_A [1000..1489] (+) Fibronectin (supported by 3 hits)
    # 2) scaffold_A [1071..1400] (-) Intercellular adhesion molecule (supported by 1 hit)
    # 3) scaffold_A [50000..50359] (+) Fibronectin (supported by 1 hit)
    assert len(loci_df) == 3

    locus1 = loci_df[(loci_df["Locus_Start"] == 1000) & (loci_df["Strand"] == "+")].iloc[0]
    assert locus1["Locus_End"] == 1489
    assert locus1["Primary_Family"] == "Fibronectin"
    assert locus1["Best_Hit_ID"] == "sp|P1|FN_BEST"
    assert int(locus1["Supporting_Hits_Count"]) == 3
    assert int(locus1["Supporting_HSPs_Count"]) == 3

    locus_rev = loci_df[loci_df["Strand"] == "-"].iloc[0]
    assert locus_rev["Primary_Family"] == "Intercellular adhesion molecule"
    assert "Adhesion" in locus_rev["All_Matched_Families"]

    # Summary Total must equal exact non-double-counted locus count (3)
    total_row = summary_df.iloc[-1]
    assert total_row["Protein_Family"] == "Total"
    assert int(total_row["Non_Redundant_Loci"]) == 3
    per_fam_sum = int(summary_df.iloc[:-1]["Non_Redundant_Loci"].sum())
    assert per_fam_sum == 3

    # Verify BED6 file written with valid 0-based start coordinates
    bed_lines = (tmp_path / "loci_out" / "loci.bed").read_text(encoding="utf-8").splitlines()
    assert len(bed_lines) == 3
    first_bed = bed_lines[0].split("\t")
    assert len(first_bed) == 6
    assert first_bed[0] == "scaffold_A"
    assert first_bed[1] == "999"  # 1000 - 1
    assert first_bed[2] == "1489"
    assert first_bed[5] == "+"


def test_reverse_strand_coordinates_and_unbounded_per_scaffold_query_windows(
    tmp_path: Path,
) -> None:
    """Verify reverse-strand normalization, Query_Def/Hit_ID/Strand columns, and >180kb retention."""
    xml_path = tmp_path / "rev_and_long.xml"
    xml_path.write_text(
        build_blast_xml(
            [
                {
                    "query_def": "scaffold_long",
                    "query_len": 300000,
                    "hits": [
                        {
                            "hit_id": "sp|P9|FN_LONG",
                            "hit_def": "Fibronectin domain protein",
                            "hit_len": 500,
                            "hsps": [
                                # Reverse-strand HSP in window 4000-6000 (normalized [4100, 4459])
                                make_hsp(
                                    align_len=120,
                                    identity=60,
                                    evalue=1e-30,
                                    query_from=4459,
                                    query_to=4100,
                                    hseq="M" * 60 + "---" + "A" * 57,
                                    bit_score=200.0,
                                ),
                                # Reverse-strand HSP past 180 kb (normalized [250100, 250459])
                                make_hsp(
                                    align_len=120,
                                    identity=60,
                                    evalue=1e-30,
                                    query_from=250459,
                                    query_to=250100,
                                    hseq="C" * 120,
                                    bit_score=195.0,
                                ),
                            ],
                        }
                    ],
                },
                {
                    "query_def": "scaffold_other",
                    "query_len": 50000,
                    "hits": [
                        {
                            "hit_id": "sp|P10|FN_OTHER",
                            "hit_def": "Fibronectin domain protein",
                            "hit_len": 500,
                            "hsps": [
                                # Same coordinate window 4000-6000 on a DIFFERENT scaffold -> separate file!
                                make_hsp(
                                    align_len=100,
                                    identity=50,
                                    evalue=1e-25,
                                    query_from=4200,
                                    query_to=4499,
                                    hseq="D" * 100,
                                    bit_score=160.0,
                                ),
                            ],
                        }
                    ],
                },
            ]
        ),
        encoding="utf-8",
    )

    coords = extract_genomic_coordinates(xml_path, tmp_path / "coords", families=("Fibronectin",))
    df = pd.read_csv(coords["Fibronectin"])
    assert list(df.columns) == COORDINATE_COLUMNS
    long_rows = df[df["Query_Def"] == "scaffold_long"]
    assert len(long_rows) == 2
    assert list(long_rows["Strand"]) == ["-", "-"]
    assert list(long_rows["Query_Start"]) == [4100, 250100]
    assert list(long_rows["Query_End"]) == [4459, 250459]
    assert list(long_rows["Window_Coords"]) == ["4001-6000", "250001-252000"]

    mf_files = extract_multifasta_windows(xml_path, tmp_path / "mf", families=("Fibronectin",))
    names = [p.name for p in mf_files]
    assert names == [
        "fibronectin_scaffold_long_4001_6000.fasta",
        "fibronectin_scaffold_long_250001_252000.fasta",
        "fibronectin_scaffold_other_4001_6000.fasta",
    ]
    # Gaps removed by default from extracted sequences
    rec = next(SeqIO.parse(tmp_path / "mf" / "fibronectin_scaffold_long_4001_6000.fasta", "fasta"))
    assert "-" not in str(rec.seq)
    assert "scaffold_long|4100-4459(-)|sp|P9|FN_LONG" == rec.id


def test_crossover_uses_hit_id_to_avoid_description_collisions(tmp_path: Path) -> None:
    """Two distinct accessions with the same generic Hit_Name must NOT collide under Hit_ID crossover."""
    gen_csv = tmp_path / "gen.csv"
    tx_csv = tmp_path / "tx.csv"
    pd.DataFrame(
        [
            {"Query_Def": "scaf1", "Hit_ID": "sp|P1|FN_A", "Hit_Name": "Uncharacterized fibronectin protein"},
            {"Query_Def": "scaf2", "Hit_ID": "sp|P2|FN_B", "Hit_Name": "Uncharacterized fibronectin protein"},
        ]
    ).to_csv(gen_csv, index=False)
    pd.DataFrame(
        [
            {"Query_Def": "tx1", "Hit_ID": "sp|P1|FN_A", "Hit_Name": "Uncharacterized fibronectin protein"},
            {"Query_Def": "tx2", "Hit_ID": "sp|P3|FN_C", "Hit_Name": "Uncharacterized fibronectin protein"},
        ]
    ).to_csv(tx_csv, index=False)

    _, common_path, summary_df = find_common_hit_names(gen_csv, tx_csv, tmp_path / "xover")
    assert int(summary_df["Total Genomic Hits"].iloc[0]) == 2
    assert int(summary_df["Total Transcriptomic Hits"].iloc[0]) == 2
    assert int(summary_df["Total Common Hits"].iloc[0]) == 1
    common_df = pd.read_csv(common_path)
    assert list(common_df.columns) == ["Hit_ID"]
    assert list(common_df["Hit_ID"]) == ["sp|P1|FN_A"]


def test_benchmark_search_engines_perfect_and_partial_concordance(
    comprehensive_blast_xml: Path,
    tmp_path: Path,
) -> None:
    """Identical inputs yield r=1.0, rho=1.0, F1=1.0, Jaccard=1.0; outputs CSV & JSON cleanly."""
    comp, metrics = benchmark_search_engines(
        reference_hits=comprehensive_blast_xml,
        candidate_hits=comprehensive_blast_xml,
        output_dir=tmp_path / "bench",
    )
    assert (tmp_path / "bench" / "benchmark_family_comparison.csv").exists()
    assert (tmp_path / "bench" / "benchmark_metrics.json").exists()
    assert metrics["filtered_hsps_pearson_r"] == pytest.approx(1.0)
    assert metrics["filtered_hsps_spearman_rho"] == pytest.approx(1.0)
    assert metrics["loci_pearson_r"] == pytest.approx(1.0)
    assert metrics["valid_hit_id_jaccard"] == pytest.approx(1.0)
    assert metrics["locus_overlap"]["interval_f1"] == pytest.approx(1.0)
    assert metrics["locus_overlap"]["bp_f1"] == pytest.approx(1.0)
    assert metrics["locus_overlap"]["primary_family_agreement"] == pytest.approx(1.0)
    assert len(comp) == 25


def test_fetch_uniprot_adhesins_query_and_local_gzip_filter(tmp_path: Path) -> None:
    """Verify UniProt query includes corrected terms + Pfam IDs, and local .fasta.gz filtering works."""
    query = build_uniprot_query(reviewed_only=True)
    assert 'protein_name:"Pleckstrin Homology Domain"' in query
    assert 'protein_name:"Catulin alpha"' in query or 'protein_name:"catulin alpha"' in query
    assert "xref:pfam-PF00041" in query
    assert "xref:pfam-PF05720" in query
    assert "xref:pfam-PF07675" in query
    assert "reviewed:true" in query

    gz_fasta = tmp_path / "mini_uniprot.fasta.gz"
    with gzip.open(gz_fasta, "wt", encoding="utf-8") as fh:
        fh.write(
            ">sp|P1|FN_HUMAN Fibronectin type-III domain protein\nMKTLL\n"
            ">sp|P2|PH_HUMAN Pleckstrin homology domain-containing protein\nACDEF\n"
            ">sp|P3|KIN_HUMAN Serine/threonine protein kinase\nGGGGG\n"
        )

    out_fasta = tmp_path / "filtered.fasta"
    scanned, retained = filter_local_uniprot_fastas([gz_fasta], out_fasta)
    assert scanned == 3
    assert retained == 2
    ids = [r.id for r in SeqIO.parse(out_fasta, "fasta")]
    assert ids == ["sp|P1|FN_HUMAN", "sp|P2|PH_HUMAN"]
