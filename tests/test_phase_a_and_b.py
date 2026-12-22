"""Comprehensive regression & feature tests for consensus Phase A fixes and Phase B modules."""

from __future__ import annotations

import gzip
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from analysis.analyze_rnaseq_expression import run_rnaseq_analysis
from analysis.annotate_orthology import annotate_orthology
from analysis.audit_assemblies import run_assembly_qc, run_miniprot_audit
from analysis.benchmark_search_engines import _locus_overlap_metrics
from analysis.cluster_loci import cluster_adhesin_loci
from analysis.compare_datasets import compare_adhesome_summaries
from analysis.deconvolve_adhesome import deconvolve_adhesome
from analysis.extract_multifasta_windows import extract_multifasta_windows
from analysis.reconcile_gff3_loci import reconcile_gff3_loci
from analysis.summarize_adhesome import build_adhesome_summary_table
from src.blast_parser import (
    MMSEQS_DEFAULT_COLUMNS,
    extract_canonical_accession,
    iter_blast_hits,
    iter_mmseqs_hits,
)
from src.config import REPO_ROOT
from src.fetch_uniprot_adhesins import filter_out_taxid
from tests.conftest import build_blast_xml, make_hsp


# ---------------------------------------------------------------------------
# Phase A Regression Tests
# ---------------------------------------------------------------------------


def test_blastx_negative_frame_with_ascending_coords_assigns_minus_strand(tmp_path: Path) -> None:
    """Authentic NCBI BLASTX XML uses ascending query_from < query_to with Hsp_query-frame < 0."""
    xml_path = tmp_path / "neg_frame_blastx.xml"
    xml_path.write_text(
        build_blast_xml(
            [
                {
                    "query_def": "contig_neg",
                    "query_len": 5000,
                    "hits": [
                        {
                            "hit_id": "gnl|BL_ORD_ID|42",
                            "accession": "42",
                            "hit_def": "sp|P02751|FINC_HUMAN Fibronectin type-III domain protein",
                            "hit_len": 300,
                            "hsps": [
                                make_hsp(
                                    align_len=95,
                                    identity=50,
                                    evalue=1e-25,
                                    query_from=16,
                                    query_to=300,
                                    query_frame=-3,
                                    bit_score=180.0,
                                ),
                                make_hsp(
                                    align_len=80,
                                    identity=42,
                                    evalue=1e-20,
                                    query_from=100,
                                    query_to=339,
                                    query_frame=2,
                                    bit_score=150.0,
                                ),
                            ],
                        }
                    ],
                }
            ]
        ),
        encoding="utf-8",
    )

    hits = list(iter_blast_hits(xml_path))
    assert len(hits) == 1
    # gnl|BL_ORD_ID|42 recovered stable UniProt ID from Hit_def!
    assert hits[0].hit_id == "sp|P02751|FINC_HUMAN"
    assert extract_canonical_accession(hits[0].hit_id) == "P02751"
    assert hits[0].hit_def == "Fibronectin type-III domain protein"
    assert hits[0].hsps[0].query_frame == -3
    assert hits[0].hsps[0].strand == "-"
    assert hits[0].hsps[1].query_frame == 2
    assert hits[0].hsps[1].strand == "+"

    # Opposing strands on overlapping coords must remain 2 distinct intervals
    loci_df, _ = cluster_adhesin_loci(xml_path)
    assert len(loci_df) == 2
    assert set(loci_df["Strand"]) == {"+", "-"}


def test_mmseqs_non_contiguous_query_guard(tmp_path: Path) -> None:
    """Non-contiguous MMseqs2 query blocks raise ValueError by default, and merge when allowed."""
    tsv = tmp_path / "non_contig.tsv"
    header = "\t".join(MMSEQS_DEFAULT_COLUMNS)
    row_a = "\t".join(["q1", "P1", "60", "80", "1e-25", "1", "240", "1", "80", "150", "500", "100", "q1", "sp|P1|FN Fibronectin", "M" * 80, "M" * 80])
    row_b = "\t".join(["q2", "P2", "60", "80", "1e-25", "1", "240", "1", "80", "150", "500", "100", "q2", "sp|P2|CAD Cadherin", "A" * 80, "A" * 80])
    row_a2 = "\t".join(["q1", "P1", "65", "85", "1e-28", "300", "554", "1", "85", "165", "500", "100", "q1", "sp|P1|FN Fibronectin", "C" * 85, "C" * 85])
    tsv.write_text("\n".join([header, row_a, row_b, row_a2]) + "\n", encoding="utf-8")

    with pytest.raises(ValueError, match="Non-contiguous"):
        list(iter_mmseqs_hits(tsv))

    merged = list(iter_mmseqs_hits(tsv, allow_non_contiguous=True))
    assert len(merged) == 2
    q1_hit = [h for h in merged if h.query_def == "q1"][0]
    assert len(q1_hit.hsps) == 2


def test_benchmark_overlap_rejects_gpt_false_perfect_counterexample() -> None:
    """GPT Astra 6.3 counterexample (1-bp touching + split intervals) must NOT report 1.0."""
    ref_df = pd.DataFrame(
        [
            {"Query_Def": "scaf1", "Strand": "+", "Locus_Start": 1, "Locus_End": 150, "Primary_Family": "Fibronectin"},
            {"Query_Def": "scaf1", "Strand": "+", "Locus_Start": 301, "Locus_End": 450, "Primary_Family": "Fibronectin"},
            {"Query_Def": "scaf1", "Strand": "+", "Locus_Start": 601, "Locus_End": 1050, "Primary_Family": "Fibronectin"},
        ]
    )
    cand_df = pd.DataFrame(
        [
            {"Query_Def": "scaf1", "Strand": "+", "Locus_Start": 150, "Locus_End": 301, "Primary_Family": "Fibronectin"},
            {"Query_Def": "scaf1", "Strand": "+", "Locus_Start": 601, "Locus_End": 750, "Primary_Family": "Fibronectin"},
            {"Query_Def": "scaf1", "Strand": "+", "Locus_Start": 880, "Locus_End": 1050, "Primary_Family": "Fibronectin"},
        ]
    )
    m = _locus_overlap_metrics(ref_df, cand_df, min_iou=0.5)
    assert m["interval_f1"] == 0.0
    assert m["bp_jaccard"] < 0.5
    assert m["split_reference_count"] == 1
    # 1-bp touching candidate [150, 301] is below the 10% split/merge overlap threshold
    assert m["merged_candidate_count"] == 0

    # Empty vs empty must return None (undefined), never 1.0
    empty_df = ref_df.iloc[0:0]
    m_empty = _locus_overlap_metrics(empty_df, empty_df)
    assert m_empty["interval_f1"] is None
    assert m_empty["bp_f1"] is None


def test_extract_multifasta_raises_without_qseq_and_zero_db_warns_nan(tmp_path: Path) -> None:
    """Silent qseq->hseq fallback is eliminated, and zero DB denominator emits NaN + UserWarning."""
    tsv = tmp_path / "no_qaln.tsv"
    cols = ("query", "target", "nident", "alnlen", "evalue", "qstart", "qend", "tstart", "tend", "bits", "qlen", "tlen", "qheader", "theader", "taln")
    row = ("q1", "P1", "60", "80", "1e-25", "1", "240", "1", "80", "150", "500", "100", "q1", "sp|P1|FN Fibronectin", "M" * 80)
    tsv.write_text("\t".join(cols) + "\n" + "\t".join(row) + "\n", encoding="utf-8")

    with pytest.raises(ValueError, match="qseq"):
        extract_multifasta_windows(tsv, tmp_path / "mf", sequence_source="query")

    # Zero DB denominator warns and returns NaN
    hit_df = pd.DataFrame([{"Protein_Family": "Fibronectin", "Hit_IDs": 5}])
    hsp_df = pd.DataFrame([{"Protein_Family": "Fibronectin", "Hit_HSPs": 10}])
    filt_df = pd.DataFrame(
        [
            {
                "Protein_Family": "Fibronectin",
                "Total_Filtered_HSPs": 5,
                "Avg_Identity_Filtered_HSPs (%)": 50.0,
                "Avg_Filtered_HSP_Align_Length": 100.0,
            }
        ]
    )
    db_df = pd.DataFrame([{"Protein_Family": "Fibronectin", "DB_Unique_Proteins": 0}])
    with pytest.warns(UserWarning, match="Zero or missing DB_Unique_Proteins"):
        summary = build_adhesome_summary_table(hit_df, hsp_df, filt_df, db_df)
    assert np.isnan(summary.loc[0, "Normalized_BLAST_Hits"])


def test_exclude_taxid_pre_clustering_audit_and_all_cli_help(tmp_path: Path) -> None:
    """--exclude-taxid filters T. solium self-matches cleanly, and every CLI --help exits 0."""
    fa = tmp_path / "uniprot.fasta"
    fa.write_text(
        ">tr|A0A0R3V101|A0A0R3V101_TAESO Fibronectin domain protein OS=Taenia solium OX=6204\nMKTLL\n"
        ">sp|P02751|FINC_HUMAN Fibronectin OS=Homo sapiens OX=9606\nACDEF\n",
        encoding="utf-8",
    )
    out_fa = tmp_path / "filtered.fasta"
    excl_tsv = tmp_path / "excluded.tsv"
    kept, excluded = filter_out_taxid(
        fa,
        out_fa,
        exclude_taxid=6204,
        audit_tsv=excl_tsv,
    )
    assert (kept, excluded) == (1, 1)
    assert "A0A0R3V101_TAESO" in excl_tsv.read_text(encoding="utf-8")

    modules = [
        "src.fetch_uniprot_adhesins",
        "src.prepare_reference_db",
        "src.prepare_raw_metrics",
        "analysis.count_hits_and_hsps",
        "analysis.filter_hsps",
        "analysis.count_best_hsp",
        "analysis.summarize_adhesome",
        "analysis.cluster_loci",
        "analysis.extract_coordinates",
        "analysis.extract_multifasta_windows",
        "analysis.cross_genomic_transcriptomic",
        "analysis.compare_datasets",
        "analysis.benchmark_search_engines",
        "analysis.deconvolve_adhesome",
        "analysis.reconcile_gff3_loci",
        "analysis.audit_assemblies",
        "analysis.analyze_rnaseq_expression",
        "analysis.annotate_orthology",
        "analysis.analyze_fniii_inflation",
        "analysis.annotate_cyst_proteomics",
    ]
    for mod in modules:
        res = subprocess.run(
            [sys.executable, "-m", mod, "--help"],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
            check=False,
        )
        assert res.returncode == 0, f"{mod} --help failed:\n{res.stderr}"


# ---------------------------------------------------------------------------
# Phase B End-to-End Tests (B1, B2, B3, B4, B5)
# ---------------------------------------------------------------------------


def test_phase_b1_deconvolve_adhesome_separates_surface_vs_sarcomeric(tmp_path: Path) -> None:
    """Phase B1 separates Tier 1 surface FNIII adhesins from Tier 2 sarcomeric titin/twitchin."""
    prot_fa = tmp_path / "wbps18_prot.fa"
    prot_fa.write_text(
        ">TsM_00000100.1 gene=TsM_00000100\nM" + "A" * 249 + "\n"
        ">TsM_00000200.1 gene=TsM_00000200\nM" + "C" * 1999 + "\n"
        ">TsM_00000300.1 gene=TsM_00000300\nM" + "D" * 399 + "\n",
        encoding="utf-8",
    )
    domtbl = tmp_path / "pfam.domtbl"
    domtbl.write_text(
        "\n".join(
            [
                "# target name accession tlen query name accession qlen E-value score bias # of c-Evalue i-Evalue score bias from to from to from to acc desc",
                "TsM_00000100.1 - 250 fn3 PF00041.24 85 1e-20 80.0 0.0 1 1 1e-20 1e-20 80.0 0.0 1 85 50 135 50 135 0.95 Fibronectin type III domain",
                # Giant intracellular titin/twitchin: 5 tandem FNIII + Pkinase
                "TsM_00000200.1 - 2000 fn3 PF00041.24 85 1e-80 250.0 0.0 1 5 1e-18 1e-18 65.0 0.0 1 85 100 185 100 185 0.95 fn3",
                "TsM_00000200.1 - 2000 fn3 PF00041.24 85 1e-80 250.0 0.0 2 5 1e-18 1e-18 65.0 0.0 1 85 250 335 250 335 0.95 fn3",
                "TsM_00000200.1 - 2000 fn3 PF00041.24 85 1e-80 250.0 0.0 3 5 1e-18 1e-18 65.0 0.0 1 85 400 485 400 485 0.95 fn3",
                "TsM_00000200.1 - 2000 fn3 PF00041.24 85 1e-80 250.0 0.0 4 5 1e-18 1e-18 65.0 0.0 1 85 550 635 550 635 0.95 fn3",
                "TsM_00000200.1 - 2000 fn3 PF00041.24 85 1e-80 250.0 0.0 5 5 1e-18 1e-18 65.0 0.0 1 85 700 785 700 785 0.95 fn3",
                "TsM_00000200.1 - 2000 Pkinase PF00069.28 260 1e-50 180.0 0.0 1 1 1e-50 1e-50 180.0 0.0 1 260 1500 1760 1500 1760 0.95 Protein kinase",
                # Intracellular catenin
                "TsM_00000300.1 - 400 Arm PF00514.26 42 1e-30 110.0 0.0 1 1 1e-30 1e-30 110.0 0.0 1 42 50 92 50 92 0.95 Armadillo repeat",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    tmbed_out = tmp_path / "tmbed.pred"
    tmbed_out.write_text(
        ">TsM_00000100.1\n" + "M" + "A" * 249 + "\n" + "S" * 22 + "." * 180 + "H" * 22 + "." * 26 + "\n"
        ">TsM_00000200.1\n" + "M" + "C" * 1999 + "\n" + "." * 2000 + "\n"
        ">TsM_00000300.1\n" + "M" + "D" * 399 + "\n" + "." * 400 + "\n",
        encoding="utf-8",
    )

    catalog_df, summary_df = deconvolve_adhesome(
        proteome_fasta=prot_fa,
        pfam_domtbl=domtbl,
        tmbed_path=tmbed_out,
        output_dir=tmp_path / "deconv",
    )
    tiers = dict(zip(catalog_df["Protein_ID"], catalog_df["Evidence_Tier"]))
    assert tiers["TsM_00000100.1"] == "Tier1_Surface_Secreted_Adhesin"
    assert tiers["TsM_00000200.1"] == "Tier2_Sarcomeric_Signaling_FNIII_Ig"
    assert tiers["TsM_00000300.1"] == "Tier2_Intracellular_Adhesome_Linker"
    assert not summary_df.empty


def test_phase_b2_reconcile_gff3_loci_counts_genes_and_exon_splitting(tmp_path: Path) -> None:
    """Phase B2 reconciles split-exon homology intervals back to 1 annotated gene + flags intergenic."""
    gff3 = tmp_path / "wbps18.gff3"
    gff3.write_text(
        "##gff-version 3\n"
        "scaf1\tWBPS\tgene\t100\t2000\t.\t+\t.\tID=gene:TsM_00000100\n"
        "scaf1\tWBPS\tmRNA\t100\t2000\t.\t+\t.\tID=transcript:TsM_00000100.1;Parent=gene:TsM_00000100\n"
        "scaf1\tWBPS\texon\t100\t400\t.\t+\t.\tID=exon1;Parent=transcript:TsM_00000100.1\n"
        "scaf1\tWBPS\texon\t1200\t1600\t.\t+\t.\tID=exon2;Parent=transcript:TsM_00000100.1\n",
        encoding="utf-8",
    )
    loci_csv = tmp_path / "loci.csv"
    pd.DataFrame(
        [
            {"Locus_ID": "LOCUS_000001", "Query_Def": "scaf1", "Strand": "+", "Locus_Start": 120, "Locus_End": 380, "Primary_Family": "Fibronectin"},
            {"Locus_ID": "LOCUS_000002", "Query_Def": "scaf1", "Strand": "+", "Locus_Start": 1250, "Locus_End": 1550, "Primary_Family": "Fibronectin"},
            {"Locus_ID": "LOCUS_000003", "Query_Def": "scaf1", "Strand": "+", "Locus_Start": 5000, "Locus_End": 5400, "Primary_Family": "Fibronectin"},
        ]
    ).to_csv(loci_csv, index=False)

    rec_df, summary_df = reconcile_gff3_loci(
        loci_path=loci_csv,
        gff3_path=gff3,
        output_dir=tmp_path / "gff3_rec",
    )
    classes = list(rec_df["Reconciliation_Class"])
    assert classes == ["Annotated_Exonic", "Annotated_Exonic", "Unannotated_Intergenic"]
    fn_row = summary_df[summary_df["Protein_Family"] == "Fibronectin"].iloc[0]
    assert int(fn_row["Annotated_Genes"]) == 1
    assert int(fn_row["Overlapping_Intervals"]) == 2
    assert float(fn_row["Exon_Splitting_Ratio"]) == pytest.approx(2.0)
    assert int(fn_row["Unannotated_Intergenic_Intervals"]) == 1


def test_phase_b3_assembly_qc_and_miniprot_audit(tmp_path: Path) -> None:
    """Phase B3 separates nuclear/mtDNA contigs and detects Complete vs Edge_Truncated genes."""
    asm_fa = tmp_path / "asm.fa"
    asm_fa.write_text(
        ">ctg1 nuclear scaffold\n" + "ACGT" * 2500 + "\n"
        ">ctg2_mt mitochondrion complete genome\n" + "AATT" * 500 + "\n",
        encoding="utf-8",
    )
    qc_df, contig_len_maps = run_assembly_qc({"mexico": asm_fa}, output_dir=tmp_path / "qc")
    assert int(qc_df.loc[0, "Nuclear_Sequences"]) == 1
    assert int(qc_df.loc[0, "MtDNA_Sequences"]) == 1
    assert int(qc_df.loc[0, "Nuclear_bp"]) == 10000

    prot_fa = tmp_path / "prot.fa"
    prot_fa.write_text(">P1\n" + "M" * 200 + "\n>P2\n" + "A" * 200 + "\n", encoding="utf-8")
    mp_gff = tmp_path / "mp.gff"
    mp_gff.write_text(
        "##gff-version 3\n"
        "ctg1\tminiprot\tmRNA\t2000\t2600\t500\t+\t.\tID=MP1;Rank=1;Identity=0.98;Positive=0.99;Target=P1 1 200\n"
        "ctg1\tminiprot\tCDS\t2000\t2600\t500\t+\t0\tParent=MP1;Target=P1 1 200\n"
        # Edge-truncated hit starting at pos 50 (within 500 bp of contig start) with 50% cov
        "ctg1\tminiprot\tmRNA\t50\t350\t200\t+\t.\tID=MP2;Rank=1;Identity=0.95;Positive=0.97;Target=P2 1 100\n"
        "ctg1\tminiprot\tCDS\t50\t350\t200\t+\t0\tParent=MP2;Target=P2 1 100\n",
        encoding="utf-8",
    )
    mat_df, sum_df = run_miniprot_audit(
        proteome_fasta=prot_fa,
        miniprot_gffs={"mexico": mp_gff},
        contig_length_maps=contig_len_maps,
        output_dir=tmp_path / "mp_audit",
    )
    statuses = dict(zip(mat_df["Protein_ID"], mat_df["mexico_Status"]))
    assert statuses["P1"] == "Complete"
    assert statuses["P2"] == "Edge_Truncated_ContigBoundary"
    assert not sum_df.empty


def test_phase_b4_rnaseq_manifest_and_within_study_expression_enrichment(tmp_path: Path) -> None:
    """Verify real 32-run ENA manifest and within-study paired DE + Fisher enrichment."""
    manifest_path = REPO_ROOT / "data" / "rnaseq_manifest.json"
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert manifest["total_verified_rnaseq_runs"] == 32
    assert len(manifest["runs"]) == 32
    assert manifest["studies"]["PRJNA733169"]["analysis_role"] == "descriptive_only"

    # Synthetic mini-manifest matching the real schema (paired PRJNA1108604 wall vs scolex)
    mini_manifest = {
        "studies": {
            "PRJNA1108604": {
                "bioproject": "PRJNA1108604",
                "analysis_role": "within_study_de",
                "study_design_note": "Paired porcine cyst wall vs scolex",
                "confounding_note": "Racemose cysts derive from human host",
                "contrasts": [
                    {
                        "name": "scolex_vs_vesicular_wall_paired",
                        "case_condition": "scolex",
                        "control_condition": "vesicular_wall",
                        "paired": True,
                        "host_confounding_flag": False,
                    }
                ],
            }
        },
        "runs": [
            {"run_accession": "R1", "bioproject": "PRJNA1108604", "condition": "vesicular_wall", "sample_pair_id": "p1", "host_confounding_flag": False, "analysis_role": "within_study_de"},
            {"run_accession": "R2", "bioproject": "PRJNA1108604", "condition": "vesicular_wall", "sample_pair_id": "p2", "host_confounding_flag": False, "analysis_role": "within_study_de"},
            {"run_accession": "R3", "bioproject": "PRJNA1108604", "condition": "vesicular_wall", "sample_pair_id": "p3", "host_confounding_flag": False, "analysis_role": "within_study_de"},
            {"run_accession": "R4", "bioproject": "PRJNA1108604", "condition": "scolex", "sample_pair_id": "p1", "host_confounding_flag": False, "analysis_role": "within_study_de"},
            {"run_accession": "R5", "bioproject": "PRJNA1108604", "condition": "scolex", "sample_pair_id": "p2", "host_confounding_flag": False, "analysis_role": "within_study_de"},
            {"run_accession": "R6", "bioproject": "PRJNA1108604", "condition": "scolex", "sample_pair_id": "p3", "host_confounding_flag": False, "analysis_role": "within_study_de"},
        ],
    }
    mm_path = tmp_path / "mini_manifest.json"
    mm_path.write_text(json.dumps(mini_manifest), encoding="utf-8")

    salmon_dir = tmp_path / "salmon"
    genes = [f"TsM_{i:04d}.1" for i in range(1, 21)]
    for run, is_scolex in [("R1", False), ("R2", False), ("R3", False), ("R4", True), ("R5", True), ("R6", True)]:
        rdir = salmon_dir / run
        (rdir / "aux_info").mkdir(parents=True)
        (rdir / "aux_info" / "meta_info.json").write_text(
            json.dumps({"num_processed": 10000, "num_mapped": 8000, "percent_mapped": 80.0}),
            encoding="utf-8",
        )
        rows = []
        for idx, g in enumerate(genes):
            # First 5 genes strongly upregulated in scolex
            tpm = (200.0 if is_scolex else 10.0) if idx < 5 else 25.0
            rows.append({"Name": g, "Length": 1000, "EffectiveLength": 800, "TPM": tpm, "NumReads": tpm * 10})
        pd.DataFrame(rows).to_csv(rdir / "quant.sf", sep="\t", index=False)

    cat_path = tmp_path / "catalog.csv"
    pd.DataFrame(
        [
            {
                "Protein_ID": g,
                "Gene_ID": g.split(".")[0],
                "Evidence_Tier": "Tier1_Surface_Secreted_Adhesin" if i < 5 else "Non_Adhesin",
                "Legacy_Regex_Families": "Fibronectin" if i < 5 else "",
                "Topology_Class": "Secreted_TM" if i < 5 else "Intracellular",
            }
            for i, g in enumerate(genes)
        ]
    ).to_csv(cat_path, index=False)

    out = run_rnaseq_analysis(
        salmon_dir=salmon_dir,
        manifest_path=mm_path,
        output_dir=tmp_path / "rnaseq_out",
        gene_catalog_path=cat_path,
        engine="python",
    )
    assert (tmp_path / "rnaseq_out" / "rnaseq_qc_summary.csv").exists()
    de_df = pd.read_csv(tmp_path / "rnaseq_out" / "de_PRJNA1108604_scolex_vs_vesicular_wall_paired.csv")
    unchanged = de_df[~de_df["Gene_ID"].isin([f"TsM_{i:04d}" for i in range(1, 6)])]
    assert int((unchanged["DE_Status"].isin(["Up", "Down"])).sum()) == 0
    enrich_df = pd.read_csv(tmp_path / "rnaseq_out" / "adhesome_expression_enrichment.csv")
    t1_up = enrich_df[
        (enrich_df["Category_Value"] == "Tier1_Surface_Secreted_Adhesin")
        & (enrich_df["Direction"] == "Up")
    ]
    assert len(t1_up) == 1
    assert float(t1_up["Fisher_P_Greater"].iloc[0]) < 0.001
    assert out is not None


def test_phase_b5_annotate_orthology_descriptive_scopes(tmp_path: Path) -> None:
    """Phase B5 classifies observed ortholog scopes descriptively from WBPS18 orthologs.tsv.gz."""
    ortho_gz = tmp_path / "orthologs.tsv.gz"
    with gzip.open(ortho_gz, "wt", encoding="utf-8") as fh:
        fh.write("gene_id\tortholog_species\tortholog_gene_id\torthology_type\tperc_id\n")
        fh.write("TsM_0001\ttaenia_asiatica\tTASI_001\tortholog_one2one\t92.5\n")
        fh.write("TsM_0002\techinococcus_granulosus\tEGR_001\tortholog_one2one\t80.0\n")
        fh.write("TsM_0003\tschistosoma_mansoni\tSmp_001\tortholog_one2one\t55.0\n")
        fh.write("TsM_0004\thomo_sapiens\tENSG0001\tortholog_one2one\t40.0\n")

    cat_path = tmp_path / "catalog.csv"
    pd.DataFrame(
        [
            {"Protein_ID": f"TsM_000{i}.1", "Gene_ID": f"TsM_000{i}", "Evidence_Tier": "Tier1_Surface_Secreted_Adhesin"}
            for i in range(1, 6)
        ]
    ).to_csv(cat_path, index=False)

    res = annotate_orthology(
        orthologs_path=ortho_gz,
        gene_catalog_path=cat_path,
        output_dir=tmp_path / "ortho_out",
    )
    ctx_df = pd.read_csv(tmp_path / "ortho_out" / "adhesome_orthology_context.csv")
    sum_df = pd.read_csv(tmp_path / "ortho_out" / "orthology_summary_by_tier.csv")
    scopes = dict(zip(ctx_df["Gene_ID"], ctx_df["Observed_Ortholog_Scope"]))
    assert scopes["TsM_0001"] == "Taenia_Observed_Only"
    assert scopes["TsM_0002"] == "Cestode_Observed"
    assert scopes["TsM_0003"] == "Platyhelminth_Observed"
    assert scopes["TsM_0004"] == "Broad_Metazoan_Or_Platyhelminth"
    assert scopes["TsM_0005"] == "No_WBPS_Ortholog_Recorded"
    assert not sum_df.empty
    assert res is not None
