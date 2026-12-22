"""Negative-control and P0 regression tests verifying every GPT 6.3 Astra + Gemini Neon xhigh audit fix."""

from __future__ import annotations

import gzip
import json
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from analysis.analyze_fniii_inflation import analyze_fniii_inflation
from analysis.analyze_rnaseq_expression import (
    compute_adhesome_enrichment,
    fisher_exact_2x2,
    run_rnaseq_analysis,
    run_within_study_de_python,
)
from analysis.annotate_cyst_proteomics import annotate_cyst_proteomics
from analysis.annotate_orthology import annotate_orthology
from analysis.audit_assemblies import run_assembly_qc, run_miniprot_audit
from analysis.benchmark_search_engines import _locus_overlap_metrics
from analysis.deconvolve_adhesome import deconvolve_adhesome
from analysis.reconcile_gff3_loci import reconcile_gff3_loci
from analysis.summarize_adhesome import build_adhesome_summary_table
from tests.conftest import build_blast_xml, make_hsp


# ---------------------------------------------------------------------------
# P0-1: Phase A Unique_Total completeness & bidirectional benchmark self-check
# ---------------------------------------------------------------------------


def test_p0_summarize_rejects_incomplete_unique_totals_and_never_fakes_zero() -> None:
    """Missing filtered unique-total keys become NaN (never 0) and raise when required."""
    hit_df = pd.DataFrame([{"Protein_Family": "Fibronectin", "Hit_IDs": 5}])
    hsp_df = pd.DataFrame([{"Protein_Family": "Fibronectin", "Hit_HSPs": 10}])
    filt_df = pd.DataFrame(
        [
            {
                "Protein_Family": "Fibronectin",
                "Total_Filtered_HSPs": 4,
                "Avg_Identity_Filtered_HSPs (%)": 50.0,
                "Avg_Filtered_HSP_Align_Length": 100.0,
            }
        ]
    )
    incomplete = {"Total_BLAST_Hits": 5, "Total_HSPs": 10}
    df = build_adhesome_summary_table(hit_df, hsp_df, filt_df, unique_totals=incomplete)
    ut = df[df["Protein_Family"] == "Unique_Total"].iloc[0]
    assert pd.isna(ut["Total_Filtered_HSPs"])

    with pytest.raises(ValueError, match="missing required"):
        build_adhesome_summary_table(
            hit_df, hsp_df, filt_df, unique_totals=incomplete, require_complete_totals=True
        )


def test_p0_benchmark_bidirectional_self_comparison_has_zero_strand_mismatches() -> None:
    """Overlapping '+' and '-' loci compared against themselves must report 0 strand mismatches."""
    df = pd.DataFrame(
        [
            {"Query_Def": "scaf1", "Strand": "+", "Locus_Start": 100, "Locus_End": 500, "Primary_Family": "Fibronectin"},
            {"Query_Def": "scaf1", "Strand": "-", "Locus_Start": 150, "Locus_End": 480, "Primary_Family": "Cadherin"},
        ]
    )
    m = _locus_overlap_metrics(df, df, min_iou=0.5)
    assert m["interval_f1"] == pytest.approx(1.0)
    assert m["bp_f1"] == pytest.approx(1.0)
    assert m["strand_mismatch_count"] == 0


# ---------------------------------------------------------------------------
# P0-2: Phase B1 strict per-family HSPs, PF00002 guard, non-circularity, DeepSig
# ---------------------------------------------------------------------------


def test_p0_b1_strict_family_hsp_attribution_pf00002_guard_and_deepsig_sp_only(
    tmp_path: Path,
) -> None:
    """Verify strict family HSP counts, PF00002 GPCR non-leak, and DeepSig SP-only topology."""
    prot_fa = tmp_path / "prot.fa"
    prot_fa.write_text(
        ">P_MULTI gene=P_MULTI\nM" + "A" * 299 + "\n"
        ">P_GPCR_HORMONE gene=P_GPCR_HORMONE\nM" + "C" * 399 + "\n",
        encoding="utf-8",
    )
    # P_MULTI has 1 Fibronectin HSP, 3 Cadherin HSPs, and 4 unmatched kinase HSPs = 8 total
    hits_xml = tmp_path / "hits.xml"
    hits_xml.write_text(
        build_blast_xml(
            [
                {
                    "query_def": "P_MULTI",
                    "query_len": 300,
                    "hits": [
                        {
                            "hit_id": "sp|H1|FN1",
                            "hit_def": "Fibronectin domain protein",
                            "hit_len": 200,
                            "hsps": [make_hsp(align_len=80, identity=45, evalue=1e-25, query_from=1, query_to=80, bit_score=140.0)],
                        },
                        {
                            "hit_id": "sp|H2|CAD1",
                            "hit_def": "Epithelial cadherin",
                            "hit_len": 300,
                            "hsps": [
                                make_hsp(align_len=70, identity=40, evalue=1e-20, query_from=1, query_to=70, bit_score=120.0),
                                make_hsp(align_len=70, identity=40, evalue=1e-20, query_from=100, query_to=169, bit_score=115.0),
                                make_hsp(align_len=70, identity=40, evalue=1e-20, query_from=200, query_to=269, bit_score=110.0),
                            ],
                        },
                        {
                            "hit_id": "sp|H3|OTHER",
                            "hit_def": "Unrelated metabolic enzyme",
                            "hit_len": 300,
                            "hsps": [
                                make_hsp(align_len=60, identity=35, evalue=1e-18, query_from=10, query_to=69, bit_score=95.0),
                                make_hsp(align_len=60, identity=35, evalue=1e-18, query_from=80, query_to=139, bit_score=94.0),
                                make_hsp(align_len=60, identity=35, evalue=1e-18, query_from=150, query_to=209, bit_score=93.0),
                                make_hsp(align_len=60, identity=35, evalue=1e-18, query_from=220, query_to=279, bit_score=92.0),
                            ],
                        },
                    ],
                }
            ]
        ),
        encoding="utf-8",
    )
    # P_GPCR_HORMONE has bare PF00002 (7tm_2) without GAIN/GPS + 7 TM helices -> must NOT be Tier1!
    domtbl = tmp_path / "pfam.domtbl"
    domtbl.write_text(
        "P_GPCR_HORMONE - 400 7tm_2 PF00002.27 250 1e-40 150.0 0.0 1 1 1e-40 1e-40 150.0 0.0 1 250 100 350 100 350 0.95 7tm_2\n",
        encoding="utf-8",
    )
    tmbed = tmp_path / "tmbed.pred"
    tmbed.write_text(
        ">P_MULTI\nM" + "A" * 299 + "\n" + "." * 300 + "\n"
        ">P_GPCR_HORMONE\nM" + "C" * 399 + "\n" + "." * 50 + ("H" * 20 + "." * 15) * 7 + "." * 105 + "\n",
        encoding="utf-8",
    )

    cat_df, sum_df = deconvolve_adhesome(
        proteome_fasta=prot_fa,
        hits_path=hits_xml,
        pfam_domtbl=domtbl,
        tmbed_path=tmbed,
        output_dir=tmp_path / "b1_out",
    )
    fam_rows = sum_df[sum_df["Category_Type"] == "Legacy_Family"]
    fam_hsps = dict(zip(fam_rows["Category_Name"], fam_rows["Total_Family_HSPs"]))
    assert int(fam_hsps["Fibronectin"]) == 1
    assert int(fam_hsps["Cadherin"]) == 3

    gpcr_row = cat_df[cat_df["Protein_ID"] == "P_GPCR_HORMONE"].iloc[0]
    assert gpcr_row["Evidence_Tier"] != "Tier1_Surface_Secreted_Adhesin"

    # DeepSig-only non-SP protein must be No_SP_TM_Unknown (never Intracellular)
    deepsig = tmp_path / "deepsig.gff3"
    deepsig.write_text("P_GPCR_HORMONE\tDeepSig\tChain\t1\t400\t0.99\t.\t.\t.\n", encoding="utf-8")
    cat_ds, _ = deconvolve_adhesome(
        proteome_fasta=prot_fa,
        deepsig_path=deepsig,
        output_dir=tmp_path / "b1_ds",
    )
    assert cat_ds.loc[cat_ds["Protein_ID"] == "P_GPCR_HORMONE", "Topology_Class"].iloc[0] == "No_SP_TM_Unknown"


# ---------------------------------------------------------------------------
# P0-3: Phase B2 nontranslating_CDS, ##sequence-region, exonic splitting, BED/E=0
# ---------------------------------------------------------------------------


def test_p0_b2_nontranslating_cds_seqregion_guard_and_exonic_splitting(tmp_path: Path) -> None:
    """Verify nontranslating_CDS exons, strict ##sequence-region check, E=0.0, and exonic-only ratio."""
    gff3 = tmp_path / "wbps18.gff3"
    gff3.write_text(
        "##gff-version 3\n"
        "##sequence-region scaf1 1 10000\n"
        "scaf1\tWBPS\tgene\t100\t2000\t.\t+\t.\tID=gene:G1\n"
        "scaf1\tWBPS\tnontranslating_CDS\t100\t2000\t.\t+\t.\tID=transcript:G1.1;Parent=gene:G1\n"
        "scaf1\tWBPS\texon\t100\t400\t.\t+\t.\tID=ex1;Parent=transcript:G1.1\n",
        encoding="utf-8",
    )
    # 1 exonic interval (E=0.0) + 1 purely intronic interval -> Exon_Splitting_Ratio must be 1.0 (not 2.0!)
    loci_csv = tmp_path / "loci.csv"
    pd.DataFrame(
        [
            {"Locus_ID": "L1", "Query_Def": "scaf1", "Strand": "+", "Locus_Start": 120, "Locus_End": 350, "Primary_Family": "Fibronectin", "Best_Hit_ID": "sp|P02751|FINC_HUMAN", "Best_EValue": 0.0},
            {"Locus_ID": "L2", "Query_Def": "scaf1", "Strand": "+", "Locus_Start": 800, "Locus_End": 1200, "Primary_Family": "Fibronectin", "Best_Hit_ID": "sp|P02751|FINC_HUMAN", "Best_EValue": 1e-20},
        ]
    ).to_csv(loci_csv, index=False)

    rec_df, sum_df = reconcile_gff3_loci(loci_csv, gff3, output_dir=tmp_path / "b2_ok")
    assert list(rec_df["Reconciliation_Class"]) == ["Annotated_Exonic", "Annotated_Intronic"]
    assert float(rec_df.loc[0, "Best_EValue"]) == 0.0
    fn = sum_df[sum_df["Protein_Family"] == "Fibronectin"].iloc[0]
    assert float(fn["Exon_Splitting_Ratio"]) == pytest.approx(1.0)

    # Mismatched scaffold must raise ValueError in strict mode
    bad_loci = tmp_path / "bad_loci.csv"
    pd.DataFrame(
        [{"Locus_ID": "L9", "Query_Def": "UNKNOWN_SCAFFOLD", "Strand": "+", "Locus_Start": 100, "Locus_End": 300, "Primary_Family": "Fibronectin"}]
    ).to_csv(bad_loci, index=False)
    with pytest.raises(ValueError, match="##sequence-region"):
        reconcile_gff3_loci(bad_loci, gff3, strict_seqids=True)


# ---------------------------------------------------------------------------
# P0-4: Phase B3 disrupted Multi_Copy_Candidate guard & mtDNA exclusion
# ---------------------------------------------------------------------------


def test_p0_b3_disrupted_pseudogenes_not_complete_and_mtdna_excluded(tmp_path: Path) -> None:
    """Two disrupted low-identity mappings must NOT be Multi_Copy_Candidate or Complete."""
    asm = tmp_path / "asm.fa"
    asm.write_text(">nuc1\n" + "ACGT" * 2500 + "\n>mt1 mitochondrion\n" + "AATT" * 1000 + "\n", encoding="utf-8")
    qc_df, len_maps, mito_maps = run_assembly_qc({"mex": asm}, return_mito_contigs=True)
    assert "mt1" in mito_maps["mex"]

    prot = tmp_path / "prot.fa"
    prot.write_text(">P_PSEUDO\n" + "M" * 200 + "\n>P_MITO_ONLY\n" + "A" * 200 + "\n", encoding="utf-8")
    mp = tmp_path / "mp.gff"
    mp.write_text(
        "##gff-version 3\n"
        "nuc1\tminiprot\tmRNA\t1000\t1600\t200\t+\t.\tID=M1;Rank=1;Identity=0.40;Positive=0.55;Frameshift=2;StopCodon=3;Target=P_PSEUDO 1 200\n"
        "nuc1\tminiprot\tCDS\t1000\t1600\t200\t+\t0\tParent=M1;Target=P_PSEUDO 1 200\n"
        "nuc1\tminiprot\tmRNA\t3000\t3600\t190\t+\t.\tID=M2;Rank=2;Identity=0.40;Positive=0.55;Frameshift=1;StopCodon=2;Target=P_PSEUDO 1 200\n"
        "nuc1\tminiprot\tCDS\t3000\t3600\t190\t+\t0\tParent=M2;Target=P_PSEUDO 1 200\n"
        "mt1\tminiprot\tmRNA\t100\t700\t400\t+\t.\tID=M3;Rank=1;Identity=0.99;Positive=0.99;Target=P_MITO_ONLY 1 200\n"
        "mt1\tminiprot\tCDS\t100\t700\t400\t+\t0\tParent=M3;Target=P_MITO_ONLY 1 200\n",
        encoding="utf-8",
    )
    mat_df, sum_df = run_miniprot_audit(
        proteome_fasta=prot,
        miniprot_gffs={"mex": mp},
        contig_length_maps=len_maps,
        excluded_contigs_maps=mito_maps,
    )
    st = dict(zip(mat_df["Protein_ID"], mat_df["mex_Status"]))
    assert st["P_PSEUDO"] == "Intact_Frameshift_Or_Stop"
    assert st["P_MITO_ONLY"] == "Unmapped"
    assert float(sum_df.loc[0, "Complete_Pct"]) == 0.0
    assert int(sum_df.loc[0, "Excluded_NonNuclear_Alignments"]) == 1


# ---------------------------------------------------------------------------
# P0-5: Phase B4 4x depth-only null, degenerate Fisher NaN, fail-closed QC
# ---------------------------------------------------------------------------


def test_p0_b4_fourfold_depth_null_zero_false_de_and_degenerate_fisher_nan() -> None:
    """Pure 4x sequencing-depth scaling must produce 0/100 false DE in both paired & unpaired modes."""
    genes = [f"TsM_{i:04d}" for i in range(1, 101)]
    rng = np.random.default_rng(7)
    base = rng.integers(50, 500, size=100).astype(float)
    counts = pd.DataFrame(
        {
            "ctrl1": base,
            "ctrl2": base,
            "ctrl3": base,
            "case1": base * 4.0,
            "case2": base * 4.0,
            "case3": base * 4.0,
        },
        index=genes,
    )
    tpm = pd.DataFrame({c: base / base.sum() * 1e6 for c in counts.columns}, index=genes)

    case_run_dicts = [
        {"run_accession": f"case{i}", "bioproject": "PRJ_NULL", "condition": "case", "sample_pair_id": f"p{i}"}
        for i in (1, 2, 3)
    ]
    ctrl_run_dicts = [
        {"run_accession": f"ctrl{i}", "bioproject": "PRJ_NULL", "condition": "ctrl", "sample_pair_id": f"p{i}"}
        for i in (1, 2, 3)
    ]

    for paired in (False, True):
        de_df = run_within_study_de_python(
            counts_df=counts,
            tpm_df=tpm,
            case_runs=case_run_dicts,
            ctrl_runs=ctrl_run_dicts,
            bioproject="PRJ_NULL",
            study_meta={"bioproject": "PRJ_NULL", "analysis_role": "within_study_de"},
            contrast={"name": "null_4x", "case_condition": "case", "control_condition": "ctrl", "paired": paired},
        )
        assert float(de_df["log2FC"].abs().max()) < 1e-9
        assert int((de_df["DE_Status"].isin(["Up", "Down"])).sum()) == 0

    # Degenerate zero-margin Fisher table must return NaN odds ratio, never 0.0
    or_val, _, _, _ = fisher_exact_2x2(5, 15, 0, 0)
    assert np.isnan(or_val)


# ---------------------------------------------------------------------------
# P0-6: Phase B5 real 6-column WBPS18 schema & Trematoda / Fungi / Unclassified
# ---------------------------------------------------------------------------


def test_p0_b5_real_wbps18_6col_schema_and_taxonomy(tmp_path: Path) -> None:
    """Real 6-column WBPS18 orthologs TSV parses directional identities, NaN types, and taxonomy."""
    ortho_gz = tmp_path / "wbps18_orthologs.tsv.gz"
    with gzip.open(ortho_gz, "wt", encoding="utf-8") as fh:
        fh.write("gene_id\tortholog_species_name\tortholog_gene_id\ttarget_identity\tquery_identity\tortholog_description\n")
        fh.write("TsM_0001\tatriophallophorus_winterbourni\tAW_1\t62.5\t58.0\tFibronectin domain\n")
        fh.write("TsM_0002\tsaccharomyces_cerevisiae\tYLR001\t34.0\t31.5\tYeast protein\n")
        fh.write("TsM_0003\tunknown_mystery_species\tUNK_1\t45.0\t44.0\tMystery\n")

    cat = tmp_path / "cat.csv"
    pd.DataFrame(
        [{"Protein_ID": f"TsM_000{i}", "Gene_ID": f"TsM_000{i}", "Evidence_Tier": "Tier1_Surface_Secreted_Adhesin"} for i in range(1, 4)]
    ).to_csv(cat, index=False)

    with pytest.warns(UserWarning, match="Unclassified"):
        annotate_orthology(ortho_gz, tmp_path / "b5_out", gene_catalog_path=cat)

    ctx = pd.read_csv(tmp_path / "b5_out" / "adhesome_orthology_context.csv")
    scopes = dict(zip(ctx["Gene_ID"], ctx["Observed_Ortholog_Scope"]))
    assert scopes["TsM_0001"] == "Platyhelminth_Observed"
    assert scopes["TsM_0002"] == "Broad_Eukaryotic_Observed"
    assert scopes["TsM_0003"] == "Unclassified_Ortholog_Observed"
    assert pd.isna(ctx["One2One_Count"]).all()
    assert float(ctx.loc[ctx["Gene_ID"] == "TsM_0001", "Max_Target_Identity"].iloc[0]) == pytest.approx(62.5)
    assert float(ctx.loc[ctx["Gene_ID"] == "TsM_0001", "Max_Query_Identity"].iloc[0]) == pytest.approx(58.0)


# ---------------------------------------------------------------------------
# Supporting Modules: FNIII Inflation Control + Navarrete-Perea Cyst Proteomics
# ---------------------------------------------------------------------------


def test_supporting_fniii_inflation_and_cyst_proteomics_xlsx(tmp_path: Path) -> None:
    """Verify HC3 OLS + leave-giant-out sensitivity and pure-Python .xlsx cyst proteomics join."""
    rng = np.random.default_rng(42)
    rows = []
    for i in range(1, 31):
        is_giant = i <= 3
        is_t1 = 4 <= i <= 12
        length = int(12000 + i * 500) if is_giant else int(300 + rng.integers(0, 400))
        fn3 = 25 if is_giant else (2 if is_t1 else 0)
        fn_hsps = 500 if is_giant else (12 if is_t1 else 0)
        tier = (
            "Tier2_Sarcomeric_Signaling_FNIII_Ig"
            if is_giant
            else ("Tier1_Surface_Secreted_Adhesin" if is_t1 else "Non_Adhesin")
        )
        rows.append(
            {
                "Protein_ID": f"TsM_{i:08d}",
                "Gene_ID": f"TsM_{i:08d}",
                "Protein_Length_aa": length,
                "FNIII_Count": fn3,
                "Ig_Count": 10 if is_giant else 0,
                "Evidence_Tier": tier,
                "Legacy_Regex_Families": "Fibronectin" if (is_giant or is_t1) else "",
                "Homology_HSP_Count": fn_hsps,
                "Family_HSP_Counts_JSON": json.dumps({"Fibronectin": fn_hsps}) if fn_hsps > 0 else "{}",
            }
        )
    cat_path = tmp_path / "catalog.csv"
    pd.DataFrame(rows).to_csv(cat_path, index=False)

    analyze_fniii_inflation(
        gene_catalog_path=cat_path,
        output_dir=tmp_path / "fniii_out",
        bootstrap_iters=50,
    )
    sens = pd.read_csv(tmp_path / "fniii_out" / "fniii_leave_giant_out_sensitivity.csv")
    excl_sarc = sens[sens["Cohort"] == "Excl_Sarcomeric_Signaling_Tier2"].iloc[0]
    # Removing 3 giant genes (10% of genes) removes >90% of Fibronectin HSPs!
    assert float(excl_sarc["Target_Family_HSPs_Pct_Reduction"]) > 90.0

    # Minimal valid .xlsx archive testing pure-Python xlsx reader
    xlsx_path = tmp_path / "navarrete_s2.xlsx"
    sheet_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><sheetData>'
        '<row r="1">'
        '<c r="A1" t="inlineStr"><is><t>Accession</t></is></c>'
        '<c r="B1" t="inlineStr"><is><t>Number of peptides</t></is></c>'
        '<c r="C1" t="inlineStr"><is><t>SM_average</t></is></c>'
        '<c r="D1" t="inlineStr"><is><t>CNS_average</t></is></c>'
        '<c r="E1" t="inlineStr"><is><t>T test</t></is></c>'
        '</row>'
        + "".join(
            f'<row r="{idx + 2}">'
            f'<c r="A{idx + 2}" t="inlineStr"><is><t>TsM_{i:08d}</t></is></c>'
            f'<c r="B{idx + 2}"><v>{4 if i <= 10 else 1}</v></c>'
            f'<c r="C{idx + 2}"><v>10.5</v></c>'
            f'<c r="D{idx + 2}"><v>12.0</v></c>'
            f'<c r="E{idx + 2}"><v>0.02</v></c>'
            '</row>'
            for idx, i in enumerate(range(4, 13))
        )
        + '</sheetData></worksheet>'
    )
    wb_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
        '<sheets><sheet name="S2_Data" sheetId="1" r:id="rId1"/></sheets></workbook>'
    )
    rels_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet1.xml"/>'
        '</Relationships>'
    )
    with zipfile.ZipFile(xlsx_path, "w") as zf:
        zf.writestr("xl/workbook.xml", wb_xml)
        zf.writestr("xl/_rels/workbook.xml.rels", rels_xml)
        zf.writestr("xl/worksheets/sheet1.xml", sheet_xml)

    annotate_cyst_proteomics(
        gene_catalog_path=cat_path,
        proteomics_path=xlsx_path,
        output_dir=tmp_path / "prot_out",
    )
    sup = pd.read_csv(tmp_path / "prot_out" / "adhesome_proteomics_support.csv")
    tier_sup = pd.read_csv(tmp_path / "prot_out" / "proteomics_support_by_tier.csv")
    assert int(sup["Detected_in_Cyst_Proteome"].sum()) == 9
    assert int(sup["Proteomics_HighConf_2Peptides"].sum()) == 7
    t1_row = tier_sup[tier_sup["Evidence_Tier"] == "Tier1_Surface_Secreted_Adhesin"].iloc[0]
    assert float(t1_row["Any_Detected_Pct"]) == pytest.approx(100.0)


# ---------------------------------------------------------------------------
# Pass-3 P0 & P1 Regressions: B4 unpaired independence, FNIII attribution &
# HC3 unit-leverage suppression, Proteomics 2-row S2 header, B3 split/edge
# ---------------------------------------------------------------------------


def test_p0_pass3_b4_unpaired_model_excludes_paired_scolex_and_rejects_repeated_pairs(
    tmp_path: Path,
) -> None:
    """Unpaired DESeq2 study model must reject repeated sample_pair_id and exclude paired scolex runs."""
    from analysis.analyze_rnaseq_expression import (
        resolve_rscript_binary,
        run_within_study_de_deseq2_study_model,
    )

    genes = [f"TsM_{i:04d}" for i in range(1, 25)]
    rng = np.random.default_rng(123)

    manifest = {
        "studies": {
            "PRJNA1108604": {
                "bioproject": "PRJNA1108604",
                "citation": "Orrego et al. (2024)",
                "analysis_role": "within_study_de",
                "contrasts": [
                    {
                        "name": "scolex_vs_vesicular_wall_paired",
                        "case_condition": "scolex",
                        "control_condition": "vesicular_wall",
                        "paired": True,
                        "pair_column": "sample_pair_id",
                    },
                    {
                        "name": "racemose_vs_vesicular_confounded_host",
                        "case_condition": "racemose_wall",
                        "control_condition": "vesicular_wall",
                        "paired": False,
                        "pair_column": None,
                    },
                ],
            }
        },
        "runs": [
            {"run_accession": "S1", "bioproject": "PRJNA1108604", "condition": "scolex", "sample_pair_id": "cyst_1"},
            {"run_accession": "S2", "bioproject": "PRJNA1108604", "condition": "scolex", "sample_pair_id": "cyst_2"},
            {"run_accession": "S3", "bioproject": "PRJNA1108604", "condition": "scolex", "sample_pair_id": "cyst_3"},
            {"run_accession": "W1", "bioproject": "PRJNA1108604", "condition": "vesicular_wall", "sample_pair_id": "cyst_1"},
            {"run_accession": "W2", "bioproject": "PRJNA1108604", "condition": "vesicular_wall", "sample_pair_id": "cyst_2"},
            {"run_accession": "W3", "bioproject": "PRJNA1108604", "condition": "vesicular_wall", "sample_pair_id": "cyst_3"},
            {"run_accession": "R1", "bioproject": "PRJNA1108604", "condition": "racemose_wall", "sample_pair_id": None},
            {"run_accession": "R2", "bioproject": "PRJNA1108604", "condition": "racemose_wall", "sample_pair_id": None},
            {"run_accession": "R3", "bioproject": "PRJNA1108604", "condition": "racemose_wall", "sample_pair_id": None},
        ],
    }

    counts = pd.DataFrame(
        {r["run_accession"]: rng.integers(30, 300, size=len(genes)).astype(float) for r in manifest["runs"]},
        index=genes,
    )
    tpm = counts / counts.sum(axis=0) * 1e6

    # Direct call with all 9 runs (repeated cyst_1..3 across scolex + vesicular_wall) must raise ValueError
    with pytest.raises(ValueError, match="sample_pair_id"):
        run_within_study_de_deseq2_study_model(
            counts_df=counts,
            tpm_df=tpm,
            proj_runs=manifest["runs"],
            bioproject="PRJNA1108604",
            study_meta=manifest["studies"]["PRJNA1108604"],
            contrasts=[manifest["studies"]["PRJNA1108604"]["contrasts"][1]],
        )

    # Full run_rnaseq_analysis with real DESeq2 (if installed) must fit unpaired model on ONLY the 6 wall runs
    if resolve_rscript_binary(require_deseq2=True) is not None:
        manifest_path = tmp_path / "manifest.json"
        manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
        salmon_dir = tmp_path / "salmon"
        for run in manifest["runs"]:
            rdir = salmon_dir / run["run_accession"]
            (rdir / "aux_info").mkdir(parents=True)
            (rdir / "aux_info" / "meta_info.json").write_text(
                json.dumps({"percent_mapped": 75.0, "num_processed": 50000, "num_mapped": 37500}),
                encoding="utf-8",
            )
            pd.DataFrame(
                {
                    "Name": [f"{g}.1" for g in genes],
                    "Length": [1000] * len(genes),
                    "EffectiveLength": [900.0] * len(genes),
                    "TPM": tpm[run["run_accession"]].values,
                    "NumReads": counts[run["run_accession"]].values,
                }
            ).to_csv(rdir / "quant.sf", sep="\t", index=False)

        summary = run_rnaseq_analysis(
            manifest_path=manifest_path,
            salmon_dir=salmon_dir,
            output_dir=tmp_path / "b4_out",
            engine="deseq2",
        )
        shared_info = summary["studies"]["PRJNA1108604"]["shared_dispersion_deseq2_model"]
        assert shared_info["n_runs_in_shared_model"] == 6
        assert shared_info["residual_df"] == pytest.approx(4.0)
        assert sorted(shared_info["conditions"]) == ["racemose_wall", "vesicular_wall"]


def test_p0_pass3_fniii_unique_adhesome_hsps_primary_family_intervals_and_nontranslating_cds(
    tmp_path: Path,
) -> None:
    """Adhesome HSPs must use Unique_Adhesome_HSPs and target intervals must filter by Primary_Family."""
    cat_path = tmp_path / "catalog.csv"
    # 10 total Homology_HSP_Count across genes, but only 4 Unique_Adhesome_HSPs!
    pd.DataFrame(
        [
            {
                "Protein_ID": "TsM_0001.1",
                "Gene_ID": "TsM_0001",
                "Protein_Length_aa": 1000,
                "FNIII_Count": 2,
                "Ig_Count": 0,
                "Evidence_Tier": "Tier1_Surface_Secreted_Adhesin",
                "Legacy_Regex_Families": "Fibronectin",
                "Homology_HSP_Count": 4,
                "Unique_Adhesome_HSPs": 4,
                "Family_HSP_Counts_JSON": json.dumps({"Fibronectin": 4}),
            },
            {
                "Protein_ID": "TsM_0002.1",
                "Gene_ID": "TsM_0002",
                "Protein_Length_aa": 500,
                "FNIII_Count": 0,
                "Ig_Count": 0,
                "Evidence_Tier": "Non_Adhesin",
                "Legacy_Regex_Families": "",
                "Homology_HSP_Count": 6,
                "Unique_Adhesome_HSPs": 0,
                "Family_HSP_Counts_JSON": "{}",
            },
        ]
    ).to_csv(cat_path, index=False)

    # 2 intervals on Fibronectin-positive TsM_0001, BOTH with Primary_Family == Cadherin -> 0 Fibronectin intervals!
    rec_path = tmp_path / "rec.csv"
    pd.DataFrame(
        [
            {"Locus_ID": "L1", "Assigned_Gene_ID": "TsM_0001", "Primary_Family": "Cadherin", "Reconciliation_Class": "Annotated_Exonic"},
            {"Locus_ID": "L2", "Assigned_Gene_ID": "TsM_0001", "Primary_Family": "Cadherin", "Reconciliation_Class": "Annotated_Exonic"},
        ]
    ).to_csv(rec_path, index=False)

    gff3_path = tmp_path / "wbps18.gff3"
    gff3_path.write_text(
        "##gff-version 3\n"
        "scaf1\tWBPS\tgene\t1\t5000\t.\t+\t.\tID=gene:TsM_0001\n"
        "scaf1\tWBPS\tnontranslating_CDS\t1\t5000\t.\t+\t.\tID=transcript:TsM_0001.1;Parent=gene:TsM_0001\n"
        "scaf1\tWBPS\texon\t1\t500\t.\t+\t.\tID=e1;Parent=transcript:TsM_0001.1\n"
        "scaf1\tWBPS\texon\t1000\t1500\t.\t+\t.\tID=e2;Parent=transcript:TsM_0001.1\n",
        encoding="utf-8",
    )

    feat_df, _reg_df, sens_df, manifest = analyze_fniii_inflation(
        gene_catalog_path=cat_path,
        gff3_path=gff3_path,
        reconciliation_path=rec_path,
        target_family="Fibronectin",
        bootstrap_iters=20,
        output_dir=tmp_path / "fniii_p0_out",
    )
    all_row = sens_df[sens_df["Cohort"] == "All_Genes"].iloc[0]
    assert int(all_row["Total_Adhesome_HSPs"]) == 4
    assert int(all_row["Target_Family_Intervals"]) == 0
    assert float(feat_df.loc[feat_df["Gene_ID"] == "TsM_0001", "Exon_Count"].iloc[0]) == pytest.approx(2.0)
    assert manifest["cohort_summary"]["adhesome_hsp_source"] == "Unique_Adhesome_HSPs"
    assert manifest["cohort_summary"]["target_family_interval_source"] == "Primary_Family_column"


def test_p0_pass3_fniii_hc3_unit_leverage_suppresses_inference_and_flags_status() -> None:
    """Singleton indicator (h_ii == 1) must emit NaN SE/p-value and non-ok model status."""
    from analysis.analyze_fniii_inflation import fit_ols_hc3

    rng = np.random.default_rng(77)
    n = 40
    x_cont = rng.normal(0.0, 1.0, size=n)
    x_singleton = np.zeros(n, dtype=float)
    x_singleton[0] = 1.0  # Exact leverage h_00 == 1.0
    y = rng.normal(5.0, 1.0, size=n)
    y[0] += 3.0  # Pure normal draw on singleton; must NEVER give p ~ 1e-16!

    df = pd.DataFrame({"y": y, "x_cont": x_cont, "x_singleton": x_singleton})
    rows, meta = fit_ols_hc3(
        df=df,
        outcome_col="y",
        outcome_label="log1p(y)",
        cohort_label="Unit_Lev_Test",
        model_name="Unit_Lev_Model",
        predictor_specs=[("x_cont", x_cont), ("x_singleton", x_singleton)],
    )
    assert meta["status"] == "non_estimable_unit_leverage"
    assert meta["n_unit_leverage_obs"] == 1
    assert "x_singleton" in meta["hc3_undefined_predictors"]

    by_pred = {r["Predictor"]: r for r in rows}
    assert pd.isna(by_pred["x_singleton"]["SE_HC3"])
    assert pd.isna(by_pred["x_singleton"]["T_Stat"])
    assert pd.isna(by_pred["x_singleton"]["P_Value"])
    # Unaffected predictor retains finite exact HC3 SE
    assert np.isfinite(by_pred["x_cont"]["SE_HC3"])
    assert np.isfinite(by_pred["x_cont"]["P_Value"])


def test_p0_pass3_proteomics_two_row_s2_header_tsm_skip_and_quant_validation(
    tmp_path: Path,
) -> None:
    """Two-row Navarrete-Perea S2 header must recover SM/CNS/T-test; missing quant must warn."""
    from analysis.annotate_cyst_proteomics import _detect_header_row_index

    # Verify _detect_header_row_index never picks a TsM_ data row even if row 2 has 'Protein'
    tricky_rows = [
        ["TsM_ID", "Count", "Notes"],
        ["TsM_0001", "2", "First"],
        ["TsM_0002", "Protein", "Description"],
    ]
    assert _detect_header_row_index(tricky_rows) == 0

    # Build an .xlsx replicating the exact 2-row header of Navarrete-Perea et al. (2017) S2 Data
    xlsx_path = tmp_path / "s2_two_row.xlsx"
    sheet_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><sheetData>'
        '<row r="1">'
        '<c r="A1" t="inlineStr"><is><t>Protein ID</t></is></c>'
        '<c r="B1" t="inlineStr"><is><t>Number of peptides</t></is></c>'
        '<c r="C1" t="inlineStr"><is><t>Log2 (Relative abundance)</t></is></c>'
        '<c r="E1" t="inlineStr"><is><t>Average abundance</t></is></c>'
        '<c r="G1" t="inlineStr"><is><t>T test</t></is></c>'
        '</row>'
        '<row r="2">'
        '<c r="C2" t="inlineStr"><is><t>SM1 Log</t></is></c>'
        '<c r="D2" t="inlineStr"><is><t>CNS1 Log</t></is></c>'
        '<c r="E2" t="inlineStr"><is><t>SM_average</t></is></c>'
        '<c r="F2" t="inlineStr"><is><t>CNS_average</t></is></c>'
        '</row>'
        '<row r="3">'
        '<c r="A3" t="inlineStr"><is><t>TsM_000103600</t></is></c>'
        '<c r="B3"><v>3</v></c>'
        '<c r="C3"><v>-0.38</v></c>'
        '<c r="D3"><v>0.42</v></c>'
        '<c r="E3"><v>-0.45</v></c>'
        '<c r="F3"><v>0.41</v></c>'
        '<c r="G3"><v>3.18E-6</v></c>'
        '</row>'
        '</sheetData></worksheet>'
    )
    wb_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
        '<sheets><sheet name="Taenia solium proteins" sheetId="1" r:id="rId1"/></sheets></workbook>'
    )
    rels_xml = (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet1.xml"/>'
        '</Relationships>'
    )
    with zipfile.ZipFile(xlsx_path, "w") as zf:
        zf.writestr("xl/workbook.xml", wb_xml)
        zf.writestr("xl/_rels/workbook.xml.rels", rels_xml)
        zf.writestr("xl/worksheets/sheet1.xml", sheet_xml)

    cat_path = tmp_path / "cat.csv"
    pd.DataFrame(
        [{"Protein_ID": "TsM_000103600", "Gene_ID": "TsM_000103600", "Evidence_Tier": "Tier1_Surface_Secreted_Adhesin"}]
    ).to_csv(cat_path, index=False)

    sup, _tier, manifest = annotate_cyst_proteomics(
        gene_catalog_path=cat_path,
        proteomics_path=xlsx_path,
        output_dir=tmp_path / "prot_2row",
    )
    assert float(sup.loc[0, "SM_Mean_Abundance"]) == pytest.approx(-0.45)
    assert float(sup.loc[0, "CNS_Mean_Abundance"]) == pytest.approx(0.41)
    assert float(sup.loc[0, "Proteomics_PValue"]) == pytest.approx(3.18e-6)
    assert manifest["id_match_audit"]["proteomics_rows_with_sm_abundance"] == 1
    assert manifest["id_match_audit"]["proteomics_rows_with_cns_abundance"] == 1
    assert manifest["quantitative_coverage_warning"] is None

    # Missing quantitative columns must warn and flag manifest
    no_quant = tmp_path / "no_quant.tsv"
    no_quant.write_text("Protein ID\tNumber of peptides\nTsM_000103600\t3\n", encoding="utf-8")
    with pytest.warns(UserWarning, match="quantitative"):
        _, _, warn_manifest = annotate_cyst_proteomics(
            gene_catalog_path=cat_path,
            proteomics_path=no_quant,
            output_dir=tmp_path / "prot_noquant",
        )
    assert warn_manifest["quantitative_coverage_warning"] is not None


def test_p1_pass3_b3_high_id_split_and_edge_not_masked_by_low_id_paralog(tmp_path: Path) -> None:
    """A low-identity full-span paralog must not mask a genuine high-identity split or edge hit."""
    prot = tmp_path / "prot.fa"
    prot.write_text(">P_SPLIT\n" + "M" * 200 + "\n>P_EDGE\n" + "A" * 200 + "\n", encoding="utf-8")
    mp = tmp_path / "mp.gff"
    mp.write_text(
        "##gff-version 3\n"
        # P_SPLIT: distant 0.50 full-span paralog on ctgP + genuine 0.96 split across ctgA and ctgB
        "ctgP\tminiprot\tmRNA\t2000\t2600\t120\t+\t.\tID=S0;Rank=1;Identity=0.50;Positive=0.60;Target=P_SPLIT 1 190\n"
        "ctgP\tminiprot\tCDS\t2000\t2600\t120\t+\t0\tParent=S0;Target=P_SPLIT 1 190\n"
        "ctgA\tminiprot\tmRNA\t2000\t2300\t250\t+\t.\tID=S1;Rank=2;Identity=0.96;Positive=0.98;Target=P_SPLIT 1 100\n"
        "ctgA\tminiprot\tCDS\t2000\t2300\t250\t+\t0\tParent=S1;Target=P_SPLIT 1 100\n"
        "ctgB\tminiprot\tmRNA\t2000\t2300\t240\t+\t.\tID=S2;Rank=3;Identity=0.95;Positive=0.97;Target=P_SPLIT 101 195\n"
        "ctgB\tminiprot\tCDS\t2000\t2300\t240\t+\t0\tParent=S2;Target=P_SPLIT 101 195\n"
        # P_EDGE: distant 0.45 full-span paralog on ctgP + genuine 0.95 edge-truncated hit at start of ctgC
        "ctgP\tminiprot\tmRNA\t5000\t5600\t110\t+\t.\tID=E0;Rank=1;Identity=0.45;Positive=0.55;Target=P_EDGE 1 190\n"
        "ctgP\tminiprot\tCDS\t5000\t5600\t110\t+\t0\tParent=E0;Target=P_EDGE 1 190\n"
        "ctgC\tminiprot\tmRNA\t10\t370\t300\t+\t.\tID=E1;Rank=2;Identity=0.95;Positive=0.97;Target=P_EDGE 1 120\n"
        "ctgC\tminiprot\tCDS\t10\t370\t300\t+\t0\tParent=E1;Target=P_EDGE 1 120\n",
        encoding="utf-8",
    )
    mat_df, _ = run_miniprot_audit(
        proteome_fasta=prot,
        miniprot_gffs={"mex": mp},
        contig_length_maps={"mex": {"ctgP": 10000, "ctgA": 10000, "ctgB": 10000, "ctgC": 10000}},
    )
    st = dict(zip(mat_df["Protein_ID"], mat_df["mex_Status"]))
    assert st["P_SPLIT"] == "Multi_Contig_Split"
    assert st["P_EDGE"] == "Edge_Truncated_ContigBoundary"

