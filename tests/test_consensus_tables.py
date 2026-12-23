"""Reconcile the published counts with the compact reporting archive offline."""

import hashlib
import json
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "manuscript/supplementary_tables"


def published(name):
    return pd.read_csv(TABLES / f"Table_{name}.csv")


def test_reference_counts_and_benchmark_intergenic_coordinates():
    counts = published("S1c_Provenance").set_index("Item").Value
    shared = int(counts["WBPS18_shared_CDS_mRNA_identifiers"])
    identical = int(
        counts["WBPS18_identical_CDS_mRNA_records_among_shared_identifiers"]
    )
    assert shared == 12356 and identical == 12345
    assert round(100 * identical / shared, 2) == 99.91
    comparison = published("S2").set_index("Comparison").loc["scaffolds_tm0_vs_blastx"]
    assert comparison.wbps18_gff3_intergenic_ref == 5
    assert comparison.wbps18_gff3_intergenic_cand == 5
    assert comparison.wbps18_gff3_intergenic_exact_matches == 2
    assert "96.2% exonic fraction" in comparison.Diagnosis
    assert "no mergers" in comparison.Diagnosis.lower()


def test_s1c_reconciles_collapsed_pairs_with_archived_identifiers():
    counts = published("S1c_Provenance").set_index("Item").Value
    path = counts["Salmon_duplicate_clusters_path"]
    assert (
        path == "data/analysis/rnaseq_salmon/salmon_index_decoy/duplicate_clusters.tsv"
    )
    manifest = json.loads((ROOT / "data/derived_tables_manifest.json").read_text())
    (entry,) = [item for item in manifest["files"] if item["path"] == path]
    with ZipFile(ROOT / "data/derived_tables.zip") as archive:
        data = archive.read(entry["member"])
    digest = hashlib.sha256(data).hexdigest()
    assert digest == entry["sha256"] == counts["Salmon_duplicate_clusters_SHA256"]
    pairs = pd.read_csv(BytesIO(data), sep="\t")
    assert list(pairs.columns) == ["RetainedRef", "DuplicateRef"]
    assert len(pairs) == int(counts["Salmon_duplicate_pairs"]) == 13
    for prefix, key, expected in (
        ("TsM_", "Salmon_collapsed_CDS_pairs", 8),
        ("pathogen_TSM_contig_", "Salmon_collapsed_genomic_decoy_pairs", 5),
    ):
        retained = pairs.RetainedRef.str.startswith(prefix)
        duplicate = pairs.DuplicateRef.str.startswith(prefix)
        assert retained.equals(duplicate)
        assert duplicate.sum() == int(counts[key]) == expected


def test_s3_uses_separate_support_counts_and_deduplicated_totals():
    total = published("S3").set_index("Protein_Family").loc["Unique_Total"]
    for profile, pruned, support in [
        ("wbps18", 67805, 67912),
        ("CDS_diagnostic", 66898, 88423),
        ("CDS_transcriptome_strict_70", 4851, 4867),
    ]:
        assert total[f"{profile}_Overlap_Pruned_HSPs"] == pruned
        assert total[f"{profile}_Interval_Supporting_HSPs"] == support


def test_subthreshold_overlap_sensitivity_leaves_the_family_order_intact():
    frame = published("S4").query("Library == 'nonself'").set_index("Protein_Family")
    zero = frame.Intronic_No_Exon_Or_CDS_Overlap
    boundary = frame.Intronic_Overlap_1_to_14_bp
    assert (zero + boundary).equals(frame.Annotated_Intronic_Intervals)
    assert zero.Total == 35 and boundary.Total == 3
    retained = frame.Genes_Excluding_1_to_14_bp_Intervals
    assert (retained.Total, retained.Fibronectin, retained.Lectin) == (2054, 259, 394)


def test_s7e_reconciles_title_matches_and_reported_targets():
    """Title counts are per qualifying HSP, the reporting limit is per query."""
    audit = published("S7e_Query_Audit").set_index("Protein_ID")
    with ZipFile(ROOT / "data/derived_tables.zip") as archive:
        with archive.open("data/analysis/ankyrin_title_audit.csv") as source:
            inputs = pd.read_csv(source).set_index("Protein_ID")
    pd.testing.assert_frame_equal(
        audit[inputs.columns].sort_index(), inputs.sort_index()
    )
    ank = audit[audit.Query_Group == "Ankyrin repeats"]
    sarc = audit[audit.Query_Group == "Tier 2 sarcomeric/signaling"]
    assert audit.index.is_unique and len(ank) == 35 and len(sarc) == 19
    assert ank.Fibronectin_Labeled_HSPs.sum() == 5804
    assert ank.Fibronectin_HSPs_With_Ankyrin_In_Title.sum() == 4243
    assert ank.Reported_Targets.eq(500).sum() == ank.At_500_Target_Limit.sum() == 18
    assert sarc.Reported_Targets.eq(500).all() and sarc.At_500_Target_Limit.all()
    assert sarc.Homology_HSP_Count.sum() == 23227
    assert sarc.Fibronectin_Labeled_HSPs.sum() == 65
    assert sarc.Fibronectin_Labeled_HSPs.gt(0).sum() == 10


def test_figure_6_denominators_match_the_catalog():
    catalog = published("S5")
    counts = catalog.Observed_Ortholog_Scope.value_counts()
    tier = (
        published("S10a_Orthology")
        .set_index("Evidence_Tier")
        .loc["Tier1_Surface_Secreted_Adhesin"]
    )
    assert counts["Non_Flatworm_Metazoa"] == tier.N_Non_Flatworm_Metazoa == 63
    assert counts["Platyhelminth_Observed"] == tier.N_Platyhelminth_Observed == 7
    assert tier.N_Broad_Combined == 64
    assert catalog.Integrated_Without_Egg_TPM_GE1.sum() == 68
    assert catalog.All_Conditions_Without_Egg_TPM_GE1.sum() == 70
