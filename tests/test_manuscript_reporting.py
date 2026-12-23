"""Check the article against the published tables without private inputs."""

import csv
import hashlib
import json
from pathlib import Path
import re
from zipfile import ZipFile

import pandas as pd

from scripts.summarize_ankyrin_overlap import overlap

ROOT = Path(__file__).resolve().parents[1]
PAPER = ROOT / "manuscript"
TEXT = (PAPER / "manuscript.md").read_text()
SUPPLEMENT = (PAPER / "supplementary_materials.md").read_text()
TABLES = PAPER / "supplementary_tables"


def test_ankyrin_envelopes_count_each_position_once():
    assert overlap(5, 10, [(8, 12), (4, 8), (5, 6)]) == 6
    assert overlap(5, 10, [(1, 5), (11, 17)]) == 1
    assert overlap(5, 10, []) == 0


def test_table_3_uses_the_recorded_wald_intervals_and_unpaired_design():
    rows = [
        line.strip("| ").split(" | ")
        for line in TEXT.splitlines()
        if line.startswith("| TsM_")
    ]
    with (TABLES / "Table_S9h_Tissue.csv").open() as stream:
        data = list(csv.DictReader(stream))
    assert len(rows) == len(data) == 24
    for (gene, _, scolex, wall, fc, interval, _, retained), record in zip(rows, data):
        assert gene == record["Gene_ID"]
        assert scolex == f"{float(record['Scolex_Mean_TPM']):.2f}"
        assert wall == f"{float(record['VesicularWall_Mean_TPM']):.2f}"
        assert fc.replace("−", "-") == f"{float(record['log2FC']):+.2f}"
        assert interval.replace("−", "-") == " to ".join(
            f"{float(record[k]):.2f}" for k in ("CI_Lower", "CI_Upper")
        )
        same = record["Salmon_Paired_Status"] == record["Salmon_Unpaired_Status"]
        assert retained == ("Yes" if same else "No")


def test_supplement_index_counts_every_csv_row():
    rows = re.findall(r"^\| (S\d+) \| [^|]+ \| ([\d,]+) \|$", SUPPLEMENT, re.M)
    assert len(rows) == 10
    for name, count in rows:
        with (TABLES / f"Table_{name}.csv").open() as stream:
            assert int(count.replace(",", "")) == sum(1 for _ in csv.reader(stream)) - 1


def test_adjusted_intervals_and_label_resolution_are_in_the_main_text():
    abstract = TEXT.split("## Abstract", 1)[1].split("## Author Summary", 1)[0]
    results = TEXT.split("### 6. ", 1)[1].split("### 7. ", 1)[0]
    fits = pd.read_csv(TABLES / "Table_S9f_Adjustments.csv")
    adjusted = fits[fits.Model == "Topology_Length_Abundance"].set_index("Design")
    for design in ("Paired", "Unpaired"):
        record = adjusted.loc[design]
        interval = f"{record.CI_Lower:.2f}–{record.CI_Upper:.2f}"
        for section in (abstract, results):
            assert f"{record.OR:.2f}" in section and interval in section
    scores = pd.read_csv(TABLES / "Table_S9j_Label_Sensitivity.csv")
    paired = scores.set_index("Design").loc["Paired"]
    assert f"1/{int(paired.Assignments)} ({paired.Minimum_Upper_Tail:.3f})" in results


def test_figure_3_caption_uses_both_correlation_populations():
    caption = TEXT.split("### [Figure 3.", 1)[1].split("### [Figure 4.", 1)[0]
    with ZipFile(ROOT / "data/derived_tables.zip") as archive:
        with archive.open(
            "data/analysis/master_integrated_adhesome_catalog.csv"
        ) as source:
            data = pd.read_csv(
                source, usecols=["Protein_Length_aa", "Intervals_Per_Gene"]
            )
    for cohort in (data, data[data.Intervals_Per_Gene > 0]):
        rho = cohort.Protein_Length_aa.rank().corr(cohort.Intervals_Per_Gene.rank())
        assert f"{len(cohort):,}" in caption
        assert f"ρ = {rho:.3f}" in caption


def test_figure_4_separates_assembly_recovery_from_tissue_calls():
    data = pd.read_csv(TABLES / "Table_S5.csv", index_col="Gene_ID")
    columns = ["wbps18", "mexico", "huancayo", "puno_huancayo"]
    status = data[[f"{c}_Status" for c in columns]]
    complete = status.isin(["Complete", "Multi_Copy_Candidate"]).sum(axis=1)
    assert data.Assemblies_Present.eq(4).all()
    assert complete.equals(data.Assemblies_Complete)
    assert complete.value_counts().sort_index(ascending=False).tolist() == [
        75,
        6,
        4,
        1,
        1,
    ]
    full = status[complete == 4]
    assert full.eq("Complete").all(axis=1).sum() == 74
    assert full.loc["TsM_000449900", "mexico_Status"] == "Multi_Copy_Candidate"
    assert status.loc["TsM_000439000"].eq("Intact_Frameshift_Or_Stop").all()
    calls = data.Scolex_vs_Wall_DE
    columns = ["Up", "Down", "Not_Sig", "Low_Count", "Filtered_NA"]
    counts = pd.crosstab(complete == 4, calls)[columns]
    assert counts.loc[True].tolist() == [17, 6, 42, 8, 2]
    assert counts.loc[False].tolist() == [0, 1, 10, 1, 0]
    wall = data[(complete < 4) & (calls == "Down")]
    assert wall.index.tolist() == ["TsM_000061600"]
    assert wall.puno_huancayo_Status.item() == "Partial_Internal"
    caption = TEXT.split("### [Figure 4.", 1)[1].split("### [Figure 5.", 1)[0]
    assert (
        wall.index.item() in caption and "No call" in caption and "No result" in caption
    )


def test_table_2_explains_rsem_calls_outside_figure_5c():
    catalog = pd.read_csv(TABLES / "Table_S5.csv", index_col="Gene_ID")
    figure = pd.read_csv(TABLES / "Table_S9h_Tissue.csv", index_col="Gene_ID")
    designs = pd.read_csv(TABLES / "Table_S9e_Designs.csv")
    record = designs.query("Quantification == 'RSEM' and Design == 'Unpaired'").iloc[0]
    calls = catalog.index[catalog.RSEM_Unpaired_Status == "Up"]
    assert catalog.RSEM_Unpaired_BH_P.notna().sum() == record.Foreground_Tested == 75
    assert len(calls) == record.Foreground_Up == 15
    original = figure.index[figure.Salmon_Paired_Status == "Up"]
    assert len(calls.intersection(original)) == record.Original_Up_Retained == 13
    extra = calls.difference(figure.index)
    assert set(extra) == {"TsM_001017800", "TsM_001086300"}
    note = TEXT.split("### Table 2.", 1)[1].split("**B. Choice", 1)[0]
    assert "Figure 5C" in note and all(gene in note for gene in extra)


def test_blank_relaxed_qc_flags_are_descriptive_egg_libraries():
    qc = pd.read_csv(TABLES / "Table_S9a_Salmon_QC.csv")
    eggs = qc.bioproject.eq("PRJNA733169")
    assert (
        eggs.sum() == 2 and qc.loc[eggs, "analysis_role"].eq("descriptive_only").all()
    )
    assert qc.cal10_Included.isna().equals(eggs)
    assert "cal10_Included" in SUPPLEMENT.split("**Table S9.", 1)[1]


def test_figure_links_and_word_media_match_the_figure_manifest():
    manifest = json.loads((ROOT / "figures/figures_manifest.json").read_text())
    seen = set()
    for source, edition in [
        (TEXT, "Manuscript"),
        (SUPPLEMENT, "Supplementary_Materials"),
    ]:
        images = re.findall(r"^### \[Figure .*?\]\(([^)]+\.png)\)", source, re.M)
        with ZipFile(PAPER / f"Taenia_solium_Adhesome_{edition}.docx") as doc:
            media = {
                hashlib.sha256(doc.read(k)).hexdigest()
                for k in doc.namelist()
                if k.startswith("word/media/")
            }
        assert len(images) == len(media)
        for name in images:
            path = PAPER / name
            for asset in [path, path.with_suffix(".pdf")]:
                digest = hashlib.sha256(asset.read_bytes()).hexdigest()
                assert digest == manifest[path.stem]["files"][asset.name]["sha256"]
                if asset == path:
                    assert digest in media
            seen.add(path.stem)
    assert seen == set(manifest)


def test_fibronectin_intersection_uses_the_whole_proteome():
    """The two percentages in Figure 3E use different sets of protein models."""
    with ZipFile(ROOT / "data/derived_tables.zip") as archive:
        with archive.open("data/analysis/master_integrated_adhesome_catalog.csv") as f:
            models = pd.read_csv(f, usecols=["Family_HSP_Counts_JSON", "FNIII_Count"])
    hits = models.Family_HSP_Counts_JSON.fillna("{}").map(
        lambda row: json.loads(row).get("Fibronectin", 0)
    )
    domain = models.FNIII_Count.gt(0)
    both = hits.gt(0) & domain
    assert len(models) == 12356 and hits.sum() == 11006
    assert hits[both].sum() == 1318
    for group in (domain, hits.gt(0)):
        ratio = f"{both.sum()}/{group.sum()}"
        assert ratio in TEXT.split("## Author Summary")[0]
        assert f"{100 * both.sum() / group.sum():.1f}%" in TEXT
    audit = pd.read_csv(TABLES / "Table_S7e_Query_Audit.csv")
    capped = audit.Query_Group.eq("Ankyrin repeats") & audit.At_500_Target_Limit
    assert audit.loc[capped, "Fibronectin_Labeled_HSPs"].sum() == 5306


def test_cadherin_pair_table_matches_both_screens():
    catalog = pd.read_csv(TABLES / "Table_S5.csv", index_col="Gene_ID")
    cad = catalog[catalog.Cadherin_Domain]
    contigs = cad.filter(like="_Best_Contig").columns
    assert len(contigs) == 4 and cad[contigs].notna().all().all()
    sp = cad[cad.Topology_Class == "Secreted"]
    tm = cad[cad.Topology_Class == "Transmembrane"]
    assert len(sp) * len(tm) == 126
    expected = []
    for first, a in sp.iterrows():
        for second, b in tm.iterrows():
            shared = a[contigs].eq(b[contigs]).all()
            hit = pd.notna(a.Best_Hit_ID) and a.Best_Hit_ID == b.Best_Hit_ID
            if shared or hit:
                both = a.Scolex_Up_DESeq2 and b.Scolex_Up_DESeq2
                flags = ["Yes" if x else "No" for x in (shared, hit, both)]
                expected.append([first, second, *flags])
    table = SUPPLEMENT.split("| SP-only model |", 1)[1].split("\n\n", 1)[0]
    rows = [line.strip("| ").split(" | ") for line in table.splitlines()[2:]]
    assert len(rows) == 7 and sorted(rows) == sorted(expected)
    assert len({gene for row in rows for gene in row[:2]}) == 14
    assert sum(row[-1] == "Yes" for row in rows) == 2


def test_four_designs_and_whole_cyst_detection_are_reported_separately():
    tissue = pd.read_csv(TABLES / "Table_S9h_Tissue.csv", index_col="Gene_ID")
    scolex = tissue[tissue.Salmon_Paired_Status == "Up"]
    wall = tissue[tissue.Salmon_Paired_Status == "Down"]
    fits = ["Salmon_Paired", "Salmon_Unpaired", "RSEM_Paired", "RSEM_Unpaired"]
    minimum = scolex[[f"{fit}_log2FC" for fit in fits]].min(axis=1)
    significant = scolex[[f"{fit}_BH_P" for fit in fits]].le(0.05).all(axis=1)
    assert len(scolex) == 17 and minimum.gt(0).all()
    assert significant.sum() == 15 and minimum.ge(1).sum() == 13
    assert (minimum.ge(1) & significant).sum() == 11
    misses = minimum[significant & minimum.lt(1)]
    assert len(misses) == 4 and f"{misses.min():.3f}–{misses.max():.3f}" in TEXT
    assert scolex.CI_Lower.gt(1).sum() == 2
    assert (
        len(wall) == 7
        and wall[[f"{fit}_Status" for fit in fits]].eq("Down").all().all()
    )
    catalog = pd.read_csv(TABLES / "Table_S5.csv", index_col="Gene_ID")
    detected = catalog.loc[tissue.index, "Detected_in_Cyst_Proteome"]
    average = tissue[["Scolex_Mean_TPM", "VesicularWall_Mean_TPM"]].mean(axis=1)
    assert detected.sum() == 5
    for median in average.groupby(detected).median():
        assert f"{median:.2f}" in TEXT
