"""Check the reader-facing workbook and its sources without restoring the archive."""

import json
import math
from pathlib import Path
from zipfile import ZipFile

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "manuscript/supplementary_tables"


def test_s9a_reconciles_each_run_with_its_own_salmon_metadata():
    qc = pd.read_csv(TABLES / "Table_S9a_Salmon_QC.csv")
    assert len(qc) == qc.run_accession.nunique() == 32
    manifest = json.loads((ROOT / "data/derived_tables_manifest.json").read_text())
    members = {item["path"]: item["member"] for item in manifest["files"]}
    with ZipFile(ROOT / "data/derived_tables.zip") as archive:
        for row in qc.itertuples():
            path = (
                f"data/analysis/rnaseq_salmon/quant/{row.run_accession}"
                "/aux_info/meta_info.json"
            )
            native = json.loads(archive.read(members[path]))
            assert row.num_processed == native["num_processed"]
            assert row.num_mapped == native["num_mapped"]
            assert row.num_decoy_fragments == native["num_decoy_fragments"]
            assert math.isclose(
                row.percent_decoy_fragments,
                100 * native["num_decoy_fragments"] / native["num_processed"],
            )


def test_s9a_distinguishes_historical_codes_from_sampling_units():
    qc = pd.read_csv(TABLES / "Table_S9a_Salmon_QC.csv")
    eggs = qc[qc.bioproject == "PRJNA733169"]
    assert set(eggs.sample_alias) == {"GSM5343649", "GSM5343650"}
    assert eggs.condition.eq("egg_derived").all()
    assert eggs.archived_condition.eq("single_egg").all()
    assert eggs.sampling_note.str.contains("two eggs", case=False).all()
    assert eggs.sampling_note.str.contains("same stool specimen").all()
    paired = qc[qc.sample_pair_id.notna()]
    assert len(paired) == 6
    assert paired.sampling_note.str.contains("inferred").all()
    assert paired.sampling_note.str.contains("unconfirmed").all()


def test_workbook_links_from_index_and_glossary_resolve_locally():
    openpyxl = pytest.importorskip("openpyxl")
    book = openpyxl.load_workbook(TABLES / "Supplementary_Tables_S1_to_S10.xlsx")
    try:
        assert book.sheetnames[:2] == ["README_Index", "Glossary"]
        assert book["README_Index"]["A2"].value == "Glossary"
        assert "S9l_Pairing_Range" in book.sheetnames
        for sheet, column in [("README_Index", "A"), ("Glossary", "C")]:
            for cell in book[sheet][column][1:]:
                assert cell.value in book.sheetnames
                assert cell.hyperlink.location == f"'{cell.value}'!A1"
                assert cell.hyperlink.target is None
        terms = {cell.value for cell in book["Glossary"]["A"]}
        assert {
            "Tier1_Surface_Secreted_Adhesin",
            "Annotated_Intronic_Intervals",
            "Scolex_Up_Unpaired_Robust",
            "DE_Rate_Background",
            "Outside_DE_Rate",
            "single_egg",
        } <= terms
    finally:
        book.close()
