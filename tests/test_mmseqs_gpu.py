"""Unit, XML-vs-TSV parity, and real MMseqs2-GPU integration tests."""

from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

import pandas as pd
import pytest
from Bio import SeqIO

from analysis.count_best_hsp import count_best_hsps
from analysis.count_hits_and_hsps import count_hits_and_hsps
from analysis.extract_coordinates import extract_genomic_coordinates
from analysis.extract_multifasta_windows import extract_multifasta_windows
from analysis.filter_hsps import filter_hsps_by_family
from analysis.summarize_adhesome import build_adhesome_summary_table
from src.blast_parser import (
    MMSEQS_DEFAULT_COLUMNS,
    HitRecord,
    HspRecord,
    iter_blast_hits,
    iter_mmseqs_hits,
)
from src.config import REPO_ROOT
from src.families import count_database_proteins_by_family
from src.hsp_filters import compute_qcovhsp, filter_non_nested_by_length

DEMO_DIR: Path = REPO_ROOT / "data" / "demo"
DEMO_REF_FASTA: Path = DEMO_DIR / "reference_adhesins_demo.fasta"
DEMO_GENOME_XML: Path = DEMO_DIR / "blastx_genome_demo.xml"

# Deterministic codon table for reverse-translating synthetic test proteins
_CODON_TABLE: dict[str, str] = {
    "A": "GCT",
    "C": "TGC",
    "D": "GAT",
    "E": "GAA",
    "F": "TTC",
    "G": "GGT",
    "H": "CAT",
    "I": "ATC",
    "K": "AAA",
    "L": "CTG",
    "M": "ATG",
    "N": "AAC",
    "P": "CCG",
    "Q": "CAG",
    "R": "CGT",
    "S": "TCT",
    "T": "ACC",
    "V": "GTT",
    "W": "TGG",
    "Y": "TAC",
}


def _find_mmseqs_bin() -> str | None:
    env_bin = os.environ.get("MMSEQS_BIN")
    if env_bin:
        env_path = Path(env_bin)
        if env_path.is_file() and os.access(env_path, os.X_OK):
            return str(env_path)
        resolved = shutil.which(env_bin)
        if resolved:
            return resolved
    in_path = shutil.which("mmseqs")
    if in_path:
        return in_path
    fallback = Path("/home/berg/bin/mmseqs")
    if fallback.is_file() and os.access(fallback, os.X_OK):
        return str(fallback)
    return None


def _reverse_translate(protein_seq: str) -> str:
    return "".join(_CODON_TABLE[aa] for aa in protein_seq)


def _reverse_complement(dna_seq: str) -> str:
    return dna_seq.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def _format_tsv_row(values: dict[str, object], columns: tuple[str, ...] = MMSEQS_DEFAULT_COLUMNS) -> str:
    return "\t".join(str(values.get(col, "")) for col in columns)


def _xml_to_mmseqs_tsv(
    xml_path: Path,
    tsv_path: Path,
    columns: tuple[str, ...] = MMSEQS_DEFAULT_COLUMNS,
    include_header: bool = True,
) -> None:
    """Convert a BLAST XML file into an equivalent MMseqs2 convertalis TSV."""
    lines: list[str] = []
    if include_header:
        lines.append("\t".join(columns))

    for hit in iter_blast_hits(xml_path, include_sequences=True):
        query_id = hit.query_def.split()[0] if hit.query_def else "query"
        target_id = hit.hit_id.split("|")[1] if "|" in hit.hit_id else hit.hit_id
        theader = f"{hit.hit_id} {hit.hit_def}".strip()
        for hsp in hit.hsps:
            row = {
                "query": query_id,
                "target": target_id,
                "nident": hsp.identity,
                "alnlen": hsp.align_len,
                "evalue": repr(hsp.evalue),
                "qstart": hsp.query_from,
                "qend": hsp.query_to,
                "tstart": hsp.hit_from,
                "tend": hsp.hit_to,
                "bits": repr(hsp.bit_score),
                "qlen": hit.query_len,
                "tlen": hit.hit_len,
                "qheader": hit.query_def,
                "theader": theader,
                "qaln": hsp.qseq,
                "taln": hsp.hseq,
            }
            lines.append(_format_tsv_row(row, columns=columns))

    tsv_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


# ---------------------------------------------------------------------------
# Unit tests: iter_mmseqs_hits & iter_blast_hits auto-detection
# ---------------------------------------------------------------------------


def test_mmseqs_headered_and_headerless_parsing_and_autodetect(tmp_path: Path) -> None:
    """Headered (--format-mode 4) and headerless (--format-mode 0) TSVs yield identical records."""
    rows = [
        {
            "query": "contig_1",
            "target": "P02751",
            "nident": 120,
            "alnlen": 150,
            "evalue": "1.5e-42",
            "qstart": 10,
            "qend": 459,
            "tstart": 5,
            "tend": 154,
            "bits": "245.5",
            "qlen": 500,
            "tlen": 200,
            "qheader": "contig_1 synthetic fibronectin locus",
            "theader": "sp|P02751|FINC_HUMAN Fibronectin type-III domain protein",
            "qaln": "ACDEFGHIKLMNPQRSTVWY" * 3,
            "taln": "ACDEFGHIKLMNPQRSTVWY" * 3,
        },
        {
            "query": "contig_2",
            "target": "P12830",
            "nident": 88,
            "alnlen": 110,
            "evalue": "2.3e-31",
            "qstart": 400,
            "qend": 71,
            "tstart": 1,
            "tend": 110,
            "bits": "190.0",
            "qlen": 450,
            "tlen": 150,
            "qheader": "contig_2 reverse cadherin locus",
            "theader": "sp|P12830|CADH1_HUMAN Epithelial cadherin precursor",
            "qaln": "MKLPVQSTGRAW" * 5,
            "taln": "MKLPVQSTGRAW" * 5,
        },
    ]

    headered = tmp_path / "mode4.tsv"
    headered.write_text(
        "\t".join(MMSEQS_DEFAULT_COLUMNS)
        + "\n"
        + "\n".join(_format_tsv_row(r) for r in rows)
        + "\n",
        encoding="utf-8",
    )

    headerless = tmp_path / "mode0.tsv"
    headerless.write_text(
        "\n".join(_format_tsv_row(r) for r in rows) + "\n",
        encoding="utf-8",
    )

    hits_m4 = list(iter_mmseqs_hits(headered, include_sequences=True))
    hits_m0 = list(iter_mmseqs_hits(headerless, include_sequences=True))
    hits_auto_m4 = list(iter_blast_hits(headered, include_sequences=True))
    hits_auto_m0 = list(iter_blast_hits(headerless, include_sequences=True))

    assert hits_m4 == hits_m0 == hits_auto_m4 == hits_auto_m0
    assert len(hits_m4) == 2

    first, second = hits_m4
    assert first.hit_id == "sp|P02751|FINC_HUMAN"
    assert first.hit_def == "Fibronectin type-III domain protein"
    assert first.hit_len == 200
    assert first.query_def == "contig_1 synthetic fibronectin locus"
    assert first.query_len == 500
    assert len(first.hsps) == 1
    assert first.hsps[0] == HspRecord(
        align_len=150,
        identity=120,
        evalue=1.5e-42,
        query_from=10,
        query_to=459,
        hit_from=5,
        hit_to=154,
        hseq="ACDEFGHIKLMNPQRSTVWY" * 3,
        bit_score=245.5,
        qseq="ACDEFGHIKLMNPQRSTVWY" * 3,
    )
    assert second.hsps[0].query_from == 400
    assert second.hsps[0].query_to == 71


def test_mmseqs_reordered_columns_and_validation(tmp_path: Path) -> None:
    """Reordered --format-mode 4 columns parse accurately; missing/truncated rows raise ValueError."""
    reordered_cols = (
        "theader",
        "bits",
        "evalue",
        "tend",
        "tstart",
        "qend",
        "qstart",
        "alnlen",
        "nident",
        "target",
        "query",
        "tlen",
        "qlen",
        "qheader",
        "taln",
    )
    row = {
        "query": "q_reord",
        "target": "P14151",
        "nident": 75,
        "alnlen": 100,
        "evalue": "1.0e-25",
        "qstart": 25,
        "qend": 324,
        "tstart": 10,
        "tend": 109,
        "bits": "162.5",
        "qlen": 360,
        "tlen": 130,
        "qheader": "q_reord lectin query",
        "theader": "sp|P14151|LYAM1_HUMAN C-type lectin domain family member 1",
        "taln": "CDEFGHIKLM",
    }
    tsv_path = tmp_path / "reordered.tsv"
    tsv_path.write_text(
        "\t".join(reordered_cols) + "\n" + _format_tsv_row(row, reordered_cols) + "\n",
        encoding="utf-8",
    )

    hits = list(iter_blast_hits(tsv_path, include_sequences=True))
    assert len(hits) == 1
    assert hits[0].hit_id == "sp|P14151|LYAM1_HUMAN"
    assert hits[0].hit_def == "C-type lectin domain family member 1"
    assert hits[0].query_def == "q_reord lectin query"
    assert hits[0].query_len == 360
    assert hits[0].hit_len == 130
    assert hits[0].hsps[0].bit_score == pytest.approx(162.5)
    assert hits[0].hsps[0].hseq == "CDEFGHIKLM"

    # Missing required column in header raises ValueError
    missing_col_tsv = tmp_path / "missing_col.tsv"
    missing_col_tsv.write_text(
        "query\ttarget\tnident\talnlen\tevalue\tqstart\tqend\ttstart\n"
        "q1\tt1\t50\t60\t1e-20\t1\t180\t1\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="missing required column"):
        list(iter_mmseqs_hits(missing_col_tsv))

    # Truncated row where a required column sits past index 8 raises ValueError
    truncated_tsv = tmp_path / "truncated_reordered.tsv"
    truncated_tsv.write_text(
        "\t".join(reordered_cols) + "\n" + "\t".join(["x"] * 9) + "\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Malformed MMseqs2 TSV row"):
        list(iter_mmseqs_hits(truncated_tsv))


def test_mmseqs_include_sequences_toggle_and_omitted_taln(tmp_path: Path) -> None:
    """include_sequences=False omits hseq and works cleanly when taln column is absent."""
    cols_without_taln = tuple(c for c in MMSEQS_DEFAULT_COLUMNS if c != "taln")
    row = {
        "query": "q1",
        "target": "P02751",
        "nident": 80,
        "alnlen": 100,
        "evalue": "1e-30",
        "qstart": 1,
        "qend": 300,
        "tstart": 1,
        "tend": 100,
        "bits": "180.0",
        "qlen": 300,
        "tlen": 100,
        "qheader": "q1",
        "theader": "sp|P02751|FINC_HUMAN Fibronectin protein",
        "taln": "MKTAYIAKQRQISFVKSHFSRQ",
    }

    with_taln = tmp_path / "with_taln.tsv"
    with_taln.write_text(
        "\t".join(MMSEQS_DEFAULT_COLUMNS) + "\n" + _format_tsv_row(row) + "\n",
        encoding="utf-8",
    )
    without_taln = tmp_path / "without_taln.tsv"
    without_taln.write_text(
        "\t".join(cols_without_taln) + "\n" + _format_tsv_row(row, cols_without_taln) + "\n",
        encoding="utf-8",
    )

    hits_no_seq = list(iter_mmseqs_hits(with_taln, include_sequences=False))
    hits_with_seq = list(iter_mmseqs_hits(with_taln, include_sequences=True))
    hits_omitted_false = list(iter_mmseqs_hits(without_taln, include_sequences=False))
    hits_omitted_true = list(iter_mmseqs_hits(without_taln, include_sequences=True))

    assert hits_no_seq[0].hsps[0].hseq == ""
    assert hits_with_seq[0].hsps[0].hseq == "MKTAYIAKQRQISFVKSHFSRQ"
    assert hits_omitted_false[0].hsps[0].hseq == ""
    assert hits_omitted_true[0].hsps[0].hseq == ""


def test_mmseqs_non_contiguous_hsps_grouped_preserving_order(tmp_path: Path) -> None:
    """Non-contiguous HSPs for the same (query, hit) merge while preserving hit & HSP order."""
    rows = [
        # Query 1: hit A (hsp 1), hit B (hsp 1), hit A (hsp 2), hit C (hsp 1), hit B (hsp 2)
        {
            "query": "scaffold_1",
            "target": "P1",
            "nident": 90,
            "alnlen": 100,
            "evalue": "1e-40",
            "qstart": 100,
            "qend": 399,
            "tstart": 1,
            "tend": 100,
            "bits": "220",
            "qlen": 5000,
            "tlen": 200,
            "qheader": "scaffold_1",
            "theader": "sp|P1|HIT_A Fibronectin alpha",
            "taln": "AAAA",
        },
        {
            "query": "scaffold_1",
            "target": "P2",
            "nident": 85,
            "alnlen": 100,
            "evalue": "1e-35",
            "qstart": 500,
            "qend": 799,
            "tstart": 1,
            "tend": 100,
            "bits": "205",
            "qlen": 5000,
            "tlen": 180,
            "qheader": "scaffold_1",
            "theader": "sp|P2|HIT_B Cadherin beta",
            "taln": "BBBB",
        },
        {
            "query": "scaffold_1",
            "target": "P1",
            "nident": 70,
            "alnlen": 90,
            "evalue": "1e-28",
            "qstart": 2500,
            "qend": 2769,
            "tstart": 101,
            "tend": 190,
            "bits": "175",
            "qlen": 5000,
            "tlen": 200,
            "qheader": "scaffold_1",
            "theader": "sp|P1|HIT_A Fibronectin alpha",
            "taln": "AAAA2",
        },
        {
            "query": "scaffold_1",
            "target": "P3",
            "nident": 65,
            "alnlen": 80,
            "evalue": "1e-22",
            "qstart": 3200,
            "qend": 3439,
            "tstart": 1,
            "tend": 80,
            "bits": "150",
            "qlen": 5000,
            "tlen": 150,
            "qheader": "scaffold_1",
            "theader": "sp|P3|HIT_C Lectin gamma",
            "taln": "CCCC",
        },
        {
            "query": "scaffold_1",
            "target": "P2",
            "nident": 60,
            "alnlen": 75,
            "evalue": "1e-19",
            "qstart": 4100,
            "qend": 4324,
            "tstart": 90,
            "tend": 164,
            "bits": "135",
            "qlen": 5000,
            "tlen": 180,
            "qheader": "scaffold_1",
            "theader": "sp|P2|HIT_B Cadherin beta",
            "taln": "BBBB2",
        },
        # Query 2: hit A again must be emitted as a separate HitRecord for scaffold_2
        {
            "query": "scaffold_2",
            "target": "P1",
            "nident": 80,
            "alnlen": 100,
            "evalue": "1e-32",
            "qstart": 50,
            "qend": 349,
            "tstart": 1,
            "tend": 100,
            "bits": "195",
            "qlen": 600,
            "tlen": 200,
            "qheader": "scaffold_2",
            "theader": "sp|P1|HIT_A Fibronectin alpha",
            "taln": "AAAA3",
        },
    ]

    tsv_path = tmp_path / "non_contiguous.tsv"
    tsv_path.write_text(
        "\t".join(MMSEQS_DEFAULT_COLUMNS)
        + "\n"
        + "\n".join(_format_tsv_row(r) for r in rows)
        + "\n",
        encoding="utf-8",
    )

    hits = list(iter_mmseqs_hits(tsv_path, include_sequences=True))
    assert [(h.query_def, h.hit_id) for h in hits] == [
        ("scaffold_1", "sp|P1|HIT_A"),
        ("scaffold_1", "sp|P2|HIT_B"),
        ("scaffold_1", "sp|P3|HIT_C"),
        ("scaffold_2", "sp|P1|HIT_A"),
    ]
    assert [h.bit_score for h in hits[0].hsps] == [220.0, 175.0]
    assert [h.hseq for h in hits[0].hsps] == ["AAAA", "AAAA2"]
    assert [h.bit_score for h in hits[1].hsps] == [205.0, 135.0]
    assert [h.hseq for h in hits[1].hsps] == ["BBBB", "BBBB2"]
    assert len(hits[2].hsps) == 1
    assert len(hits[3].hsps) == 1


def test_mmseqs_reverse_strand_coordinates_and_filtering(tmp_path: Path) -> None:
    """Reverse-strand HSPs (qstart > qend) preserve coordinates, spans, coverage, and overlap rules."""
    rows = [
        # Outer reverse-strand HSP spanning [181, 600] (420 nt = 140 aa)
        {
            "query": "rev_contig",
            "target": "P12830",
            "nident": 100,
            "alnlen": 140,
            "evalue": "1e-45",
            "qstart": 600,
            "qend": 181,
            "tstart": 1,
            "tend": 140,
            "bits": "240.0",
            "qlen": 500,
            "tlen": 160,
            "qheader": "rev_contig",
            "theader": "sp|P12830|CADH1_HUMAN Epithelial cadherin precursor",
            "taln": "A" * 140,
        },
        # Nested reverse-strand HSP spanning [241, 450] (should be dropped as nested)
        {
            "query": "rev_contig",
            "target": "P12830",
            "nident": 50,
            "alnlen": 70,
            "evalue": "1e-20",
            "qstart": 450,
            "qend": 241,
            "tstart": 20,
            "tend": 89,
            "bits": "120.0",
            "qlen": 500,
            "tlen": 160,
            "qheader": "rev_contig",
            "theader": "sp|P12830|CADH1_HUMAN Epithelial cadherin precursor",
            "taln": "C" * 70,
        },
        # Disjoint reverse-strand HSP spanning [901, 1200] (300 nt = 100 aa)
        {
            "query": "rev_contig",
            "target": "P12830",
            "nident": 70,
            "alnlen": 100,
            "evalue": "1e-30",
            "qstart": 1200,
            "qend": 901,
            "tstart": 1,
            "tend": 100,
            "bits": "180.0",
            "qlen": 500,
            "tlen": 160,
            "qheader": "rev_contig",
            "theader": "sp|P12830|CADH1_HUMAN Epithelial cadherin precursor",
            "taln": "D" * 100,
        },
    ]

    tsv_path = tmp_path / "reverse_strand.tsv"
    tsv_path.write_text(
        "\t".join(MMSEQS_DEFAULT_COLUMNS)
        + "\n"
        + "\n".join(_format_tsv_row(r) for r in rows)
        + "\n",
        encoding="utf-8",
    )

    hits = list(iter_blast_hits(tsv_path))
    assert len(hits) == 1
    hsps = hits[0].hsps
    assert len(hsps) == 3
    assert all(h.query_from > h.query_to for h in hsps)
    assert hsps[0].query_span == 420
    assert compute_qcovhsp(hsps[0], hits[0].query_len) == pytest.approx(84.0)

    kept = filter_non_nested_by_length(
        hsps,
        query_len=hits[0].query_len,
        hit_len=hits[0].hit_len,
        min_qcovhsp=0.0,
        min_scovhsp=0.0,
    )
    assert len(kept) == 2
    assert [(h.query_from, h.query_to) for h in kept] == [(600, 181), (1200, 901)]


def test_mmseqs_theader_and_qheader_splitting_and_fallbacks(tmp_path: Path) -> None:
    """Verify theader splitting into (hit_id, hit_def) and fallbacks for no-space/empty headers."""
    rows = [
        # Standard UniProt header with description
        {
            "query": "q1",
            "target": "P02751",
            "nident": 60,
            "alnlen": 80,
            "evalue": "1e-20",
            "qstart": 1,
            "qend": 240,
            "tstart": 1,
            "tend": 80,
            "bits": "140",
            "qlen": 300,
            "tlen": 100,
            "qheader": "  q1 full header  ",
            "theader": "sp|P02751|FINC_HUMAN   Fibronectin domain protein OS=Homo sapiens  ",
            "taln": "AAAA",
        },
        # theader with no whitespace -> hit_id == hit_def == theader
        {
            "query": "q2",
            "target": "T_NOSPACE",
            "nident": 60,
            "alnlen": 80,
            "evalue": "1e-20",
            "qstart": 1,
            "qend": 240,
            "tstart": 1,
            "tend": 80,
            "bits": "130",
            "qlen": 300,
            "tlen": 100,
            "qheader": "   ",
            "theader": "sp|Q00001|ONLY_ID",
            "taln": "CCCC",
        },
        # Empty theader -> falls back to target_id for both hit_id and hit_def
        {
            "query": "q3",
            "target": "FALLBACK_TARGET",
            "nident": 60,
            "alnlen": 80,
            "evalue": "1e-20",
            "qstart": 1,
            "qend": 240,
            "tstart": 1,
            "tend": 80,
            "bits": "120",
            "qlen": 300,
            "tlen": 100,
            "qheader": "",
            "theader": "",
            "taln": "DDDD",
        },
    ]

    tsv_path = tmp_path / "headers.tsv"
    tsv_path.write_text(
        "\t".join(MMSEQS_DEFAULT_COLUMNS)
        + "\n"
        + "\n".join(_format_tsv_row(r) for r in rows)
        + "\n",
        encoding="utf-8",
    )

    hits = list(iter_mmseqs_hits(tsv_path))
    assert len(hits) == 3

    assert hits[0].query_def == "q1 full header"
    assert hits[0].hit_id == "sp|P02751|FINC_HUMAN"
    assert hits[0].hit_def == "Fibronectin domain protein OS=Homo sapiens"

    assert hits[1].query_def == "q2"
    assert hits[1].hit_id == "sp|Q00001|ONLY_ID"
    assert hits[1].hit_def == "sp|Q00001|ONLY_ID"

    assert hits[2].query_def == "q3"
    assert hits[2].hit_id == "FALLBACK_TARGET"
    assert hits[2].hit_def == "FALLBACK_TARGET"


def test_mmseqs_empty_and_header_only_files(tmp_path: Path) -> None:
    """Empty TSV, whitespace-only TSV, and header-only TSV yield zero hits cleanly."""
    empty_tsv = tmp_path / "empty.tsv"
    empty_tsv.write_text("", encoding="utf-8")

    ws_tsv = tmp_path / "whitespace.tsv"
    ws_tsv.write_text("   \n\t\n", encoding="utf-8")

    header_only = tmp_path / "header_only.tsv"
    header_only.write_text("\t".join(MMSEQS_DEFAULT_COLUMNS) + "\n", encoding="utf-8")

    bom_header_only = tmp_path / "bom_header_only.tsv"
    bom_header_only.write_bytes(("\ufeff" + "\t".join(MMSEQS_DEFAULT_COLUMNS) + "\n").encode("utf-8"))

    for path in (empty_tsv, ws_tsv, header_only, bom_header_only):
        assert list(iter_mmseqs_hits(path)) == []
        assert list(iter_blast_hits(path)) == []


# ---------------------------------------------------------------------------
# Exact XML vs. MMseqs2 TSV downstream numerical parity
# ---------------------------------------------------------------------------


@pytest.mark.skipif(
    not DEMO_GENOME_XML.exists(),
    reason="data/demo/blastx_genome_demo.xml not present",
)
def test_exact_numerical_parity_xml_vs_mmseqs_tsv(tmp_path: Path) -> None:
    """Equivalent BLAST XML and MMseqs2 TSV yield identical results across all 6 analysis stages."""
    tsv_path = tmp_path / "blastx_genome_demo_equiv.tsv"
    _xml_to_mmseqs_tsv(DEMO_GENOME_XML, tsv_path, include_header=True)

    # Direct record-by-record parity (ignoring BLAST XML-only query_frame metadata)
    tsv_headerless = tmp_path / "blastx_genome_demo_equiv_mode0.tsv"
    _xml_to_mmseqs_tsv(DEMO_GENOME_XML, tsv_headerless, include_header=False)
    xml_records: list[HitRecord] = list(iter_blast_hits(DEMO_GENOME_XML, include_sequences=True))
    tsv_records: list[HitRecord] = list(iter_blast_hits(tsv_path, include_sequences=True))
    tsv_m0_records: list[HitRecord] = list(iter_blast_hits(tsv_headerless, include_sequences=True))
    assert tsv_m0_records == tsv_records
    assert len(tsv_records) == len(xml_records)
    for t_rec, x_rec in zip(tsv_records, xml_records, strict=True):
        assert (t_rec.hit_id, t_rec.hit_def, t_rec.hit_len, t_rec.query_def, t_rec.query_len) == (
            x_rec.hit_id,
            x_rec.hit_def,
            x_rec.hit_len,
            x_rec.query_def,
            x_rec.query_len,
        )
        assert len(t_rec.hsps) == len(x_rec.hsps)
        for t_h, x_h in zip(t_rec.hsps, x_rec.hsps, strict=True):
            assert (
                t_h.align_len, t_h.identity, t_h.evalue, t_h.query_from, t_h.query_to,
                t_h.hit_from, t_h.hit_to, t_h.hseq, t_h.bit_score, t_h.qseq, t_h.strand,
            ) == (
                x_h.align_len, x_h.identity, x_h.evalue, x_h.query_from, x_h.query_to,
                x_h.hit_from, x_h.hit_to, x_h.hseq, x_h.bit_score, x_h.qseq, x_h.strand,
            )

    # 1. count_hits_and_hsps
    xml_hits, xml_hsps = count_hits_and_hsps(DEMO_GENOME_XML)
    tsv_hits, tsv_hsps = count_hits_and_hsps(tsv_path)
    pd.testing.assert_frame_equal(tsv_hits, xml_hits)
    pd.testing.assert_frame_equal(tsv_hsps, xml_hsps)

    # 2. filter_hsps
    xml_filt = filter_hsps_by_family(DEMO_GENOME_XML)
    tsv_filt = filter_hsps_by_family(tsv_path)
    pd.testing.assert_frame_equal(tsv_filt, xml_filt)

    # 3. count_best_hsp (summary + individual records)
    xml_rec_csv = tmp_path / "xml_best_records.csv"
    tsv_rec_csv = tmp_path / "tsv_best_records.csv"
    xml_best = count_best_hsps(DEMO_GENOME_XML, records_output=xml_rec_csv)
    tsv_best = count_best_hsps(tsv_path, records_output=tsv_rec_csv)
    pd.testing.assert_frame_equal(tsv_best, xml_best)
    pd.testing.assert_frame_equal(pd.read_csv(tsv_rec_csv), pd.read_csv(xml_rec_csv))

    # 4. summarize_adhesome
    db_counts = count_database_proteins_by_family(DEMO_REF_FASTA, match_mode="word")
    db_counts_df = pd.DataFrame(
        list(db_counts.items()),
        columns=["Protein_Family", "DB_Unique_Proteins"],
    )
    xml_summary = build_adhesome_summary_table(xml_hits, xml_hsps, xml_filt, db_counts_df)
    tsv_summary = build_adhesome_summary_table(tsv_hits, tsv_hsps, tsv_filt, db_counts_df)
    pd.testing.assert_frame_equal(tsv_summary, xml_summary)

    # 5. extract_coordinates
    xml_coords = extract_genomic_coordinates(DEMO_GENOME_XML, tmp_path / "xml_coords")
    tsv_coords = extract_genomic_coordinates(tsv_path, tmp_path / "tsv_coords")
    assert set(tsv_coords.keys()) == set(xml_coords.keys())
    for family in xml_coords:
        assert tsv_coords[family].read_text(encoding="utf-8") == xml_coords[family].read_text(
            encoding="utf-8"
        )

    # 6. extract_multifasta_windows
    xml_mf = extract_multifasta_windows(DEMO_GENOME_XML, tmp_path / "xml_mf")
    tsv_mf = extract_multifasta_windows(tsv_path, tmp_path / "tsv_mf")
    assert [p.name for p in tsv_mf] == [p.name for p in xml_mf]
    for xml_p, tsv_p in zip(xml_mf, tsv_mf, strict=True):
        assert tsv_p.read_text(encoding="utf-8") == xml_p.read_text(encoding="utf-8")


# ---------------------------------------------------------------------------
# Real MMseqs2-GPU end-to-end integration test
# ---------------------------------------------------------------------------


@pytest.mark.skipif(
    _find_mmseqs_bin() is None,
    reason="mmseqs executable not found in PATH or /home/berg/bin/mmseqs",
)
@pytest.mark.skipif(
    not DEMO_REF_FASTA.exists(),
    reason="data/demo/reference_adhesins_demo.fasta not present",
)
def test_mmseqs_gpu_end_to_end_pipeline(tmp_path: Path) -> None:
    """Run real build_mmseqs_db.sh -> run_mmseqs_gpu.sh --gpu 1 -> run_pipeline.sh end-to-end."""
    # Load reference demo proteins by accession prefix
    ref_by_id: dict[str, str] = {}
    for rec in SeqIO.parse(DEMO_REF_FASTA, "fasta"):
        ref_by_id[rec.id] = str(rec.seq)

    # Non-coding flanking sequence packed with in-frame stop codons in all 3 reading frames
    # Short enough (~45 nt per flank) that every synthetic locus easily exceeds 70% qcovhsp
    flank_45 = "TAATGATAG" * 5  # 45 nt

    def _make_locus(aa_seq: str, reverse: bool = False) -> str:
        cds = _reverse_translate(aa_seq) + "TAA"
        body = _reverse_complement(cds) if reverse else cds
        return flank_45 + body + flank_45

    # Synthetic multi-locus genome: forward & reverse strands across 5 adhesin families
    genome_loci = [
        ("Tsol_gpu_locus_01_FN_fwd", _make_locus(ref_by_id["sp|P02751|FINC_HUMAN"], reverse=False)),
        ("Tsol_gpu_locus_02_FN_rev", _make_locus(ref_by_id["tr|A0A0R3V101|A0A0R3V101_TAESO"], reverse=True)),
        ("Tsol_gpu_locus_03_CAD_rev", _make_locus(ref_by_id["sp|P12830|CADH1_HUMAN"], reverse=True)),
        ("Tsol_gpu_locus_04_LEC_fwd", _make_locus(ref_by_id["sp|P14151|LYAM1_HUMAN"], reverse=False)),
        ("Tsol_gpu_locus_05_LAM_rev", _make_locus(ref_by_id["sp|P25391|LAMA1_HUMAN"], reverse=True)),
        ("Tsol_gpu_locus_06_ITG_fwd", _make_locus(ref_by_id["sp|P05556|ITB1_HUMAN"], reverse=False)),
    ]
    genome_fasta = tmp_path / "synthetic_genome.fa"
    genome_fasta.write_text(
        "".join(f">{name} synthetic genomic scaffold\n{seq}\n" for name, seq in genome_loci),
        encoding="utf-8",
    )

    # Synthetic larval transcriptome CDS: overlapping subset (FN, Cadherin, Lectin, Laminin; no Integrin)
    tx_cds = [
        ("Tsol_gpu_tx_01_FN", _reverse_translate(ref_by_id["sp|P02751|FINC_HUMAN"]) + "TAA"),
        ("Tsol_gpu_tx_02_CAD", _reverse_translate(ref_by_id["sp|P12830|CADH1_HUMAN"]) + "TAA"),
        ("Tsol_gpu_tx_03_LEC", _reverse_translate(ref_by_id["sp|P14151|LYAM1_HUMAN"]) + "TAA"),
        ("Tsol_gpu_tx_04_LAM", _reverse_translate(ref_by_id["sp|P25391|LAMA1_HUMAN"]) + "TAA"),
    ]
    tx_fasta = tmp_path / "synthetic_transcriptome_cds.fa"
    tx_fasta.write_text(
        "".join(f">{name} synthetic larval CDS\n{seq}\n" for name, seq in tx_cds),
        encoding="utf-8",
    )

    # 1. Build GPU-padded MMseqs2 protein database
    db_prefix = tmp_path / "mmseqs_db" / "adhesin_demo_db"
    build_res = subprocess.run(
        [
            "bash",
            str(REPO_ROOT / "scripts" / "build_mmseqs_db.sh"),
            "-i",
            str(DEMO_REF_FASTA),
            "-o",
            str(db_prefix),
            "-t",
            "4",
        ],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert build_res.returncode == 0, f"build_mmseqs_db.sh failed:\n{build_res.stdout}\n{build_res.stderr}"
    assert db_prefix.exists() and Path(f"{db_prefix}.dbtype").exists()

    # 2. Run MMseqs2-GPU search (--gpu 1) on synthetic genome & transcriptome
    genome_tsv = tmp_path / "genome_mmseqs.tsv"
    tx_tsv = tmp_path / "transcriptome_mmseqs.tsv"

    for label, q_fa, out_tsv in (
        ("genome", genome_fasta, genome_tsv),
        ("transcriptome", tx_fasta, tx_tsv),
    ):
        search_res = subprocess.run(
            [
                "bash",
                str(REPO_ROOT / "scripts" / "run_mmseqs_gpu.sh"),
                "-q",
                str(q_fa),
                "-d",
                str(db_prefix),
                "-o",
                str(out_tsv),
                "--gpu",
                "1",
                "-t",
                "4",
            ],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
            check=False,
        )
        assert search_res.returncode == 0, (
            f"run_mmseqs_gpu.sh ({label}) failed:\n{search_res.stdout}\n{search_res.stderr}"
        )
        combined_log = search_res.stdout + "\n" + search_res.stderr
        assert "GPU enabled      : 1" in combined_log
        assert "ungappedprefilter" in combined_log
        assert out_tsv.exists() and out_tsv.stat().st_size > 0

        lines = out_tsv.read_text(encoding="utf-8").splitlines()
        assert lines[0] == "\t".join(MMSEQS_DEFAULT_COLUMNS)
        assert len(lines) > 1, f"Expected non-empty MMseqs2 hits for {label}"

    # Verify both forward-strand and reverse-strand hits were recovered on the genome
    genome_hits = list(iter_blast_hits(genome_tsv, include_sequences=True))
    fwd_hsps = [h for hit in genome_hits for h in hit.hsps if h.query_from < h.query_to]
    rev_hsps = [h for hit in genome_hits for h in hit.hsps if h.query_from > h.query_to]
    assert len(fwd_hsps) >= 3, f"Expected >= 3 forward-strand HSPs, got {len(fwd_hsps)}"
    assert len(rev_hsps) >= 3, f"Expected >= 3 reverse-strand HSPs, got {len(rev_hsps)}"
    assert all(len(h.hseq) >= 50 for h in fwd_hsps + rev_hsps)

    # 3. Run full end-to-end run_pipeline.sh with --genome-hits / --transcriptome-hits
    dataset_name = "mmseqs_gpu_test"
    raw_out_dir = REPO_ROOT / "data" / "raw" / dataset_name
    analysis_out_dir = REPO_ROOT / "data" / "analysis" / dataset_name

    try:
        pipe_res = subprocess.run(
            [
                "bash",
                str(REPO_ROOT / "scripts" / "run_pipeline.sh"),
                "--dataset",
                dataset_name,
                "--genome-hits",
                str(genome_tsv),
                "--transcriptome-hits",
                str(tx_tsv),
                "--db-fasta",
                str(DEMO_REF_FASTA),
            ],
            cwd=REPO_ROOT,
            capture_output=True,
            text=True,
            check=False,
        )
        assert pipe_res.returncode == 0, (
            f"run_pipeline.sh failed:\n{pipe_res.stdout}\n{pipe_res.stderr}"
        )

        # Verify expected genomic & transcriptomic outputs (including non-redundant loci)
        for subset in ("genome", "transcriptome"):
            sub_dir = analysis_out_dir / subset
            assert (sub_dir / "adhesome_summary.csv").exists()
            assert (sub_dir / "filtered_hsps.csv").exists()
            assert (sub_dir / "best_hsps.csv").exists()
            assert (sub_dir / "best_hsp_records.csv").exists()
            assert (sub_dir / "loci" / "loci.csv").exists()
            assert (sub_dir / "loci" / "loci.bed").exists()
            assert (sub_dir / "loci" / "loci_summary.csv").exists()
            assert (sub_dir / "coordinates").is_dir()
            assert (sub_dir / "multifasta_windows").is_dir()

        # Check expected families detected in genome summary, filtered_hsps, and best_hsps
        gen_summary = pd.read_csv(analysis_out_dir / "genome" / "adhesome_summary.csv")
        gen_counts = dict(zip(gen_summary["Protein_Family"], gen_summary["Total_Filtered_HSPs"]))
        for family in ("Fibronectin", "Cadherin", "Lectin", "Laminin", "Integrin"):
            assert gen_counts[family] >= 1, f"Expected genome filtered HSPs for {family}, got {gen_counts}"
        assert gen_counts["Fibronectin"] >= 2  # both forward and reverse Fibronectin loci

        gen_filt = pd.read_csv(analysis_out_dir / "genome" / "filtered_hsps.csv")
        gen_filt_counts = dict(zip(gen_filt["Protein_Family"], gen_filt["Total_Filtered_HSPs"]))
        for family in ("Fibronectin", "Cadherin", "Lectin", "Laminin", "Integrin"):
            assert gen_filt_counts[family] == gen_counts[family]

        tx_summary = pd.read_csv(analysis_out_dir / "transcriptome" / "adhesome_summary.csv")
        tx_counts = dict(zip(tx_summary["Protein_Family"], tx_summary["Total_Filtered_HSPs"]))
        for family in ("Fibronectin", "Cadherin", "Lectin", "Laminin"):
            assert tx_counts[family] >= 1, f"Expected transcriptome filtered HSPs for {family}, got {tx_counts}"
        assert tx_counts["Integrin"] == 0

        gen_best = pd.read_csv(analysis_out_dir / "genome" / "best_hsps.csv")
        gen_best_counts = dict(zip(gen_best["Protein_Family"], gen_best["Best_HSPs_Count"]))
        for family in ("Fibronectin", "Cadherin", "Lectin", "Laminin", "Integrin"):
            assert gen_best_counts.get(family, 0) >= 1

        # Multifasta windows for Fibronectin must be non-empty (grouped per scaffold)
        fn_window_fastas = sorted(
            (analysis_out_dir / "genome" / "multifasta_windows").glob("fibronectin_*.fasta")
        )
        assert len(fn_window_fastas) >= 2
        total_fn_seqs = sum(len(list(SeqIO.parse(p, "fasta"))) for p in fn_window_fastas)
        assert total_fn_seqs >= 2

        # Coordinates directory has all 25 families with hits for expected families
        coord_files = list((analysis_out_dir / "genome" / "coordinates").glob("resultados_*_first_last.csv"))
        assert len(coord_files) == 25
        for slug in ("fibronectin", "cadherin", "lectin", "laminin", "integrin"):
            coord_df = pd.read_csv(
                analysis_out_dir / "genome" / "coordinates" / f"resultados_{slug}_first_last.csv"
            )
            assert len(coord_df) >= 1

        # Crossover summary detects shared hits across FN, Cadherin, Lectin, Laminin (not Integrin)
        crossover_csv = analysis_out_dir / "crossover" / "crossover_summary_all_families.csv"
        assert crossover_csv.exists()
        cross_df = pd.read_csv(crossover_csv)
        cross_map = {
            row["Protein_Family"]: (
                int(row["Total Genomic Hits"]),
                int(row["Total Transcriptomic Hits"]),
                int(row["Total Common Hits"]),
            )
            for _, row in cross_df.iterrows()
        }
        for family in ("Fibronectin", "Cadherin", "Lectin", "Laminin"):
            g_hits, t_hits, c_hits = cross_map[family]
            assert g_hits >= 1 and t_hits >= 1 and c_hits >= 1, (
                f"Expected shared crossover hit for {family}, got {cross_map[family]}"
            )
        assert cross_map["Integrin"][0] >= 1
        assert cross_map["Integrin"][1] == 0
        assert cross_map["Integrin"][2] == 0
    finally:
        shutil.rmtree(raw_out_dir, ignore_errors=True)
        shutil.rmtree(analysis_out_dir, ignore_errors=True)
