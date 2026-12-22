"""Shared pytest fixtures generating synthetic BLAST XML, FASTA, and CSV data."""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Any, Sequence
from xml.sax.saxutils import escape

import pytest

from src.blast_parser import HspRecord


def make_hsp(
    align_len: int = 80,
    identity: int = 40,
    evalue: float = 1e-20,
    query_from: int = 100,
    query_to: int = 340,
    hit_from: int = 10,
    hit_to: int = 90,
    hseq: str | None = None,
    bit_score: float = 120.5,
    query_frame: int | None = None,
    qseq: str | None = None,
) -> dict[str, Any]:
    """Build a dictionary describing one BLAST XML HSP element."""
    if hseq is None:
        motif = "ACDEFGHIKLMNPQRSTVWY"
        repeats = (align_len // len(motif)) + 1
        hseq = (motif * repeats)[:align_len]
    if query_frame is None:
        query_frame = -1 if query_from > query_to else 1
    return {
        "align_len": align_len,
        "identity": identity,
        "evalue": evalue,
        "query_from": query_from,
        "query_to": query_to,
        "hit_from": hit_from,
        "hit_to": hit_to,
        "hseq": hseq,
        "qseq": hseq if qseq is None else qseq,
        "bit_score": bit_score,
        "query_frame": query_frame,
    }


def make_hsp_record(
    align_len: int = 80,
    identity: int = 40,
    evalue: float = 1e-20,
    query_from: int = 100,
    query_to: int = 340,
    hit_from: int = 10,
    hit_to: int = 90,
    hseq: str = "",
    bit_score: float = 120.5,
) -> HspRecord:
    """Build an ``HspRecord`` dataclass instance for unit tests."""
    return HspRecord(
        align_len=align_len,
        identity=identity,
        evalue=evalue,
        query_from=query_from,
        query_to=query_to,
        hit_from=hit_from,
        hit_to=hit_to,
        hseq=hseq,
        bit_score=bit_score,
    )


def build_blast_xml(iterations: Sequence[dict[str, Any]]) -> str:
    """Render a minimal, valid NCBI BLASTX XML (``-outfmt 5``) document.

    Compatible with both ``xml.etree.ElementTree`` and ``Bio.Blast.NCBIXML.parse``.
    """
    first_query_def = iterations[0]["query_def"] if iterations else "query_1"
    first_query_len = iterations[0].get("query_len", 200000) if iterations else 200000

    lines: list[str] = [
        '<?xml version="1.0"?>',
        "<BlastOutput>",
        "  <BlastOutput_program>blastx</BlastOutput_program>",
        "  <BlastOutput_version>BLASTX 2.15.0+</BlastOutput_version>",
        "  <BlastOutput_reference>Altschul et al. (1997)</BlastOutput_reference>",
        "  <BlastOutput_db>adhesome_reference_db</BlastOutput_db>",
        "  <BlastOutput_query-ID>Query_1</BlastOutput_query-ID>",
        f"  <BlastOutput_query-def>{escape(first_query_def)}</BlastOutput_query-def>",
        f"  <BlastOutput_query-len>{first_query_len}</BlastOutput_query-len>",
        "  <BlastOutput_param>",
        "    <Parameters>",
        "      <Parameters_matrix>BLOSUM62</Parameters_matrix>",
        "      <Parameters_expect>10</Parameters_expect>",
        "      <Parameters_gap-open>11</Parameters_gap-open>",
        "      <Parameters_gap-extend>1</Parameters_gap-extend>",
        "      <Parameters_filter>L;</Parameters_filter>",
        "    </Parameters>",
        "  </BlastOutput_param>",
        "  <BlastOutput_iterations>",
    ]

    for iter_idx, iteration in enumerate(iterations, start=1):
        query_def = iteration["query_def"]
        query_len = iteration.get("query_len", 200000)
        lines.extend(
            [
                "    <Iteration>",
                f"      <Iteration_iter-num>{iter_idx}</Iteration_iter-num>",
                f"      <Iteration_query-ID>Query_{iter_idx}</Iteration_query-ID>",
                f"      <Iteration_query-def>{escape(query_def)}</Iteration_query-def>",
                f"      <Iteration_query-len>{query_len}</Iteration_query-len>",
                "      <Iteration_hits>",
            ]
        )

        for hit_idx, hit in enumerate(iteration.get("hits", []), start=1):
            hit_id = hit["hit_id"]
            hit_def = hit["hit_def"]
            hit_len = hit.get("hit_len", 400)
            accession = hit.get("accession", f"ACC{iter_idx}_{hit_idx}")
            lines.extend(
                [
                    "        <Hit>",
                    f"          <Hit_num>{hit_idx}</Hit_num>",
                    f"          <Hit_id>{escape(hit_id)}</Hit_id>",
                    f"          <Hit_def>{escape(hit_def)}</Hit_def>",
                    f"          <Hit_accession>{escape(accession)}</Hit_accession>",
                    f"          <Hit_len>{hit_len}</Hit_len>",
                    "          <Hit_hsps>",
                ]
            )

            for hsp_idx, hsp in enumerate(hit.get("hsps", []), start=1):
                hseq = hsp["hseq"]
                qseq = hsp.get("qseq", hseq)
                qframe = hsp.get("query_frame", -1 if hsp["query_from"] > hsp["query_to"] else 1)
                lines.extend(
                    [
                        "            <Hsp>",
                        f"              <Hsp_num>{hsp_idx}</Hsp_num>",
                        f"              <Hsp_bit-score>{hsp['bit_score']}</Hsp_bit-score>",
                        f"              <Hsp_score>{int(hsp['bit_score'] * 2)}</Hsp_score>",
                        f"              <Hsp_evalue>{hsp['evalue']}</Hsp_evalue>",
                        f"              <Hsp_query-from>{hsp['query_from']}</Hsp_query-from>",
                        f"              <Hsp_query-to>{hsp['query_to']}</Hsp_query-to>",
                        f"              <Hsp_hit-from>{hsp['hit_from']}</Hsp_hit-from>",
                        f"              <Hsp_hit-to>{hsp['hit_to']}</Hsp_hit-to>",
                        f"              <Hsp_query-frame>{qframe}</Hsp_query-frame>",
                        "              <Hsp_hit-frame>0</Hsp_hit-frame>",
                        f"              <Hsp_identity>{hsp['identity']}</Hsp_identity>",
                        f"              <Hsp_positive>{hsp['identity']}</Hsp_positive>",
                        "              <Hsp_gaps>0</Hsp_gaps>",
                        f"              <Hsp_align-len>{hsp['align_len']}</Hsp_align-len>",
                        f"              <Hsp_qseq>{escape(qseq)}</Hsp_qseq>",
                        f"              <Hsp_hseq>{escape(hseq)}</Hsp_hseq>",
                        f"              <Hsp_midline>{escape(hseq)}</Hsp_midline>",
                        "            </Hsp>",
                    ]
                )

            lines.extend(
                [
                    "          </Hit_hsps>",
                    "        </Hit>",
                ]
            )

        lines.extend(
            [
                "      </Iteration_hits>",
                "      <Iteration_stat>",
                "        <Statistics>",
                "          <Statistics_db-num>100</Statistics_db-num>",
                "          <Statistics_db-len>50000</Statistics_db-len>",
                "          <Statistics_hsp-len>0</Statistics_hsp-len>",
                "          <Statistics_eff-space>0</Statistics_eff-space>",
                "          <Statistics_kappa>0.041</Statistics_kappa>",
                "          <Statistics_lambda>0.267</Statistics_lambda>",
                "          <Statistics_entropy>0.14</Statistics_entropy>",
                "        </Statistics>",
                "      </Iteration_stat>",
                "    </Iteration>",
            ]
        )

    lines.extend(
        [
            "  </BlastOutput_iterations>",
            "</BlastOutput>",
        ]
    )
    return "\n".join(lines) + "\n"


@pytest.fixture
def boundary_blast_xml(tmp_path: Path) -> Path:
    """BLAST XML containing exact boundary HSPs for align_len, evalue, and identity."""
    xml_text = build_blast_xml(
        [
            {
                "query_def": "contig_boundary",
                "hits": [
                    {
                        "hit_id": "sp|B00001|FIBR_BOUND",
                        "hit_def": "Fibronectin boundary test protein",
                        "hit_len": 1200,
                        "hsps": [
                            # FAIL: align_len == 50 (strictly > 50 required)
                            make_hsp(align_len=50, identity=25, evalue=1e-20, query_from=10, query_to=160),
                            # PASS: align_len == 51
                            make_hsp(align_len=51, identity=26, evalue=1e-20, query_from=200, query_to=353),
                            # PASS: evalue == 1e-10 (<= 1e-10)
                            make_hsp(align_len=100, identity=50, evalue=1e-10, query_from=500, query_to=800),
                            # FAIL: evalue == 1.1e-10
                            make_hsp(align_len=100, identity=50, evalue=1.1e-10, query_from=900, query_to=1200),
                            # FAIL: identity == 30.0% (strictly > 30% required)
                            make_hsp(align_len=100, identity=30, evalue=1e-20, query_from=1300, query_to=1600),
                            # PASS: identity == 30.1%
                            make_hsp(align_len=1000, identity=301, evalue=1e-20, query_from=2100, query_to=5100),
                        ],
                    }
                ],
            }
        ]
    )
    path = tmp_path / "boundary_blast.xml"
    path.write_text(xml_text, encoding="utf-8")
    return path


@pytest.fixture
def comprehensive_blast_xml(tmp_path: Path) -> Path:
    """Multi-iteration BLAST XML exercising all filtering, nesting, window, and family edge cases."""
    xml_text = build_blast_xml(
        [
            {
                "query_def": "scaffold_001",
                "query_len": 200000,
                "hits": [
                    # 1. Fibronectin multi-HSP hit: valid, invalid, overlapping, multi-window, and >180000
                    {
                        "hit_id": "sp|P10001|FN1_HUMAN",
                        "hit_def": "Fibronectin type III domain protein",
                        "hit_len": 500,
                        "hsps": [
                            # Valid HSP in window 0-2000
                            make_hsp(
                                align_len=120,
                                identity=60,
                                evalue=1e-30,
                                query_from=100,
                                query_to=460,
                                hit_from=10,
                                hit_to=130,
                                hseq="M" * 120,
                            ),
                            # Strictly nested inside (100, 460) -> dropped by overlapping filter
                            make_hsp(
                                align_len=80,
                                identity=48,
                                evalue=1e-22,
                                query_from=150,
                                query_to=390,
                                hit_from=20,
                                hit_to=100,
                                hseq="A" * 80,
                            ),
                            # Valid non-overlapping HSP in window 2000-4000
                            make_hsp(
                                align_len=90,
                                identity=45,
                                evalue=1e-15,
                                query_from=2500,
                                query_to=2770,
                                hit_from=200,
                                hit_to=290,
                                hseq="C" * 90,
                            ),
                            # Invalid boundary HSP (align_len=50)
                            make_hsp(
                                align_len=50,
                                identity=40,
                                evalue=1e-25,
                                query_from=3100,
                                query_to=3250,
                                hit_from=300,
                                hit_to=350,
                                hseq="D" * 50,
                            ),
                            # Valid HSP beyond 180000 limit (kept in coords, excluded in multifasta)
                            make_hsp(
                                align_len=70,
                                identity=35,
                                evalue=1e-12,
                                query_from=185000,
                                query_to=185210,
                                hit_from=360,
                                hit_to=430,
                                hseq="E" * 70,
                            ),
                        ],
                    },
                    # 2. Plural "fibronectins": skipped in word mode, matched in word_plural & substring
                    {
                        "hit_id": "sp|P10002|FNS_MOUSE",
                        "hit_def": "Extracellular fibronectins precursor",
                        "hit_len": 300,
                        "hsps": [
                            make_hsp(
                                align_len=65,
                                identity=39,
                                evalue=1e-18,
                                query_from=400,
                                query_to=595,
                                hit_from=5,
                                hit_to=70,
                                hseq="F" * 65,
                            ),
                        ],
                    },
                    # 3. Protocadherin: matches Protocadherin in word/word_plural, ALSO Cadherin in substring
                    {
                        "hit_id": "sp|P10003|PCDH_HUMAN",
                        "hit_def": "Protocadherin alpha-1",
                        "hit_len": 600,
                        "hsps": [
                            # Length-sorted containment test: align_len=110 inside [200, 500],
                            # while align_len=75 spans [100, 600] (contained by subsequent element!)
                            make_hsp(
                                align_len=110,
                                identity=55,
                                evalue=1e-25,
                                query_from=200,
                                query_to=500,
                                hit_from=50,
                                hit_to=160,
                                hseq="G" * 110,
                            ),
                            make_hsp(
                                align_len=75,
                                identity=30,
                                evalue=1e-11,
                                query_from=100,
                                query_to=600,
                                hit_from=40,
                                hit_to=115,
                                hseq="H" * 75,
                            ),
                        ],
                    },
                    # 4. Cadherin with tied align_len for select_best_hsp (-evalue tie-breaker)
                    {
                        "hit_id": "sp|P10004|CADH_HUMAN",
                        "hit_def": "E-cadherin epithelial adhesion protein",
                        "hit_len": 400,
                        "hsps": [
                            make_hsp(
                                align_len=100,
                                identity=50,
                                evalue=1e-30,
                                query_from=1000,
                                query_to=1300,
                                hit_from=1,
                                hit_to=100,
                                hseq="I" * 100,
                            ),
                            # Same align_len=60, smaller evalue (1e-25) vs larger evalue (1e-12)
                            make_hsp(
                                align_len=60,
                                identity=36,
                                evalue=1e-25,
                                query_from=2100,
                                query_to=2280,
                                hit_from=120,
                                hit_to=180,
                                hseq="K" * 60,
                            ),
                            make_hsp(
                                align_len=60,
                                identity=30,
                                evalue=1e-12,
                                query_from=4200,
                                query_to=4380,
                                hit_from=200,
                                hit_to=260,
                                hseq="L" * 60,
                            ),
                        ],
                    },
                ],
            },
            {
                "query_def": "scaffold_002",
                "query_len": 50000,
                "hits": [
                    # 5. Plural "adhesions": matches Adhesion in ALL modes (including word)
                    {
                        "hit_id": "sp|P20001|ADH_PLURAL",
                        "hit_def": "Focal adhesions assembly factor",
                        "hit_len": 250,
                        "hsps": [
                            make_hsp(
                                align_len=51,
                                identity=26,
                                evalue=1e-10,
                                query_from=0,
                                query_to=153,
                                hit_from=1,
                                hit_to=51,
                                hseq="N" * 51,
                            ),
                        ],
                    },
                    # 6. Multi-family: GAIN domain + Adhesion + Adhesion GPCr
                    {
                        "hit_id": "sp|P20002|ADGR_HUMAN",
                        "hit_def": "GAIN domain containing Adhesion GPCr receptor",
                        "hit_len": 800,
                        "hsps": [
                            make_hsp(
                                align_len=1000,
                                identity=301,
                                evalue=1e-14,
                                query_from=1999,
                                query_to=4999,
                                hit_from=10,
                                hit_to=790,
                                hseq="P" * 1000,
                            ),
                        ],
                    },
                    # 7. Adhesin vs Adhesion separation (matches Adhesin ONLY)
                    {
                        "hit_id": "sp|P20003|ADHESIN_BAC",
                        "hit_def": "Surface adhesin B precursor",
                        "hit_len": 350,
                        "hsps": [
                            make_hsp(
                                align_len=85,
                                identity=45,
                                evalue=1e-19,
                                query_from=6000,
                                query_to=6255,
                                hit_from=20,
                                hit_to=105,
                                hseq="Q" * 85,
                            ),
                        ],
                    },
                    # 8. Hit with ONLY invalid HSPs (counted in raw hits/HSPs, excluded from filtered/best)
                    {
                        "hit_id": "sp|P20004|INT_INVALID",
                        "hit_def": "Integrin beta-1 low-identity fragment",
                        "hit_len": 300,
                        "hsps": [
                            # Fails identity == 30.0%
                            make_hsp(
                                align_len=100,
                                identity=30,
                                evalue=1e-20,
                                query_from=50,
                                query_to=350,
                                hit_from=1,
                                hit_to=100,
                                hseq="R" * 100,
                            ),
                            # Fails evalue == 1.1e-10
                            make_hsp(
                                align_len=100,
                                identity=50,
                                evalue=1.1e-10,
                                query_from=400,
                                query_to=700,
                                hit_from=101,
                                hit_to=200,
                                hseq="S" * 100,
                            ),
                        ],
                    },
                    # 9. Unmatched protein family
                    {
                        "hit_id": "sp|P20005|HYP_OTHER",
                        "hit_def": "Hypothetical kinase protein",
                        "hit_len": 200,
                        "hsps": [
                            make_hsp(
                                align_len=95,
                                identity=60,
                                evalue=1e-25,
                                query_from=100,
                                query_to=385,
                                hit_from=1,
                                hit_to=95,
                                hseq="T" * 95,
                            ),
                        ],
                    },
                ],
            },
        ]
    )
    path = tmp_path / "comprehensive_blast.xml"
    path.write_text(xml_text, encoding="utf-8")
    return path


@pytest.fixture
def mini_reference_fasta(tmp_path: Path) -> Path:
    """Mini reference FASTA with duplicate headers to verify deduplicated family counts."""
    fasta_content = "\n".join(
        [
            ">sp|P00001|FN1_HUMAN Fibronectin type III domain protein",
            "MKTLLLTLVVVTIVCLDLGYT",
            ">sp|P00001|FN1_HUMAN Fibronectin type III domain protein",
            "MKTLLLTLVVVTIVCLDLGYT",
            ">sp|P00002|FNS_MOUSE Fibronectins precursor",
            "ACDEFGHIKLMNPQRSTVWY",
            ">sp|P00003|PCDH_HUMAN Protocadherin alpha-1",
            "GGGGGGGGGGGGGGGGGGGG",
            ">sp|P00004|CADH_HUMAN Cadherin-1 adhesion protein",
            "AAAAAAAAAAAAAAAAAAAA",
            ">sp|P00005|ADH_PLURAL Focal adhesions regulator",
            "CCCCCCCCCCCCCCCCCCCC",
            ">sp|P00006|ADGR_HUMAN GAIN domain Adhesion GPCr protein",
            "DDDDDDDDDDDDDDDDDDDD",
            ">sp|P00007|ADHESIN_BAC Surface adhesin protein",
            "EEEEEEEEEEEEEEEEEEEE",
            ">sp|P00007|ADHESIN_BAC Surface adhesin protein",
            "EEEEEEEEEEEEEEEEEEEE",
            ">sp|P00008|OTHER_PROT Hypothetical uncharacterized protein",
            "FFFFFFFFFFFFFFFFFFFF",
            "",
        ]
    )
    path = tmp_path / "mini_reference.fasta"
    path.write_text(fasta_content, encoding="utf-8")
    return path


@pytest.fixture
def mini_crossover_csvs(tmp_path: Path) -> tuple[Path, Path]:
    """Mini genomic and transcriptomic coordinate CSVs for crossover tests."""
    genomic_path = tmp_path / "resultados_fibronectin_genomica.csv"
    transcriptomic_path = tmp_path / "resultados_fibronectin_transcriptomica.csv"

    fieldnames = [
        "Hit_Name",
        "Window_Coords",
        "Query_Start",
        "Query_End",
        "Sbjct_Start",
        "Sbjct_End",
    ]
    genomic_rows = [
        {
            "Hit_Name": "Fibronectin shared hit A",
            "Window_Coords": "0-2000",
            "Query_Start": 100,
            "Query_End": 460,
            "Sbjct_Start": 10,
            "Sbjct_End": 130,
        },
        # Duplicate Hit_Name (first_hsp / last_hsp pair)
        {
            "Hit_Name": "Fibronectin shared hit A",
            "Window_Coords": "2000-4000",
            "Query_Start": 2500,
            "Query_End": 2770,
            "Sbjct_Start": 200,
            "Sbjct_End": 290,
        },
        {
            "Hit_Name": "Fibronectin shared hit B",
            "Window_Coords": "4000-6000",
            "Query_Start": 4100,
            "Query_End": 4400,
            "Sbjct_Start": 15,
            "Sbjct_End": 115,
        },
        {
            "Hit_Name": "Fibronectin genomic only C",
            "Window_Coords": "6000-8000",
            "Query_Start": 6200,
            "Query_End": 6500,
            "Sbjct_Start": 30,
            "Sbjct_End": 130,
        },
    ]
    transcriptomic_rows = [
        {
            "Hit_Name": "Fibronectin shared hit A",
            "Window_Coords": "0-2000",
            "Query_Start": 50,
            "Query_End": 350,
            "Sbjct_Start": 12,
            "Sbjct_End": 112,
        },
        {
            "Hit_Name": "Fibronectin shared hit B",
            "Window_Coords": "0-2000",
            "Query_Start": 120,
            "Query_End": 420,
            "Sbjct_Start": 18,
            "Sbjct_End": 118,
        },
        {
            "Hit_Name": "Fibronectin transcriptomic only D",
            "Window_Coords": "0-2000",
            "Query_Start": 300,
            "Query_End": 600,
            "Sbjct_Start": 1,
            "Sbjct_End": 100,
        },
        {
            "Hit_Name": "Fibronectin transcriptomic only E",
            "Window_Coords": "0-2000",
            "Query_Start": 700,
            "Query_End": 980,
            "Sbjct_Start": 5,
            "Sbjct_End": 95,
        },
    ]

    with genomic_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(genomic_rows)

    with transcriptomic_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(transcriptomic_rows)

    return genomic_path, transcriptomic_path
