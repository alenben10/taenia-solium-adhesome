"""Streaming BLAST XML parser with lightweight dataclasses.

Uses ``xml.etree.ElementTree.iterparse`` so multi-gigabyte BLASTX XML files
(``-outfmt 5``) can be processed in constant memory while returning the exact
same fields parsed by the original ``ET.parse`` and ``Bio.Blast.NCBIXML`` scripts.
"""

from __future__ import annotations

import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator


@dataclass(frozen=True)
class HspRecord:
    """Single High-Scoring Segment Pair (HSP) extracted from a BLAST XML Hit."""

    align_len: int
    identity: int
    evalue: float
    query_from: int
    query_to: int
    hit_from: int
    hit_to: int
    hseq: str = ""
    bit_score: float = 0.0

    @property
    def identity_percent(self) -> float:
        """Percentage of identical residues over alignment length."""
        if self.align_len == 0:
            return 0.0
        return (self.identity / self.align_len) * 100.0

    @property
    def query_span(self) -> int:
        """Inclusive nucleotide span covered on the query sequence."""
        return abs(self.query_to - self.query_from) + 1

    @property
    def hit_span(self) -> int:
        """Inclusive amino-acid span covered on the subject sequence."""
        return abs(self.hit_to - self.hit_from) + 1


@dataclass(frozen=True)
class HitRecord:
    """Single BLAST Hit containing its metadata and all associated HSPs."""

    hit_id: str
    hit_def: str
    hit_len: int
    hsps: tuple[HspRecord, ...]
    query_def: str = ""
    query_len: int = 0


def _text(elem: ET.Element, tag: str, default: str = "") -> str:
    child = elem.find(tag)
    return child.text if child is not None and child.text is not None else default


def iter_blast_hits(xml_path: str | Path, include_sequences: bool = False) -> Iterator[HitRecord]:
    """Stream ``HitRecord`` entries from a BLAST XML (``-outfmt 5``) file.

    Parameters
    ----------
    xml_path:
        Path to the BLAST XML output file.
    include_sequences:
        When ``True``, also extract ``Hsp_hseq`` (subject aligned sequence,
        equivalent to Biopython's ``hsp.sbjct``). Disabled by default to reduce
        memory overhead for counting/filtering analyses.
    """
    path = Path(xml_path)
    current_query_def = ""
    current_query_len = 0

    context = ET.iterparse(path, events=("end",))
    for _event, elem in context:
        tag = elem.tag
        if tag == "Iteration_query-def":
            current_query_def = elem.text or ""
            continue
        if tag == "Iteration_query-len":
            current_query_len = int(elem.text) if elem.text else 0
            continue

        if tag == "Iteration":
            elem.clear()
            continue

        if tag != "Hit":
            continue

        hit_id = _text(elem, "Hit_id")
        hit_def = _text(elem, "Hit_def")
        hit_len_str = _text(elem, "Hit_len", "0")
        hit_len = int(hit_len_str) if hit_len_str else 0

        hsps: list[HspRecord] = []
        for hsp_elem in elem.findall(".//Hsp"):
            align_len = int(_text(hsp_elem, "Hsp_align-len", "0"))
            identity = int(_text(hsp_elem, "Hsp_identity", "0"))
            evalue = float(_text(hsp_elem, "Hsp_evalue", "1.0"))
            query_from = int(_text(hsp_elem, "Hsp_query-from", "0"))
            query_to = int(_text(hsp_elem, "Hsp_query-to", "0"))
            hit_from = int(_text(hsp_elem, "Hsp_hit-from", "0"))
            hit_to = int(_text(hsp_elem, "Hsp_hit-to", "0"))
            bit_score_str = _text(hsp_elem, "Hsp_bit-score", "0")
            bit_score = float(bit_score_str) if bit_score_str else 0.0
            hseq = _text(hsp_elem, "Hsp_hseq") if include_sequences else ""

            hsps.append(
                HspRecord(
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
            )

        yield HitRecord(
            hit_id=hit_id,
            hit_def=hit_def,
            hit_len=hit_len,
            hsps=tuple(hsps),
            query_def=current_query_def,
            query_len=current_query_len,
        )

        # Free memory for the completed <Hit> subtree
        elem.clear()
