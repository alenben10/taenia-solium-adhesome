"""Streaming BLAST XML and MMseqs2 tabular parser with lightweight dataclasses.

Supports both:
- NCBI BLASTX XML (``-outfmt 5``) streamed via ``xml.etree.ElementTree.iterparse``
- MMseqs2 ``convertalis`` tabular output (``--format-mode 4`` headered or
  ``--format-mode 0`` headerless TSV) streamed line-by-line in constant
  per-query memory

Both formats yield identical :class:`HitRecord` / :class:`HspRecord` objects
(including both aligned query ``qseq`` and subject ``hseq`` sequences when
``include_sequences=True``) so multi-gigabyte homology searches can be
processed seamlessly by all downstream analysis scripts.
"""

from __future__ import annotations

import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator

# Default 16-column MMseqs2 convertalis schema (matching BLAST XML semantics)
MMSEQS_DEFAULT_COLUMNS: tuple[str, ...] = (
    "query",
    "target",
    "nident",
    "alnlen",
    "evalue",
    "qstart",
    "qend",
    "tstart",
    "tend",
    "bits",
    "qlen",
    "tlen",
    "qheader",
    "theader",
    "qaln",
    "taln",
)
# Legacy 15-column positional schema (prior to qaln addition)
MMSEQS_LEGACY_15_COLUMNS: tuple[str, ...] = (
    "query",
    "target",
    "nident",
    "alnlen",
    "evalue",
    "qstart",
    "qend",
    "tstart",
    "tend",
    "bits",
    "qlen",
    "tlen",
    "qheader",
    "theader",
    "taln",
)
MMSEQS_FORMAT_OUTPUT: str = ",".join(MMSEQS_DEFAULT_COLUMNS)

_MMSEQS_REQUIRED_COLUMNS: frozenset[str] = frozenset(
    {"query", "target", "nident", "alnlen", "evalue", "qstart", "qend", "tstart", "tend"}
)
_MMSEQS_HEADER_SENTINELS: frozenset[str] = frozenset(
    {"evalue", "alnlen", "nident", "bits", "qstart", "tstart", "pident", "fident"}
)
_UNIPROT_PIPE_ID_RE = re.compile(r"^(?:sp|tr)\|[^|\s]+\|[^|\s]+$", re.IGNORECASE)
_CANONICAL_DB_PREFIXES: frozenset[str] = frozenset(
    {"sp", "tr", "gb", "emb", "dbj", "ref", "pir", "prf", "lcl"}
)


def extract_canonical_accession(hit_id: str) -> str:
    """Extract a canonical protein accession from a BLAST/MMseqs2 hit ID.

    Examples:
    - ``sp|P02751|FINC_HUMAN`` -> ``P02751``
    - ``tr|A0A0R3V101|A0A0R3V101_TAESO`` -> ``A0A0R3V101``
    - ``P02751`` -> ``P02751``
    """
    cleaned = hit_id.strip()
    if not cleaned:
        return ""
    parts = cleaned.split("|")
    if len(parts) >= 2 and parts[0].lower() in _CANONICAL_DB_PREFIXES and parts[1].strip():
        return parts[1].strip()
    return cleaned


@dataclass(frozen=True)
class HspRecord:
    """Single High-Scoring Segment Pair (HSP) extracted from a BLAST or MMseqs2 Hit."""

    align_len: int
    identity: int
    evalue: float
    query_from: int
    query_to: int
    hit_from: int
    hit_to: int
    hseq: str = ""
    bit_score: float = 0.0
    qseq: str = ""
    query_frame: int | None = None

    def __post_init__(self) -> None:
        if self.align_len < 0:
            raise ValueError(f"HspRecord.align_len must be >= 0, got {self.align_len}.")
        if self.identity < 0:
            raise ValueError(f"HspRecord.identity must be >= 0, got {self.identity}.")
        if self.identity > self.align_len:
            raise ValueError(
                f"HspRecord.identity ({self.identity}) cannot exceed align_len ({self.align_len})."
            )
        if self.query_from < 0 or self.query_to < 0:
            raise ValueError(
                f"HspRecord query coordinates must be >= 0, got ({self.query_from}, {self.query_to})."
            )
        if self.hit_from < 0 or self.hit_to < 0:
            raise ValueError(
                f"HspRecord hit coordinates must be >= 0, got ({self.hit_from}, {self.hit_to})."
            )
        if self.evalue < 0.0:
            raise ValueError(f"HspRecord.evalue must be >= 0, got {self.evalue}.")

    @property
    def identity_percent(self) -> float:
        """Percentage of identical residues over alignment length."""
        if self.align_len == 0:
            return 0.0
        return (self.identity / self.align_len) * 100.0

    @property
    def strand(self) -> str:
        """Query alignment strand (``'+'`` for forward, ``'-'`` for reverse).

        In NCBI BLASTX XML, ``Hsp_query-from`` is always <= ``Hsp_query-to`` even on
        minus-strand frames, so ``Hsp_query-frame`` (negative for -1/-2/-3, positive
        for +1/+2/+3) is authoritative whenever present and non-zero. Falls back to
        coordinate orientation for MMseqs2/tabular records where ``query_frame`` is
        ``None``.
        """
        if self.query_frame is not None and self.query_frame != 0:
            return "-" if self.query_frame < 0 else "+"
        return "-" if self.query_from > self.query_to else "+"

    @property
    def query_start(self) -> int:
        """Strand-normalized 5' (smaller) query coordinate."""
        return min(self.query_from, self.query_to)

    @property
    def query_end(self) -> int:
        """Strand-normalized 3' (larger) query coordinate."""
        return max(self.query_from, self.query_to)

    @property
    def hit_start(self) -> int:
        """Normalized smaller subject coordinate."""
        return min(self.hit_from, self.hit_to)

    @property
    def hit_end(self) -> int:
        """Normalized larger subject coordinate."""
        return max(self.hit_from, self.hit_to)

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
    """Single homology Hit containing its metadata and all associated HSPs."""

    hit_id: str
    hit_def: str
    hit_len: int
    hsps: tuple[HspRecord, ...]
    query_def: str = ""
    query_len: int = 0


def _text(elem: ET.Element, tag: str, default: str = "") -> str:
    child = elem.find(tag)
    return child.text if child is not None and child.text is not None else default


def _normalize_blast_xml_hit(
    raw_hit_id: str,
    raw_hit_accession: str,
    raw_hit_def: str,
) -> tuple[str, str]:
    """Recover a stable protein ID when BLAST XML emits ``gnl|BL_ORD_ID|<n>``.

    When ``makeblastdb`` is run without ``-parse_seqids``, NCBI BLAST+ emits
    synthetic ordinal IDs (``gnl|BL_ORD_ID|0``) and places the full FASTA header
    inside ``<Hit_def>``. This helper restores a stable ID consistent with
    ``makeblastdb -parse_seqids`` and MMseqs2 ``theader`` parsing.
    """
    hit_id = raw_hit_id.strip()
    hit_acc = raw_hit_accession.strip()
    hit_def = raw_hit_def.strip()

    if not hit_id.startswith("gnl|BL_ORD_ID|"):
        return hit_id, hit_def

    ordinal = hit_id.split("|", 2)[2].strip() if hit_id.count("|") >= 2 else ""
    def_parts = hit_def.split(None, 1) if hit_def else []
    first_tok = def_parts[0] if def_parts else ""

    if first_tok and _UNIPROT_PIPE_ID_RE.match(first_tok):
        cleaned_def = def_parts[1].strip() if len(def_parts) == 2 else first_tok
        return first_tok, cleaned_def

    if hit_acc and hit_acc.upper() != "BL_ORD_ID" and hit_acc != ordinal:
        return hit_acc, hit_def

    if first_tok:
        return first_tok, hit_def

    return hit_id, hit_def


def _is_xml_input(path: Path) -> bool:
    """Detect whether ``path`` is XML or tabular MMseqs2 output.

    Inspects the first non-whitespace byte (skipping any UTF-8 BOM): XML files
    begin with ``<`` while MMseqs2 TSV files begin with a header or sequence ID.
    Empty or whitespace-only files fall back to the file extension so empty TSV
    outputs yield zero records cleanly.
    """
    with path.open("rb") as fh:
        first_chunk = True
        while True:
            chunk = fh.read(4096)
            if not chunk:
                return path.suffix.lower() == ".xml"
            if first_chunk:
                first_chunk = False
                if chunk.startswith(b"\xef\xbb\xbf"):
                    chunk = chunk[3:]
            stripped = chunk.lstrip(b" \t\r\n")
            if stripped:
                return stripped.startswith(b"<")


def _split_target_header(theader: str, fallback_target: str) -> tuple[str, str]:
    """Split an MMseqs2 ``theader`` into BLAST-style ``(hit_id, hit_def)``.

    Matches NCBI BLAST XML semantics where the first whitespace-delimited token
    is ``Hit_id`` (e.g., ``sp|P02751|FINC_HUMAN``) and the remainder of the
    FASTA header is ``Hit_def``. Falls back cleanly to ``fallback_target`` when
    ``theader`` is empty or lacks a description.
    """
    cleaned = theader.strip()
    if not cleaned:
        return fallback_target, fallback_target
    parts = cleaned.split(None, 1)
    if len(parts) == 2:
        return parts[0], parts[1].strip()
    return parts[0], parts[0]


def _is_mmseqs_header_row(fields: list[str]) -> bool:
    """Return True if the first tabular line is a ``--format-mode 4`` header."""
    normalized = {token.strip() for token in fields}
    return {"query", "target"}.issubset(normalized) and bool(
        normalized & _MMSEQS_HEADER_SENTINELS
    )


def _get_field(fields: list[str], col_idx: dict[str, int], name: str, default: str = "") -> str:
    idx = col_idx.get(name)
    if idx is None or idx >= len(fields):
        return default
    return fields[idx]


def _iter_blast_xml_events(xml_path: Path) -> Iterator[tuple[str, ET.Element]]:
    """Stream end-tag XML events across single- or multi-document BLAST+ XML files.

    Modern NCBI BLAST+ (``-outfmt 5``) emits concatenated ``<?xml ...?><BlastOutput>
    ... </BlastOutput>`` documents for multi-query batches. Feeding each complete
    document into a fresh ``XMLPullParser`` keeps memory constant while handling
    both single-document and concatenated multi-document BLAST XML streams.
    """
    end_marker = b"</BlastOutput>"
    parser: ET.XMLPullParser | None = None
    buf = bytearray()
    has_non_ws = False

    def _flush_to_parser(data: bytes) -> Iterator[tuple[str, ET.Element]]:
        nonlocal parser
        if not data:
            return
        if parser is None:
            parser = ET.XMLPullParser(events=("end",))
        parser.feed(data)
        yield from parser.read_events()

    with xml_path.open("rb") as fh:
        for line in fh:
            if end_marker in line:
                before, _, after = line.partition(end_marker)
                buf.extend(before)
                buf.extend(end_marker)
                yield from _flush_to_parser(bytes(buf))
                buf.clear()
                if parser is not None:
                    parser.close()
                    yield from parser.read_events()
                    parser = None
                has_non_ws = False
                if after.strip():
                    buf.extend(after)
                    has_non_ws = True
            else:
                if not has_non_ws:
                    if not line.strip():
                        continue
                    has_non_ws = True
                buf.extend(line)
                if len(buf) >= 65536:
                    yield from _flush_to_parser(bytes(buf))
                    buf.clear()

    if buf:
        yield from _flush_to_parser(bytes(buf))
        buf.clear()
    if parser is not None:
        parser.close()
        yield from parser.read_events()


def _iter_blast_xml_hits(
    xml_path: Path, include_sequences: bool = False
) -> Iterator[HitRecord]:
    """Stream ``HitRecord`` entries from a BLAST XML (``-outfmt 5``) file."""
    current_query_def = ""
    current_query_len = 0

    for _event, elem in _iter_blast_xml_events(xml_path):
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

        raw_hit_id = _text(elem, "Hit_id")
        raw_hit_accession = _text(elem, "Hit_accession")
        raw_hit_def = _text(elem, "Hit_def")
        hit_id, hit_def = _normalize_blast_xml_hit(
            raw_hit_id, raw_hit_accession, raw_hit_def
        )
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
            qseq = _text(hsp_elem, "Hsp_qseq") if include_sequences else ""
            qframe_str = _text(hsp_elem, "Hsp_query-frame", "").strip()
            query_frame: int | None = None
            if qframe_str:
                parsed_frame = int(qframe_str)
                if parsed_frame != 0:
                    query_frame = parsed_frame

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
                    qseq=qseq,
                    query_frame=query_frame,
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


def iter_mmseqs_hits(
    tsv_path: str | Path,
    include_sequences: bool = False,
    allow_non_contiguous: bool = False,
) -> Iterator[HitRecord]:
    """Stream ``HitRecord`` entries from an MMseqs2 ``convertalis`` TSV file.

    Supports both headered (``--format-mode 4``, with arbitrary column ordering)
    and headerless (``--format-mode 0``, auto-detecting 16-column default or
    legacy 15-column positional layouts) outputs. Groups all HSPs belonging to
    the same ``(query, hit_id)`` pair within each contiguous query block in
    constant per-query memory, preserving first-seen hit order and HSP order.

    Parameters
    ----------
    tsv_path:
        Path to the MMseqs2 tabular output file.
    include_sequences:
        When ``True``, extract ``qaln`` into :attr:`HspRecord.qseq` and ``taln``
        into :attr:`HspRecord.hseq`. Disabled by default to reduce memory usage
        and allow files omitting alignment sequences to be parsed cleanly.
    allow_non_contiguous:
        When ``False`` (default, constant-memory streaming), raises ``ValueError``
        if rows for an already-flushed query reappear later in the TSV so
        non-contiguous rows can never cause silent double-counting. When ``True``,
        accumulates across the full file in memory to merge non-contiguous query
        blocks cleanly.
    """
    path = Path(tsv_path)
    col_idx: dict[str, int] | None = None
    min_required_cols = len(_MMSEQS_REQUIRED_COLUMNS)

    current_query_key: tuple[str, str] | None = None
    current_query_def = ""
    current_query_len = 0
    # Preserves first-seen hit order within the active contiguous query block:
    # hit_id -> (hit_def, hit_len, hsps)
    pending_hits: dict[str, tuple[str, int, list[HspRecord]]] = {}
    flushed_query_keys: set[tuple[str, str]] = set()
    # Used only when allow_non_contiguous=True:
    # query_key -> (qheader, query_len, {hit_id: (hit_def, hit_len, hsps)})
    grouped_queries: dict[
        tuple[str, str], tuple[str, int, dict[str, tuple[str, int, list[HspRecord]]]]
    ] = {}

    def _flush_query_block() -> Iterator[HitRecord]:
        for hit_id, (hit_def, hit_len, hsps) in pending_hits.items():
            yield HitRecord(
                hit_id=hit_id,
                hit_def=hit_def,
                hit_len=hit_len,
                hsps=tuple(hsps),
                query_def=current_query_def,
                query_len=current_query_len,
            )
        pending_hits.clear()

    with path.open("r", encoding="utf-8-sig") as fh:
        for line_num, raw_line in enumerate(fh, start=1):
            line = raw_line.rstrip("\r\n")
            if not line.strip():
                continue

            fields = line.split("\t")

            if col_idx is None:
                if _is_mmseqs_header_row(fields):
                    col_idx = {name.strip(): idx for idx, name in enumerate(fields)}
                    missing = sorted(_MMSEQS_REQUIRED_COLUMNS - set(col_idx))
                    if missing:
                        raise ValueError(
                            f"MMseqs2 TSV header in '{path}' is missing required column(s): "
                            f"{', '.join(missing)}"
                        )
                    min_required_cols = max(col_idx[col] for col in _MMSEQS_REQUIRED_COLUMNS) + 1
                    continue
                schema = (
                    MMSEQS_LEGACY_15_COLUMNS
                    if len(fields) == len(MMSEQS_LEGACY_15_COLUMNS)
                    else MMSEQS_DEFAULT_COLUMNS
                )
                col_idx = {name: idx for idx, name in enumerate(schema)}
                min_required_cols = max(col_idx[col] for col in _MMSEQS_REQUIRED_COLUMNS) + 1

            if len(fields) < min_required_cols:
                raise ValueError(
                    f"Malformed MMseqs2 TSV row at {path}:{line_num}: expected at least "
                    f"{min_required_cols} tab-separated columns, found {len(fields)}."
                )

            query_id = _get_field(fields, col_idx, "query").strip()
            target_id = _get_field(fields, col_idx, "target").strip()
            qheader = _get_field(fields, col_idx, "qheader").strip() or query_id
            theader = _get_field(fields, col_idx, "theader")
            hit_id, hit_def = _split_target_header(theader, target_id)

            qlen_str = _get_field(fields, col_idx, "qlen", "0")
            tlen_str = _get_field(fields, col_idx, "tlen", "0")
            bits_str = _get_field(fields, col_idx, "bits", "0")

            query_len = int(qlen_str) if qlen_str else 0
            hit_len = int(tlen_str) if tlen_str else 0

            hsp = HspRecord(
                align_len=int(_get_field(fields, col_idx, "alnlen", "0")),
                identity=int(_get_field(fields, col_idx, "nident", "0")),
                evalue=float(_get_field(fields, col_idx, "evalue", "1.0")),
                query_from=int(_get_field(fields, col_idx, "qstart", "0")),
                query_to=int(_get_field(fields, col_idx, "qend", "0")),
                hit_from=int(_get_field(fields, col_idx, "tstart", "0")),
                hit_to=int(_get_field(fields, col_idx, "tend", "0")),
                hseq=_get_field(fields, col_idx, "taln") if include_sequences else "",
                bit_score=float(bits_str) if bits_str else 0.0,
                qseq=_get_field(fields, col_idx, "qaln") if include_sequences else "",
            )

            query_key = (query_id, qheader)
            if allow_non_contiguous:
                q_entry = grouped_queries.get(query_key)
                if q_entry is None:
                    hits_map: dict[str, tuple[str, int, list[HspRecord]]] = {}
                    grouped_queries[query_key] = (qheader, query_len, hits_map)
                else:
                    hits_map = q_entry[2]
                h_entry = hits_map.get(hit_id)
                if h_entry is None:
                    hits_map[hit_id] = (hit_def, hit_len, [hsp])
                else:
                    h_entry[2].append(hsp)
                continue

            if current_query_key is not None and query_key != current_query_key:
                flushed_query_keys.add(current_query_key)
                yield from _flush_query_block()
                if query_key in flushed_query_keys:
                    raise ValueError(
                        f"Non-contiguous MMseqs2 query rows detected for query '{query_id}' "
                        f"at {path}:{line_num}. Sort the TSV by the query column or pass "
                        "allow_non_contiguous=True."
                    )

            if current_query_key != query_key:
                current_query_key = query_key
                current_query_def = qheader
                current_query_len = query_len

            entry = pending_hits.get(hit_id)
            if entry is None:
                pending_hits[hit_id] = (hit_def, hit_len, [hsp])
            else:
                entry[2].append(hsp)

    if allow_non_contiguous:
        for qheader, query_len, hits_map in grouped_queries.values():
            for hit_id, (hit_def, hit_len, hsps) in hits_map.items():
                yield HitRecord(
                    hit_id=hit_id,
                    hit_def=hit_def,
                    hit_len=hit_len,
                    hsps=tuple(hsps),
                    query_def=qheader,
                    query_len=query_len,
                )
    elif pending_hits:
        yield from _flush_query_block()


def iter_blast_hits(
    xml_path: str | Path,
    include_sequences: bool = False,
    allow_non_contiguous: bool = False,
) -> Iterator[HitRecord]:
    """Stream ``HitRecord`` entries from a BLAST XML or MMseqs2 TSV file.

    Automatically detects whether ``xml_path`` is NCBI BLAST XML (``-outfmt 5``)
    or MMseqs2 ``convertalis`` tabular output (``--format-mode 4`` / ``0``) and
    dispatches to the corresponding streaming parser.
    """
    path = Path(xml_path)
    if _is_xml_input(path):
        yield from _iter_blast_xml_hits(path, include_sequences=include_sequences)
    else:
        yield from iter_mmseqs_hits(
            path,
            include_sequences=include_sequences,
            allow_non_contiguous=allow_non_contiguous,
        )
