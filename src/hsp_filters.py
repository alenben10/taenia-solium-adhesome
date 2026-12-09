"""HSP quality filtering, nested/overlapping HSP removal, and best-HSP selection.

Default predicates and ranking priorities implement the Methods section of
Landa et al. (2025):
- ``is_hsp_valid``: ``align_len >= 50``, ``evalue <= 1e-10``,
  ``identity_percent >= 30.0``, and optional ``qcovhsp >= 70.0`` / ``scovhsp >= 70.0``
- ``filter_non_nested_by_length``: sorts valid HSPs by ``(bit_score, align_len)``
  descending and removes any HSP nested within or overlapping a higher-ranking
  kept HSP (strand-normalized query coordinates)
- ``filter_non_nested_overlapping``: interval-overlap filter used in genomic
  windowing and first/last coordinate extraction
- ``select_best_hsp``: selects the highest-bitscore valid HSP (breaking ties by
  longest alignment), with optional ``selection_mode="original"`` for legacy parity
"""

from __future__ import annotations

from typing import Literal, Sequence

from src.blast_parser import HspRecord
from src.config import (
    DEFAULT_MAX_EVALUE,
    DEFAULT_MIN_ALIGN_LENGTH,
    DEFAULT_MIN_IDENTITY_PERCENT,
    DEFAULT_SELECTION_MODE,
)

SelectionMode = Literal["bitscore", "original"]


def compute_qcovhsp(hsp: HspRecord, query_len: int) -> float:
    """Compute query HSP coverage percentage (``qcovhsp``), capped at 100%."""
    if query_len <= 0:
        return 0.0
    return min((hsp.query_span / query_len) * 100.0, 100.0)


def compute_scovhsp(hsp: HspRecord, hit_len: int) -> float:
    """Compute subject HSP coverage percentage (``scovhsp``), capped at 100%."""
    if hit_len <= 0:
        return 0.0
    return min((hsp.hit_span / hit_len) * 100.0, 100.0)


def _query_interval(hsp: HspRecord) -> tuple[int, int]:
    """Return strand-normalized inclusive query coordinates ``(start, end)``."""
    return (min(hsp.query_from, hsp.query_to), max(hsp.query_from, hsp.query_to))


def _intervals_overlap(a_start: int, a_end: int, b_start: int, b_end: int) -> bool:
    """Return True if two inclusive coordinate intervals overlap or nest."""
    return a_start <= b_end and b_start <= a_end


def is_hsp_valid(
    hsp: HspRecord,
    min_align_length: int = DEFAULT_MIN_ALIGN_LENGTH,
    max_evalue: float = DEFAULT_MAX_EVALUE,
    min_identity_percent: float = DEFAULT_MIN_IDENTITY_PERCENT,
    query_len: int = 0,
    hit_len: int = 0,
    min_qcovhsp: float | None = None,
    min_scovhsp: float | None = None,
) -> bool:
    """Return True if an HSP satisfies length, E-value, identity, and coverage cutoffs."""
    if not (
        hsp.align_len >= min_align_length
        and hsp.evalue <= max_evalue
        and hsp.identity_percent >= min_identity_percent
    ):
        return False
    if min_qcovhsp is not None and min_qcovhsp > 0.0:
        if compute_qcovhsp(hsp, query_len) < min_qcovhsp:
            return False
    if min_scovhsp is not None and min_scovhsp > 0.0:
        if compute_scovhsp(hsp, hit_len) < min_scovhsp:
            return False
    return True


def filter_non_nested_by_length(
    hsps: Sequence[HspRecord],
    min_align_length: int = DEFAULT_MIN_ALIGN_LENGTH,
    max_evalue: float = DEFAULT_MAX_EVALUE,
    min_identity_percent: float = DEFAULT_MIN_IDENTITY_PERCENT,
    query_len: int = 0,
    hit_len: int = 0,
    min_qcovhsp: float | None = None,
    min_scovhsp: float | None = None,
) -> list[HspRecord]:
    """Filter valid HSPs and remove nested or overlapping lower-priority HSPs.

    Valid HSPs are sorted by ``(bit_score, align_len)`` descending so the most
    statistically significant and longest segments are evaluated first. An HSP
    is retained only if its strand-normalized query interval does not nest
    within or overlap any previously retained HSP.
    """
    filtered = [
        hsp
        for hsp in hsps
        if is_hsp_valid(
            hsp,
            min_align_length=min_align_length,
            max_evalue=max_evalue,
            min_identity_percent=min_identity_percent,
            query_len=query_len,
            hit_len=hit_len,
            min_qcovhsp=min_qcovhsp,
            min_scovhsp=min_scovhsp,
        )
    ]
    filtered.sort(key=lambda h: (h.bit_score, h.align_len), reverse=True)

    non_nested: list[HspRecord] = []
    kept_intervals: list[tuple[int, int]] = []
    for hsp in filtered:
        q_start, q_end = _query_interval(hsp)
        if not any(_intervals_overlap(q_start, q_end, ks, ke) for ks, ke in kept_intervals):
            non_nested.append(hsp)
            kept_intervals.append((q_start, q_end))
    return non_nested


def filter_non_nested_overlapping(
    hsps: Sequence[HspRecord],
    min_align_length: int = DEFAULT_MIN_ALIGN_LENGTH,
    max_evalue: float = DEFAULT_MAX_EVALUE,
    min_identity_percent: float = DEFAULT_MIN_IDENTITY_PERCENT,
    query_len: int = 0,
    hit_len: int = 0,
    min_qcovhsp: float | None = None,
    min_scovhsp: float | None = None,
) -> list[HspRecord]:
    """Filter valid HSPs and remove nested/overlapping HSPs in BLAST rank order.

    Used by windowed multifasta extraction and first/last coordinate tables.
    Strand-normalizes query intervals so both forward and reverse-strand BLASTX
    alignments are handled consistently.
    """
    filtered = [
        hsp
        for hsp in hsps
        if is_hsp_valid(
            hsp,
            min_align_length=min_align_length,
            max_evalue=max_evalue,
            min_identity_percent=min_identity_percent,
            query_len=query_len,
            hit_len=hit_len,
            min_qcovhsp=min_qcovhsp,
            min_scovhsp=min_scovhsp,
        )
    ]

    non_nested: list[HspRecord] = []
    kept_intervals: list[tuple[int, int]] = []
    for hsp in filtered:
        q_start, q_end = _query_interval(hsp)
        if not any(_intervals_overlap(q_start, q_end, ks, ke) for ks, ke in kept_intervals):
            non_nested.append(hsp)
            kept_intervals.append((q_start, q_end))
    return non_nested


def select_best_hsp(
    hsps: Sequence[HspRecord],
    min_align_length: int = DEFAULT_MIN_ALIGN_LENGTH,
    max_evalue: float = DEFAULT_MAX_EVALUE,
    min_identity_percent: float = DEFAULT_MIN_IDENTITY_PERCENT,
    query_len: int = 0,
    hit_len: int = 0,
    min_qcovhsp: float | None = None,
    min_scovhsp: float | None = None,
    selection_mode: SelectionMode = DEFAULT_SELECTION_MODE,  # type: ignore[assignment]
) -> HspRecord | None:
    """Select one representative valid HSP.

    Parameters
    ----------
    selection_mode:
        - ``"bitscore"`` (default, Landa et al. 2025 Methods): highest
          ``bit_score``, breaking ties by longest ``align_len``.
        - ``"original"`` (legacy): ascending ``(align_len, -evalue)`` order
          from the original ``Count_Best_Hsp.py`` script.
    """
    valid = [
        hsp
        for hsp in hsps
        if is_hsp_valid(
            hsp,
            min_align_length=min_align_length,
            max_evalue=max_evalue,
            min_identity_percent=min_identity_percent,
            query_len=query_len,
            hit_len=hit_len,
            min_qcovhsp=min_qcovhsp,
            min_scovhsp=min_scovhsp,
        )
    ]
    if not valid:
        return None
    if selection_mode == "bitscore":
        valid.sort(key=lambda h: (h.bit_score, h.align_len), reverse=True)
    elif selection_mode == "original":
        valid.sort(key=lambda h: (h.align_len, -h.evalue))
    else:
        raise ValueError(
            f"Unsupported selection_mode '{selection_mode}'. Choose 'bitscore' or 'original'."
        )
    return valid[0]


def compute_window_coords(query_start: int, window_size: int = 2000) -> str:
    """Format genomic window string ``'<start>-<end>'`` for ``query_start``."""
    win_start = (query_start // window_size) * window_size
    return f"{win_start}-{win_start + window_size}"
