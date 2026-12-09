"""HSP quality filtering, nested-HSP removal, and best-HSP selection.

Every function preserves the exact mathematical predicates and sorting order
from the original scripts:
- ``is_hsp_valid``: ``align_len > 50 and evalue <= 1e-10 and identity_percent > 30``
- ``filter_non_nested_by_length``: exact logic from ``filtrado_hsp_mish.py``
- ``filter_non_nested_overlapping``: exact logic from ``multifasta_window_2000.py``
  and ``Genomica_coordenadas.py``
- ``select_best_hsp``: exact logic from ``Count_Best_Hsp.py``
"""

from __future__ import annotations

from typing import Literal, Sequence

from src.blast_parser import HspRecord
from src.config import (
    DEFAULT_MAX_EVALUE,
    DEFAULT_MIN_ALIGN_LENGTH,
    DEFAULT_MIN_IDENTITY_PERCENT,
)

SelectionMode = Literal["original", "bitscore"]


def compute_qcovhsp(hsp: HspRecord, query_len: int) -> float:
    """Compute query HSP coverage percentage (``qcovhsp``)."""
    if query_len <= 0:
        return 0.0
    return (hsp.query_span / query_len) * 100.0


def compute_scovhsp(hsp: HspRecord, hit_len: int) -> float:
    """Compute subject HSP coverage percentage (``scovhsp``)."""
    if hit_len <= 0:
        return 0.0
    return (hsp.hit_span / hit_len) * 100.0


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
    """Return True if an HSP satisfies length, E-value, identity, and optional coverage cutoffs."""
    if not (
        hsp.align_len > min_align_length
        and hsp.evalue <= max_evalue
        and hsp.identity_percent > min_identity_percent
    ):
        return False
    if min_qcovhsp is not None and compute_qcovhsp(hsp, query_len) < min_qcovhsp:
        return False
    if min_scovhsp is not None and compute_scovhsp(hsp, hit_len) < min_scovhsp:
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
    """Filter valid HSPs and remove nested HSPs using the ``filtrado_hsp_mish.py`` rule.

    Valid HSPs are sorted by ``align_len`` descending. An HSP at index ``i`` is
    retained if no subsequent HSP ``h`` in ``filtered[i + 1:]`` spans its full
    query range (``h.query_from <= hsp.query_from and h.query_to >= hsp.query_to``).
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
    filtered.sort(key=lambda h: h.align_len, reverse=True)

    non_nested: list[HspRecord] = []
    for i, hsp in enumerate(filtered):
        is_contained = any(
            other.query_from <= hsp.query_from and other.query_to >= hsp.query_to
            for other in filtered[i + 1 :]
        )
        if not is_contained:
            non_nested.append(hsp)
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
    """Filter valid HSPs and remove nested/overlapping HSPs using the coordinates rule.

    Preserves the exact logic from ``multifasta_window_2000.py`` and
    ``Genomica_coordenadas.py``: iterates through valid HSPs in BLAST order and
    keeps an HSP if neither its ``query_from`` nor ``query_to`` falls strictly
    inside the query interval ``(other.query_from, other.query_to)`` of any
    previously kept HSP.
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
    for hsp in filtered:
        is_nested = any(
            other.query_from < hsp.query_from < other.query_to
            or other.query_from < hsp.query_to < other.query_to
            for other in non_nested
        )
        if not is_nested:
            non_nested.append(hsp)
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
    selection_mode: SelectionMode = "original",
) -> HspRecord | None:
    """Select one representative valid HSP per hit.

    Parameters
    ----------
    selection_mode:
        - ``"original"`` (default): exact ``Count_Best_Hsp.py`` ordering
          ``(align_len, -evalue)`` ascending, returning index ``0``.
        - ``"bitscore"``: manuscript-described priority choosing the highest
          ``bit_score``, breaking ties by longest ``align_len``.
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
            f"Unsupported selection_mode '{selection_mode}'. Choose 'original' or 'bitscore'."
        )
    return valid[0]


def compute_window_coords(query_start: int, window_size: int = 2000) -> str:
    """Format genomic window string ``'<start>-<end>'`` for ``query_start``."""
    win_start = (query_start // window_size) * window_size
    return f"{win_start}-{win_start + window_size}"
