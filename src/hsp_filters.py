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

from typing import Sequence

from src.blast_parser import HspRecord
from src.config import (
    DEFAULT_MAX_EVALUE,
    DEFAULT_MIN_ALIGN_LENGTH,
    DEFAULT_MIN_IDENTITY_PERCENT,
)


def is_hsp_valid(
    hsp: HspRecord,
    min_align_length: int = DEFAULT_MIN_ALIGN_LENGTH,
    max_evalue: float = DEFAULT_MAX_EVALUE,
    min_identity_percent: float = DEFAULT_MIN_IDENTITY_PERCENT,
) -> bool:
    """Return True if an HSP satisfies alignment length, E-value, and identity cutoffs."""
    return (
        hsp.align_len > min_align_length
        and hsp.evalue <= max_evalue
        and hsp.identity_percent > min_identity_percent
    )


def filter_non_nested_by_length(
    hsps: Sequence[HspRecord],
    min_align_length: int = DEFAULT_MIN_ALIGN_LENGTH,
    max_evalue: float = DEFAULT_MAX_EVALUE,
    min_identity_percent: float = DEFAULT_MIN_IDENTITY_PERCENT,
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
) -> HspRecord | None:
    """Select one representative valid HSP per hit using ``Count_Best_Hsp.py`` logic.

    Filters valid HSPs and sorts them by ``(align_len, -evalue)`` ascending,
    returning the first element (or ``None`` if no valid HSP exists).
    """
    valid = [
        hsp
        for hsp in hsps
        if is_hsp_valid(
            hsp,
            min_align_length=min_align_length,
            max_evalue=max_evalue,
            min_identity_percent=min_identity_percent,
        )
    ]
    if not valid:
        return None
    valid.sort(key=lambda h: (h.align_len, -h.evalue))
    return valid[0]


def compute_window_coords(query_start: int, window_size: int = 2000) -> str:
    """Format genomic window string ``'<start>-<end>'`` for ``query_start``."""
    win_start = (query_start // window_size) * window_size
    return f"{win_start}-{win_start + window_size}"
