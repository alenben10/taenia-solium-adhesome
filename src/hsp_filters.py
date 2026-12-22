"""HSP quality filtering, nested/overlapping HSP removal, and best-HSP selection.

Default predicates and ranking priorities implement the Methods section of
Landa et al. (2025) with unified strand-aware overlap suppression:
- ``is_hsp_valid``: ``align_len >= 50``, ``evalue <= 1e-10``,
  ``identity_percent >= 30.0``, and optional ``qcovhsp`` / ``scovhsp`` cutoffs
- ``filter_non_nested_by_length`` and ``filter_non_nested_overlapping``: sort
  valid HSPs deterministically by ``(-bit_score, evalue, -align_len, query_start, query_end)``
  and remove any HSP nested within or overlapping a higher-ranking kept HSP on
  the **same strand** (opposite-strand HSPs do not suppress each other)
- ``select_best_hsp``: selects the highest-bitscore valid HSP (breaking ties by
  evalue, longest alignment, and coordinates), with optional
  ``selection_mode="original"`` for legacy parity
- ``compute_window_bounds`` / ``compute_window_coords``: unambiguous 1-based
  inclusive genomic windows (``1-2000``, ``2001-4000``, ...)
"""

from __future__ import annotations

from collections import defaultdict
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
    return (hsp.query_start, hsp.query_end)


def _intervals_overlap(a_start: int, a_end: int, b_start: int, b_end: int) -> bool:
    """Return True if two inclusive coordinate intervals overlap or nest."""
    return a_start <= b_end and b_start <= a_end


def _hsp_rank_key(hsp: HspRecord) -> tuple[float, float, int, int, int]:
    """Unified deterministic HSP ranking key (highest bitscore first)."""
    return (-hsp.bit_score, hsp.evalue, -hsp.align_len, hsp.query_start, hsp.query_end)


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


def _filter_non_overlapping_strand_aware(hsps: Sequence[HspRecord]) -> list[HspRecord]:
    """Retain non-overlapping HSPs independently per strand in the provided order."""
    non_nested: list[HspRecord] = []
    kept_by_strand: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for hsp in hsps:
        q_start, q_end = _query_interval(hsp)
        strand_intervals = kept_by_strand[hsp.strand]
        if not any(_intervals_overlap(q_start, q_end, ks, ke) for ks, ke in strand_intervals):
            non_nested.append(hsp)
            strand_intervals.append((q_start, q_end))
    return non_nested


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
    """Filter valid HSPs and remove nested or overlapping lower-priority same-strand HSPs.

    Valid HSPs are sorted deterministically by
    ``(-bit_score, evalue, -align_len, query_start, query_end)``. An HSP is
    retained only if its strand-normalized query interval does not nest within
    or overlap any previously retained HSP on the same strand.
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
    filtered.sort(key=_hsp_rank_key)
    return _filter_non_overlapping_strand_aware(filtered)


def filter_non_nested_overlapping(
    hsps: Sequence[HspRecord],
    min_align_length: int = DEFAULT_MIN_ALIGN_LENGTH,
    max_evalue: float = DEFAULT_MAX_EVALUE,
    min_identity_percent: float = DEFAULT_MIN_IDENTITY_PERCENT,
    query_len: int = 0,
    hit_len: int = 0,
    min_qcovhsp: float | None = None,
    min_scovhsp: float | None = None,
    preserve_input_order: bool = False,
) -> list[HspRecord]:
    """Filter valid HSPs and remove nested/overlapping same-strand HSPs.

    Uses the unified deterministic ranking
    ``(-bit_score, evalue, -align_len, query_start, query_end)`` by default so
    filtered HSP counting, coordinate extraction, and windowed multifasta
    extraction are mutually consistent. Pass ``preserve_input_order=True`` to
    retain legacy input-order evaluation.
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
    if not preserve_input_order:
        filtered.sort(key=_hsp_rank_key)
    return _filter_non_overlapping_strand_aware(filtered)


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
          ``bit_score``, breaking ties deterministically by lowest ``evalue``,
          longest ``align_len``, and query coordinates.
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
        valid.sort(key=_hsp_rank_key)
    elif selection_mode == "original":
        valid.sort(key=lambda h: (h.align_len, -h.evalue))
    else:
        raise ValueError(
            f"Unsupported selection_mode '{selection_mode}'. Choose 'bitscore' or 'original'."
        )
    return valid[0]


def compute_window_bounds(query_start: int, window_size: int = 2000) -> tuple[int, int]:
    """Return 1-based inclusive window bounds ``(start, end)`` for ``query_start``.

    For ``window_size=2000``:
    - ``query_start`` in ``1..2000`` (and degenerate ``0``) -> ``(1, 2000)``
    - ``query_start`` in ``2001..4000`` -> ``(2001, 4000)``
    """
    if window_size <= 0:
        raise ValueError("window_size must be a positive integer.")
    if query_start < 0:
        raise ValueError(f"query_start must be >= 0, got {query_start}.")
    win_idx = 0 if query_start <= 1 else (query_start - 1) // window_size
    start = win_idx * window_size + 1
    end = (win_idx + 1) * window_size
    return start, end


def compute_window_coords(query_start: int, window_size: int = 2000) -> str:
    """Format 1-based inclusive genomic window string ``'<start>-<end>'``."""
    start, end = compute_window_bounds(query_start, window_size=window_size)
    return f"{start}-{end}"
