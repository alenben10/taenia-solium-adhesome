"""Unit tests for HSP validity thresholds, nesting/overlap filters, best-HSP selection, and windows."""

from __future__ import annotations

import pytest

from src.hsp_filters import (
    compute_qcovhsp,
    compute_scovhsp,
    compute_window_coords,
    filter_non_nested_by_length,
    filter_non_nested_overlapping,
    is_hsp_valid,
    select_best_hsp,
)
from tests.conftest import make_hsp_record


# ---------------------------------------------------------------------------
# is_hsp_valid boundary tests (>= 50, <= 1e-10, >= 30.0) — Landa et al. 2025
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("align_len", "identity", "evalue", "expected"),
    [
        # align_len inclusive >= 50
        (0, 0, 1e-20, False),
        (49, 40, 1e-20, False),
        (50, 40, 1e-20, True),
        (51, 26, 1e-20, True),
        # evalue inclusive <= 1e-10
        (100, 50, 0.0, True),
        (100, 50, 1e-10, True),
        (100, 50, 1.0000001e-10, False),
        (100, 50, 1.1e-10, False),
        # identity_percent inclusive >= 30.0
        (100, 29, 1e-20, False),   # 29.0%
        (100, 30, 1e-20, True),    # 30.0%
        (1000, 301, 1e-20, True),  # 30.1%
        # Combined boundary pass: 50 aa, 1e-10, 15/50 = 30.0%
        (50, 15, 1e-10, True),
        # Combined boundary fail: 50 aa, 1e-10, 14/50 = 28.0%
        (50, 14, 1e-10, False),
    ],
)
def test_is_hsp_valid_exact_boundaries(
    align_len: int,
    identity: int,
    evalue: float,
    expected: bool,
) -> None:
    """Verify inclusive manuscript thresholds: align_len >= 50, evalue <= 1e-10, identity >= 30%."""
    hsp = make_hsp_record(align_len=align_len, identity=identity, evalue=evalue)
    assert is_hsp_valid(hsp) is expected


def test_is_hsp_valid_coverage_and_custom_thresholds() -> None:
    """Verify qcovhsp/scovhsp >= 70% cutoffs and custom threshold overrides."""
    hsp = make_hsp_record(
        align_len=100,
        identity=50,
        evalue=1e-20,
        query_from=1,
        query_to=300,
        hit_from=1,
        hit_to=100,
    )
    assert compute_qcovhsp(hsp, 400) == pytest.approx(75.0)
    assert compute_scovhsp(hsp, 140) == pytest.approx(100 / 140 * 100)

    assert is_hsp_valid(hsp, query_len=400, hit_len=140, min_qcovhsp=70.0, min_scovhsp=70.0) is True
    assert is_hsp_valid(hsp, query_len=500, hit_len=140, min_qcovhsp=70.0, min_scovhsp=70.0) is False
    assert is_hsp_valid(hsp, query_len=400, hit_len=200, min_qcovhsp=70.0, min_scovhsp=70.0) is False
    # Passing 0 disables coverage cutoffs
    assert is_hsp_valid(hsp, query_len=500, hit_len=200, min_qcovhsp=0.0, min_scovhsp=0.0) is True

    short_hsp = make_hsp_record(align_len=40, identity=10, evalue=1e-5)
    assert is_hsp_valid(short_hsp) is False
    assert is_hsp_valid(short_hsp, min_align_length=40, max_evalue=1e-5, min_identity_percent=25.0) is True


# ---------------------------------------------------------------------------
# filter_non_nested_by_length (sorted by bitscore & align_len desc)
# ---------------------------------------------------------------------------


def test_filter_non_nested_by_length_removes_nested_and_overlapping_hsps() -> None:
    """Higher-bitscore/longer HSPs are retained; nested or overlapping lower-priority HSPs are dropped."""
    invalid = make_hsp_record(align_len=49, identity=45, evalue=1e-30, query_from=1, query_to=9999, bit_score=500.0)
    best = make_hsp_record(align_len=150, identity=80, evalue=1e-40, query_from=100, query_to=549, bit_score=240.0)
    nested_inside = make_hsp_record(align_len=80, identity=45, evalue=1e-20, query_from=200, query_to=439, bit_score=140.0)
    partial_overlap = make_hsp_record(align_len=100, identity=55, evalue=1e-25, query_from=450, query_to=749, bit_score=160.0)
    disjoint = make_hsp_record(align_len=100, identity=50, evalue=1e-22, query_from=1000, query_to=1299, bit_score=150.0)

    result = filter_non_nested_by_length([invalid, nested_inside, disjoint, partial_overlap, best])
    assert result == [best, disjoint]


def test_filter_non_nested_by_length_handles_reverse_strand_coordinates() -> None:
    """Reverse-strand HSPs (query_from > query_to) are properly normalized before overlap detection."""
    rev_outer = make_hsp_record(align_len=140, identity=75, evalue=1e-35, query_from=600, query_to=181, bit_score=220.0)
    rev_inner = make_hsp_record(align_len=70, identity=40, evalue=1e-18, query_from=450, query_to=241, bit_score=110.0)
    rev_disjoint = make_hsp_record(align_len=90, identity=50, evalue=1e-22, query_from=1200, query_to=931, bit_score=150.0)

    assert filter_non_nested_by_length([rev_inner, rev_disjoint, rev_outer]) == [rev_outer, rev_disjoint]


# ---------------------------------------------------------------------------
# filter_non_nested_overlapping (BLAST order with inclusive overlap check)
# ---------------------------------------------------------------------------


def test_filter_non_nested_overlapping_removes_nested_and_overlapping() -> None:
    """Unified deterministic ranking keeps best valid HSP and drops overlapping HSPs on same strand."""
    invalid_wide = make_hsp_record(align_len=49, identity=40, evalue=1e-30, query_from=1, query_to=9999)
    base = make_hsp_record(align_len=100, identity=50, evalue=1e-20, query_from=100, query_to=500)
    strictly_inside = make_hsp_record(align_len=80, identity=40, evalue=1e-18, query_from=200, query_to=400)
    overlap_right = make_hsp_record(align_len=90, identity=45, evalue=1e-18, query_from=300, query_to=700)
    overlap_left = make_hsp_record(align_len=90, identity=45, evalue=1e-18, query_from=50, query_to=250)
    enclosing = make_hsp_record(align_len=120, identity=60, evalue=1e-25, query_from=50, query_to=600)
    disjoint = make_hsp_record(align_len=60, identity=35, evalue=1e-12, query_from=1000, query_to=1200)

    # Default unified deterministic ranking selects enclosing (lowest evalue / longest align_len) + disjoint
    result = filter_non_nested_overlapping(
        [invalid_wide, base, strictly_inside, overlap_right, overlap_left, enclosing, disjoint]
    )
    assert result == [enclosing, disjoint]

    # Legacy input-order mode preserves base + disjoint
    legacy_result = filter_non_nested_overlapping(
        [invalid_wide, base, strictly_inside, overlap_right, overlap_left, enclosing, disjoint],
        preserve_input_order=True,
    )
    assert legacy_result == [base, disjoint]


# ---------------------------------------------------------------------------
# select_best_hsp (bitscore default + legacy original option)
# ---------------------------------------------------------------------------


def test_select_best_hsp_returns_none_when_no_valid_hsps() -> None:
    """Returns None for empty lists or lists containing only invalid HSPs."""
    assert select_best_hsp([]) is None
    invalid = [
        make_hsp_record(align_len=49, identity=40, evalue=1e-30),
        make_hsp_record(align_len=100, identity=29, evalue=1e-30),
        make_hsp_record(align_len=100, identity=60, evalue=1.1e-10),
    ]
    assert select_best_hsp(invalid) is None


def test_select_best_hsp_bitscore_default_and_tie_break() -> None:
    """Default bitscore mode selects highest bitscore and breaks ties by longest alignment."""
    invalid_short = make_hsp_record(align_len=40, identity=35, evalue=1e-30, bit_score=500.0)
    lower_bit = make_hsp_record(align_len=150, identity=80, evalue=1e-40, bit_score=200.0)
    tied_shorter = make_hsp_record(align_len=100, identity=60, evalue=1e-35, bit_score=250.0)
    tied_longer = make_hsp_record(align_len=130, identity=65, evalue=1e-38, bit_score=250.0)

    best = select_best_hsp([invalid_short, lower_bit, tied_shorter, tied_longer])
    assert best == tied_longer


def test_select_best_hsp_legacy_original_mode() -> None:
    """Legacy selection_mode='original' preserves Count_Best_Hsp.py ascending (align_len, -evalue)."""
    longer = make_hsp_record(align_len=120, identity=80, evalue=1e-40, bit_score=220.0)
    short_small_eval = make_hsp_record(align_len=60, identity=40, evalue=1e-25, bit_score=110.0)
    short_large_eval = make_hsp_record(align_len=60, identity=35, evalue=1e-12, bit_score=90.0)

    best = select_best_hsp([longer, short_small_eval, short_large_eval], selection_mode="original")
    assert best == short_large_eval


# ---------------------------------------------------------------------------
# compute_window_coords
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("query_start", "expected"),
    [
        (0, "1-2000"),
        (1, "1-2000"),
        (1999, "1-2000"),
        (2000, "1-2000"),
        (2001, "2001-4000"),
        (4500, "4001-6000"),
    ],
)
def test_compute_window_coords_default_2000(query_start: int, expected: str) -> None:
    """Verify 1-based inclusive 2000-nt window binning across boundary positions."""
    assert compute_window_coords(query_start) == expected


def test_compute_window_coords_custom_window_size() -> None:
    """Verify custom window_size parameter under 1-based inclusive windows."""
    assert compute_window_coords(1, window_size=500) == "1-500"
    assert compute_window_coords(500, window_size=500) == "1-500"
    assert compute_window_coords(501, window_size=500) == "501-1000"
