"""Unit tests for HSP validity thresholds, nesting filters, best-HSP selection, and windows."""

from __future__ import annotations

import pytest

from src.hsp_filters import (
    compute_window_coords,
    filter_non_nested_by_length,
    filter_non_nested_overlapping,
    is_hsp_valid,
    select_best_hsp,
)
from tests.conftest import make_hsp_record


# ---------------------------------------------------------------------------
# is_hsp_valid boundary tests (> 50, <= 1e-10, > 30.0)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("align_len", "identity", "evalue", "expected"),
    [
        # align_len strict > 50
        (0, 0, 1e-20, False),
        (50, 40, 1e-20, False),
        (51, 26, 1e-20, True),
        # evalue inclusive <= 1e-10
        (100, 50, 0.0, True),
        (100, 50, 1e-10, True),
        (100, 50, 1.0000001e-10, False),
        (100, 50, 1.1e-10, False),
        # identity_percent strict > 30.0
        (100, 30, 1e-20, False),  # 30.0%
        (1000, 301, 1e-20, True),  # 30.1%
        (100, 31, 1e-20, True),  # 31.0%
        # Combined boundary pass: 51 aa, 1e-10, 16/51 = 31.37%
        (51, 16, 1e-10, True),
        # Combined boundary fail: 51 aa, 1e-10, 15/51 = 29.41%
        (51, 15, 1e-10, False),
    ],
)
def test_is_hsp_valid_exact_boundaries(
    align_len: int,
    identity: int,
    evalue: float,
    expected: bool,
) -> None:
    """Verify strict/inclusive boundary predicates for align_len, evalue, and identity."""
    hsp = make_hsp_record(align_len=align_len, identity=identity, evalue=evalue)
    assert is_hsp_valid(hsp) is expected


def test_is_hsp_valid_custom_thresholds() -> None:
    """Custom thresholds override the default cutoffs."""
    hsp = make_hsp_record(align_len=40, identity=10, evalue=1e-5)  # 25% identity
    assert is_hsp_valid(hsp) is False
    assert is_hsp_valid(hsp, min_align_length=30, max_evalue=1e-5, min_identity_percent=20.0) is True
    assert is_hsp_valid(hsp, min_align_length=40, max_evalue=1e-5, min_identity_percent=20.0) is False


# ---------------------------------------------------------------------------
# filter_non_nested_by_length (filtrado_hsp_mish.py logic)
# ---------------------------------------------------------------------------


def test_filter_non_nested_by_length_matches_filtrado_hsp_mish_logic() -> None:
    """Verify sorting by align_len desc and forward-looking containment check."""
    # Invalid HSP should be excluded before sorting/nesting
    invalid = make_hsp_record(align_len=50, identity=45, evalue=1e-30, query_from=1, query_to=9999)
    # Larger align_len (120) whose query coords [200, 400] are contained by a subsequent
    # smaller align_len HSP (80) spanning [100, 500] -> hsp_a is DROPPED, hsp_b is KEPT
    hsp_a = make_hsp_record(align_len=120, identity=60, evalue=1e-25, query_from=200, query_to=400)
    hsp_b = make_hsp_record(align_len=80, identity=40, evalue=1e-15, query_from=100, query_to=500)
    # Separate non-overlapping HSP with intermediate length
    hsp_c = make_hsp_record(align_len=100, identity=50, evalue=1e-20, query_from=1000, query_to=1300)

    result = filter_non_nested_by_length([invalid, hsp_b, hsp_c, hsp_a])
    # Sorted valid order: [hsp_a(120), hsp_c(100), hsp_b(80)]
    # hsp_a is contained in hsp_b (filtered[1:]) -> dropped
    # hsp_c is not contained in hsp_b -> kept
    # hsp_b has nothing after it -> kept
    assert result == [hsp_c, hsp_b]


def test_filter_non_nested_by_length_preserves_forward_only_check_quirk() -> None:
    """An HSP contained only in an *earlier* (longer align_len) HSP is still kept."""
    outer = make_hsp_record(align_len=150, identity=75, evalue=1e-30, query_from=100, query_to=600)
    inner = make_hsp_record(align_len=70, identity=35, evalue=1e-15, query_from=200, query_to=350)

    # Sorted: [outer(150), inner(70)]. Neither is contained in any element after it.
    assert filter_non_nested_by_length([inner, outer]) == [outer, inner]


def test_filter_non_nested_by_length_identical_intervals_keeps_last_in_sorted_order() -> None:
    """With identical query intervals, earlier HSP satisfies <= and >= against later one."""
    longer = make_hsp_record(align_len=120, identity=60, evalue=1e-25, query_from=100, query_to=400)
    shorter = make_hsp_record(align_len=90, identity=45, evalue=1e-20, query_from=100, query_to=400)

    assert filter_non_nested_by_length([longer, shorter]) == [shorter]


# ---------------------------------------------------------------------------
# filter_non_nested_overlapping (multifasta_window_2000.py & Genomica_coordenadas.py)
# ---------------------------------------------------------------------------


def test_filter_non_nested_overlapping_strict_interval_rules() -> None:
    """Verify exact BLAST-order strict-inequality overlap filtering."""
    invalid_wide = make_hsp_record(align_len=50, identity=40, evalue=1e-30, query_from=1, query_to=9999)
    base = make_hsp_record(align_len=100, identity=50, evalue=1e-20, query_from=100, query_to=500)
    # Strictly inside (100, 500) -> dropped
    strictly_inside = make_hsp_record(align_len=80, identity=40, evalue=1e-18, query_from=200, query_to=400)
    # Start strictly inside (100, 500) -> dropped
    overlap_right = make_hsp_record(align_len=90, identity=45, evalue=1e-18, query_from=300, query_to=700)
    # End strictly inside (100, 500) -> dropped
    overlap_left = make_hsp_record(align_len=90, identity=45, evalue=1e-18, query_from=50, query_to=250)
    # Touching right boundary (query_from == 500, NOT strictly < 500) -> kept
    touching_right = make_hsp_record(align_len=70, identity=35, evalue=1e-15, query_from=500, query_to=800)
    # Disjoint downstream -> kept
    disjoint = make_hsp_record(align_len=60, identity=30 + 5, evalue=1e-12, query_from=1000, query_to=1200)

    result = filter_non_nested_overlapping(
        [
            invalid_wide,
            base,
            strictly_inside,
            overlap_right,
            overlap_left,
            touching_right,
            disjoint,
        ]
    )
    assert result == [base, touching_right, disjoint]


def test_filter_non_nested_overlapping_equal_and_enclosing_intervals() -> None:
    """Strict inequality keeps identical endpoints and intervals enclosing an earlier HSP."""
    first = make_hsp_record(align_len=80, identity=40, evalue=1e-20, query_from=200, query_to=400)
    identical = make_hsp_record(align_len=90, identity=45, evalue=1e-20, query_from=200, query_to=400)
    enclosing = make_hsp_record(align_len=120, identity=60, evalue=1e-25, query_from=100, query_to=500)

    # Neither 200 nor 400 is strictly inside (200, 400); neither 100 nor 500 is strictly inside (200, 400).
    assert filter_non_nested_overlapping([first, identical, enclosing]) == [
        first,
        identical,
        enclosing,
    ]


# ---------------------------------------------------------------------------
# select_best_hsp (Count_Best_Hsp.py logic)
# ---------------------------------------------------------------------------


def test_select_best_hsp_returns_none_when_no_valid_hsps() -> None:
    """Returns None for empty lists or lists containing only invalid HSPs."""
    assert select_best_hsp([]) is None
    invalid = [
        make_hsp_record(align_len=50, identity=40, evalue=1e-30),
        make_hsp_record(align_len=100, identity=30, evalue=1e-30),
        make_hsp_record(align_len=100, identity=60, evalue=1.1e-10),
    ]
    assert select_best_hsp(invalid) is None


def test_select_best_hsp_matches_count_best_hsp_sort_order() -> None:
    """Sorts valid HSPs by (align_len, -evalue) ascending and picks the first element."""
    invalid_short = make_hsp_record(align_len=40, identity=35, evalue=1e-30)
    longer = make_hsp_record(align_len=120, identity=80, evalue=1e-40)
    short_small_eval = make_hsp_record(align_len=60, identity=40, evalue=1e-25)
    short_large_eval = make_hsp_record(align_len=60, identity=35, evalue=1e-12)

    # Among valid HSPs, align_len=60 precedes 120; between 1e-25 and 1e-12,
    # -1e-12 < -1e-25 so short_large_eval sorts first!
    best = select_best_hsp([invalid_short, longer, short_small_eval, short_large_eval])
    assert best == short_large_eval


# ---------------------------------------------------------------------------
# compute_window_coords
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("query_start", "expected"),
    [
        (0, "0-2000"),
        (1, "0-2000"),
        (1999, "0-2000"),
        (2000, "2000-4000"),
        (2001, "2000-4000"),
        (4500, "4000-6000"),
    ],
)
def test_compute_window_coords_default_2000(query_start: int, expected: str) -> None:
    """Verify 2000-nt window binning across boundary positions."""
    assert compute_window_coords(query_start) == expected


def test_compute_window_coords_custom_window_size() -> None:
    """Verify custom window_size parameter."""
    assert compute_window_coords(0, window_size=500) == "0-500"
    assert compute_window_coords(499, window_size=500) == "0-500"
    assert compute_window_coords(500, window_size=500) == "500-1000"
