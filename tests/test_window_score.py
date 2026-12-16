import pytest

from trash_py._ext import seq_win_score_int, window_compare_scores
from trash_py.merge_windows import Region, merge_windows
from trash_py.window_score import sequence_window_score


def test_score_includes_last_kmer() -> None:
    # aa, ac, cc, ca, aa
    assert seq_win_score_int(1, 6, 2, "aaccaa") == 60.0
    assert seq_win_score_int(2, 7, 2, "taaccaat") == 60.0
    with pytest.raises(ValueError):
        seq_win_score_int(1, 7, 2, "aaccaa")


def test_comparison_includes_last_kmer() -> None:
    assert window_compare_scores("aaccaa", 2, [1], [1], [2], [5]) == [1 / 4]
    assert window_compare_scores("aaccaa", 2, [1, 2], [1, 2], [2, 3], [6, 6]) == [1 / 5, 0]


@pytest.mark.parametrize(
    "length, expected_scores, expected_regions",
    [
        (6, [100], []),
        (11, [100], []),
        (12, [100, 0], [Region(7, 12, 0)]),
        (13, [100, 0], [Region(7, 13, 0)]),
        (18, [100, 0, 0], [Region(7, 18, 0)]),
    ],
)
def test_complete_windows(length, expected_scores, expected_regions) -> None:
    seq = "aacctg" + "a" * (length - 6)
    scores = sequence_window_score(seq, window_size=6, kmer=2)
    assert scores == expected_scores
    assert merge_windows(scores, 6, length) == expected_regions
