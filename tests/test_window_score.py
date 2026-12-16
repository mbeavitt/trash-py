import pytest

from trash_py._ext import seq_win_score_int, window_compare_scores


def test_score_includes_last_kmer() -> None:
    # aa, ac, cc, ca, aa
    assert seq_win_score_int(1, 6, 2, "aaccaa") == 60.0
    assert seq_win_score_int(2, 7, 2, "taaccaat") == 60.0
    with pytest.raises(ValueError):
        seq_win_score_int(1, 7, 2, "aaccaa")


def test_comparison_includes_last_kmer() -> None:
    assert window_compare_scores("aaccaa", 2, [1], [1], [2], [5]) == [1 / 4]
    assert window_compare_scores("aaccaa", 2, [1, 2], [1, 2], [2, 3], [6, 6]) == [1 / 5, 0]
