"""Port of stage 04: `src/array/sequence_window_score.R` and
`src/array/seq_win_score_int.R`."""
from __future__ import annotations

from ._ext import seq_win_score_int


def window_starts(length: int, window_size: int) -> range:
    """Return the 1-based starts of all complete, non-overlapping windows."""
    return range(1, length - window_size + 2, window_size)


def sequence_window_score(seq: str, window_size: int, kmer: int = 10) -> list[float]:
    """Produce a per-window singleton-kmer score across the whole sequence.

    Only complete windows are scored.
    """
    if (window_size // 2) <= kmer:
        raise ValueError("sequence_window_score: window size is too small")

    scores = [
        seq_win_score_int(1, window_size, kmer, seq[start - 1 : start - 1 + window_size])
        for start in window_starts(len(seq), window_size)
    ]

    if not scores or any(sc != sc for sc in scores):  # NaN check
        raise RuntimeError("sequence_window_score did not produce valid result")
    return scores
