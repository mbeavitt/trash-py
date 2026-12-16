"""Final-stage tabulation: per-array aggregates, repeat-table cleanup,
and (optional) sequence-column extraction for the repeats table.
"""
from __future__ import annotations

import math
import statistics
from typing import Any

from .sequence import rev_comp_string


ARRAYS_COLUMNS = [
    "start", "end", "seqID", "numID", "score", "top_N", "top_5_N",
    "representative", "class", "array_num_ID",
    "repeats_number", "median_repeat_width", "median_score",
]

REPEATS_COLUMNS = [
    "seqID", "arrayID", "start", "end", "strand", "score", "eval",
    "width", "class", "score_template",
]

REPEATS_WITH_SEQ_COLUMNS = REPEATS_COLUMNS + ["sequence"]


def summarise_arrays(
    arrays: list[dict[str, Any]],
    repeats: list[dict[str, Any]],
) -> list[dict[str, Any]]:
    """Reassign each array's representative from its first repeat, append
    aggregate columns (`repeats_number`, `median_repeat_width`,
    `median_score`), and drop arrays that ended up with zero repeats.

    IDs are assigned before filtering unclassified arrays, so they can
    have gaps and need not match row positions.
    """
    by_array_id: dict[int, list[dict]] = {}
    for r in repeats:
        by_array_id.setdefault(int(r["arrayID"]), []).append(r)

    out = []
    for array in arrays:
        bucket = by_array_id.get(int(array["array_num_ID"]))
        if not bucket:
            continue
        arr = dict(array)
        arr["representative"] = bucket[0]["representative"]
        widths = [int(r["width"]) for r in bucket]
        scores = [float(r["score"]) for r in bucket]
        arr["repeats_number"] = len(bucket)
        arr["median_repeat_width"] = math.ceil(statistics.median(widths))
        # Discard percentage roundoff at the same precision used for CSV scores.
        median_score = statistics.median(scores)
        arr["median_score"] = math.ceil(float(f"{median_score:.15g}"))
        out.append(arr)

    return out


def strip_repeats_columns(repeats: list[dict[str, Any]]) -> list[dict[str, Any]]:
    """Drop the `representative` column before the repeats table is written."""
    return [{k: r[k] for k in REPEATS_COLUMNS} for r in repeats]


def append_sequence_column(
    repeats: list[dict[str, Any]],
    fasta_by_seqID: dict[str, str],
) -> list[dict[str, Any]]:
    """Append the genomic-sequence slice for each repeat row (rev-complemented
    on the minus strand). Returns a fresh list."""
    out: list[dict[str, Any]] = []
    for r in repeats:
        start = int(r["start"])
        end = int(r["end"])
        seq = fasta_by_seqID[r["seqID"]][start - 1:end]
        if r["strand"] == "-":
            seq = rev_comp_string(seq)
        out.append({**r, "sequence": seq})
    return out
