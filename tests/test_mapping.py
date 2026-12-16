"""Regression tests for per-array repeat mapping."""
import os
import random
from pathlib import Path

from trash_py import mapping


def test_nhmmer_thread_limits_are_local(monkeypatch):
    monkeypatch.setenv("HMMER_NCPU", "4")
    monkeypatch.setenv("OPENBLAS_NUM_THREADS", "8")

    def run(tool, args, *, env, **kwargs):
        assert tool == "nhmmer"
        assert env == {**os.environ, "HMMER_NCPU": "0", "OPENBLAS_NUM_THREADS": "1"}
        Path(args[args.index("--tblout") + 1]).touch()

    monkeypatch.setattr(mapping.log, "run_external", run)
    assert mapping.map_nhmmer("acgt" * 4, "acgt" * 12, "chr1", 1, 1) == []
    assert os.environ["HMMER_NCPU"] == "4"
    assert os.environ["OPENBLAS_NUM_THREADS"] == "8"


def _resolve_by_rescanning(rows, threshold):
    """Small-input reference for the original leftmost-maximum algorithm."""
    hits = sorted((row.copy() for row in rows), key=lambda r: r["start"])
    while len(hits) > 1:
        overlaps = [a["end"] - b["start"] + 1 for a, b in zip(hits, hits[1:])]
        overlap = max(overlaps)
        if overlap <= 0:
            break
        i = overlaps.index(overlap)
        a, b = hits[i:i + 2]
        if overlap / min(a["width"], b["width"]) < threshold:
            a["end"] -= (overlap + 1) // 2
            b["start"] += overlap // 2
            for hit in (a, b):
                hit.update(score=0.0, eval=-1.0)
        elif -1 in (a["eval"], b["eval"]):
            hits.pop(i if a["score"] <= b["score"] else i + 1)
        else:
            hits.pop(i if a["eval"] >= b["eval"] else i + 1)
    return hits


def test_overlaps_match_rescanning():
    # Small coordinate and score ranges force ties, nested hits and
    # deletions that leave stale pairs on both sides of a removed hit.
    rng = random.Random(42)
    for threshold in (0.1, 0.5, 1.0):
        for _ in range(150):
            rows = []
            for i in range(rng.randrange(2, 40)):
                start = rng.randint(1, 100)
                width = rng.randint(5, 30)
                rows.append({
                    "seqID": "chr1", "arrayID": i, "class": "test",
                    "start": start, "end": start + width - 1, "width": width,
                    "strand": "+", "score": rng.choice([0., 1., 2.]),
                    "eval": rng.choice([-1., 0., 0.01]),
                })
            expected = _resolve_by_rescanning(rows, threshold)
            assert mapping.handle_overlaps(rows, threshold) == expected


def test_new_left_repeat_score_is_independent_of_chunk_offset():
    rep = "acgttccggttgcatgcatt"
    chunk = "n" * 10 + rep * 3 + "n" * 10
    for offset in (0, 5, 1000):
        rows = [
            {
                "seqID": "chr1", "arrayID": 1, "class": "test", "strand": "+",
                "start": offset + start, "end": offset + start + 19, "width": 20,
                "score": 0, "score_template": 0, "eval": 0, "representative": rep,
            }
            for start in (31, 51)
        ]
        result = mapping.handle_edge_repeat(rows, chunk, offset, template_sequence=rep)
        left = min(result, key=lambda row: row["start"])
        assert (left["start"] - offset, left["end"] - offset) == (10, 29)
        # The extra leading n and missing final t cost two edits in 20 bases.
        assert left["score"] == left["score_template"] == 10.0


def test_minus_strand_edge_scores_use_reverse_complements():
    rep = "acgttccggttgcatgcatt"
    chunk = "n" * 10 + "aatgcatgcaaccggaacgt" * 3 + "n" * 10
    rows = [
        {
            "seqID": "chr1", "arrayID": 1, "class": "test", "strand": "-",
            "start": start, "end": start + 19, "width": 20,
            "score": 0, "score_template": 0, "eval": 0, "representative": rep,
        }
        for start in (31, 51)
    ]
    result = mapping.handle_edge_repeat(rows, chunk, 0, template_sequence=rep + "a")
    # The adjusted left repeat exactly matches the reverse-complemented template.
    assert {r["start"]: (r["score"], r["score_template"]) for r in result} == {
        10: (10.0, 2 / 21 * 100),
        30: (5.0, 0.0),
        51: (5.0, 2 / 21 * 100),
    }
