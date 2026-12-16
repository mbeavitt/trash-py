import pytest

from trash_py import pipeline


@pytest.mark.parametrize("count", [1, 100, 101, 200, 201])
def test_mapping_tasks_cover_each_array_once(count):
    arrays = [
        {"seqID": "chr1", "array_num_ID": i + 1, "representative": "ac",
         "start": i * 8 + 3, "end": i * 8 + 6}
        for i in range(count)
    ]
    seq = "ttacacgg" * count
    tasks = pipeline._mapping_tasks(arrays, {"chr1": seq}, {}, ".")
    assert [task[0] for task in tasks] == arrays
    for arr, _, target, context, offset, _, _ in tasks:
        assert target == "acac"
        if arr["array_num_ID"] in (100, 101, 200) and arr["array_num_ID"] < count:
            start = arr["start"] - 1 - offset
            assert context[start - 2:start + 6] == "ttacacgg"


def test_chunk_context_only_extends_left_for_the_boundary_array(monkeypatch):
    monkeypatch.setattr(pipeline, "ARRAYS_PER_CHUNK", 2)
    arrays = [
        {"seqID": chrom, "start": start, "end": start + 2, "representative": "acg"}
        for chrom in ("a", "b") for start in (1, 6, 11, 16)
    ]
    seq = "acgttacggaacgctacg"
    tasks = pipeline._mapping_tasks(arrays, {"a": seq, "b": seq}, {}, ".")
    assert [task[0] for task in tasks] == arrays
    for first, second, boundary, last in (tasks[:4], tasks[4:]):
        assert first[4] == second[4] == 0
        assert boundary[3:5] == (seq[5:], 5)
        assert last[4] == 10
