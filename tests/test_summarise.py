from trash_py.summarise import summarise_arrays


def test_representatives_follow_array_ids_after_filtering():
    # Unclassified array 2 has already been removed. Array 5 has no hits.
    arrays = [{"array_num_ID": i, "representative": "original"} for i in (1, 3, 4, 5)]
    repeats = [
        {"arrayID": i, "representative": rep, "width": 4, "score": 0}
        for i, rep in [(4, "ttag"), (1, "aacc"), (3, "cgta"), (4, "ggat")]
    ]

    result = summarise_arrays(arrays, repeats)

    assert [(a["array_num_ID"], a["representative"], a["repeats_number"])
            for a in result] == [(1, "aacc", 1), (3, "cgta", 1), (4, "ttag", 2)]
    assert all(a["representative"] == "original" for a in arrays)
