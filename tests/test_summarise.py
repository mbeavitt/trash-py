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


def test_median_score_rounds_up_only_genuine_fractions():
    cases = [
        ([28 / 100 * 100], 28),
        ([3 / 26 * 100, 10 / 26 * 100], 25),
        ([28.0000000001], 29),
    ]
    for scores, expected in cases:
        repeats = [
            {"arrayID": 1, "representative": "acgt", "width": 4, "score": score}
            for score in scores
        ]
        result = summarise_arrays([{"array_num_ID": 1}], repeats)
        assert result[0]["median_score"] == expected
