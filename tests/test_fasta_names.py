import csv
import subprocess
import sys

from Bio.Seq import reverse_complement

from trash_py.io_fasta import unique_sequence_names


def test_generated_names_do_not_collide():
    # Both x followed by 11 and x1 followed by 1 would produce x11.
    records = [("x1", "a"), ("x1", "b")] + [("x", str(i)) for i in range(11)]
    renamed = unique_sequence_names(records)
    assert len({name for name, _ in renamed}) == len(records)
    assert [seq for _, seq in renamed] == [seq for _, seq in records]


def test_duplicate_headers_map_to_original_sequences(tmp_path):
    records = [("x", "acgttcc" * 420), ("x", "ttatccg" * 420), ("x1", "ggtaact" * 420)]
    fasta = tmp_path / "case.fa"
    fasta.write_text("".join(f">{name}\n{seq}\n" for name, seq in records))
    out = tmp_path / "out"
    subprocess.run(
        [sys.executable, "-m", "trash_py", "-f", str(fasta), "-o", str(out), "-q"],
        check=True,
    )

    expected = {"x2": records[0][1], "x3": records[1][1], "x1": records[2][1]}
    seen = set()
    with (out / "case.fa_repeats_with_seq.csv").open() as f:
        for row in csv.DictReader(f):
            name = row["seqID"]
            seen.add(name)
            seq = expected[name][int(row["start"]) - 1 : int(row["end"])]
            if row["strand"] == "-":
                seq = reverse_complement(seq)
            assert row["sequence"] == seq
    assert seen == set(expected)
