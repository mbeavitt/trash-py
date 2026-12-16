from unittest.mock import Mock

import pytest

from trash_py import cli


@pytest.mark.parametrize("empty_input", ["", ">chr\n" + "N" * 4000 + "\n"])
def test_empty_rerun_replaces_outputs_and_skips_hor(tmp_path, monkeypatch, capsys, empty_input):
    fasta = tmp_path / "input.fa"
    fasta.write_text(">chr\n" + "acgttcc" * 420 + "\n")
    out = tmp_path / "out"
    args = ["-f", str(fasta), "-o", str(out), "--name", "sample", "--hor-chr-list", "chr"]
    hor = Mock(return_value=0)
    monkeypatch.setattr(cli, "run_hor_after_pipeline", hor)

    assert cli.main(args) == 0
    table = out / "sample_repeats_with_seq.csv"
    hor.assert_called_once()
    assert hor.call_args.args[1] == table
    assert len(table.read_text().splitlines()) > 1
    headers = {p: p.read_bytes().splitlines(keepends=True)[0] for p in out.glob("sample_*.csv")}
    other = out / "sample_other_repeats_with_seq.csv"
    other.write_text("unrelated\n")

    fasta.write_text(empty_input)
    hor.reset_mock()
    assert cli.main(args) == 1
    assert "no repeats found" in capsys.readouterr().err
    hor.assert_not_called()
    for path, header in headers.items():
        assert path.read_bytes() == header
    for name in ("arrays", "repeats"):
        assert (out / f"sample_{name}.gff").read_bytes() == b""
    assert other.read_text() == "unrelated\n"


def test_empty_mapping_skips_hor(tmp_path, monkeypatch):
    fasta = tmp_path / "input.fa"
    fasta.write_text(">chr\n" + "acgttcc" * 420 + "\n")
    args = ["-f", str(fasta), "-o", str(tmp_path)]
    mapping = Mock(return_value=[])
    hor = Mock(return_value=0)
    monkeypatch.setattr("trash_py.pipeline._map_array", mapping)
    monkeypatch.setattr(cli, "run_hor_after_pipeline", hor)

    assert cli.main(args) == 0
    mapping.assert_called_once()
    assert cli.main(args + ["--hor-chr-list", "chr"]) == 1
    hor.assert_not_called()
