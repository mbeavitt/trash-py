"""Regression tests for per-array repeat mapping."""
import os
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
