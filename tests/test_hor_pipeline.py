"""Compare HOR structure with upstream and verify corrected divergence independently."""
from __future__ import annotations

import csv
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

from Bio import SeqIO

import pytest

import trash_py.hor as hor
from trash_py.hor import HorArgs, run_hor_single
import trash_py._log as log

REPO = Path(__file__).resolve().parent.parent
DATA = REPO / "tests" / "data"
GOLD = REPO / "tests" / "golden" / "hor"
SAMPLE_REPEATS = DATA / "hor_sample_repeats.csv"
SAMPLE_ALN = DATA / "hor_sample_aligned.fasta"

# The divergence threshold the golden and upstream reference files were made with.
REF_THRESHOLD = 25


def _inject_alignment(monkeypatch, aln: Path) -> None:
    def fake_align(repeats, out_dir, name, threads=1):
        dst = Path(out_dir) / f"{name}temp.aligned.fasta"
        shutil.copy(aln, dst)
        return dst
    monkeypatch.setattr(hor, "align_repeats", fake_align)


def _check_hor_table(got, reference, alignment=None):
    # Only total_variant and SNV_per_kbp may differ from upstream.
    with got.open() as f, reference.open() as g:
        assert next(f) == next(g)
        for line, ref in zip(f, g, strict=True):
            row = line.rstrip().split(",")
            old = ref.rstrip().split(",")
            assert row[:6] == old[:6]
            assert row[7:13] == old[7:13]
            assert list(map(int, row[13:16])) == list(map(float, old[13:16]))
            total = int(row[6])
            mean_length = (int(row[14]) + int(row[15])) / 2
            assert math.isclose(float(row[16]), 1000 * total / mean_length, rel_tol=1e-13)
            if alignment is not None:
                sa, ea, sb, eb, direction = map(int, row[1:6])
                a, b = alignment[sa - 1:ea], alignment[sb - 1:eb]
                if direction == 2:
                    b = b[::-1]
                assert total == sum(
                    x != y for left, right in zip(a, b, strict=True)
                    for x, y in zip(left, right, strict=True)
                )


def test_hor_tables_match_alignment(tmp_path: Path, monkeypatch) -> None:
    log.configure(quiet=True)
    _inject_alignment(monkeypatch, SAMPLE_ALN)
    args = HorArgs(repeats=SAMPLE_REPEATS, output_folder=tmp_path,
                   hor_class="178_1", hor_threshold=REF_THRESHOLD, make_plot=False)
    run_hor_single(args, "CP116282.1")

    alignment = [str(r.seq) for r in SeqIO.parse(SAMPLE_ALN, "fasta")]
    name = "HORs_178_1_CP116282.1.csv"
    _check_hor_table(tmp_path / name, GOLD / name, alignment)
    name = "repeats_with_hors_178_1_CP116282.1.csv"
    assert (tmp_path / name).read_bytes() == (GOLD / name).read_bytes()


@pytest.mark.parametrize("paired", [False, True])
def test_one_hor_and_region_boundary(tmp_path, monkeypatch, paired):
    # Two matching triples. Block B spans an extra base between repeats.
    aln = tmp_path / "one.fa"
    repeats = tmp_path / "repeats.csv"
    with repeats.open("w") as f, aln.open("w") as g:
        writer = csv.writer(f)
        writer.writerow(hor.REPEATS_IN_COLUMNS)
        for i, seq in enumerate(["AAAA", "CCCC", "GGGG", "AAAT", "CCCC", "GGGG"]):
            start = 1 + 4 * i + (i == 5)
            chrom = "B" if paired and i >= 3 else "A"
            writer.writerow([chrom, 1, start, start + 3, "+", 0, 0, 4, "x", 0, seq])
            g.write(f">{i + 1}_D1\n{seq}\n")
    _inject_alignment(monkeypatch, aln)
    args = HorArgs(repeats, tmp_path, "x", hor_threshold=25, make_plot=False)
    if paired:
        hor.run_hor_pair(args, "A", "B", "x", repeats)
        with next(tmp_path.glob("summary_of_hors_*.csv")).open() as f:
            summary = next(csv.DictReader(f))
        assert summary["A_repeats_found_in_B"] == summary["B_repeats_found_in_A"] == "3"
    else:
        run_hor_single(args, "A")
    with next(tmp_path.glob("HORs_*.csv")).open() as f:
        row, = csv.DictReader(f)
    assert row["total_variant"] == "1"
    assert float(row["SNV_per_kbp"]) == 80.0


def test_hor_plot_is_written(tmp_path: Path, monkeypatch) -> None:
    pytest.importorskip("matplotlib")
    log.configure(quiet=True)
    _inject_alignment(monkeypatch, SAMPLE_ALN)
    args = HorArgs(repeats=SAMPLE_REPEATS, output_folder=tmp_path,
                   hor_class="178_1", make_plot=True)
    run_hor_single(args, "CP116282.1")
    png = tmp_path / "HORs_dotplot_178_1_CP116282.1.png"
    assert png.exists() and png.stat().st_size > 0


def test_hor_sweep_writes_interactive_html(tmp_path: Path, monkeypatch) -> None:
    """--sweep writes a self-contained Plotly HTML with one frame per threshold,
    and the frame at the single-run threshold agrees on the HOR count."""
    import json
    import re

    log.configure(quiet=True)
    _inject_alignment(monkeypatch, SAMPLE_ALN)
    args = HorArgs(repeats=SAMPLE_REPEATS, output_folder=tmp_path,
                   hor_class="178_1", hor_threshold=REF_THRESHOLD, make_plot=False,
                   sweep=True, sweep_max=REF_THRESHOLD)
    run_hor_single(args, "CP116282.1")

    html = tmp_path / "HORs_sweep_178_1_CP116282.1.html"
    assert html.exists() and html.stat().st_size > 0
    text = html.read_text()
    assert "cdn.plot.ly" in text          # Plotly loaded from CDN, no bundled JS

    payload = json.loads(re.search(r"const D = (\{.*?\});\n", text, re.S).group(1))
    frames = payload["frames"]
    assert [f["pct"] for f in frames] == list(range(1, REF_THRESHOLD + 1))

    # The single-threshold table is written at REF_THRESHOLD; its row count must
    # equal that frame's HOR count (same scan, same threshold_SNV).
    single = (tmp_path / "HORs_178_1_CP116282.1.csv").read_text().splitlines()
    assert frames[REF_THRESHOLD - 1]["n"] == len(single) - 1  # minus header


def test_hor_sweep_dump_and_3d(tmp_path: Path, monkeypatch) -> None:
    """--sweep also writes a structured NPZ dump and a 3D-stack HTML; the loader
    round-trips, and its per-threshold records match the HOR table
    at the single-run threshold."""
    from trash_py.hor_sweep import load_sweep

    log.configure(quiet=True)
    _inject_alignment(monkeypatch, SAMPLE_ALN)
    messages = []
    monkeypatch.setattr(log, "detail", messages.append)
    args = HorArgs(repeats=SAMPLE_REPEATS, output_folder=tmp_path,
                   hor_class="178_1", hor_threshold=REF_THRESHOLD, make_plot=False,
                   sweep=True, sweep_max=REF_THRESHOLD)
    run_hor_single(args, "CP116282.1")

    for phase in ("building 2D sweep HTML",
                  "writing compressed sweep NPZ",
                  "building 3D sweep HTML"):
        assert f"{phase}..." in messages
    written = [
        m
        for m in messages
        if m.startswith("wrote HORs_sweep_") and " MB), " in m
    ]
    assert len(written) == 3
    assert all(" MB), " in m for m in written)

    stem = "HORs_sweep_178_1_CP116282.1"
    assert (tmp_path / f"{stem}.npz").exists()
    assert (tmp_path / f"{stem}_3d.html").exists()

    s = load_sweep(tmp_path / f"{stem}.npz")
    assert s.thresholds == list(range(1, REF_THRESHOLD + 1))
    assert s.chrA == "CP116282.1" and s.hor_class == "178_1"

    # records at REF_THRESHOLD must reproduce the HOR table exactly.
    rec = s.records(REF_THRESHOLD)
    with (tmp_path / "HORs_178_1_CP116282.1.csv").open() as f:
        rows = list(csv.DictReader(f))
    assert len(rec["snv_per_kbp"]) == len(rows)
    got = sorted(round(v, 6) for v in rec["snv_per_kbp"].tolist())
    ref = sorted(round(float(r["SNV_per_kbp"]), 6) for r in rows)
    assert got == ref

    # Older dumps lack enough information to correct rejected-pair counts.
    import numpy as np
    legacy = tmp_path / "legacy.npz"
    with np.load(tmp_path / f"{stem}.npz") as archive:
        np.savez(legacy, **{k: archive[k] for k in archive if k != "matched_pair_totals"})
    with pytest.warns(UserWarning, match="legacy variant counts"):
        load_sweep(legacy)


def test_threaded_hor_sweep_matches_sequential(tmp_path: Path) -> None:
    """Threshold parallelism preserves every native HOR record and cleans up
    its per-threshold scratch files."""
    import numpy as np
    from trash_py.hor import read_repeats
    from trash_py.hor_sweep import scan_sweep

    aligned = tmp_path / "sample.aligned.fasta"
    shutil.copy(SAMPLE_ALN, aligned)
    repeats = [
        r for r in read_repeats(SAMPLE_REPEATS)
        if r.raw["class"] == "178_1" and r.seqID == "CP116282.1"
    ]

    sequential = scan_sweep(aligned, repeats, max_threshold=12,
                            min_len=3, workers=1)
    threaded = scan_sweep(aligned, repeats, max_threshold=12,
                          min_len=3, workers=4)

    assert threaded.thresholds == sequential.thresholds
    assert np.array_equal(threaded.pct_snv, sequential.pct_snv)
    assert set(threaded.scans) == set(sequential.scans)
    for snv in sequential.scans:
        assert np.array_equal(threaded.scans[snv], sequential.scans[snv])
    assert threaded.counts().tolist() == sequential.counts().tolist()
    assert not list(tmp_path.glob("*.sweep.*.raw"))


def test_hor_sweep_logs_each_distinct_cutoff(tmp_path: Path, monkeypatch) -> None:
    """Progress output identifies every distinct cutoff at start and finish."""
    from trash_py.hor import read_repeats
    from trash_py.hor_sweep import scan_sweep

    aligned = tmp_path / "sample.aligned.fasta"
    shutil.copy(SAMPLE_ALN, aligned)
    repeats = [
        r for r in read_repeats(SAMPLE_REPEATS)
        if r.raw["class"] == "178_1" and r.seqID == "CP116282.1"
    ]
    messages = []
    monkeypatch.setattr(log, "detail", messages.append)

    sweep = scan_sweep(aligned, repeats, max_threshold=8,
                       min_len=3, workers=4)

    for index, snv in enumerate(dict.fromkeys(sweep.pct_snv.tolist()), start=1):
        prefix = f"HOR sweep scan {index}/{len(sweep.scans)}:"
        matching = [m for m in messages if m.startswith(prefix) and f"SNV cutoff {snv}" in m]
        assert len(matching) == 2
        assert any(m.endswith("— starting") for m in matching)
        assert any(" HORs, " in m for m in matching)


@pytest.mark.skipif(shutil.which("mafft") is None, reason="mafft not installed")
def test_hor_subcommand_auto_selects_class(tmp_path: Path) -> None:
    """`trash-py hor <repeats> --chr-list <seq>` with no --class auto-picks the
    most abundant class and produces the expected HOR table."""
    result = subprocess.run(
        [sys.executable, "-m", "trash_py", "hor", str(SAMPLE_REPEATS),
         "--chr-list", "CP116282.1", "-o", str(tmp_path), "--no-plot",
         "-t", str(REF_THRESHOLD)],
        capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stderr
    assert "auto-selected class '178_1'" in result.stdout
    name = "HORs_178_1_CP116282.1.csv"
    alignment = [str(r.seq) for r in SeqIO.parse(SAMPLE_ALN, "fasta")]
    _check_hor_table(tmp_path / name, GOLD / name, alignment)


@pytest.mark.skipif(shutil.which("mafft") is None, reason="mafft not installed")
def test_full_mafft_path_runs(tmp_path: Path) -> None:
    """Smoke test of the real alignment path — HORs are found and tables written.
    (Byte-parity depends on the local MAFFT version, so we don't assert it here.)"""
    log.configure(quiet=True)
    args = HorArgs(repeats=SAMPLE_REPEATS, output_folder=tmp_path,
                   hor_class="178_1", make_plot=False)
    run_hor_single(args, "CP116282.1")
    assert (tmp_path / "HORs_178_1_CP116282.1.csv").exists()
    assert (tmp_path / "repeats_with_hors_178_1_CP116282.1.csv").exists()


# Opt-in full-reference parity: set HOR_REF_DIR to the upstream hor_output dir
# (and HOR_REF_REPEATS to the repeats_with_seq.csv). Validates a full chromosome
# for block parity and correct divergence normalisation.
@pytest.mark.skipif(
    not os.environ.get("HOR_REF_DIR") or shutil.which("mafft") is None,
    reason="HOR_REF_DIR not set or mafft missing",
)
def test_full_reference_parity(tmp_path: Path) -> None:
    ref_dir = Path(os.environ["HOR_REF_DIR"])
    repeats = Path(os.environ["HOR_REF_REPEATS"])
    chrom = os.environ.get("HOR_REF_CHR", "CP116282.1")
    log.configure(quiet=True)
    args = HorArgs(repeats=repeats, output_folder=tmp_path,
                   hor_class="178_1", hor_threshold=REF_THRESHOLD, make_plot=False)
    run_hor_single(args, chrom)
    name = f"HORs_178_1_{chrom}.csv"
    _check_hor_table(tmp_path / name, ref_dir / name)
