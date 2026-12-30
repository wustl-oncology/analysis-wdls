"""Small utility tools: renaming, interval list conversions, and unreferenced tools."""

import pytest

from helpers import assert_nonempty, missing_input, open_text, run_tool
from run_task import TEST_INPUTS

TARGETS = TEST_INPUTS / "intervals" / "targets.interval_list"


def _interval_rows(path):
    with open_text(path) as fh:
        return [line.rstrip("\n").split("\t") for line in fh if line.strip() and not line.startswith("@")]


@pytest.mark.tier1
def test_staged_rename():
    out = run_tool("staged_rename", "stagedRename", copy_input_files=True)
    assert_nonempty(out["replacement"])
    assert out["replacement"].endswith("renamed.txt")
    assert open(out["replacement"]).read() == (TEST_INPUTS / "text/lines_a.txt").read_text()


@pytest.mark.tier1
def test_intervals_to_bed():
    out = run_tool("intervals_to_bed", "intervalsToBed")
    rows = _interval_rows(out["interval_bed"])
    src = _interval_rows(TARGETS)
    assert len(rows) == len(src)
    # BED is 0-based half-open: start shifts down by one, end stays.
    assert rows[0] == [src[0][0], str(int(src[0][1]) - 1), src[0][2]]


@pytest.mark.tier1
def test_interval_list_expand():
    out = run_tool("interval_list_expand", "intervalListExpand")
    rows = _interval_rows(out["expanded_interval_list"])
    assert rows, "no intervals after padding"
    src = _interval_rows(TARGETS)
    # Padding by 100 bp each side merges neighbors, so never more intervals,
    # and the first interval starts 100 bp earlier.
    assert len(rows) <= len(src)
    assert int(rows[0][1]) == int(src[0][1]) - 100


@pytest.mark.tier1
def test_split_interval_list():
    out = run_tool("split_interval_list", "splitIntervalList")
    parts = out["split_interval_lists"]
    assert len(parts) == 3
    total = sum(len(_interval_rows(p)) for p in parts)
    assert total >= len(_interval_rows(TARGETS))  # scatter may split intervals, never drops them


@pytest.mark.tier1
def test_split_interval_list_to_bed():
    out = run_tool("split_interval_list_to_bed", "splitIntervalListToBed")
    parts = out["split_beds"]
    assert len(parts) == 3
    for p in parts:
        assert_nonempty(p)
        for row in _interval_rows(p)[:20]:
            assert len(row) >= 3 and int(row[1]) < int(row[2])


@pytest.mark.tier1
def test_echo_file():
    # echoFile takes no inputs and no workflow calls it; nothing meaningful to test.
    missing_input("echo_file is unreferenced by any workflow; no inputs to exercise")


@pytest.mark.tier2
def test_xenosplit():
    missing_input("xenosplit needs graft and host BAMs aligned to two genomes (e.g. human and mouse)")

