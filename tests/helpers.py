"""Assertion helpers shared by the tool tests."""

import gzip
import os
import platform
import shutil
import subprocess
from pathlib import Path

import pytest

from run_task import REPO, TaskFailed, load_inputs, run_task, runner


def open_text(path):
    path = str(path)
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", errors="replace")
    return open(path, "rt", errors="replace")


def assert_nonempty(path):
    p = Path(path)
    assert p.exists(), f"missing output {p}"
    assert p.stat().st_size > 0, f"empty output {p}"


def vcf_header_and_records(path):
    header, records = [], []
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#"):
                header.append(line.rstrip("\n"))
            elif line.strip():
                records.append(line.rstrip("\n").split("\t"))
    return header, records


def assert_vcf(path, min_records=0):
    """Check that path is a well-formed VCF: ##fileformat, #CHROM line, 8+ columns."""
    assert_nonempty(path)
    header, records = vcf_header_and_records(path)
    assert header and header[0].startswith("##fileformat=VCF"), f"{path}: no ##fileformat line"
    assert any(h.startswith("#CHROM") for h in header), f"{path}: no #CHROM line"
    for rec in records[:50]:
        assert len(rec) >= 8, f"{path}: short record {rec[:3]}"
    assert len(records) >= min_records, f"{path}: {len(records)} records < {min_records}"
    return header, records


def count_vcf_records(path):
    return len(vcf_header_and_records(path)[1])


def vcf_samples(path):
    header, _ = vcf_header_and_records(path)
    chrom = [h for h in header if h.startswith("#CHROM")][0].split("\t")
    return chrom[9:]


def assert_bam(path):
    """Check BAM/CRAM magic and, when samtools is on hand, quickcheck it."""
    assert_nonempty(path)
    with open(path, "rb") as fh:
        magic = fh.read(4)
    assert magic in (b"\x1f\x8b\x08\x04", b"CRAM"), f"{path}: not BAM/CRAM (magic {magic!r})"
    samtools = host_tool("samtools")
    if samtools:
        res = subprocess.run([samtools, "quickcheck", str(path)], capture_output=True)
        assert res.returncode == 0, f"{path}: samtools quickcheck failed"


def host_tool(name):
    """Path to a program on this machine: in tmp/conda_miniwdl if it's there, else on PATH."""
    local = REPO / "tmp" / "conda_miniwdl" / "bin" / name
    return str(local) if local.exists() else shutil.which(name)


# For tests that call host_samtools(), so that they skip before running a container.
needs_samtools = pytest.mark.skipif(host_tool("samtools") is None,
                                    reason="samtools is not installed on this machine")


def host_samtools(*args):
    """Run this machine's samtools and return its stdout. Mark the test with @needs_samtools."""
    exe = host_tool("samtools")
    assert exe, "samtools is not installed on this machine; mark this test with @needs_samtools"
    return subprocess.run([exe, *map(str, args)], capture_output=True, text=True, check=True).stdout


def assert_tsv_columns(path, required, sep="\t", comment=None):
    """Check that the first non-comment line has all the `required` column names."""
    assert_nonempty(path)
    with open_text(path) as fh:
        for line in fh:
            if comment and line.startswith(comment):
                continue
            cols = line.rstrip("\n").split(sep)
            break
        else:
            raise AssertionError(f"{path}: no header line")
    missing = [c for c in required if c not in cols]
    assert not missing, f"{path}: missing columns {missing}; have {cols[:20]}"
    return cols


def assert_gzip(path):
    assert_nonempty(path)
    with open(path, "rb") as fh:
        assert fh.read(2) == b"\x1f\x8b", f"{path}: not gzip"


# ---------------------------------------------------------------- running and marking

# What each runner reports when a task dies of SIGILL.
ILLEGAL_INSTRUCTION = {"miniwdl": "command failed with exit status 132",
                       "cromwell": "exited with return code 132 "}


def _emulated():
    """True when tasks run on this machine and it's an ARM Mac, which emulates the amd64 images."""
    # A Cromwell server that pytest didn't start may run its tasks anywhere.
    local = runner() == "miniwdl" or (os.environ.get("WDL_CROMWELL_STARTED")
                                      and not os.environ.get("WDL_GCS_ROOT"))
    return platform.machine() == "arm64" and bool(local)


def run_tool(tool, task, name=None, workflow=False, timeout=None, copy_input_files=False,
             min_cores=None, min_memory_gb=None, call_cache=True, **overrides):
    """Run `task` from definitions/tools/<tool>.wdl with tests/tools/inputs/<tool>.json.

    Keyword overrides replace template keys; an override of None drops the key.
    copy_input_files=True copies inputs into the container instead of bind-mounting
    them, for tasks that `mv` an input file (allowed by Cromwell, refused by a mount).
    min_cores, min_memory_gb and call_cache are described in run_task().
    """
    try:
        return run_task(tool, task, load_inputs(tool, **overrides), name=name or tool,
                        workflow=workflow, timeout=timeout, copy_input_files=copy_input_files,
                        min_cores=min_cores, min_memory_gb=min_memory_gb, call_cache=call_cache)
    except TaskFailed as exc:
        # The emulator lacks AVX.
        if _emulated() and ILLEGAL_INSTRUCTION[runner()] in str(exc):
            pytest.skip(f"{tool} needs CPU instructions that this ARM host can't emulate; "
                        "run it on an x86 machine")
        raise


_RESULTS = {}


def cached_result(key, fn):
    """fn()'s result, or the TaskFailed that it raised. fn runs once per process for each key.

    Lets one tool's test feed its output to the tests of the tools after it. pytest-xdist workers
    are separate processes, so give all tests that share a key the same
    @pytest.mark.xdist_group(name): with `--dist loadgroup` they then run on one worker.
    """
    if key not in _RESULTS:
        try:
            _RESULTS[key] = fn()
        except TaskFailed as exc:
            _RESULTS[key] = exc
    return _RESULTS[key]


def own_result(key, fn):
    """The cached result, for the test of the tool itself: a failure is raised."""
    result = cached_result(key, fn)
    if isinstance(result, Exception):
        raise result
    return result


def upstream_result(key, fn):
    """The cached result, for a test that only consumes it: a failure becomes a skip."""
    result = cached_result(key, fn)
    if isinstance(result, Exception):
        pytest.skip(f"upstream {key} failed: {str(result).splitlines()[0]}")
    return result


def known_bug(reason):
    """xfail(strict=True) for a bug found by reading the WDLs. A fix flips it to XPASS, which fails."""
    return pytest.mark.xfail(strict=True, reason=f"KNOWN BUG: {reason}")


def new_bug(reason):
    """xfail(strict=False) for a WDL bug found while writing these tests."""
    return pytest.mark.xfail(strict=False, reason=f"NEW BUG: {reason}")


def missing_input(what):
    """Skip because the test_inputs bundle can't satisfy this tool."""
    pytest.skip(f"missing input: {what}")


def first_lines(path, n=5):
    with open_text(path) as fh:
        return [next(fh, "").rstrip("\n") for _ in range(n)]


def line_count(path):
    with open_text(path) as fh:
        return sum(1 for _ in fh)


def vcf_positions(path):
    return [(r[0], int(r[1])) for r in vcf_header_and_records(path)[1]]


def info_field(record, key):
    """Return INFO value for key from a split VCF record (True for flags, None if absent)."""
    for item in record[7].split(";"):
        k, _, v = item.partition("=")
        if k == key:
            return v if _ else True
    return None


TUMOR_SAMPLE = "H_NJ-HCC1395-HCC1395"
NORMAL_SAMPLE = "H_NJ-HCC1395-HCC1395_BL"
TP53_INTERVAL = "chr17:7661778-7687538"
