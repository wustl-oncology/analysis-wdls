"""Shared fixtures for the per-tool WDL tests.

Markers:
  tier1  cheap tools; run on every PR
  tier2  tools needing big databases or slow algorithms
  slow   takes more than a couple of minutes even on tiny data

Options:
  --tier {1,2,all}             select tests by tier (default: all)
  --runner {miniwdl,cromwell}  what runs the WDL tasks (default: $WDL_RUNNER, or miniwdl)
"""

import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

import pytest

TESTS_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(TESTS_DIR))
sys.path.insert(0, str(TESTS_DIR / "tools"))

from run_task import FIXTURES, TEST_INPUTS, TaskFailed, run_task, runner  # noqa: E402
from helpers import TP53_INTERVAL, count_vcf_records  # noqa: E402


def pytest_addoption(parser):
    parser.addoption("--tier", action="store", default="all", choices=["1", "2", "all"],
                     help="run only tier-1 or tier-2 tool tests (default: all)")
    parser.addoption("--runner", action="store", choices=["miniwdl", "cromwell"],
                     help="what runs the WDL tasks (default: $WDL_RUNNER, or miniwdl)")


_cromwell_server = None


def pytest_configure(config):
    for name, desc in [("tier1", "cheap tool test, run on every PR"),
                       ("tier2", "tool test needing big data or a slow algorithm"),
                       ("slow", "slow even on tiny data")]:
        config.addinivalue_line("markers", f"{name}: {desc}")
    if config.getoption("--runner"):
        os.environ["WDL_RUNNER"] = config.getoption("--runner")


@pytest.hookimpl(tryfirst=True)  # before pytest-xdist starts its workers
def pytest_sessionstart(session):
    # The workers inherit the environment, so they share this server and session name.
    is_worker = hasattr(session.config, "workerinput")
    if runner() != "cromwell" or is_worker or session.config.option.collectonly:
        return
    os.environ.setdefault("WDL_TEST_SESSION", f"{time.strftime('%Y%m%d_%H%M%S')}_{os.getpid()}")
    from cromwell_backend import check_synced, gcs_root, start_server
    global _cromwell_server
    try:
        if gcs_root():
            check_synced()
        if not os.environ.get("CROMWELL_URL"):
            _cromwell_server, os.environ["CROMWELL_URL"] = start_server()
            os.environ["WDL_CROMWELL_STARTED"] = "1"  # tells helpers.py that CROMWELL_URL is ours
    except RuntimeError as exc:
        raise pytest.UsageError(str(exc)) from exc


def pytest_unconfigure(config):
    global _cromwell_server
    if _cromwell_server is not None:
        from cromwell_backend import stop_server
        stop_server(_cromwell_server)
        _cromwell_server = None
        del os.environ["CROMWELL_URL"], os.environ["WDL_CROMWELL_STARTED"]


def _container_backend():
    """miniwdl's container backend: docker_swarm (miniwdl's default), singularity or podman.

    Set it with MINIWDL__SCHEDULER__CONTAINER_BACKEND, e.g. =singularity on an HPC cluster.
    """
    return os.environ.get("MINIWDL__SCHEDULER__CONTAINER_BACKEND", "docker_swarm").lower()


def _docker_available():
    """True when the configured container backend can run tasks."""
    if runner() == "cromwell" and (os.environ.get("WDL_GCS_ROOT") or os.environ.get("CROMWELL_URL")):
        return True  # the server's backend runs the containers
    backend = _container_backend()
    if backend in ("singularity", "apptainer", "podman"):
        exe = "podman" if backend == "podman" else (shutil.which("singularity") and "singularity") or "apptainer"
        return shutil.which(exe) is not None
    if not shutil.which("docker"):
        return False
    try:
        return subprocess.run(["docker", "info"], capture_output=True, timeout=30).returncode == 0
    except (OSError, subprocess.TimeoutExpired):
        return False


def pytest_collection_modifyitems(config, items):
    tier = config.getoption("--tier")
    if tier != "all":
        keep = f"tier{tier}"
        selected, deselected = [], []
        for item in items:
            (selected if item.get_closest_marker(keep) else deselected).append(item)
        if deselected:
            config.hook.pytest_deselected(items=deselected)
            items[:] = selected
    if not _docker_available():
        skip = pytest.mark.skip(reason="docker is not available")
        for item in items:
            item.add_marker(skip)


# ---------------------------------------------------------------- paths

@pytest.fixture(scope="session")
def ref():
    """The mini reference trio (chr17:1-8,500,000) as WDL input keys."""
    return {
        "reference": str(TEST_INPUTS / "ref/mini.fa"),
        "reference_fai": str(TEST_INPUTS / "ref/mini.fa.fai"),
        "reference_dict": str(TEST_INPUTS / "ref/mini.dict"),
    }


@pytest.fixture(scope="session")
def small_bam():
    return {"bam": str(TEST_INPUTS / "bam/tumor_small.bam"),
            "bai": str(TEST_INPUTS / "bam/tumor_small.bam.bai")}


# ---------------------------------------------------------------- germline bootstrap

@pytest.fixture(scope="session")
def germline(ref, small_bam):
    """A germline VCF and its index, made by gatk_haplotype_caller on tumor_small.bam over TP53.

    Tests that use it are skipped when that fails. Give them all @pytest.mark.xdist_group("germline").
    """
    if not _docker_available():
        pytest.skip("docker is not available")
    out = {}
    try:
        hc = run_task("gatk_haplotype_caller", "gatkHaplotypeCaller", {
            **ref, "bam": small_bam["bam"], "bai": small_bam["bai"],
            "emit_reference_confidence": "NONE", "gvcf_gq_bands": [],
            "intervals": [TP53_INTERVAL], "output_file_name": "germline.vcf.gz",
            # Workaround for the contamination bug at gatk_haplotype_caller.wdl:43-46:
            # without this file the command gets a bare `--contamination` and GATK fails.
            # With it the value is silently ignored, which is fine for a 0.0 fraction.
            "contamination_fraction": str(FIXTURES / "contamination.txt"),
        }, name="germline_hc", copy_input_files=True)  # the command `mv`s its BAM
    except TaskFailed as exc:
        pytest.skip(f"germline bootstrap failed at gatk_haplotype_caller: {str(exc)[:300]}")
    out["vcf"], out["vcf_tbi"] = hc["gvcf"], hc["gvcf_tbi"]
    if count_vcf_records(out["vcf"]) == 0:
        pytest.skip("germline bootstrap produced no variants over TP53")
    return out


