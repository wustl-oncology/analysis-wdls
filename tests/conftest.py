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

from run_task import FIXTURES, REPO, TEST_INPUTS, TaskFailed, load_inputs, run_task, runner  # noqa: E402
from helpers import count_vcf_records  # noqa: E402

TUMOR_SAMPLE = "H_NJ-HCC1395-HCC1395"
NORMAL_SAMPLE = "H_NJ-HCC1395-HCC1395_BL"
TP53_INTERVAL = "chr17:7661778-7687538"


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
    # pytest-xdist workers inherit the environment, so they share this server and session name.
    is_worker = hasattr(config, "workerinput")
    if runner() == "cromwell" and not is_worker and not config.option.collectonly:
        os.environ.setdefault("WDL_TEST_SESSION", f"{time.strftime('%Y%m%d_%H%M%S')}_{os.getpid()}")
        if not os.environ.get("CROMWELL_URL"):
            from cromwell_backend import start_server
            global _cromwell_server
            try:
                _cromwell_server, os.environ["CROMWELL_URL"] = start_server()
            except RuntimeError as exc:
                raise pytest.UsageError(str(exc)) from exc


def pytest_unconfigure(config):
    global _cromwell_server
    if _cromwell_server is not None:
        from cromwell_backend import stop_server
        stop_server(_cromwell_server)
        _cromwell_server = None
        del os.environ["CROMWELL_URL"]


def _container_backend():
    """miniwdl's container backend: docker_swarm (miniwdl's default), singularity or podman.

    Set it with MINIWDL__SCHEDULER__CONTAINER_BACKEND, e.g. =singularity on an HPC cluster.
    """
    return os.environ.get("MINIWDL__SCHEDULER__CONTAINER_BACKEND", "docker_swarm").lower()


def _docker_available():
    """True when the configured container backend can run tasks (name kept for callers)."""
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
def inputs_dir():
    return TEST_INPUTS


@pytest.fixture(scope="session")
def ref():
    """The mini reference trio (chr17:1-8,500,000) as WDL input keys."""
    return {
        "reference": str(TEST_INPUTS / "ref/mini.fa"),
        "reference_fai": str(TEST_INPUTS / "ref/mini.fa.fai"),
        "reference_dict": str(TEST_INPUTS / "ref/mini.dict"),
    }


@pytest.fixture(scope="session")
def tumor_bam():
    return {"bam": str(TEST_INPUTS / "bam/tumor.bam"), "bai": str(TEST_INPUTS / "bam/tumor.bam.bai")}


@pytest.fixture(scope="session")
def normal_bam():
    return {"bam": str(TEST_INPUTS / "bam/normal.bam"), "bai": str(TEST_INPUTS / "bam/normal.bam.bai")}


@pytest.fixture(scope="session")
def small_bam():
    return {"bam": str(TEST_INPUTS / "bam/tumor_small.bam"),
            "bai": str(TEST_INPUTS / "bam/tumor_small.bam.bai")}


@pytest.fixture(scope="session")
def tools_bin():
    """Directory holding host samtools/bcftools/tabix, if any (used by assertions)."""
    local = REPO / "tmp" / "conda_hisat2" / "bin"
    return local if (local / "samtools").exists() else None


# ---------------------------------------------------------------- germline bootstrap

@pytest.fixture(scope="session")
def germline(ref, small_bam):
    """Germline VCFs bootstrapped in-suite.

    gatk_haplotype_caller on tumor_small.bam over TP53, then read_backed_phasing
    and vt_decompose. Returns a dict of paths. Dependents are skipped when a
    step cannot run.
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
    try:
        ph = run_task("read_backed_phasing", "readBackedPhasing", {
            **ref, "bam": small_bam["bam"], "bam_index": small_bam["bai"],
            "vcf": out["vcf"], "vcf_tbi": out["vcf_tbi"]}, name="germline_phasing")
        out["phased_vcf"] = ph["phased_vcf"]
    except TaskFailed as exc:
        out["phasing_error"] = str(exc)[:300]
    try:
        vt = run_task("vt_decompose", "vtDecompose",
                      {"vcf": out["vcf"], "vcf_tbi": out["vcf_tbi"]}, name="germline_vt")
        out["decomposed_vcf"] = vt["decomposed_vcf"]
    except TaskFailed as exc:
        out["vt_error"] = str(exc)[:300]
    return out


