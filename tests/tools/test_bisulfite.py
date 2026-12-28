"""Bisulfite alignment, duplicate marking, pileup, methylation calls and bigWig export."""

import hashlib
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import pytest

from helpers import (assert_bam, cached_result, host_samtools, missing_input, needs_samtools, new_bug,
                     open_text, own_result, run_tool, upstream_result)
from run_task import RUNS_DIR, TEST_INPUTS


def _align():
    return run_tool("biscuit_align", "biscuitAlign")


def _docker_biscuit(name, script, result, inputs, mounts, bam=None):
    """Run `script` in the biscuit image with plain `docker run` and return the path of `result`.

    Two WDLs can't produce what the next tool's test needs (see test_biscuit_align and
    test_biscuit_pileup), so this runs the same image and command line outside the WDL.
    mounts: {container dir: host dir}, read-only. /out is the output folder; `bam` is copied to
    /out/in.bam and indexed first.

    The folder is named after the script and the contents of `inputs`, so a change to either makes a
    new result. The work is done in a temporary folder that is renamed at the end, so an interrupted
    run leaves nothing that looks finished.
    """
    if not shutil.which("docker"):
        pytest.skip("this step runs `docker run` itself, whatever container backend miniwdl uses")
    digest = hashlib.sha256(script.encode())
    for path in inputs:
        digest.update(hashlib.sha256(Path(path).read_bytes()).digest())
    final = RUNS_DIR / name / digest.hexdigest()[:16]
    if not (final / result).exists():
        final.parent.mkdir(parents=True, exist_ok=True)
        work = Path(tempfile.mkdtemp(prefix="partial_", dir=final.parent))
        try:
            if bam:
                shutil.copy(bam, work / "in.bam")
                host_samtools("index", work / "in.bam")
            volumes = [arg for inside, host in mounts.items() for arg in ("-v", f"{host}:{inside}:ro")]
            proc = subprocess.run(["docker", "run", "--rm", "--platform", "linux/amd64",
                                   "-u", f"{os.getuid()}:{os.getgid()}", *volumes, "-v", f"{work}:/out",
                                   "mgibio/biscuit:0.3.8", "bash", "-c", script],
                                  capture_output=True, text=True, timeout=900)
            if proc.returncode != 0 or not (work / result).exists():
                pytest.skip(f"{name} failed: {proc.stderr[-500:]}")
            try:
                work.rename(final)
            except OSError:  # another process finished the same work first
                if not (final / result).exists():
                    raise
        finally:
            shutil.rmtree(work, ignore_errors=True)
    return str(final / result)


def _direct_align():
    """The BAM that biscuit_align.wdl can't make, because it doesn't localize the whole index."""
    threads = os.environ.get("WDL_TEST_CORES", "2")
    script = (f'set -eo pipefail; /usr/bin/biscuit align -t {threads} -M -R "@RG\\tID:bs\\tSM:bs" '
              '/in/ref/biscuit/mini.fa /in/bisulfite/bs_R1.fastq.gz /in/bisulfite/bs_R2.fastq.gz '
              '| /usr/bin/sambamba view -S -f bam -l 0 /dev/stdin '
              f'| /usr/bin/sambamba sort -t {threads} -m 1G --tmpdir /out -o /out/aligned.bam /dev/stdin')
    return _docker_biscuit("biscuit_align_direct", script, "aligned.bam", mounts={"/in": TEST_INPUTS},
                           inputs=[TEST_INPUTS / "ref/biscuit/mini.fa", TEST_INPUTS / "bisulfite/bs_R1.fastq.gz",
                                   TEST_INPUTS / "bisulfite/bs_R2.fastq.gz"])


def _markdup():
    al = cached_result("biscuit_align", _align)
    bam = _direct_align() if isinstance(al, Exception) else al["aligned_bam"]
    bai = bam + ".bai"
    if not Path(bai).exists():
        partial = f"{bai}.{os.getpid()}"
        host_samtools("index", bam, partial)
        os.replace(partial, bai)
    return run_tool("biscuit_markdup", "biscuitMarkdup", bam=bam, bam_bai=bai)


def _pileup():
    md = upstream_result("biscuit_markdup", _markdup)
    return run_tool("biscuit_pileup", "biscuitPileup", bam=md["markdup_bam"])


def _pileup_vcf():
    """A pileup VCF with records, for bisulfite_vcf2bed.

    biscuit_pileup.wdl can't make one: it declares no BAM index, so biscuit logs "Cannot find index"
    for every chunk and writes a header-only VCF.
    """
    bam = upstream_result("biscuit_markdup", _markdup)["markdup_bam"]
    ref = TEST_INPUTS / "ref/biscuit"
    script = ("set -eo pipefail; /usr/bin/biscuit pileup -q 4 -w /out/pileup_stats.txt "
              "/ref/mini.fa /out/in.bam | /opt/htslib/bin/bgzip > /out/out.vcf")
    return _docker_biscuit("biscuit_pileup_direct", script, "out.vcf", bam=bam, mounts={"/ref": ref},
                           inputs=[bam, ref / "mini.fa"])


@pytest.mark.tier1
@needs_samtools
@pytest.mark.xdist_group("biscuit")
@new_bug("biscuit_align.wdl:5 takes the BISCUIT index as a single `File reference_index`; its "
         ".bis.*/.dau.*/.par.* sidecars are never declared, so they aren't localized and biscuit fails "
         "with 'fail to locate the index files' on any backend that stages inputs")
def test_biscuit_align():
    out = own_result("biscuit_align", _align)
    assert_bam(out["aligned_bam"])
    assert "ID:bs" in host_samtools("view", "-H", out["aligned_bam"])
    mapped = int(host_samtools("view", "-c", "-F", "0x904", out["aligned_bam"]).strip())
    assert mapped > 0


@pytest.mark.tier1
@needs_samtools
@pytest.mark.xdist_group("biscuit")
def test_biscuit_markdup():
    out = own_result("biscuit_markdup", _markdup)
    assert_bam(out["markdup_bam"])
    flags = host_samtools("flagstat", out["markdup_bam"])
    assert "duplicates" in flags


@pytest.mark.tier1
@needs_samtools
@pytest.mark.xdist_group("biscuit")
@new_bug("biscuit_pileup.wdl:26 writes out.vcf but line 30 declares `File vcf = \"output.vcf\"`, "
         "so the task always fails to collect its output. Also, lines 4-8 declare no BAM index (and "
         "biscuit_markdup.wdl makes none), so biscuit logs 'Cannot find index' and the VCF has no records")
def test_biscuit_pileup():
    out = own_result("biscuit_pileup", _pileup)
    text = open_text(out["vcf"]).read()
    assert text.startswith("##fileformat=VCF")


@pytest.mark.tier1
@needs_samtools
@pytest.mark.xdist_group("biscuit")
def test_bisulfite_vcf2bed():
    vcf = _pileup_vcf()
    out = run_tool("bisulfite_vcf2bed", "bisulfiteVcf2bed", vcf=vcf)
    assert out["methylation_bed"], "no .bed.gz output"
    graphs = out["methylation_bedgraph"]
    assert graphs, "no .bedgraph output"
    cpg = [g for g in graphs if Path(g).name == "cpgs.bedgraph"] or graphs
    rows = [ln.split("\t") for ln in open(cpg[0]) if ln.strip() and not ln.startswith("track")]
    assert rows and all(r[0] == "chr17" for r in rows)
    assert all(0 <= float(r[3]) <= 100 for r in rows)
    for bed in out["methylation_bed"]:
        open_text(bed).read()  # a truncated gzip raises here


@pytest.mark.tier2
def test_bisulfite_qc():
    missing_input("bisulfite_qc needs the QCannotation bundle, which test_inputs does not include")


@pytest.mark.tier1
def test_bedgraph_to_bigwig():
    out = run_tool("bedgraph_to_bigwig", "bedgraphToBigwig")
    bws = out["methylation_bigwig"]
    assert len(bws) == 1
    with open(bws[0], "rb") as fh:
        assert fh.read(4) == bytes.fromhex("26fc8f88"), "not a bigWig file"
