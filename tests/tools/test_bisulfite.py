"""Bisulfite alignment, duplicate marking, pileup, methylation calls and bigWig export."""

from pathlib import Path

import pytest

from helpers import assert_bam, host_samtools, missing_input, new_bug, open_text, run_tool
from run_task import RUNS_DIR, TEST_INPUTS, TaskFailed

_CACHE = {}


def _cached(key, fn):
    if key not in _CACHE:
        try:
            _CACHE[key] = fn()
        except TaskFailed as exc:
            _CACHE[key] = exc
    return _CACHE[key]


def _own(key, fn):
    result = _cached(key, fn)
    if isinstance(result, Exception):
        raise result
    return result


def _upstream(key, fn):
    result = _cached(key, fn)
    if isinstance(result, Exception):
        pytest.skip(f"upstream {key} failed: {str(result).splitlines()[0]}")
    return result


def _align():
    return run_tool("biscuit_align", "biscuitAlign")


def _direct_align():
    """Run the biscuit_align command with plain `docker run`, mounting the whole index directory.

    biscuit_align.wdl can't localize its index (see test_biscuit_align), so the downstream tools get
    their BAM this way. Same image and command line as the WDL.
    """
    import subprocess
    out_dir = RUNS_DIR / "biscuit_align_direct"
    out_dir.mkdir(parents=True, exist_ok=True)
    bam = out_dir / "aligned.bam"
    if not bam.exists():
        script = ('set -eo pipefail; /usr/bin/biscuit align -t 4 -M -R "@RG\\tID:bs\\tSM:bs" '
                  '/in/ref/biscuit/mini.fa /in/bisulfite/bs_R1.fastq.gz /in/bisulfite/bs_R2.fastq.gz '
                  '| /usr/bin/sambamba view -S -f bam -l 0 /dev/stdin '
                  '| /usr/bin/sambamba sort -t 4 -m 1G -o /out/aligned.bam /dev/stdin')
        proc = subprocess.run(["docker", "run", "--rm", "-v", f"{TEST_INPUTS}:/in:ro", "-v", f"{out_dir}:/out",
                               "mgibio/biscuit:0.3.8", "bash", "-c", script],
                              capture_output=True, text=True, timeout=900)
        if proc.returncode != 0 or not bam.exists():
            pytest.skip(f"direct biscuit align failed: {proc.stderr[-500:]}")
    return str(bam)


def _markdup():
    al = _cached("biscuit_align", _align)
    bam = _direct_align() if isinstance(al, Exception) else al["aligned_bam"]
    bai = bam + ".bai"
    if not Path(bai).exists():
        host_samtools("index", bam, bai)
    return run_tool("biscuit_markdup", "biscuitMarkdup", bam=bam, bam_bai=bai)


def _pileup():
    md = _upstream("biscuit_markdup", _markdup)
    return run_tool("biscuit_pileup", "biscuitPileup", bam=md["markdup_bam"])


def _pileup_vcf():
    """A pileup VCF for bisulfite_vcf2bed, made with plain `docker run`.

    biscuit_pileup.wdl can't produce one (see test_biscuit_pileup): it declares no BAM index, so
    biscuit logs "Cannot find index" for every chunk and writes a header-only VCF. This runs the same
    image and command line on a copy of the markdup BAM that has a .bai beside it.
    """
    import shutil
    import subprocess
    md = _upstream("biscuit_markdup", _markdup)
    out_dir = RUNS_DIR / "biscuit_pileup_direct"
    out_dir.mkdir(parents=True, exist_ok=True)
    vcf = out_dir / "out.vcf"
    if not vcf.exists():
        shutil.copy(md["markdup_bam"], out_dir / "markdup.bam")
        host_samtools("index", str(out_dir / "markdup.bam"))
        ref = TEST_INPUTS / "ref/biscuit"
        script = ("set -eo pipefail; /usr/bin/biscuit pileup -q 4 -w /out/pileup_stats.txt "
                  "/ref/mini.fa /out/markdup.bam | /opt/htslib/bin/bgzip > /out/out.vcf")
        proc = subprocess.run(["docker", "run", "--rm", "-v", f"{ref}:/ref:ro", "-v", f"{out_dir}:/out",
                               "mgibio/biscuit:0.3.8", "bash", "-c", script],
                              capture_output=True, text=True, timeout=900)
        if proc.returncode != 0 or not vcf.exists():
            vcf.unlink(missing_ok=True)
            pytest.skip(f"direct biscuit pileup failed: {proc.stderr[-500:]}")
    return str(vcf)


@pytest.mark.tier1
@new_bug("biscuit_align.wdl:5 takes the BISCUIT index as a single `File reference_index`; its "
         ".bis.*/.dau.*/.par.* sidecars are never declared, so they aren't localized and biscuit fails "
         "with 'fail to locate the index files' on any backend that stages inputs")
def test_biscuit_align():
    out = _own("biscuit_align", _align)
    assert_bam(out["aligned_bam"])
    assert "ID:bs" in host_samtools("view", "-H", out["aligned_bam"])
    mapped = int(host_samtools("view", "-c", "-F", "0x904", out["aligned_bam"]).strip())
    assert mapped > 0


@pytest.mark.tier1
def test_biscuit_markdup():
    out = _own("biscuit_markdup", _markdup)
    assert_bam(out["markdup_bam"])
    flags = host_samtools("flagstat", out["markdup_bam"])
    assert "duplicates" in flags


@pytest.mark.tier1
@new_bug("biscuit_pileup.wdl:26 writes out.vcf but line 30 declares `File vcf = \"output.vcf\"`, "
         "so the task always fails to collect its output. Also, lines 4-8 declare no BAM index (and "
         "biscuit_markdup.wdl makes none), so biscuit logs 'Cannot find index' and the VCF has no records")
def test_biscuit_pileup():
    out = _own("biscuit_pileup", _pileup)
    text = open_text(out["vcf"]).read()
    assert text.startswith("##fileformat=VCF")


@pytest.mark.tier1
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
