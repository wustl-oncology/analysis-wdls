"""Bisulfite alignment, duplicate marking, pileup, methylation calls and bigWig export.

The biscuit tests are skipped until biscuit_align.wdl and biscuit_pileup.wdl are fixed: each test takes
the output of the one before it. See "To fix in the next pass" in tests/README.md.
"""

from pathlib import Path

import pytest

from helpers import (assert_bam, host_samtools, missing_input, needs_samtools, open_text, own_result,
                     run_tool, upstream_result)

ALIGN_BUG = "biscuit_align.wdl doesn't declare the index files that biscuit needs"
PILEUP_BUG = "biscuit_pileup.wdl declares the wrong output name and no BAM index"


def _skip_until_fixed(*bugs):
    return pytest.mark.skip(reason=f"BROKEN WDL: {'; '.join(bugs)} (see tests/README.md)")


def _align():
    return run_tool("biscuit_align", "biscuitAlign")


def _markdup():
    bam = upstream_result("biscuit_align", _align)["aligned_bam"]
    bai = bam + ".bai"
    if not Path(bai).exists():
        host_samtools("index", bam, bai)
    return run_tool("biscuit_markdup", "biscuitMarkdup", bam=bam, bam_bai=bai)


def _pileup():
    md = upstream_result("biscuit_markdup", _markdup)
    return run_tool("biscuit_pileup", "biscuitPileup", bam=md["markdup_bam"])


@pytest.mark.tier1
@needs_samtools
@pytest.mark.xdist_group("biscuit")
@_skip_until_fixed(ALIGN_BUG)
def test_biscuit_align():
    out = own_result("biscuit_align", _align)
    assert_bam(out["aligned_bam"])
    assert "ID:bs" in host_samtools("view", "-H", out["aligned_bam"])
    mapped = int(host_samtools("view", "-c", "-F", "0x904", out["aligned_bam"]).strip())
    assert mapped > 0


@pytest.mark.tier1
@needs_samtools
@pytest.mark.xdist_group("biscuit")
@_skip_until_fixed(ALIGN_BUG)
def test_biscuit_markdup():
    out = own_result("biscuit_markdup", _markdup)
    assert_bam(out["markdup_bam"])
    flags = host_samtools("flagstat", out["markdup_bam"])
    assert "duplicates" in flags


@pytest.mark.tier1
@needs_samtools
@pytest.mark.xdist_group("biscuit")
@_skip_until_fixed(ALIGN_BUG, PILEUP_BUG)
def test_biscuit_pileup():
    out = own_result("biscuit_pileup", _pileup)
    text = open_text(out["vcf"]).read()
    assert text.startswith("##fileformat=VCF")
    assert any(line and line[0] != "#" for line in text.splitlines()), "no records"


@pytest.mark.tier1
@needs_samtools
@pytest.mark.xdist_group("biscuit")
@_skip_until_fixed(ALIGN_BUG, PILEUP_BUG)
def test_bisulfite_vcf2bed():
    vcf = upstream_result("biscuit_pileup", _pileup)["vcf"]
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
