"""BAM/CRAM conversion, sorting, merging, and read-level processing tools."""

import pytest

from helpers import (TP53_INTERVAL, assert_bam, assert_nonempty, host_samtools, needs_samtools, new_bug,
                     run_tool)
from run_task import TEST_INPUTS

SMALL = TEST_INPUTS / "bam/tumor_small.bam"
REF = TEST_INPUTS / "ref/mini.fa"


def _hd_sort_order(bam):
    hd = [ln for ln in host_samtools("view", "-H", bam).splitlines() if ln.startswith("@HD")]
    assert hd, f"{bam}: no @HD line"
    return dict(f.split(":", 1) for f in hd[0].split("\t")[1:]).get("SO")


def _count(bam, *extra):
    return int(host_samtools("view", "-c", *extra, bam).strip())


@pytest.mark.tier1
@needs_samtools
def test_bam_to_cram():
    out = run_tool("bam_to_cram", "bamToCram")
    assert_bam(out["cram"])
    with open(out["cram"], "rb") as fh:
        assert fh.read(4) == b"CRAM"
    assert _count(out["cram"], "-T", REF) == _count(SMALL)


@pytest.mark.tier1
@needs_samtools
def test_cram_to_bam():
    out = run_tool("cram_to_bam", "cramToBam")
    assert_bam(out["bam"])
    assert _count(out["bam"]) == _count(TEST_INPUTS / "bam/tumor.cram", "-T", REF)


@pytest.mark.tier1
@needs_samtools
def test_index_bam():
    out = run_tool("index_bam", "indexBam", copy_input_files=True)
    assert_bam(out["indexed_bam"])
    assert_nonempty(out["indexed_bam_bai"])
    assert_nonempty(out["indexed_bai"])
    # The index must be usable for a region query.
    in_tp53 = host_samtools("view", "-c", "-X", out["indexed_bam"], out["indexed_bam_bai"], TP53_INTERVAL)
    assert 0 < int(in_tp53) <= _count(SMALL)


@pytest.mark.tier1
def test_index_cram():
    out = run_tool("index_cram", "indexCram", copy_input_files=True)
    assert_nonempty(out["indexed_cram_crai"])
    assert out["indexed_cram_crai"].endswith(".cram.crai")


@pytest.mark.tier1
@needs_samtools
@new_bug("merge_bams.wdl:36 has `true=1 false=0`; WDL needs strings, so miniwdl can't render the command "
         "(Cromwell accepts it and passes)")
def test_merge_bams():
    out = run_tool("merge_bams", "mergeBams")
    assert_bam(out["merged_bam"])
    assert _count(out["merged_bam"]) == _count(SMALL) + _count(TEST_INPUTS / "bam/normal.bam")


@pytest.mark.tier1
@needs_samtools
def test_mark_duplicates_and_sort():
    out = run_tool("mark_duplicates_and_sort", "markDuplicatesAndSort")
    assert_bam(out["sorted_bam"])
    assert_nonempty(out["sorted_bam_bai"])
    assert_nonempty(out["metrics_file"])
    assert _hd_sort_order(out["sorted_bam"]) == "coordinate"
    assert _count(out["sorted_bam"]) == _count(TEST_INPUTS / "bam/tumor_small.namesorted.bam")


@pytest.mark.tier1
@needs_samtools
def test_name_sort():
    out = run_tool("name_sort", "nameSort")
    assert_bam(out["name_sorted_bam"])
    assert _hd_sort_order(out["name_sorted_bam"]) == "queryname"
    assert _count(out["name_sorted_bam"]) == _count(SMALL)


@pytest.mark.tier1
@needs_samtools
def test_samtools_sort():
    out = run_tool("samtools_sort", "samtoolsSort")
    assert_bam(out["sorted_bam"])
    assert _hd_sort_order(out["sorted_bam"]) == "coordinate"


@pytest.mark.tier1
@needs_samtools
def test_downsample():
    out = run_tool("downsample", "downsample")
    assert_bam(out["downsampled_sam"])
    kept, total = _count(out["downsampled_sam"]), _count(SMALL)
    assert 0.05 * total < kept < 0.15 * total, f"kept {kept} of {total} at p=0.1"


@pytest.mark.tier1
@needs_samtools
def test_left_align_indels():
    out = run_tool("left_align_indels", "leftAlignIndels")
    assert_bam(out["left_align_indels_bam"])
    assert_nonempty(out["left_align_indels_bam_bai"])
    assert _count(out["left_align_indels_bam"]) == _count(SMALL)


@pytest.mark.tier1
@needs_samtools
def test_split_n_cigar_reads():
    out = run_tool("split_n_cigar_reads", "splitNCigarReads")
    bam = out["split_n_cigar_bam"]
    assert_bam(bam)
    assert_nonempty(out["split_n_cigar_bam_bai"])
    # SplitNCigarReads removes every N operator from CIGARs.
    with_n = [ln for ln in host_samtools("view", bam).splitlines() if "N" in ln.split("\t")[5]]
    assert not with_n, f"{len(with_n)} reads still have N in the CIGAR"


@pytest.mark.tier1
@needs_samtools
def test_bqsr_workflow():
    out = run_tool("bqsr", None, workflow=True)
    assert_bam(out["bqsr_bam"])
    pg = host_samtools("view", "-H", out["bqsr_bam"])
    assert "ApplyBQSR" in pg
    assert _count(out["bqsr_bam"]) > 0


@pytest.mark.tier1
def test_bam_to_bigwig():
    out = run_tool("bam_to_bigwig", "bamToBigwig")
    assert_nonempty(out["outfile"])
    with open(out["outfile"], "rb") as fh:
        assert fh.read(4) == bytes.fromhex("26fc8f88"), "not a bigWig file (bad magic)"
