"""Structural-variant and copy-number callers, merging, annotation and SV filters."""

import csv
import gzip

import pytest

from helpers import (NORMAL_SAMPLE, TUMOR_SAMPLE, assert_nonempty, assert_tsv_columns, assert_vcf,
                     count_vcf_records, info_field, known_bug, new_bug, run_tool, vcf_samples)
from run_task import TEST_INPUTS

SV = TEST_INPUTS / "sv"
SMOOVE_LIKE = SV / "smoove_like.vcf.gz"
CNVNATOR_LIKE = SV / "cnvnator_like.vcf.gz"
CNVNATOR_LIKE = SV / "cnvnator_like.vcf.gz"


def _ids(records):
    return [r[2] for r in records]


# ---------------------------------------------------------------- callers

@pytest.mark.tier1
@pytest.mark.slow
def test_manta_somatic():
    # Manta's mergeLocusGraph step reserves 4 GB of its own.
    out = run_tool("manta_somatic", "mantaSomatic", min_memory_gb=6)
    for key in ("all_candidates", "small_candidates"):
        assert_vcf(out[key])
        assert_nonempty(out[key + "_tbi"])
    assert out.get("somatic_variants"), "tumor/normal run produced no somaticSV.vcf.gz"
    header, _ = assert_vcf(out["somatic_variants"])
    assert set(vcf_samples(out["somatic_variants"])) == {TUMOR_SAMPLE, NORMAL_SAMPLE}
    assert out.get("tumor_only_variants") is None


@pytest.mark.tier1
@pytest.mark.slow
@new_bug("smoove.wdl:6 takes the BAMs without their indexes, so svtyper's genotyping step fails with "
         "\"fetch called on bamfile without index\"")
def test_smoove():
    out = run_tool("smoove", "smoove")
    assert_vcf(out["output_vcf"])
    assert_nonempty(out["output_vcf_csi"])
    assert set(vcf_samples(out["output_vcf"])) == {TUMOR_SAMPLE, NORMAL_SAMPLE}


@pytest.mark.tier1
@pytest.mark.slow
@new_bug("smoove.wdl:32 emits `--exclude` without `~{exclude_regions}`, so smoove gets a flag "
         "with no value and setting exclude_regions breaks the call")
def test_smoove_exclude_regions():
    # With the bug, smoove rejects the bare flag at argument parsing, so this fails in seconds.
    out = run_tool("smoove", "smoove", exclude_regions=str(TEST_INPUTS / "intervals/tp53.bed"))
    assert_vcf(out["output_vcf"])
    assert set(vcf_samples(out["output_vcf"])) == {TUMOR_SAMPLE, NORMAL_SAMPLE}


@pytest.mark.tier1
def test_cnvnator():
    out = run_tool("cnvnator", "cnvnator")
    header, records = assert_vcf(out["vcf"])
    assert_nonempty(out["root_file"])
    assert_nonempty(out["cn_file"])
    assert all(r[0] == "chr17" for r in records)
    assert all(info_field(r, "SVTYPE") in ("DEL", "DUP") for r in records)


@pytest.mark.tier1
def test_cnvkit_batch():
    out = run_tool("cnvkit_batch", "cnvkitBatch")
    for key in ("tumor_antitarget_coverage", "tumor_target_coverage"):
        assert_nonempty(out[key])
    for key in ("tumor_bin_level_ratios", "tumor_segmented_ratios"):
        assert_tsv_columns(out[key], ["chromosome", "start", "end", "log2"])
        rows = list(csv.DictReader(open(out[key]), delimiter="\t"))
        assert rows and all(r["chromosome"] == "chr17" for r in rows)
        assert all(int(r["end"]) > int(r["start"]) for r in rows)


@pytest.mark.tier1
@new_bug("cnvkit_vcf_export.wdl:24,28 call /usr/bin/python, which mgibio/cnvkit:0.9.9 doesn't have, and "
         "line 27 passes a value to `-y`, which takes none")
def test_cnvkit_vcf_export():
    # The fixture has one loss, one neutral segment and one gain; only the changes are exported.
    out = run_tool("cnvkit_vcf_export", "cnvkitVcfExport")
    assert out["cnvkit_vcf"].endswith("cnvkit.vcf")
    _, records = assert_vcf(out["cnvkit_vcf"])
    assert [info_field(r, "SVTYPE") for r in records] == ["DEL", "DUP"]


# ---------------------------------------------------------------- annotation and merging

@pytest.mark.tier1
@new_bug("duphold.wdl:5 takes the BAM without its index, so duphold fails with \"could not open bam index\"")
def test_duphold():
    out = run_tool("duphold", "duphold")
    header, records = assert_vcf(out["annotated_sv_vcf"], min_records=1)
    assert len(records) == count_vcf_records(SMOOVE_LIKE)
    for tag in ("DHFFC", "DHBFC"):
        assert any(h.startswith(f"##FORMAT=<ID={tag}") for h in header), f"{tag} not added"
    assert all("DHFFC" in r[8].split(":") for r in records)


@pytest.mark.tier1
def test_survivor(tmp_path):
    plain = []  # SURVIVOR can't read gzipped VCFs
    for src in (SMOOVE_LIKE, CNVNATOR_LIKE):
        plain.append(tmp_path / src.stem)
        plain[-1].write_bytes(gzip.decompress(src.read_bytes()))
    out = run_tool("survivor", "survivor", vcfs=[str(p) for p in plain])
    _, records = assert_vcf(out["merged_vcf"], min_records=1)
    # The cnvnator-like calls repeat five of the six smoove-like calls at the same breakpoints.
    n_smoove = count_vcf_records(SMOOVE_LIKE)
    n_cnvnator = count_vcf_records(CNVNATOR_LIKE)
    assert n_smoove <= len(records) < n_smoove + n_cnvnator
    assert any(info_field(r, "SUPP") == "2" for r in records), "no call was merged across inputs"


@pytest.mark.tier1
@known_bug("bcftools_merge.wdl:25,27 renders `--force-samples true` and `--missing-to-ref false`; "
           "the booleans become input file names")
def test_bcftools_merge():
    out = run_tool("bcftools_merge", "bcftoolsMerge")
    _, records = assert_vcf(out["merged_sv_vcf"], min_records=1)
    # Both inputs use the same sample name; --force-samples keeps both columns.
    samples = vcf_samples(out["merged_sv_vcf"])
    assert len(samples) == 2, f"expected one sample from each input, got {samples}"


@pytest.mark.tier1
def test_annotsv():
    out = run_tool("annotsv", "annotsv")
    cols = assert_tsv_columns(out["sv_variants_tsv"], ["AnnotSV type", "SV chrom", "SV start"])
    rows = list(csv.DictReader(open(out["sv_variants_tsv"]), delimiter="\t"))
    assert rows, "AnnotSV wrote only a header"
    assert {r["AnnotSV type"] for r in rows} <= {"full", "split"}
    assert "full" in {r["AnnotSV type"] for r in rows}


@pytest.mark.tier1
def test_annotsv_filter():
    out = run_tool("annotsv_filter", "annotsvFilter")
    rows = list(csv.DictReader(open(out["filtered_tsv"]), delimiter="\t"))
    # Only the split, coding, rare DUP passes every rule.
    assert [r["ID"] for r in rows] == ["smoove_2"]


# ---------------------------------------------------------------- SV filters

@pytest.mark.tier1
def test_filter_sv_vcf_blocklist_bedpe():
    out = run_tool("filter_sv_vcf_blocklist_bedpe", "filterSvVcfBlocklistBedpe")
    _, records = assert_vcf(out["filtered_sv_vcf"], min_records=1)
    assert_nonempty(out["filtered_sv_vcf_tbi"])
    ids = _ids(records)
    assert "smoove_1" not in ids, "SV inside the blocklisted breakpoint pair was kept"
    assert sorted(ids) == ["smoove_2", "smoove_3", "smoove_4", "smoove_5", "smoove_6"]


@pytest.mark.tier1
def test_filter_sv_vcf_depth():
    out = run_tool("filter_sv_vcf_depth", "filterSvVcfDepth")
    _, records = assert_vcf(out["filtered_sv_vcf"])
    # natorRD 0.9 is inside [0.75, 1.25] and is the only call dropped.
    assert _ids(records) == ["CNVnator_del_1", "CNVnator_dup_2", "CNVnator_dup_4", "CNVnator_del_5"]


@pytest.mark.tier1
def test_filter_sv_vcf_read_support():
    out = run_tool("filter_sv_vcf_read_support", "filterSvVcfReadSupport")
    _, records = assert_vcf(out["filtered_sv_vcf"])
    assert _ids(records) == ["smoove_1", "smoove_3", "smoove_5"]


@pytest.mark.tier1
def test_filter_sv_vcf_size():
    out = run_tool("filter_sv_vcf_size", "filterSvVcfSize", sv_size=50000)
    _, records = assert_vcf(out["filtered_sv_vcf"])
    assert _ids(records) == ["smoove_5"]  # the only SV of at least 50 kb
