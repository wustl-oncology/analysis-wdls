"""VEP and table/text annotation tools."""

import gzip

import pytest

from helpers import (TUMOR_SAMPLE, assert_gzip, assert_tsv_columns, assert_vcf, count_vcf_records,
                     known_bug, line_count, missing_input, open_text, run_tool, vcf_header_and_records)
from run_task import TEST_INPUTS

ANNOTATED = TEST_INPUTS / "vcf/annotated_filtered.vcf.gz"


@pytest.mark.tier2
@pytest.mark.slow
def test_vep():
    missing_input("VEP cache (cache_dir_zip) is not in test_inputs; a chr17-only cache is ~1 GB")


@pytest.mark.tier1
def test_add_vep_fields_to_table():
    out = run_tool("add_vep_fields_to_table", "addVepFieldsToTable")
    cols = assert_tsv_columns(out["annotated_variants_tsv"], ["Consequence", "SYMBOL", "Feature"])
    assert len(cols) > 3
    assert line_count(out["annotated_variants_tsv"]) > 1


@pytest.mark.tier1
def test_variants_to_table():
    out = run_tool("variants_to_table", "variantsToTable")
    cols = assert_tsv_columns(out["variants_tsv"], ["CHROM", "POS", "REF", "ALT", f"{TUMOR_SAMPLE}.GT"])
    assert "AF" in cols
    # VariantsToTable skips filtered records unless --show-filtered, so one row per PASS record.
    n_pass = sum(1 for r in vcf_header_and_records(ANNOTATED)[1] if r[6] in ("PASS", "."))
    assert line_count(out["variants_tsv"]) - 1 == n_pass


@pytest.mark.tier1
def test_vcf_readcount_annotator():
    out = run_tool("vcf_readcount_annotator", "vcfReadcountAnnotator")
    header, records = assert_vcf(out["annotated_bam_readcount_vcf"], min_records=1)
    assert len(records) == count_vcf_records(ANNOTATED)
    assert any(h.startswith("##FORMAT=<ID=AD") for h in header)


@pytest.mark.tier1
def test_bgzip():
    out = run_tool("bgzip", "bgzip")
    assert_gzip(out["bgzipped_file"])
    with gzip.open(out["bgzipped_file"], "rt") as fh:
        assert fh.read() == (TEST_INPUTS / "text/lines_a.txt").read_text()


@pytest.mark.tier1
@known_bug("add_string_at_line.wdl:21 awk is given no input file, so the output is empty")
def test_add_string_at_line():
    src = TEST_INPUTS / "text/table.tsv"
    out = run_tool("add_string_at_line", "addStringAtLine", output_name="table.with_line.tsv")
    with open_text(out["output_file"]) as fh:
        lines = fh.read().splitlines()
    assert len(lines) == line_count(src) + 1
    assert lines[0] == "# disclaimer line"  # line_number 1
    assert lines[1:] == src.read_text().splitlines()


@pytest.mark.tier1
@known_bug("add_string_at_line_bgzipped.wdl:22 bgzip writes to stdout with no redirect; output never written")
def test_add_string_at_line_bgzipped():
    src = TEST_INPUTS / "vcf/mutect_filtered.vcf.gz"
    out = run_tool("add_string_at_line_bgzipped", "addStringAtLineBgzipped",
                   output_name="mutect.with_line.vcf.gz")
    assert_gzip(out["output_file"])
    with open_text(out["output_file"]) as fh:
        lines = fh.read().splitlines()
    assert len(lines) == line_count(src) + 1
    assert lines[1] == "##disclaimer=test"  # line_number 2
