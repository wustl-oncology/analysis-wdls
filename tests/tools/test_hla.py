"""HLA typing, allele extraction and consensus."""

import pytest

from helpers import missing_input, run_tool

NO_CHR6 = "the HLA test BAMs (test_inputs/hla) have no chr6 reads, so there is nothing to type"

EXPECTED_ALLELES = [
    "HLA-A*11:01", "HLA-A*29:02", "HLA-B*08:01", "HLA-B*45:01", "HLA-C*07:01", "HLA-C*06:02",
    "DQA1*05:01", "DQA1*05:01", "DQB1*02:01", "DQB1*03:02", "DRB1*03:01", "DRB1*04:03",
    "DPA1*01:03", "DPB1*04:01", "DPB1*02:01", "DRB3*01:01", "DRB4*01:03",
]


@pytest.mark.tier2
def test_optitype_dna():
    missing_input(NO_CHR6)


@pytest.mark.tier2
def test_phlat():
    missing_input(NO_CHR6)


@pytest.mark.tier2
def test_hlahd_dna():
    missing_input(NO_CHR6)


@pytest.mark.tier1
def test_extract_hla_alleles():
    out = run_tool("extract_hla_alleles", "extractHlaAlleles")
    lines = [ln.strip() for ln in open(out["allele_file"]) if ln.strip()]
    assert lines == EXPECTED_ALLELES
    assert [a.strip() for a in out["allele_string"] if a.strip()] == EXPECTED_ALLELES


@pytest.mark.tier1
def test_hla_consensus():
    out = run_tool("hla_consensus", "hlaConsensus")
    expected = {"HLA-A*02:01", "HLA-B*07:02", "HLA-C*07:02"}
    # consensus_calls.txt is one comma-separated line.
    alleles = {a.strip() for ln in open(out["consensus_alleles_file"]) for a in ln.split(",") if a.strip()}
    assert alleles == expected
    assert {a.strip() for s in out["consensus_alleles"] for a in s.split(",") if a.strip()} == expected
    assert out["hla_call_files"], "no files under hla_calls/"
