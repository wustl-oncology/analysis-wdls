"""HLA typing, allele extraction and consensus."""

import pytest

from helpers import missing_input, run_tool

EXPECTED_ALLELES = [
    "HLA-A*11:01", "HLA-A*29:02", "HLA-B*08:01", "HLA-B*45:01", "HLA-C*07:01", "HLA-C*06:02",
    "DQA1*05:01", "DQA1*05:01", "DQB1*02:01", "DQB1*03:02", "DRB1*03:01", "DRB1*04:03",
    "DPA1*01:03", "DPB1*04:01", "DPB1*02:01", "DRB3*01:01", "DRB4*01:03",
]


# The typing tests use the tumor, which has two alleles of most genes. The normal cell line has lost a
# copy of 6p, so it has only one. The inputs are BAMs, which both scripts accept in place of a CRAM.

@pytest.mark.tier1
@pytest.mark.slow
def test_optitype_dna():
    out = run_tool("optitype_dna", "optitypeDna")
    header, *calls = [ln.rstrip("\n").split("\t") for ln in open(out["optitype_tsv"])]
    assert len(calls) == 1
    call = dict(zip(header, calls[0]))
    # The order of the two alleles of a gene has no meaning.
    assert {gene: sorted([call[gene + "1"], call[gene + "2"]]) for gene in "ABC"} == {
        "A": ["A*11:01", "A*29:02"],
        "B": ["B*08:01", "B*45:01"],
        "C": ["C*06:02", "C*07:01"],
    }
    assert float(call["Reads"]) > 100
    with open(out["optitype_plot"], "rb") as fh:
        assert fh.read(5) == b"%PDF-"


@pytest.mark.tier1
@pytest.mark.slow
def test_phlat():
    # bowtie2 takes about 4.4 GB, nearly all of it for the index in the image.
    out = run_tool("phlat", "phlat", min_memory_gb=6)
    header, *rows = [ln.split() for ln in open(out["phlat_summary"]) if ln.strip()]
    assert header == ["Locus", "Allele1", "Allele2", "LLtot", "pval1", "pval2"]
    assert {row[0]: sorted(row[1:3]) for row in rows} == {
        "HLA_A": ["A*11:01:01", "A*29:02:01"],
        "HLA_B": ["B*08:01:01", "B*45:01"],
        "HLA_C": ["C*06:02:01", "C*07:01:01"],
        "HLA_DQA1": ["DQA1*05:01:01", "DQA1*05:01:01"],
        "HLA_DQB1": ["DQB1*02:01:01", "DQB1*03:02:01"],
        "HLA_DRB1": ["DRB1*03:01:01", "DRB1*04:03:01"],
    }


@pytest.mark.tier2
def test_hlahd_dna():
    missing_input("no test yet: test_inputs/hla has the reads, but nothing runs HLA-HD on them")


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
