"""pVACtools neoantigen prediction helpers and the fusion callers."""

import csv

import pytest

from helpers import assert_vcf, missing_input, run_tool, vcf_positions
from run_task import TEST_INPUTS

NO_VEP = "no VEP cache in test_inputs, and pVACtools needs VEP-annotated input plus IEDB tools"
NO_STAR = "no STAR genome index or STAR-Fusion CTAT library in test_inputs"


@pytest.mark.tier2
def test_pvacseq():
    missing_input(NO_VEP)


@pytest.mark.tier2
def test_pvacfuse():
    missing_input(NO_VEP + "; also needs AGFusion output")


@pytest.mark.tier2
def test_pvacsplice():
    missing_input(NO_VEP)


@pytest.mark.tier2
def test_star_align_fusion():
    missing_input(NO_STAR)


@pytest.mark.tier2
def test_star_fusion_detect():
    missing_input(NO_STAR)


@pytest.mark.tier2
def test_agfusion():
    missing_input("no AGFusion (pyensembl) annotation database in test_inputs")


@pytest.mark.tier1
@pytest.mark.xdist_group("germline")
def test_pvacseq_combine_variants(germline):
    out = run_tool("pvacseq_combine_variants", "pvacseqCombineVariants",
                   germline_vcf=germline["vcf"], germline_vcf_tbi=germline["vcf_tbi"])
    _, records = assert_vcf(out["combined_vcf"], min_records=1)
    combined = {(r[0], int(r[1])) for r in records}
    somatic = set(vcf_positions(TEST_INPUTS / "vcf/annotated_filtered.vcf.gz"))
    assert somatic <= combined, "somatic variants lost in the combined VCF"
    assert set(vcf_positions(germline["vcf"])) <= combined


@pytest.mark.tier1
def test_pvacseq_aggregated_report_to_preferred_transcripts_list():
    out = run_tool("pvacseq_aggregated_report_to_preferred_transcripts_list",
                   "pvacseqAggregatedReportToPreferredTranscriptsList")
    with open(out["preferred_transcripts_tsv"]) as fh:
        rows = [r for r in csv.reader(fh, delimiter="\t") if r]
    header, body = rows[0], rows[1:]
    assert len(body) == 2, f"expected one row per variant, got {body}"
    assert body[0][:4] == ["chr17", "7675088", "C", "T"] and "ENST00000269305.9" in body[0]
    assert body[1][:2] == ["chr17", "2905426"] and "ENST00000254695.13" in body[1]
