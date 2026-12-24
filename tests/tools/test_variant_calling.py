"""Somatic and germline small-variant callers, pindel, and read counting."""

import pytest

from helpers import (NORMAL_SAMPLE, TUMOR_SAMPLE, assert_nonempty, assert_vcf, count_vcf_records,
                     new_bug, open_text, run_tool, vcf_positions, vcf_samples)
from run_task import FIXTURES, TEST_INPUTS, TaskFailed

TP53_HOTSPOT = ("chr17", 7675088)  # PASS in every caller's filtered VCF in test_inputs/vcf
CONTAMINATION = str(FIXTURES / "contamination.txt")

# Tests here pass copy_input_files=True when the command `mv`s its inputs into the work dir,
# which fails on miniwdl's per-file bind mounts ("Device or resource busy").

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


# ---------------------------------------------------------------- somatic callers

@pytest.mark.tier1
def test_mutect():
    out = run_tool("mutect", "mutect")
    _, records = assert_vcf(out["vcf"], min_records=1)
    assert_nonempty(out["vcf_tbi"])
    assert set(vcf_samples(out["vcf"])) == {TUMOR_SAMPLE, NORMAL_SAMPLE}
    passing = [(r[0], int(r[1])) for r in records if r[6] == "PASS"]
    assert TP53_HOTSPOT in passing, f"TP53 hotspot not PASS; PASS sites: {passing[:10]}"


@pytest.mark.tier1
def test_strelka():
    out = run_tool("strelka", "strelka", copy_input_files=True)
    for key in ("snvs", "indels"):
        assert_vcf(out[key])
        assert_nonempty(out[key + "_tbi"])
    assert TP53_HOTSPOT in vcf_positions(out["snvs"])


@pytest.mark.tier1
def test_varscan_somatic():
    out = run_tool("varscan_somatic", "varscanSomatic")
    _, snvs = assert_vcf(out["snvs"], min_records=1)
    assert_vcf(out["indels"])
    assert TP53_HOTSPOT in [(r[0], int(r[1])) for r in snvs]
    # Every call is inside the TP53 ROI.
    assert all(7661778 - 1 <= int(r[1]) <= 7687538 + 1 for r in snvs)


@pytest.mark.tier1
def test_varscan_germline():
    out = run_tool("varscan_germline", "varscanGermline")
    _, records = assert_vcf(out["variants"], min_records=1)
    assert vcf_samples(out["variants"]) == [TUMOR_SAMPLE]


def _check_process_somatic(out):
    # The fixture is raw varscan_somatic output with 3 somatic and 4 germline calls. VarScan reads the
    # FORMAT fields by position, so a VCF that other tools have rewritten doesn't work here.
    expected = {"somatic": 3, "somatic_hc": 1, "germline": 4, "germline_hc": 4, "loh": 0, "loh_hc": 0}
    assert {key: len(assert_vcf(out[key])[1]) for key in expected} == expected
    assert TP53_HOTSPOT in vcf_positions(out["somatic_hc"])


@pytest.mark.tier1
def test_varscan_process_somatic():
    _check_process_somatic(run_tool("varscan_process_somatic", "varscanProcessSomatic",
                                    max_normal_freq=None, copy_input_files=True))


@pytest.mark.tier1
@new_bug("varscan_process_somatic.wdl:23 `--max-normal-freq {max_normal_freq}` is missing the `~`, "
         "so VarScan gets the literal text instead of the number and exits 1")
def test_varscan_process_somatic_max_normal_freq():
    _check_process_somatic(run_tool("varscan_process_somatic", "varscanProcessSomatic",
                                    name="varscan_process_somatic_mnf", max_normal_freq=0.05,
                                    copy_input_files=True))


# ---------------------------------------------------------------- pindel chain

def _pindel():
    return run_tool("pindel", "pindel", copy_input_files=True)


def _cat_out():
    pin = _upstream("pindel", _pindel)
    files = [pin[k] for k in ("deletions", "insertions", "tandems", "long_insertions", "inversions")]
    return run_tool("cat_out", "catOut", name="cat_out_pindel", pindel_outs=files)


def _cat_all():
    co = _upstream("cat_out", _cat_out)
    return run_tool("cat_all", "catAll", region_pindel_outs=[co["pindel_out"]])


@pytest.mark.tier1
def test_pindel():
    out = _own("pindel", _pindel)
    for key in ("deletions", "insertions", "tandems", "long_insertions", "inversions"):
        assert key in out and out[key]
    # Deletions must be reported in pindel's summary format (one ChrID line per event).
    text = open_text(out["deletions"]).read()
    for line in [ln for ln in text.splitlines() if "ChrID" in ln][:20]:
        assert "ChrID chr17" in line


@pytest.mark.tier1
def test_cat_out():
    out = run_tool("cat_out", "catOut")
    expected = (TEST_INPUTS / "text/lines_a.txt").read_text() + (TEST_INPUTS / "text/lines_b.txt").read_text()
    assert open(out["pindel_out"]).read() == expected


@pytest.mark.tier1
def test_cat_all():
    out = _own("cat_all", _cat_all)
    lines = open(out["all_region_pindel_head"]).read().splitlines()
    assert all("ChrID" in ln for ln in lines)


@pytest.mark.tier1
def test_pindel_somatic_filter():
    ca = _upstream("cat_all", _cat_all)
    if not open(ca["all_region_pindel_head"]).read().strip():
        pytest.skip("pindel found no events over TP53, nothing to filter")
    out = run_tool("pindel_somatic_filter", "pindelSomaticFilter",
                   pindel_output_summary=ca["all_region_pindel_head"])
    header, _ = assert_vcf(out["vcf"])
    assert any(h.startswith("##fileformat=VCF") for h in header)


# ---------------------------------------------------------------- GATK germline

def _assert_gvcf(path):
    header, records = assert_vcf(path, min_records=1)
    assert any("<NON_REF>" in r[4] for r in records), "no <NON_REF> blocks; not a GVCF"
    return header, records


@pytest.mark.tier1
@new_bug("gatk_haplotype_caller.wdl:43-46 the `-z` test is inverted and `$CONTAMINATION_FILE}` has a stray "
         "brace: without contamination_fraction the command gets a bare `--contamination` and GATK fails")
def test_gatk_haplotype_caller_default():
    out = run_tool("gatk_haplotype_caller", "gatkHaplotypeCaller", name="gatk_haplotype_caller_default",
                   copy_input_files=True)
    _assert_gvcf(out["gvcf"])


@pytest.mark.tier1
def test_gatk_haplotype_caller_gvcf():
    # contamination_fraction is passed only to avoid the bug above.
    out = run_tool("gatk_haplotype_caller", "gatkHaplotypeCaller", contamination_fraction=CONTAMINATION,
                   copy_input_files=True)
    header, records = _assert_gvcf(out["gvcf"])
    assert_nonempty(out["gvcf_tbi"])
    assert vcf_samples(out["gvcf"]) == [TUMOR_SAMPLE]
    assert any(h.startswith("##GVCFBlock10-20") for h in header), "requested GQ bands missing"
    assert all(7661778 - 1 <= int(r[1]) <= 7687538 for r in records)


@pytest.mark.tier1
def test_docm_gatk_haplotype_caller():
    out = run_tool("docm_gatk_haplotype_caller", "docmGatkHaplotypeCaller")
    _, records = assert_vcf(out["docm_raw_variants"])
    assert set(vcf_samples(out["docm_raw_variants"])) == {TUMOR_SAMPLE, NORMAL_SAMPLE}
    # Genotype-given-alleles calls are only made at the DoCM sites.
    docm = set(vcf_positions(TEST_INPUTS / "known/docm.vcf.gz"))
    assert all((r[0], int(r[1])) in docm for r in records)


@pytest.mark.tier1
def test_bam_readcount():
    out = run_tool("bam_readcount", "bamReadcount", copy_input_files=True)
    assert out["snv_bam_readcount_tsv"].endswith(f"test_{TUMOR_SAMPLE}_bam_readcount_snv.tsv")
    rows = [ln.split("\t") for ln in open(out["snv_bam_readcount_tsv"]).read().splitlines()]
    assert rows, "no SNV readcounts"
    sites = {(r[0], int(r[1])) for r in rows}
    assert TP53_HOTSPOT in sites
    assert all(int(r[3]) >= 0 for r in rows)  # depth column
    assert_nonempty(out["indel_bam_readcount_tsv"])


@pytest.mark.tier1
def test_read_backed_phasing(germline):
    if "phasing_error" in germline:
        pytest.fail(f"read_backed_phasing failed: {germline['phasing_error']}")
    header, records = assert_vcf(germline["phased_vcf"], min_records=1)
    assert len(records) == count_vcf_records(germline["vcf"])
    assert any(h.startswith("##FORMAT=<ID=HP") for h in header), "no HP (phasing) FORMAT field"
