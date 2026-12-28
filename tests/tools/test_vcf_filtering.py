"""VCF filtering, merging, normalization and small VCF utilities."""

import gzip

import pytest

from helpers import (NORMAL_SAMPLE, TUMOR_SAMPLE, assert_nonempty, assert_vcf, count_vcf_records,
                     info_field, missing_input, run_tool, vcf_header_and_records,
                     vcf_positions, vcf_samples)
from run_task import FIXTURES, TEST_INPUTS

VCF = TEST_INPUTS / "vcf"
MUTECT_FULL = VCF / "mutect_full.vcf.gz"
MUTECT_FILTERED = VCF / "mutect_filtered.vcf.gz"
STRELKA_FILTERED = VCF / "strelka_filtered.vcf.gz"
VARSCAN_FILTERED = VCF / "varscan_filtered.vcf.gz"
ANNOTATED = VCF / "annotated_filtered.vcf.gz"
DOCM = TEST_INPUTS / "known/docm.vcf.gz"
TP53_HOTSPOT = ("chr17", 7675088)


def _filters(header):
    return {h.split("ID=")[1].split(",")[0] for h in header if h.startswith("##FILTER=<ID=")}


def _positions(records):
    return {(r[0], int(r[1])) for r in records}


def _sample_values(record, header, key):
    """FORMAT value of `key` for each sample of a record."""
    keys = record[8].split(":")
    if key not in keys:
        return []
    i = keys.index(key)
    return [s.split(":")[i] if i < len(s.split(":")) else "." for s in record[9:]]


def _assert_soft_filter(out_vcf, in_vcf):
    """A soft filter keeps every record and declares at least one new FILTER."""
    header, records = assert_vcf(out_vcf)
    in_header, in_records = vcf_header_and_records(in_vcf)
    assert len(records) == len(in_records), "soft filter dropped or added records"
    added = _filters(header) - _filters(in_header)
    assert added, "no new ##FILTER header was declared"
    return header, records, added


# ---------------------------------------------------------------- record filters

@pytest.mark.tier1
def test_filter_vcf_cle():
    # The CLE filter expects VEP/CombineVariants output (CSQ and set= in INFO).
    out = run_tool("filter_vcf_cle", "filterVcfCle", vcf=str(ANNOTATED))
    _, records = assert_vcf(out["cle_filtered_vcf"])
    _, in_records = vcf_header_and_records(ANNOTATED)
    snvs = [r for r in in_records if len(r[3]) == 1 and len(r[4].split(",")[0]) == 1]
    # Every SNV passes through; only non-coding indels may be dropped.
    assert _positions(snvs) <= _positions(records)
    assert len(records) <= len(in_records)


@pytest.mark.tier1
def test_filter_vcf_coding_variant():
    out = run_tool("filter_vcf_coding_variant", "filterVcfCodingVariant")
    _, records = assert_vcf(out["filtered_vcf"])
    assert len(records) <= count_vcf_records(ANNOTATED)
    for r in records:
        csq = info_field(r, "CSQ") or ""
        coding = ("missense_variant", "synonymous_variant", "stop_gained", "stop_lost", "start_lost",
                  "frameshift_variant", "inframe_insertion", "inframe_deletion", "coding_sequence_variant",
                  "stop_retained_variant", "incomplete_terminal_codon_variant", "protein_altering_variant",
                  "start_retained_variant")
        assert any(c in csq for c in coding), f"non-coding record kept at {r[0]}:{r[1]}"


@pytest.mark.tier1
def test_filter_vcf_custom_allele_freq():
    out = run_tool("filter_vcf_custom_allele_freq", "filterVcfCustomAlleleFreq")
    for key in ("step1_soft_filtered", "step2_header_processed", "step3_filter_vep_pass_processed",
                "step4_filter_vep_fail_processed"):
        assert_nonempty(out[key])
    header, records = assert_vcf(out["filtered_vcf"])
    assert len(records) == count_vcf_records(ANNOTATED)
    assert "gnomade_af_0.001" in _filters(header)
    for r in records:
        assert "filter_vep_pass" not in r[6] and "filter_vep_fail" not in r[6]


@pytest.mark.tier1
def test_filter_vcf_depth():
    out = run_tool("filter_vcf_depth", "filterVcfDepth")
    _, records, _ = _assert_soft_filter(out["depth_filtered_vcf"], MUTECT_FULL)
    for r in records:
        depths = [int(d) for d in _sample_values(r, None, "DP") if d not in (".", "")]
        if depths and min(depths) < 20 and r[6] == "PASS":
            pytest.fail(f"{r[0]}:{r[1]} has a sample DP {min(depths)} < 20 but is PASS")


@pytest.mark.tier1
def test_filter_vcf_docm():
    out = run_tool("filter_vcf_docm", "filterVcfDocm")
    header, records = assert_vcf(out["docm_filtered_variants"])
    assert "DOCM_ONLY" in _filters(header)
    # Only sites with > 5 tumor ALT reads and VAF > 1% survive (7674220 has 2 reads).
    assert _positions(records) == {("chr17", 7673802), ("chr17", 7675094)}
    assert all(r[6] == "DOCM_ONLY" for r in records)
    assert vcf_samples(out["docm_filtered_variants"]) == [NORMAL_SAMPLE, TUMOR_SAMPLE]


@pytest.mark.tier1
def test_filter_vcf_mapq0():
    out = run_tool("filter_vcf_mapq0", "filterVcfMapq0")
    header, records = assert_vcf(out["mapq0_filtered_vcf"])
    assert len(records) == count_vcf_records(MUTECT_FULL)


@pytest.mark.tier1
def test_filter_vcf_somatic_llr():
    out = run_tool("filter_vcf_somatic_llr", "filterVcfSomaticLlr")
    header, records = assert_vcf(out["somatic_llr_filtered_vcf"])
    assert len(records) == count_vcf_records(MUTECT_FULL)
    assert any(h.startswith("##INFO=<ID=SOMATIC_LLR") or "LLR" in h for h in header if h.startswith("##"))
    # The TP53 hotspot is a strong somatic call and must not be LLR-filtered.
    hotspot = [r for r in records if (r[0], int(r[1])) == TP53_HOTSPOT]
    assert hotspot and "LLR" not in hotspot[0][6].upper()


@pytest.mark.tier1
def test_fp_filter():
    out = run_tool("fp_filter", "fpFilter")
    header, records = assert_vcf(out["filtered_vcf"])
    assert len(records) == count_vcf_records(MUTECT_FULL)
    assert _filters(header), "fpfilter declared no FILTER values"


@pytest.mark.tier1
def test_fp_filter_max_var_mm_qualsum():
    # fpfilter.pl really does spell this one option with underscores. Its default is 100, so use
    # another value to show that the option gets through.
    out = run_tool("fp_filter", "fpFilter", name="fp_filter_max_var_mm_qualsum", max_var_mm_qualsum=50)
    header, records = assert_vcf(out["filtered_vcf"])
    assert len(records) == count_vcf_records(MUTECT_FULL)
    assert "MMQS50" in _filters(header)


@pytest.mark.tier1
def test_single_sample_docm_filter():
    out = run_tool("single_sample_docm_filter", "singleSampleDocmFilter")
    _, records = assert_vcf(out["docm_filter_out"])
    src = FIXTURES / "docm_raw_single.vcf"
    assert _positions(records) <= set(vcf_positions(src))
    assert vcf_samples(out["docm_filter_out"]) == [TUMOR_SAMPLE]


@pytest.mark.tier1
def test_set_filter_status():
    out = run_tool("set_filter_status", "setFilterStatus")
    header, records = assert_vcf(out["merged_vcf"])
    assert len(records) == count_vcf_records(MUTECT_FULL)
    passing = {(r[0], int(r[1])) for r in records if r[6] == "PASS"}
    # Records outside the mask (the filtered VCF) get the processSomatic filter.
    assert passing <= set(vcf_positions(MUTECT_FILTERED))
    assert any(r[6] != "PASS" and "processSomatic" in r[6] for r in records)


@pytest.mark.tier1
def test_select_variants():
    out = run_tool("select_variants", "selectVariants")
    _, records = assert_vcf(out["filtered_vcf"], min_records=1)
    assert_nonempty(out["filtered_vcf_tbi"])
    assert all(r[6] in ("PASS", ".") for r in records)
    assert len(records) == sum(1 for r in vcf_header_and_records(MUTECT_FULL)[1] if r[6] == "PASS")


# ---------------------------------------------------------------- combining

def _check_combined(out, inputs):
    header, records = assert_vcf(out["combined_vcf"], min_records=1)
    assert_nonempty(out["combined_vcf_tbi"])
    union = set()
    for path in inputs:
        union |= set(vcf_positions(path))
    got = _positions(records)
    assert got == union, f"missing {sorted(union - got)[:5]}, extra {sorted(got - union)[:5]}"
    assert all(info_field(r, "set") for r in records), "CombineVariants set= annotation missing"
    return records


@pytest.mark.tier1
def test_combine_variants():
    records = _check_combined(run_tool("combine_variants", "combineVariants"),
                              [MUTECT_FILTERED, STRELKA_FILTERED, VARSCAN_FILTERED])
    hotspot = [r for r in records if (r[0], int(r[1])) == TP53_HOTSPOT][0]
    assert info_field(hotspot, "set") == "Intersection"


@pytest.mark.tier1
def test_combine_variants_wgs():
    _check_combined(run_tool("combine_variants_wgs", "combineVariantsWgs"),
                    [MUTECT_FILTERED, STRELKA_FILTERED, VARSCAN_FILTERED])


@pytest.mark.tier1
def test_germline_combine_variants():
    _check_combined(run_tool("germline_combine_variants", "germlineCombineVariants"),
                    [VARSCAN_FILTERED, DOCM])


@pytest.mark.tier1
def test_docm_add_variants():
    out = run_tool("docm_add_variants", "docmAddVariants")
    _, records = assert_vcf(out["merged_vcf"], min_records=1)
    assert_nonempty(out["merged_vcf_tbi"])
    got = _positions(records)
    assert set(vcf_positions(MUTECT_FILTERED)) <= got
    assert set(vcf_positions(DOCM)) <= got
    # --setKey null: no set= annotation is added.
    assert not any(info_field(r, "set") for r in records)


@pytest.mark.tier1
def test_merge_vcf():
    out = run_tool("merge_vcf", "mergeVcf")
    _, records = assert_vcf(out["merged_vcf"], min_records=1)
    assert _positions(records) == set(vcf_positions(MUTECT_FILTERED)) | set(vcf_positions(STRELKA_FILTERED))
    positions = [int(r[1]) for r in records]
    assert positions == sorted(positions)


@pytest.mark.tier1
def test_picard_merge_vcfs():
    out = run_tool("picard_merge_vcfs", "picardMergeVcfs")
    _, records = assert_vcf(out["merged_vcf"], min_records=1)
    assert_nonempty(out["merged_vcf_tbi"])
    assert len(records) == count_vcf_records(MUTECT_FILTERED) + count_vcf_records(VARSCAN_FILTERED)


# ---------------------------------------------------------------- normalization and utilities

@pytest.mark.tier1
def test_normalize_variants():
    out = run_tool("normalize_variants", "normalizeVariants")
    _, records = assert_vcf(out["normalized_vcf"], min_records=1)
    assert_nonempty(out["normalized_vcf_tbi"])
    assert len(records) == count_vcf_records(MUTECT_FILTERED)


@pytest.mark.tier1
def test_vt_decompose():
    out = run_tool("vt_decompose", "vtDecompose")
    _, records = assert_vcf(out["decomposed_vcf"], min_records=1)
    _, before = vcf_header_and_records(TEST_INPUTS / "known/mills.vcf.gz")
    assert any("," in r[4] for r in before), "the input needs multi-allelic records"
    assert all("," not in r[4] for r in records), "multi-allelic record survived decomposition"
    assert len(records) == sum(len(r[4].split(",")) for r in before)


@pytest.mark.tier1
def test_sort_vcf():
    out = run_tool("sort_vcf", "sortVcf")
    _, records = assert_vcf(out["sorted_vcf"], min_records=1)
    positions = [int(r[1]) for r in records]
    assert positions == sorted(positions)
    assert len(records) == count_vcf_records(MUTECT_FILTERED)


@pytest.mark.tier1
def test_index_vcf():
    out = run_tool("index_vcf", "indexVcf")
    assert out["indexed_vcf"].endswith("mutect_filtered.vcf.gz")
    assert_vcf(out["indexed_vcf"], min_records=1)
    with open(out["indexed_vcf_tbi"], "rb") as fh:
        assert gzip.decompress(fh.read())[:4] == b"TBI\x01"


@pytest.mark.tier1
def test_vcf_sanitize(tmp_path):
    """The fixture has the FORMAT tags with underscores of older Mutect2 versions, and bad REF bases."""
    src = FIXTURES / "mutect_old_tags.vcf"
    gz = tmp_path / "mutect_old_tags.vcf.gz"  # the pipelines pass a gzipped VCF
    gz.write_bytes(gzip.compress(src.read_bytes()))
    out = run_tool("vcf_sanitize", "vcfSanitize", vcf=str(gz))
    assert out["sanitized_vcf"].endswith("mutect_old_tags.sanitized.vcf.gz")
    header, records = assert_vcf(out["sanitized_vcf"], min_records=1)
    assert_nonempty(out["sanitized_vcf_tbi"])
    assert [int(r[1]) for r in records] == [7675000, 7675088, 7675150], "only REFs of A, C, G, T or N stay"
    assert {r[8] for r in records} == {"GT:AD:ALTF1R2:ALTF2R1:REFF1R2:REFF2R1"}
    for tag in ("ALTF1R2", "ALTF2R1", "REFF1R2", "REFF2R1"):
        assert any(h.startswith(f"##FORMAT=<ID={tag},") for h in header), f"no header line for {tag}"


@pytest.mark.tier1
def test_add_strelka_gt():
    out = run_tool("add_strelka_gt", "addStrelkaGt")
    header, records = assert_vcf(out["processed_vcf"], min_records=1)
    assert any(h.startswith("##FORMAT=<ID=GT") for h in header)
    # Records whose Strelka genotype can't be mapped to REF/ALT are dropped by design (with a warning).
    n_in = count_vcf_records(VCF / "strelka_full.vcf.gz")
    assert 0.8 * n_in <= len(records) <= n_in
    assert all(r[8].split(":")[0] == "GT" for r in records)


@pytest.mark.tier1
def test_remove_end_tags():
    out = run_tool("remove_end_tags", "removeEndTags")
    _, before = vcf_header_and_records(TEST_INPUTS / "sv/smoove_like.vcf.gz")
    assert before and all(info_field(r, "END") for r in before), "every input record needs an END"
    _, records = assert_vcf(out["processed_vcf"], min_records=1)
    assert len(records) == len(before)
    assert not any(info_field(r, "END") for r in records)
    assert all(info_field(r, "SVLEN") for r in records), "other INFO fields must stay"


@pytest.mark.tier1
def test_replace_vcf_sample_name():
    out = run_tool("replace_vcf_sample_name", "replaceVcfSampleName")
    assert out["renamed_vcf"].endswith("renamed.mutect_filtered.vcf.gz")
    samples = vcf_samples(out["renamed_vcf"])
    assert "TUMOR" in samples and TUMOR_SAMPLE not in samples
    assert NORMAL_SAMPLE in samples
    assert count_vcf_records(out["renamed_vcf"]) == count_vcf_records(MUTECT_FILTERED)


@pytest.mark.tier1
def test_annotate_known_variants():
    out = run_tool("annotate_known_variants", "annotateKnownVariants")
    header, records = assert_vcf(out["validated_annotated_vcf"], min_records=1)
    assert_nonempty(out["validated_annotated_vcf_tbi"])
    assert any(h.startswith("##INFO=<ID=VALIDATED") for h in header)
    # Every call is in the known-variants VCF too, but the task must ignore known variants that aren't PASS.
    known = {(r[0], int(r[1]), r[3], r[4]) for r in vcf_header_and_records(ANNOTATED)[1] if r[6] == "PASS"}
    flagged = {(r[0], int(r[1]), r[3], r[4]) for r in records if "VALIDATED" in r[7].split(";")}
    sites = {(r[0], int(r[1]), r[3], r[4]) for r in records}
    assert flagged == sites & known
    assert flagged and flagged != sites, "the inputs need known and unknown calls"


@pytest.mark.tier1
def test_intersect_known_variants():
    missing_input("intersect_known_variants.wdl is not referenced by any pipeline in definitions/")
