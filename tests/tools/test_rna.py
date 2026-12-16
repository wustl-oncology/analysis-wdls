"""RNA-seq quantification, junctions, strandedness and expression annotation."""

import csv

import pytest

from helpers import (assert_nonempty, assert_tsv_columns, assert_vcf, count_vcf_records,
                     run_tool)
from run_task import TEST_INPUTS, TaskFailed

ANNOTATED = TEST_INPUTS / "vcf/annotated_filtered.vcf.gz"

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


def _rows(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _kallisto():
    return run_tool("kallisto", "kallisto")


@pytest.mark.tier1
def test_kallisto():
    out = _own("kallisto", _kallisto)
    assert_tsv_columns(out["expression_transcript_table"], ["target_id", "length", "est_counts", "tpm"])
    rows = _rows(out["expression_transcript_table"])
    assert rows
    assert sum(float(r["est_counts"]) for r in rows) > 0, "no reads pseudoaligned"
    assert abs(sum(float(r["tpm"]) for r in rows) - 1e6) < 1e3, "TPMs don't sum to one million"
    with open(out["expression_transcript_h5"], "rb") as fh:
        assert fh.read(8) == b"\x89HDF\r\n\x1a\n"
    assert "fusion_evidence" in out and out["fusion_evidence"]


@pytest.mark.tier1
def test_transcript_to_gene():
    ka = _upstream("kallisto", _kallisto)
    out = run_tool("transcript_to_gene", "transcriptToGene", transcript_table_h5=ka["expression_transcript_h5"])
    assert_nonempty(out["gene_abundance"])
    with open(out["gene_abundance"]) as fh:
        lines = fh.read().splitlines()
    assert len(lines) > 1, "gene table has no rows"
    lookup = (TEST_INPUTS / "annotation/transcriptToGene.tsv").read_text().splitlines()[1:]
    n_genes = len({ln.split("\t")[1] for ln in lookup if "\t" in ln})
    assert len(lines) - 1 <= n_genes, "more gene rows than genes in the lookup table"


@pytest.mark.tier1
def test_stringtie():
    out = run_tool("stringtie", "stringtie")
    with open(out["transcript_gtf"]) as fh:
        features = [ln.split("\t")[2] for ln in fh if ln.strip() and not ln.startswith("#")]
    assert "transcript" in features and "exon" in features
    assert_tsv_columns(out["gene_expression_tsv"], ["Gene ID", "TPM"])
    rows = _rows(out["gene_expression_tsv"])
    assert any(float(r["TPM"]) > 0 for r in rows), "no expressed genes"


@pytest.mark.tier1
def test_regtools_workflow():
    out = run_tool("regtools", None, workflow=True)
    assert_nonempty(out["output_splice_junction_tsv"])
    with open(out["output_splice_junction_tsv"]) as fh:
        lines = fh.read().splitlines()
    assert lines and all(len(ln.split("\t")) >= 6 for ln in lines[:20])
    if out.get("output_splice_variant_vcf"):
        assert_vcf(out["output_splice_variant_vcf"])


@pytest.mark.tier1
def test_strandedness_check():
    out = run_tool("strandedness_check", "strandednessCheck")
    text = open(out["strandedness_check"]).read()
    assert text.strip()
    assert "Data is likely" in text or "stranded" in text.lower()


@pytest.mark.tier1
def test_generate_qc_metrics():
    out = run_tool("generate_qc_metrics", "generateQcMetrics")
    lines = open(out["metrics"]).read().splitlines()
    i = next(i for i, ln in enumerate(lines) if ln.startswith("## METRICS CLASS"))
    header, row = lines[i + 1].split("\t"), lines[i + 2].split("\t")
    assert "PF_BASES" in header and "PCT_MRNA_BASES" in header
    assert int(row[header.index("PF_BASES")]) > 0


@pytest.mark.tier1
def test_vcf_expression_annotator():
    ka = _upstream("kallisto", _kallisto)
    out = run_tool("vcf_expression_annotator", "vcfExpressionAnnotator",
                   expression_file=ka["expression_transcript_table"])
    header, records = assert_vcf(out["annotated_expression_vcf"], min_records=1)
    assert len(records) == count_vcf_records(ANNOTATED)
    assert any(h.startswith("##FORMAT=<ID=TX") for h in header), "TX expression FORMAT field not added"
