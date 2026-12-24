"""QC tools: samtools/Picard metrics, contamination, concordance, FastQC and the FDA tables."""

import zipfile
from pathlib import Path

import pytest

from helpers import (assert_nonempty, assert_tsv_columns, first_lines, host_samtools, open_text,
                     run_tool)
from run_task import TEST_INPUTS, TaskFailed

SMALL = TEST_INPUTS / "bam/tumor_small.bam"
RNA_R1 = TEST_INPUTS / "rna/rna_small_R1.fastq.gz"

# Results shared between tests in this module (the FDA table chain).
_CACHE = {}


def _cached(key, fn):
    """Run fn once per session. A failure is re-raised for the owning test and
    turned into a skip for tests that only consume the result."""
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


def _picard_table(path):
    """Return (header, first_data_row) of the ## METRICS CLASS block of a Picard file."""
    with open_text(path) as fh:
        lines = fh.read().splitlines()
    for i, line in enumerate(lines):
        if line.startswith("## METRICS CLASS"):
            header = lines[i + 1].split("\t")
            row = lines[i + 2].split("\t")
            return header, row
    raise AssertionError(f"{path}: no '## METRICS CLASS' block")


@pytest.mark.tier1
def test_samtools_flagstat():
    out = run_tool("samtools_flagstat", "samtoolsFlagstat")
    lines = first_lines(out["flagstats"], 20)
    total = int(lines[0].split()[0])
    expected = int(host_samtools("view", "-c", SMALL).strip())
    assert total == expected
    assert any("properly paired" in ln for ln in lines)


@pytest.mark.tier1
def test_collect_alignment_summary_metrics():
    out = run_tool("collect_alignment_summary_metrics", "collectAlignmentSummaryMetrics")
    header, row = _picard_table(out["alignment_summary_metrics"])
    assert "TOTAL_READS" in header and "PF_READS_ALIGNED" in header
    assert int(row[header.index("TOTAL_READS")]) > 0


@pytest.mark.tier1
def test_collect_gc_bias_metrics():
    out = run_tool("collect_gc_bias_metrics", "collectGcBiasMetrics")
    for key in ("gc_bias_metrics", "gc_bias_metrics_chart", "gc_bias_metrics_summary"):
        assert_nonempty(out[key])
    header, _ = _picard_table(out["gc_bias_metrics"])
    assert "GC" in header and "NORMALIZED_COVERAGE" in header
    with open(out["gc_bias_metrics_chart"], "rb") as fh:
        assert fh.read(4) == b"%PDF"


@pytest.mark.tier1
def test_collect_hs_metrics():
    out = run_tool("collect_hs_metrics", "collectHsMetrics")
    header, row = _picard_table(out["hs_metrics"])
    assert "MEAN_TARGET_COVERAGE" in header
    assert float(row[header.index("MEAN_TARGET_COVERAGE")]) > 0


@pytest.mark.tier1
def test_collect_insert_size_metrics():
    out = run_tool("collect_insert_size_metrics", "collectInsertSizeMetrics")
    header, row = _picard_table(out["insert_size_metrics"])
    median = float(row[header.index("MEDIAN_INSERT_SIZE")])
    assert 50 < median < 1000, f"implausible median insert size {median}"
    with open(out["insert_size_histogram"], "rb") as fh:
        assert fh.read(4) == b"%PDF"


@pytest.mark.tier1
def test_collect_wgs_metrics():
    out = run_tool("collect_wgs_metrics", "collectWgsMetrics")
    header, row = _picard_table(out["wgs_metrics"])
    assert "MEAN_COVERAGE" in header
    assert float(row[header.index("MEAN_COVERAGE")]) > 0


@pytest.mark.tier1
def test_verify_bam_id():
    out = run_tool("verify_bam_id", "verifyBamId")
    cols = assert_tsv_columns(out["verify_bam_id_metrics"], ["FREEMIX"], comment=None)
    lines = first_lines(out["verify_bam_id_metrics"], 3)
    assert len(lines) >= 2
    freemix = float(lines[1].split("\t")[cols.index("FREEMIX")])
    assert 0.0 <= freemix <= 1.0


@pytest.mark.tier1
def test_freemix():
    out = run_tool("freemix", "freemix")
    assert out["out"], "freemix produced no contamination.txt"
    assert Path(out["out"]).read_text().strip() == "0.01234"


@pytest.mark.tier1
def test_concordance():
    out = run_tool("concordance", "concordance")
    cols = assert_tsv_columns(out["somalier_pairs"], ["relatedness"], comment=None)
    assert any(c.lstrip("#") == "sample_a" for c in cols)
    pair = first_lines(out["somalier_pairs"], 2)[1].split("\t")
    # Tumor and normal come from the same individual, so no site is homozygous for different
    # alleles. Relatedness is no use here: HCC1395 has lost heterozygosity across this region,
    # so the tumor has no het sites and somalier reports 0.
    assert int(pair[cols.index("n")]) >= 100
    assert int(pair[cols.index("ibs0")]) == 0
    assert float(pair[cols.index("hom_concordance")]) > 0.8
    assert_nonempty(out["somalier_samples"])


# ---------------------------------------------------------------- FDA table chain

def _fastqc():
    return run_tool("fastqc", "fastqc", files=[str(RNA_R1)])


def _md5():
    return run_tool("md5sum", "md5sum", files=[str(RNA_R1)], output_name="rna")


def _unaligned():
    return run_tool("unaligned_seq_fda_stats", "unalignedSeqFdaStats", files=[str(RNA_R1)])


@pytest.mark.tier1
def test_fastqc():
    out = _own("fastqc", _fastqc)
    zips = out["fastqc_data"]
    assert len(zips) == 1
    with zipfile.ZipFile(zips[0]) as zf:
        name = [n for n in zf.namelist() if n.endswith("fastqc_data.txt")][0]
        data = zf.read(name).decode()
    assert "Filename\trna_small_R1.fastq.gz" in data
    total = int([ln for ln in data.splitlines() if ln.startswith("Total Sequences")][0].split("\t")[1])
    assert total > 0


@pytest.mark.tier1
def test_md5sum():
    import hashlib
    out = run_tool("md5sum", "md5sum")
    lines = Path(out["md5_file"]).read_text().splitlines()
    assert len(lines) == 2
    digest = hashlib.md5((TEST_INPUTS / "text/lines_a.txt").read_bytes()).hexdigest()
    assert lines[0].split()[0] == digest
    assert lines[0].split()[1].endswith("lines_a.txt")


@pytest.mark.tier1
def test_unaligned_seq_fda_stats():
    out = _own("unaligned", _unaligned)
    text = Path(out["unaligned_stats"]).read_text()
    assert "rna_small_R1.fastq.gz" in text
    assert "Median Basecall Quality Score" in text


@pytest.mark.tier1
def test_aligned_seq_fda_stats():
    out = run_tool("aligned_seq_fda_stats", "alignedSeqFdaStats")
    text = Path(out["aligned_stats"]).read_text()
    assert text.strip()
    assert "tumor_small.bam" in text


@pytest.mark.tier1
def test_generate_fda_tables():
    fq = _upstream("fastqc", _fastqc)
    md5 = _upstream("md5", _md5)
    un = _upstream("unaligned", _unaligned)
    out = run_tool("generate_fda_tables", "generateFdaTables",
                   fastqc_zips=fq["fastqc_data"], md5sum_file=md5["md5_file"],
                   unaligned_metrics=[un["unaligned_stats"]], sample_name="rna_test")
    rows = {ln.split(",")[0]: ln.split(",")[1:] for ln in Path(out["table"]).read_text().splitlines()}
    assert rows["File"] == ["rna_small_R1.fastq.gz"]
    assert rows["Sample Name"] == ["rna_test"]
    assert int(rows["Total Number of Reads"][0]) > 0
    assert len(rows["MD5 File Checksum"][0]) == 32
