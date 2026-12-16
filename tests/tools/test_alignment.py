"""Read alignment and FASTQ preparation tools."""

import gzip
import itertools

import pytest

from helpers import assert_bam, assert_nonempty, host_samtools, known_bug, open_text, run_tool
from run_task import TEST_INPUTS

R1 = TEST_INPUTS / "bam/tumor_R1.fastq.gz"
R2 = TEST_INPUTS / "bam/tumor_R2.fastq.gz"
NAMESORTED = TEST_INPUTS / "bam/tumor_small.namesorted.bam"
N_READS = 2000

_COMP = str.maketrans("ACGTN", "TGCAN")


def _revcomp(seq):
    return seq.translate(_COMP)[::-1]


def _subsample(src, dest, n=N_READS):
    with gzip.open(src, "rt") as fin, gzip.open(dest, "wt") as fout:
        fout.writelines(itertools.islice(fin, 4 * n))
    return dest


def _fastq_records(path):
    with open_text(path) as fh:
        while True:
            block = list(itertools.islice(fh, 4))
            if len(block) < 4:
                return
            yield block[0].split()[0][1:].removesuffix("/1").removesuffix("/2"), block[1].strip()


def _count_fastq(path):
    return sum(1 for _ in _fastq_records(path))


def _primary_count(bam):
    return int(host_samtools("view", "-c", "-F", "0x900", bam).strip())


@pytest.mark.tier1
def test_sequence_align_and_tag_bam_mode():
    out = run_tool("sequence_align_and_tag", "sequenceAlignAndTag")
    bam = out["aligned_bam"]
    assert_bam(bam)
    header = host_samtools("view", "-H", bam)
    assert "@RG\tID:rg1" in header
    unaligned = TEST_INPUTS / "bam/tumor_small.unaligned.bam"
    assert _primary_count(bam) == int(host_samtools("view", "-c", "-F", "0x900", unaligned).strip())
    mapped = int(host_samtools("view", "-c", "-F", "0x904", bam).strip())
    assert mapped > 0.5 * _primary_count(bam)


@pytest.mark.tier1
@known_bug("sequence_align_and_tag.wdl:70 flexbar is given `--reads $FASTQ2 --reads2 $FASTQ2`; "
           "R1 is dropped and R2 is aligned as both mates")
def test_sequence_align_and_tag_fastq_trimming(tmp_path):
    fq1 = _subsample(R1, tmp_path / "sub_R1.fastq.gz")
    fq2 = _subsample(R2, tmp_path / "sub_R2.fastq.gz")
    r1_prefix = {name: seq[:20] for name, seq in _fastq_records(fq1)}
    out = run_tool(
        "sequence_align_and_tag", "sequenceAlignAndTag", name="sequence_align_and_tag_trim",
        unaligned={"sequence": {"fastq1": str(fq1), "fastq2": str(fq2)},
                   "readgroup": "@RG\\tID:rg1\\tSM:tumor\\tLB:lib1\\tPL:Illumina"},
        trimming={"adapters": str(TEST_INPUTS / "misc/adapters.fa"), "min_overlap": 7},
    )
    bam = out["aligned_bam"]
    assert_bam(bam)
    total = matches = 0
    for line in host_samtools("view", "-f", "64", "-F", "0x900", bam).splitlines():
        f = line.split("\t")
        name, flag, seq = f[0], int(f[1]), f[9]
        if name not in r1_prefix:
            continue
        if flag & 16:
            seq = _revcomp(seq)
        total += 1
        matches += seq.startswith(r1_prefix[name])
    assert total > 0, "no first-of-pair reads with names from the R1 input"
    assert matches >= 0.9 * total, f"only {matches}/{total} first-of-pair reads carry the R1 sequence"


@pytest.mark.tier1
def test_hisat2_align():
    out = run_tool("hisat2_align", "hisat2Align")
    bam = out["aligned_bam"]
    assert_bam(bam)
    header = host_samtools("view", "-H", bam)
    assert "ID:rna" in header and "SM:rna" in header
    # RNA reads should produce some spliced alignments.
    spliced = [ln for ln in host_samtools("view", "-F", "4", bam).splitlines()[:200000]
               if "N" in ln.split("\t")[5]]
    assert spliced, "no spliced (N in CIGAR) alignments"


@pytest.mark.tier1
def test_trim_fastq():
    out = run_tool("trim_fastq", "trimFastq")
    n1, n2 = _count_fastq(out["fastq1"]), _count_fastq(out["fastq2"])
    assert n1 > 0 and n1 == n2, f"mate counts differ: {n1} vs {n2}"
    assert n1 <= _count_fastq(R1)
    lengths = [len(s) for _, s in itertools.islice(_fastq_records(out["fastq1"]), 5000)]
    assert min(lengths) >= 25  # min_readlength


@pytest.mark.tier1
def test_bam_to_fastq():
    out = run_tool("bam_to_fastq", "bamToFastq")
    n1, n2 = _count_fastq(out["fastq1"]), _count_fastq(out["fastq2"])
    assert n1 > 0 and n1 == n2
    expected_pairs = int(host_samtools("view", "-c", "-f", "64", "-F", "0x900", NAMESORTED).strip())
    assert n1 == expected_pairs


@pytest.mark.tier1
def test_sequence_to_fastq():
    out = run_tool("sequence_to_fastq", "sequenceToFastq")
    assert_nonempty(out["read1_fastq"])
    n1, n2 = _count_fastq(out["read1_fastq"]), _count_fastq(out["read2_fastq"])
    assert n1 > 0 and n1 == n2
    names1 = [n for n, _ in itertools.islice(_fastq_records(out["read1_fastq"]), 100)]
    names2 = [n for n, _ in itertools.islice(_fastq_records(out["read2_fastq"]), 100)]
    assert names1 == names2, "mates are out of order"
