#!/usr/bin/env python3
"""Build the test data in test_inputs/ from real pipeline inputs and results.

    REF=... RES=... RNA=... python3 tests/data/build_inputs.py [--dry-run] [--out DIR]

Only missing files are built. To rebuild a file, delete it and run this again. Everything that the
missing files need (inputs, tools, Docker) is checked before anything is built, and inputs that they
don't need can be left unset. --dry-run stops after the checks.

Inputs (environment variables; they are only read, never written):
  REF  reference annotation bundle (a folder), see
       https://github.com/genome/analysis-workflows/wiki/Gathering-input-files
  RES  results folder of a completed somatic pipeline run
  RNA  aligned RNA-seq BAM, with its index

Also needs samtools (1.17 or later), bcftools, tabix and bgzip, from PATH or from $SAMTOOLS, $BCFTOOLS,
$TABIX and $BGZIP, and Docker for the aligner indexes and HLA typing. Python 3.9 or later, standard
library only.

The data covers chr17:1-8,500,000, written as a contig "chr17" of that length. Coordinates don't
change, so real data can be clipped without being realigned.
"""
import argparse, glob, gzip, json, os, re, shutil, signal, subprocess, sys, tempfile, time
from collections import namedtuple

from bundle import data_files, sha256

HERE = os.path.dirname(os.path.abspath(__file__))
CHR, END = "chr17", 8_500_000
CHR_LEN = 83_257_441              # length of the whole contig in GRCh38
WINDOW = f"{CHR}:1-{END}"
HLA_WINDOW = "chr6:28000000-34000000"
TP53_WINDOW = (7_400_000, 7_950_000)  # around TP53 (chr17:7,661,778-7,687,538); 0-based start
TUMOR, NORMAL = "H_NJ-HCC1395-HCC1395", "H_NJ-HCC1395-HCC1395_BL"  # sample names in RES
MAX_READS = 1_500_000             # per DNA sample, after clipping
SMALL_READS = 200_000             # tumor_small and normal_small
RNA_MAX_READS = 400_000
RNA_SMALL_PAIRS = 50_000          # all ~195k pairs made every RNA test about 4x slower
MIN_FREE = 2_000_000_000          # bytes of disk space

VCF_CONTIG = f"##contig=<ID={CHR},length={END},assembly=GRCh38>\n"
TOOLS = {t: os.environ.get(t.upper()) or t for t in ("samtools", "bcftools", "tabix", "bgzip")}
SAMTOOLS, BCFTOOLS, TABIX, BGZIP = TOOLS.values()
THREADS = str(min(4, os.cpu_count() or 1) - 1)  # samtools counts the extra ones
VARS = {
    "REF": "a reference annotation bundle (folder)",
    "RES": "the results of a completed somatic pipeline run (folder)",
    "RNA": "an aligned RNA-seq BAM",
}


class Failure(Exception):
    pass


# ------------------------------------------------------------------ running commands
def tail(text):
    if isinstance(text, bytes):
        text = text.decode(errors="replace")
    return "\n".join("    " + line for line in text.strip().splitlines()[-15:])


def run(*cmd):
    """Run a command and return its stdout as text."""
    r = subprocess.run(cmd, stdin=subprocess.DEVNULL, capture_output=True, text=True, errors="replace")
    if r.returncode:
        raise Failure(f"{' '.join(cmd)}\n  failed with exit code {r.returncode}:\n{tail(r.stderr or r.stdout)}")
    return r.stdout


def samtools(command, *args):
    return run(SAMTOOLS, command, "--no-PG", "-@", THREADS, *args)


def write_through(sink_cmd, write):
    """Start sink_cmd, call write(its stdin), and check that it worked."""
    with tempfile.TemporaryFile() as err:
        sink = subprocess.Popen(sink_cmd, stdin=subprocess.PIPE, stdout=subprocess.DEVNULL, stderr=err)
        try:
            write(sink.stdin, err)
            sink.stdin.close()
            code = sink.wait()
        except BrokenPipeError:  # the sink stopped early, so its own message is the useful one
            code = sink.wait() or 1
        except BaseException:
            sink.kill()
            raise
        if code:
            err.seek(0)
            raise Failure(f"{' '.join(sink_cmd)}\n  failed with exit code {code}:\n{tail(err.read())}")


def docker(image, command, indir, outdir):
    """Run a shell command in an image, with indir (read-only) at /in and outdir at /out."""
    name = f"build_inputs_{os.getpid()}"
    try:
        run("docker", "run", "--rm", "--name", name, "--platform", "linux/amd64", "--memory", "6g",
            "-u", f"{os.getuid()}:{os.getgid()}", "-v", f"{indir}:/in:ro", "-v", f"{outdir}:/out",
            "--entrypoint", "/bin/bash", image, "-c", command)
    except BaseException:  # for example Ctrl-C: the container doesn't stop by itself
        subprocess.run(["docker", "kill", name], capture_output=True)
        raise


# ------------------------------------------------------------------ clipping to the window
# Each function below makes the outputs of one step. `o`, `d` and `x` are lists of paths: the outputs
# to write (in a scratch folder), the files in test_inputs/ that it reads, and the external inputs.
def read(path):
    opener = gzip.open if path.endswith(".gz") else open
    return opener(path, "rt", encoding="utf-8", newline="\n")  # keeps Windows line endings as they are


def write(path, lines):
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.writelines(lines)


def note(text):
    print(f"           note: {text}", flush=True)


def sq_line(mini_dict):
    return next(line for line in read(mini_dict) if line.startswith("@SQ"))


def copy(o, d, x):
    shutil.copyfile((x or d)[0], o[0])


def text(*lines):
    return lambda o, d, x: write(o[0], [line + "\n" for line in lines])


def rows(chrom, end, header=False):
    """Keep the rows on CHR whose column `end` is in the window, and line 1 if header is true."""
    def build(o, d, x):
        with read(x[0]) as fh:
            kept = []
            for i, line in enumerate(fh):
                f = line.rstrip("\n").split("\t")
                if (header and i == 0) or (f[chrom - 1] == CHR and int(f[end - 1]) <= END):
                    kept.append(line)
        write(o[0], kept)
    return build


def interval_list(o, d, x):
    with read(x[0]) as fh:
        lines = list(fh)
    kept = (line.split("\t") for line in lines if not line.startswith("@"))
    write(o[0], [line for line in lines if line.startswith("@HD")] + [sq_line(d[0])]
          + ["\t".join(f) for f in kept if f[0] == CHR and int(f[2]) <= END])


def vcf(keep_info=None):
    """Clip a VCF. keep_info: a pattern for the INFO fields to keep (default: all)."""
    keep = re.compile(keep_info or "").fullmatch if keep_info else lambda key: True

    def build(o, d, x):
        header = []
        for line in run(BCFTOOLS, "view", "--no-version", "-h", x[0]).splitlines(keepends=True):
            info = re.match(r"##INFO=<ID=([^,]+)", line)
            if line.startswith("##contig=") or (info and not keep(info[1])):
                continue
            header += [VCF_CONTIG, line] if line.startswith("#CHROM") else [line]
        n = 0

        def records(sink, err):
            nonlocal n
            sink.write("".join(header).encode())
            for contig in CHR, CHR[3:]:  # some files have Ensembl-style names ("17")
                cmd = [BCFTOOLS, "view", "--no-version", "-H", "-r", f"{contig}:1-{END}", x[0]]
                with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=err) as source:
                    for line in source.stdout:
                        f = line.split(b"\t", 8)
                        f[0] = CHR.encode()
                        if keep_info:
                            info = f[7].rstrip(b"\n")
                            kept = [i for i in info.split(b";") if keep(i.split(b"=")[0].decode())]
                            f[7] = (b";".join(kept) or b".") + (b"\n" if len(f) == 8 else b"")
                        sink.write(b"\t".join(f))
                        n += 1
                if source.returncode:
                    raise Failure(f"could not read {x[0]}:\n{failed_output(err)}")
                if n:
                    break
        write_through([BCFTOOLS, "view", "--no-version", "-Oz", "-o", o[0], "-"], records)
        if not n:
            note(f"{os.path.basename(x[0])} has no records in {WINDOW}")
    return build


def failed_output(err):
    err.seek(0)
    return tail(err.read())


def clip_reads(source, exclude, margin, sq, out, *args):
    """Primary alignments with both mates in the window, and not within `margin` of its end. The
    header gets the mini contig in place of the real ones, so the records go through SAM text. It loses
    the @PG command lines, which hold paths on the computer that made the source BAM."""
    header = run(SAMTOOLS, "view", "--no-PG", "-H", *args, source).splitlines(keepends=True)
    header = ([line for line in header if line.startswith("@HD")] + [sq]
              + [re.sub(r"\tCL:[^\t\n]*", "", line) if line.startswith("@PG") else line
                 for line in header if not line.startswith(("@HD", "@SQ"))])
    lim = END - margin
    cmd = [SAMTOOLS, "view", "--no-PG", "-@", THREADS, "-F", exclude, *args,
           "-e", f"refid==mrefid && pos<={lim} && mpos<={lim}", source, WINDOW]

    def records(sink, err):
        sink.write("".join(header).encode())
        sink.flush()
        if subprocess.run(cmd, stdout=sink, stderr=err).returncode:
            raise Failure(f"could not read {source}:\n{failed_output(err)}")
    write_through([SAMTOOLS, "view", "--no-PG", "-@", THREADS, "-b", "-o", out, "-"], records)


def fraction(seed, want, n):
    """The samtools -s value that keeps about `want` of n reads. It picks by read name, so mates stay together."""
    return f"{seed + min(want / max(n, 1), 0.9999):.4f}"


def count(bam, *args):
    return int(run(SAMTOOLS, "view", "-c", *args, bam))


# ------------------------------------------------------------------ reference and annotation
def mini_fa(o, d, x):
    seq = run(SAMTOOLS, "faidx", x[0], WINDOW)
    write(o[0], [f">{CHR}\n", seq.split("\n", 1)[1]])


def mini_dict(o, d, x):
    # Without -u, the header of every BAM would name a path on this computer.
    run(SAMTOOLS, "dict", "-a", "GRCh38", "-s", "Homo sapiens", "-u", "file:///test_inputs/ref/mini.fa",
        "-o", o[0], d[0])


def fai(o, d, x):
    run(SAMTOOLS, "faidx", "--fai-idx", o[0], d[0])


def sizes(o, d, x):
    write(o[0], ["\t".join(line.split("\t")[:2]) + "\n" for line in read(d[0])])


def gtf(o, d, x):
    """Keep only genes that lie entirely inside the window."""
    gene_id = re.compile(r'gene_id "[^"]+"')
    kept, genes = [], set()
    with read(x[0]) as fh:
        for line in fh:
            if line.startswith(CHR + "\t") and (m := gene_id.search(line)):
                f = line.split("\t", 5)
                kept.append((m[0], line))
                if f[2] == "gene" and int(f[4]) <= END:
                    genes.add(m[0])
    write(o[0], [line for gene, line in kept if gene in genes])


def transcript_ids(mini_gtf):
    with open(mini_gtf, encoding="utf-8") as fh:
        return set(re.findall(r'transcript_id "([^"]*)"', fh.read()))


def without_version(transcript):
    return re.sub(r"\.[0-9]+$", "", transcript)


def cdna(o, d, x):
    ids, kept, on = transcript_ids(d[0]), [], False
    with read(x[0]) as fh:
        for line in fh:
            if line.startswith(">"):
                on = without_version(line[1:].split()[0]) in ids
            if on:
                kept.append(line)
    write(o[0], kept)


def transcript_to_gene(o, d, x):
    ids = transcript_ids(d[0])
    with read(x[0]) as fh:
        write(o[0], [line for i, line in enumerate(fh)
                     if i == 0 or without_version(line.rstrip("\n").split("\t")[0]) in ids])


def common_snps(o, d, x):
    """This VCF has no header, so write a minimal one."""
    with read(x[0]) as fh:
        kept = [f for f in (line.split("\t") for line in fh if line.startswith(CHR + "\t")) if int(f[1]) <= END]
    info = {}
    for f in kept:
        for item in f[7].rstrip("\n").split(";"):
            info.setdefault(item.split("=")[0], "Number=.,Type=String" if "=" in item else "Number=0,Type=Flag")
    write(o[0], ["##fileformat=VCFv4.2\n", "##source=analysis-wdls_test_inputs_minimal_header\n",
                 f"##contig=<ID={CHR},length={END}>\n"]
          + [f'##INFO=<ID={k},{v},Description="from gnomAD">\n' for k, v in info.items()]
          + ["#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"] + ["\t".join(f) for f in kept])


# ------------------------------------------------------------------ aligner indexes
def aligner_index(image, command):
    """Run command in image. Its first input is in /in, and it writes to /out. Outputs with the name of
    an input are copies of it: some tools want the FASTA next to its index."""
    def build(o, d, x):
        copies = {os.path.basename(p): p for p in d}
        for p in o:
            if os.path.basename(p) in copies:
                shutil.copyfile(copies[os.path.basename(p)], p)
            elif os.path.basename(p) in ("mini", "mini.fa.alt"):  # empty on purpose
                write(p, [])
        docker(image, command, os.path.dirname(d[0]), os.path.dirname(o[0]))
    build.image = image
    return build


# ------------------------------------------------------------------ HLA typing
def typing(image, command):
    """Run an HLA typing tool as its WDL does, and keep its table of results. The tools insist on a
    reference FASTA, but only use it to decode CRAMs, so with a BAM any FASTA will do."""
    def build(o, d, x):
        with tempfile.TemporaryDirectory(dir=os.path.dirname(o[0])) as results:
            name = os.path.basename(o[0])
            docker(image, "cd /out && " + command.format(
                name=re.sub("_(result.tsv|HLA.sum)$", "", name), bam="/in/hla/" + os.path.basename(d[0]),
                fasta="/in/ref/mini.fa"), os.path.dirname(os.path.dirname(d[0])), results)
            os.replace(os.path.join(results, name), o[0])
    build.image = image
    return build


OPTITYPE = typing("mgibio/immuno_tools-cwl:1.0.2",
                  "/bin/bash /usr/bin/optitype_script_wdl.sh /tmp . {name} {bam} {fasta} 4 3")
PHLAT = typing("mgibio/phlat:1.1_with_index_apptainer_compatible",
               "/bin/bash /usr/bin/run.b38.sh --tag {name} --bam {bam} --ref-fasta {fasta} --rs-dir . --index-dir ''")


# ------------------------------------------------------------------ reads
def dna_bam(o, d, x):
    raw = o[0] + ".raw"
    clip_reads(x[0], "0x900", 1000, sq_line(d[0]), raw, "-T", x[1], "-x", "SA", "-x", "MC", "-x", "XA")
    n = count(raw)
    if n > MAX_READS:
        samtools("view", "-b", "-s", fraction(42, MAX_READS, n), "-o", o[0], raw)
    else:
        os.replace(raw, o[0])


def rna_bam(o, d, x):
    raw = o[0] + ".raw"
    # The margin leaves room at the end for spliced mates.
    clip_reads(x[0], "0x904", 100_000, sq_line(d[0]), raw)
    n = count(raw)
    if n > RNA_MAX_READS:
        samtools("view", "-b", "-s", fraction(11, RNA_MAX_READS, n), "-o", raw + "2", raw)
        raw += "2"
    samtools("sort", "-o", o[0], raw)


def rna_fastq(o, d, x):
    """The first pairs in collated order, which is by a hash of the name, so they come from many loci."""
    base = os.path.dirname(o[0])
    samtools("collate", "-o", f"{base}/collated.bam", d[0], f"{base}/collate_tmp")
    run(SAMTOOLS, "fastq", "-@", THREADS, "-n", "-1", f"{base}/1.fastq", "-2", f"{base}/2.fastq", "-0", "/dev/null",
        "-s", "/dev/null", f"{base}/collated.bam")
    for i, path in enumerate(o, 1):
        with open(f"{base}/{i}.fastq", "rb") as fh, open(path, "wb") as raw, \
                gzip.GzipFile("", "wb", 6, raw, mtime=0) as gz:
            for _, line in zip(range(4 * RNA_SMALL_PAIRS), fh):
                gz.write(line)


def hla_bam(o, d, x):
    """The reads that OptiType and PHLAT use, and more of chr6 around them. Keeps the full header."""
    hla_contigs = [name for name in contigs(x[1] + ".fai") if name.startswith("HLA-")]
    samtools("view", "-b", "-T", x[1], "-o", o[0], x[0], HLA_WINDOW, *hla_contigs, "*")  # * is the unmapped reads


def cram(o, d, x):
    # CRAM 3.0, because new versions of samtools write 3.1, which the pipelines' samtools can't read.
    samtools("view", "-C", "--output-fmt-option", "version=3.0", "-T", d[1], "-o", o[0] + ".raw", d[0])
    # samtools puts the path of the FASTA on this computer in the header, so put the BAM's header back.
    write(o[0] + ".sam", [run(SAMTOOLS, "view", "--no-PG", "-H", d[0])])
    with open(o[0], "wb") as fh:
        subprocess.run([SAMTOOLS, "reheader", "--no-PG", o[0] + ".sam", o[0] + ".raw"], stdout=fh, check=True)


def small(o, d, x):
    samtools("view", "-b", "-s", fraction(7, SMALL_READS, count(d[0], "-F", "0x900")), "-o", o[0], d[0])


def namesorted(o, d, x):
    samtools("sort", "-n", "-o", o[0], d[0])


def unaligned(o, d, x):
    samtools("reset", "-o", o[0], d[0])


def fastq(o, d, x):
    run(SAMTOOLS, "fastq", "-@", THREADS, "-n", "-1", o[0], "-2", o[1], "-0", "/dev/null", "-s", "/dev/null", d[0])


def tiny(o, d, x):
    # The seed must differ from the one that made tumor_small. With the same seed, all of these
    # reads already hash below 1/3, so this would keep 75% of them.
    samtools("view", "-b", "-s", "11.25", "-o", o[0], d[0])


def tp53(o, d, x):
    samtools("view", "-b", "-o", o[0], d[0], f"{CHR}:{TP53_WINDOW[0] + 1}-{TP53_WINDOW[1]}")


def index_reads(o, d, x):
    run(SAMTOOLS, "index", "-@", THREADS, "-o", o[0], d[0])


def index_vcf(o, d, x):
    # tabix writes the index next to the VCF, so give it a link in the scratch folder
    link = o[0][:-len(".tbi")]
    os.symlink(d[0], link)
    run(TABIX, "-p", "vcf", link)


# ------------------------------------------------------------------ simulated and hand-made data
def script(name, *args):
    env = dict(os.environ, BGZIP=BGZIP, TABIX=TABIX)
    r = subprocess.run([sys.executable, os.path.join(HERE, name), *args], env=env, capture_output=True)
    if r.returncode:
        raise Failure(f"{name} failed:\n{tail(r.stderr)}")


def bisulfite(o, d, x):
    script("simulate_bisulfite.py", "--fasta", d[0], "--chrom", CHR, "--start", "7000000", "--end", "8000000",
           "--pairs", "20000", "--seed", "1", "--out", o[0][:-len("_R1.fastq.gz")])


def sv(o, d, x):
    script("make_sv_fixtures.py", "--fai", d[0], "--out", os.path.dirname(o[0]))


def call_regions(o, d, x):
    bed = o[0][:-len(".gz")]
    write(bed, [f"{CHR}\t{TP53_WINDOW[0]}\t{TP53_WINDOW[1]}\n"])
    run(BGZIP, bed)
    run(TABIX, "-p", "bed", o[0])


def class_1_alleles(o, d, x):
    """Class I alleles from OptiType on the normal, one per line."""
    row = read(d[0]).read().splitlines()[1].split("\t")
    write(o[0], sorted({f"HLA-{allele}\n" for allele in row[1:7] if allele}))


# ------------------------------------------------------------------ the steps
# out: what the step makes. deps: files in test_inputs/ that it reads. ext: external inputs, each as
# (variable, path under it); the path can be a pattern, or a tuple of alternatives. An index is
# rebuilt whenever the file that it indexes is.
Step = namedtuple("Step", "out deps ext func tools is_index")
STEPS = []


def step(out, func, deps=(), ext=(), tools="", is_index=False):
    as_list = lambda v: [v] if isinstance(v, str) else list(v)
    STEPS.append(Step(as_list(out), as_list(deps), list(ext), func, tools.split(), is_index))


def with_index(out, func, suffix, **kw):
    step(out, func, **kw)
    if suffix == ".tbi":
        step(out + suffix, index_vcf, out, tools="tabix", is_index=True)
    else:
        step(out + suffix, index_reads, out, tools="samtools", is_index=True)


FASTA = ("REF", "reference_genome/all_sequences.fa")
RNA_REF = "rna_seq_annotation/Homo_sapiens.GRCh38"
EMPTY_OK = {"ref/hisat2/mini", "ref/bwamem2/mini.fa.alt"}  # the WDLs want these files to exist

step("ref/mini.fa", mini_fa, ext=[FASTA], tools="samtools")
step("ref/mini.fa.fai", fai, "ref/mini.fa", tools="samtools", is_index=True)
step("ref/mini.dict", mini_dict, "ref/mini.fa", tools="samtools", is_index=True)
step("ref/mini.sizes", sizes, "ref/mini.fa.fai")

for name, path in {
    "intervals/baits": "capture_reagents/IDT_xGen_Lockdown_Exome_v1.baits.interval_list",
    "intervals/targets": "capture_reagents/IDT_xGen_Lockdown_Exome_v1.targets.interval_list",
    "intervals/acmg": "qc_regions/acmg_genes.interval_list",
    "intervals/clinvar": "qc_regions/clinvar.interval_list",
    "annotation/ribo": f"{RNA_REF}.105.ribo_intervals",
}.items():
    step(f"{name}.interval_list", interval_list, "ref/mini.dict", [("REF", path)])
step("annotation/mini.gtf", gtf, ext=[("REF", f"{RNA_REF}.105.gtf")])
step("annotation/refFlat.txt", rows(3, 6), ext=[("REF", f"{RNA_REF}.105.refFlat.txt")])
step("annotation/cdna_mini.fa", cdna, "annotation/mini.gtf", [("REF", f"{RNA_REF}.cdna.all.fa.gz")])
step("annotation/transcriptToGene.tsv", transcript_to_gene, "annotation/mini.gtf",
     [("REF", "rna_seq_annotation/ensembl105.transcriptToGene.tsv")])
step("annotation/synonyms.tsv", copy, ext=[("REF", "reference_genome/chromAlias.ensembl.txt")])
step("misc/adapters.fa", copy, ext=[("REF", "misc/illumina_multiplex.fa")])
for name, path, keep_info in [
    ("docm", "docm", None),
    ("dbsnp", "Homo_sapiens_assembly38.dbsnp138", None),
    ("known_indels", "Homo_sapiens_assembly38.known_indels", None),
    ("mills", "Mills_and_1000G_gold_standard.indels.hg38", None),
    ("omni_sites", "omni25-ld-pruned-20000-2000-0.5-annotated.wchr.sites_only.b38.autosomes_only", None),
    # with all of its INFO fields this one would be 60 MB
    ("gnomad_exome", "gnomad_fixed_b38_exome", "AC|AN|AF"),
]:
    with_index(f"known/{name}.vcf.gz", vcf(keep_info), ".tbi", ext=[("REF", f"known_variants/{path}.vcf.gz")],
               tools="bcftools")
step("known/gnomad_common_snps.vcf", common_snps,
     ext=[("REF", "known_variants/GRC-human-build38_gnomad_exome_common_snps.vcf")])

for caller in "mutect", "strelka", "varscan", "pindel":
    for kind in "full", "filtered":
        with_index(f"vcf/{caller}_{kind}.vcf.gz", vcf(), ".tbi", tools="bcftools",
                   ext=[("RES", (f"{caller}_{kind}.vcf.gz", f"{caller}.{kind}.vcf.gz"))])
for name in ("docm_filtered_variants", "annotated.bam_readcount", "annotated_filtered", "somaticSV", "diploidSV",
             "candidateSV", "candidateSmallIndels"):
    with_index(f"vcf/{name}.vcf.gz", vcf(), ".tbi", ext=[("RES", f"{name}.vcf.gz")], tools="bcftools")
step("intervals/cnvkit_target.bed", rows(1, 3), ext=[("RES", "*.target.bed")])
step("intervals/cnvkit_antitarget.bed", rows(1, 3), ext=[("RES", "*.antitarget.bed")])
step("readcount/variants.annotated.tsv", rows(1, 2, header=True), ext=[("RES", "variants.annotated.tsv")])
for sample in TUMOR, NORMAL:
    for kind in "snv", "indel":
        name = f"{sample}_bam_readcount_{kind}.tsv"
        step(f"readcount/{name}", rows(1, 2), ext=[("RES", name)])
for name in ("reference.cnn", "tumor.bam.cnr", "tumor.bam.cns", "tumor.bam.targetcoverage.cnn",
             "tumor.bam.antitargetcoverage.cnn"):
    step(f"cnvkit/{name}", rows(1, 3, header=True), ext=[("RES", name)])

for s in "tumor", "normal":
    with_index(f"bam/{s}.bam", dna_bam, ".bai", deps="ref/mini.dict", ext=[("RES", f"{s}.bam.cram"), FASTA],
               tools="samtools")
    with_index(f"bam/{s}.cram", cram, ".crai", deps=[f"bam/{s}.bam", "ref/mini.fa"], tools="samtools")
    with_index(f"bam/{s}_small.bam", small, ".bai", deps=f"bam/{s}.bam", tools="samtools")
step("bam/tumor_small.namesorted.bam", namesorted, "bam/tumor_small.bam", tools="samtools")
step("bam/tumor_small.unaligned.bam", unaligned, "bam/tumor_small.namesorted.bam", tools="samtools")
step(["bam/tumor_R1.fastq.gz", "bam/tumor_R2.fastq.gz"], fastq, "bam/tumor_small.namesorted.bam", tools="samtools")
step("bam/tumor_tiny.unaligned.bam", tiny, "bam/tumor_small.unaligned.bam", tools="samtools")
with_index("bam/tumor_tp53.bam", tp53, ".bai", deps=["bam/tumor_small.bam", "bam/tumor_small.bam.bai"],
           tools="samtools")

with_index("rna/rna.bam", rna_bam, ".bai", deps="ref/mini.dict", ext=[("RNA", "")], tools="samtools")
step(["rna/rna_small_R1.fastq.gz", "rna/rna_small_R2.fastq.gz"], rna_fastq, "rna/rna.bam", tools="samtools")

for s in "tumor", "normal":
    with_index(f"hla/{s}_hla.bam", hla_bam, ".bai", ext=[("RES", f"{s}.bam.cram"), FASTA],
               tools="samtools")
    for tool, name in (OPTITYPE, f"optitype_{s}_result.tsv"), (PHLAT, f"phlat_{s}_HLA.sum"):
        step(f"hla/{name}", tool, [f"hla/{s}_hla.bam", f"hla/{s}_hla.bam.bai", "ref/mini.fa", "ref/mini.fa.fai"],
             tools="docker")
step("hla/alleles_classI.txt", class_1_alleles, "hla/optitype_normal_result.tsv")
# HLA-HD was not run. This file is SYNTHETIC: it only exercises the parser in extract_hla_alleles
# (DPA1/DPB1/DRB3-5 rows); the alleles are common placeholders.
step("hla/hlahd_synthetic_final.result.txt", text(
    "A\tHLA-A*11:01:01\tHLA-A*29:02:01",
    "B\tHLA-B*08:01:01\tHLA-B*45:01:01",
    "C\tHLA-C*06:02:01\tHLA-C*07:01:01",
    "DRB1\tHLA-DRB1*03:01:01\tHLA-DRB1*04:03:01",
    "DQB1\tHLA-DQB1*02:01:01\tHLA-DQB1*03:02:01",
    "DPA1\tHLA-DPA1*01:03:01\t-",
    "DPB1\tHLA-DPB1*04:01:01\tHLA-DPB1*02:01:02",
    "DRB3\tHLA-DRB3*01:01:02\t-",
    "DRB4\tHLA-DRB4*01:03:01\t-",
    "DRB5\tNot typed\tNot typed"))

step(["bisulfite/bs_R1.fastq.gz", "bisulfite/bs_R2.fastq.gz"], bisulfite, "ref/mini.fa")
step(["sv/blocklist.bedpe"] + [f"sv/{c}_like.vcf.gz{i}" for c in ("smoove", "cnvnator", "cnvkit") for i in ("", ".tbi")],
     sv, "ref/mini.fa.fai", tools="bgzip tabix")
step(["intervals/call_regions.bed.gz", "intervals/call_regions.bed.gz.tbi"], call_regions, tools="bgzip tabix")
step("intervals/region.bed", text(f"{CHR}\t0\t{END}"))
step("intervals/tp53.bed", text(f"{CHR}\t7661778\t7687538\tTP53"))
step("text/table.tsv", text("chrom\tpos\tref\talt\tgene", "chr17\t7674220\tC\tT\tTP53", "chr17\t7675088\tC\tT\tTP53"))
step("text/lines_a.txt", text("alpha", "beta"))
step("text/lines_b.txt", text("gamma", "delta"))
step("text/disclaimer.txt", text("# Research use only. Not for clinical decisions."))

step([f"ref/bwamem2/mini.{e}" for e in ("fa", "fa.fai", "dict", "fa.alt", "fa.0123", "fa.amb", "fa.ann",
                                        "fa.bwt.2bit.64", "fa.pac")],
     aligner_index("mgibio/alignment_helper-cwl:2.2.1",
                   "PATH=$PATH:/usr/local/bin; cd /out && bwa-mem2 index mini.fa"),
     ["ref/mini.fa", "ref/mini.fa.fai", "ref/mini.dict"], tools="docker")
step(["ref/hisat2/mini"] + [f"ref/hisat2/mini.{i}.ht2" for i in range(1, 9)],
     aligner_index("mgibio/hisat2-sambamba:0.1", "hisat2-build -p 2 /in/mini.fa /out/mini"),
     "ref/mini.fa", tools="docker")
step([f"ref/biscuit/mini.fa{e}" for e in ("", ".fai", ".bis.amb", ".bis.ann", ".bis.pac", ".dau.bwt", ".dau.sa",
                                          ".par.bwt", ".par.sa")],
     aligner_index("mgibio/biscuit:0.3.8", "/usr/bin/biscuit index /out/mini.fa"),
     ["ref/mini.fa", "ref/mini.fa.fai"], tools="docker")
step("annotation/kallisto_mini.idx",
     aligner_index("quay.io/biocontainers/kallisto:0.46.1--h4f7b962_0",
                   "kallisto index -i /out/kallisto_mini.idx /in/cdna_mini.fa"),
     "annotation/cdna_mini.fa", tools="docker")


# ------------------------------------------------------------------ checks before building
BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def readable(path):
    if not os.path.isfile(path):
        raise Failure(f"{path} does not exist")
    if not os.path.getsize(path):
        raise Failure(f"{path} is empty")
    try:
        open(path, "rb").close()
    except OSError as e:
        raise Failure(f"{path} can't be read ({e.strerror})")


def contigs(path):
    """Contig lengths, from a .fai or from the header of a BAM or CRAM."""
    if path.endswith(".fai"):
        return {f[0]: int(f[1]) for f in (line.split("\t") for line in read(path))}
    found = {}
    for line in run(SAMTOOLS, "view", "-H", path).splitlines():
        if line.startswith("@SQ"):
            f = dict(item.split(":", 1) for item in line.split("\t")[1:])
            found[f["SN"]] = int(f["LN"])
    return found


def check_complete(path):
    """A cheap check that a file isn't damaged or cut short."""
    readable(path)
    if path.endswith((".bam", ".cram")):
        if subprocess.run([SAMTOOLS, "quickcheck", "-u", path], capture_output=True).returncode:
            raise Failure(f"{path} is damaged or incomplete (samtools quickcheck)")
    elif path.endswith((".vcf.gz", ".tbi")):
        with open(path, "rb") as fh:
            fh.seek(max(0, os.path.getsize(path) - len(BGZF_EOF)))
            if fh.read() != BGZF_EOF:
                raise Failure(f"{path} is damaged or incomplete (no end-of-file block)")


def resolve(ext):
    """The path of an external input. Raises Failure if it's missing."""
    var, names = ext
    root = os.environ.get(var)
    if not root:
        raise Failure(f"{var} is not set. Set it to {VARS[var]}")
    root = os.path.abspath(root)
    if not os.path.exists(root):
        raise Failure(f"{var}: {root} does not exist. Set it to {VARS[var]}")
    if not names:
        return root
    names = (names,) if isinstance(names, str) else names
    for name in names:
        found = glob.glob(os.path.join(glob.escape(root), name))
        if len(found) > 1:
            raise Failure(f"{var}: more than one file matches {root}/{name}")
        if found:
            return found[0]
    raise Failure(f"{var}: {root} has no {' or '.join(names)}")


def check_input(path, have_samtools):
    """Check an external input and its index. Raises Failure."""
    if path.endswith((".bam", ".cram")) and not have_samtools:
        return readable(path)  # the missing samtools is already reported
    check_complete(path)
    if path.endswith("all_sequences.fa"):
        readable(path + ".fai")
        found = contigs(path + ".fai")
    elif path.endswith((".bam", ".cram")):
        suffix = ".bai" if path.endswith(".bam") else ".crai"
        index = [p for p in (path + suffix, os.path.splitext(path)[0] + suffix, path + ".csi") if os.path.exists(p)]
        if not index:
            raise Failure(f"{path} has no {suffix} index")
        readable(index[0])
        found = contigs(path)
    elif path.endswith(".vcf.gz"):
        return check_complete(path + ".tbi")
    else:
        return None
    if found.get(CHR) != CHR_LEN:
        raise Failure(f"{path} is not on GRCh38 with chr-style names: {CHR} has length {found.get(CHR)}, not {CHR_LEN}")
    return found


def check_tools(steps):
    """Yields (problem, step) for each tool or Docker image that's missing."""
    users = {}
    for s in steps:
        for tool in s.tools:
            users.setdefault(tool, []).append(s)
    for tool, using in users.items():
        if not shutil.which(TOOLS.get(tool, tool)):
            hint = f", and ${tool.upper()} is not set to a copy of it" if tool in TOOLS else ""
            yield f"{TOOLS.get(tool, tool)} is not on PATH{hint}", using
        elif tool == "samtools":
            version = run(SAMTOOLS, "--version").split()[1]
            if tuple(int(n) for n in re.findall(r"\d+", version)[:2]) < (1, 17):
                yield f"{SAMTOOLS} is version {version}; 1.17 or later is needed", using
        elif tool == "docker" and subprocess.run(["docker", "info"], capture_output=True).returncode:
            yield "Docker is not running", using


def check(steps, out):
    """Check everything that the steps need. Returns ({problem: [outputs]}, {external input: path})."""
    problems, paths, checked = {}, {}, {}

    def add(problem, using):
        problems.setdefault(problem, []).extend(s.out[0] for s in using)

    for problem, using in check_tools(steps):
        add(problem, using)
    have_samtools = bool(shutil.which(SAMTOOLS))
    building = {name for s in steps for name in s.out}
    for s in steps:
        for ext in s.ext:
            if ext not in checked:
                try:
                    paths[ext] = resolve(ext)
                    checked[ext] = check_input(paths[ext], have_samtools)
                except Failure as e:
                    checked[ext] = str(e)
            if isinstance(checked[ext], str):
                add(checked[ext], [s])
        for dep in s.deps:  # these exist, or an earlier step makes them
            if dep not in building and (have_samtools or not dep.endswith((".bam", ".cram"))):
                try:
                    check_complete(os.path.join(out, dep))
                except Failure as e:
                    add(f"{e}. Delete it to rebuild it", [s])
        # Decoding a CRAM needs the reference that it was made with.
        found = [checked[ext] for ext in s.ext]
        if FASTA in s.ext[1:] and all(isinstance(f, dict) for f in found):
            missing = [c for c, n in found[0].items() if found[1].get(c) != n]
            if missing:
                add(f"{paths[s.ext[0]]} was not made with {paths[FASTA]}: {len(missing)} contigs differ, "
                    f"such as {missing[0]}", [s])
    folder = out
    while not os.path.isdir(folder):
        folder = os.path.dirname(folder)
    free = shutil.disk_usage(folder).free
    if free < MIN_FREE:
        add(f"{out} has {free / 1e9:.1f} GB of free space; {MIN_FREE / 1e9:.0f} GB is needed", steps)
    return problems, paths


# ------------------------------------------------------------------ building
def select(out):
    """The steps to run: those with a missing output, and the indexes of what they make."""
    def missing(name):
        path = os.path.join(out, name)
        return not os.path.exists(path) or not (name in EMPTY_OK or os.path.getsize(path))

    chosen, building = [], set()
    for s in STEPS:
        if any(missing(name) for name in s.out) or (s.is_index and s.deps[0] in building):
            chosen.append(s)
            building.update(s.out)
    return chosen


def build(s, out, paths):
    """Run one step in a scratch folder, then move its outputs into place."""
    with tempfile.TemporaryDirectory(prefix=".partial-", dir=out) as scratch:
        made = [os.path.join(scratch, name) for name in s.out]
        for path in made:
            os.makedirs(os.path.dirname(path), exist_ok=True)
        s.func(made, [os.path.join(out, name) for name in s.deps], [paths[ext] for ext in s.ext])
        for name, path in zip(s.out, made):
            if not os.path.isfile(path) or not (name in EMPTY_OK or os.path.getsize(path)):
                raise Failure(f"{name} was not written, or is empty")
        # Remove the old indexes first. If this run stops early, the next one then rebuilds them.
        for other in STEPS:
            if other.is_index and other.deps[0] in s.out:
                for name in other.out:
                    if os.path.exists(os.path.join(out, name)):
                        os.remove(os.path.join(out, name))
        for name, path in zip(s.out, made):
            os.makedirs(os.path.dirname(os.path.join(out, name)), exist_ok=True)
            os.replace(path, os.path.join(out, name))


def write_manifest(out, built):
    path = os.path.join(out, "manifest.json")
    old = json.load(open(path)) if os.path.exists(path) else {}
    new = {name: {"bytes": os.path.getsize(os.path.join(out, name)), "sha256": sha256(os.path.join(out, name))}
           for name in data_files(out)}
    with open(path + ".tmp", "w") as fh:
        json.dump(new, fh, indent=1)
    os.replace(path + ".tmp", path)
    print(f"manifest.json: {len(new)} files, {sum(v['bytes'] for v in new.values()) / 1e6:.1f} MB")

    changed = {name for name in new if name in old and new[name] != old[name]}
    for name in sorted(changed - built):
        print(f"WARNING: {name} was not rebuilt, but differs from the previous manifest.json")
    stale = set()
    for s in STEPS:
        if not built & set(s.out) and any(d in changed or d in stale for d in s.deps):
            stale.update(s.out)
    if stale:
        print("WARNING: these were made from an earlier version of a file that has now changed. Delete them and "
              "run this again to update them:\n  " + "\n  ".join(sorted(stale)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dry-run", action="store_true", help="check the inputs and list what would be built")
    ap.add_argument("--out", default=os.path.join(HERE, "..", "..", "test_inputs"), help="default: test_inputs/")
    args = ap.parse_args()
    out = os.path.realpath(args.out)
    for sig in signal.SIGTERM, signal.SIGHUP:
        signal.signal(sig, lambda number, frame: sys.exit(128 + number))

    start = time.time()
    steps = select(out)
    if not steps and os.path.exists(os.path.join(out, "manifest.json")):
        return print(f"Nothing is missing from {out}")
    names = [name for s in steps for name in s.out]
    print(f"{len(names)} files to build in {out}")
    if args.dry_run or len(names) <= 10:
        print("".join(f"  {name}\n" for name in names), end="")

    problems, paths = check(steps, out)
    if problems:
        print("\nNothing was built, because of these problems:")
        for problem, using in problems.items():
            more = f" and {len(using) - 3} more" if len(using) > 3 else ""
            print(f"- {problem}\n    needed for {', '.join(using[:3])}{more}")
        sys.exit(1)
    images = [s.func.image for s in steps if hasattr(s.func, "image")]
    images = [i for i in images if subprocess.run(["docker", "image", "inspect", i], capture_output=True).returncode]
    print(f"All inputs and tools are ready ({time.time() - start:.0f} s)")
    if args.dry_run:
        return print("".join(f"Would download the Docker image {i}\n" for i in images), end="")

    for image in images:
        print(f"Downloading the Docker image {image}", flush=True)
        run("docker", "pull", "-q", "--platform", "linux/amd64", image)
    os.makedirs(out, exist_ok=True)
    for leftover in glob.glob(os.path.join(glob.escape(out), ".partial-*")):  # from a run that was killed
        shutil.rmtree(leftover)
    for i, s in enumerate(steps, 1):
        began = time.time()
        try:
            build(s, out, paths)
        except Failure as e:
            sys.exit(f"\n{s.out[0]} failed. Finished files were kept, so a new run continues from here.\n  {e}")
        more = f" (+{len(s.out) - 1})" if len(s.out) > 1 else ""
        print(f"[{i:3}/{len(steps)}] {time.time() - began:6.1f} s  {s.out[0]}{more}", flush=True)
    write_manifest(out, set(names))
    print(f"Done in {time.time() - start:.0f} s")


if __name__ == "__main__":
    try:
        main()
    except KeyboardInterrupt:
        sys.exit(130)
    except Failure as e:
        sys.exit(str(e))
