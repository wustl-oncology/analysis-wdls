#!/usr/bin/env python3
"""Simulate directional paired-end bisulfite reads from a region of a FASTA.

Each fragment comes from the original top (OT) or original bottom (OB) strand. Non-CpG
cytosines are converted to T at --conv; CpG cytosines stay C (methylated) at --meth.
R1 is the converted strand read 5'->3'; R2 is the reverse complement of its other end.
Output: <out>_R1.fastq.gz and <out>_R2.fastq.gz. Standard library only.
"""
import argparse, gzip, random

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_region(fasta, chrom, start, end):
    seq, on = [], False
    with open(fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                if on:
                    break
                on = line[1:].split()[0] == chrom
            elif on:
                seq.append(line.strip())
    s = "".join(seq).upper()
    return s[start - 1:end]


def convert(s, rng, meth, conv):
    out = list(s)
    for i, b in enumerate(s):
        if b != "C":
            continue
        cpg = i + 1 < len(s) and s[i + 1] == "G"
        keep = rng.random() < meth if cpg else rng.random() >= conv
        if not keep:
            out[i] = "T"
    return "".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--chrom", required=True)
    ap.add_argument("--start", type=int, required=True)
    ap.add_argument("--end", type=int, required=True)
    ap.add_argument("--pairs", type=int, default=20000)
    ap.add_argument("--read-len", type=int, default=100)
    ap.add_argument("--frag-mean", type=int, default=300)
    ap.add_argument("--meth", type=float, default=0.8)
    ap.add_argument("--conv", type=float, default=0.99)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    rng = random.Random(a.seed)
    region = read_region(a.fasta, a.chrom, a.start, a.end)
    qual = "I" * a.read_len
    n = 0
    with gzip.open(a.out + "_R1.fastq.gz", "wt") as r1, gzip.open(a.out + "_R2.fastq.gz", "wt") as r2:
        while n < a.pairs:
            flen = max(a.read_len + 20, int(rng.gauss(a.frag_mean, 40)))
            p = rng.randrange(0, len(region) - flen)
            frag = region[p:p + flen]
            if "N" in frag:
                continue
            strand = frag if rng.random() < 0.5 else revcomp(frag)
            bs = convert(strand, rng, a.meth, a.conv)
            n += 1
            name = f"bs{n}_{a.chrom}_{a.start + p}"
            r1.write(f"@{name}/1\n{bs[:a.read_len]}\n+\n{qual}\n")
            r2.write(f"@{name}/2\n{revcomp(bs[-a.read_len:])}\n+\n{qual}\n")


if __name__ == "__main__":
    main()
