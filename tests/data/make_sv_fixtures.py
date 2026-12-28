#!/usr/bin/env python3
"""Write hand-crafted SV fixtures on the mini reference (chr17:1-8.5Mb).

These are SYNTHETIC records in the shape each caller emits, so the SV filter, merge and
annotation tools have something to parse. Output (bgzipped and indexed with $BGZIP and $TABIX, or bgzip and tabix from PATH):
  smoove_like.vcf.gz    INFO SVTYPE/END/SVLEN/SU/PE/SR/AS/AP/RS/RP, FORMAT GT
  cnvnator_like.vcf.gz  INFO SVTYPE/END/SVLEN/natorRD..., FORMAT GT
  cnvkit_like.vcf.gz    INFO SVTYPE/END/SVLEN/FOLD_CHANGE/..., FORMAT GT
  blocklist.bedpe       one pair overlapping the first smoove DEL
Positions are chosen inside TP53-adjacent exome targets but are not real HCC1395 calls.
"""
import argparse, os, subprocess

SAMPLE = "H_NJ-HCC1395-HCC1395_BL"

# (pos, svtype, length)
EVENTS = [
    (1_200_000, "DEL", 2_500),
    (2_450_000, "DUP", 15_000),
    (3_800_000, "DEL", 600),
    (5_100_000, "INV", 40_000),
    (6_300_000, "DUP", 120_000),
    (7_700_000, "DEL", 8_000),
]


def header(contig_len, info_lines, source):
    h = [
        "##fileformat=VCFv4.2",
        f"##source={source}_synthetic_fixture",
        f"##contig=<ID=chr17,length={contig_len},assembly=GRCh38>",
        '##ALT=<ID=DEL,Description="Deletion">',
        '##ALT=<ID=DUP,Description="Duplication">',
        '##ALT=<ID=INV,Description="Inversion">',
        '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">',
        '##INFO=<ID=SVLEN,Number=.,Type=Integer,Description="SV length">',
        '##INFO=<ID=CIPOS,Number=2,Type=Integer,Description="CI around POS">',
        '##INFO=<ID=CIEND,Number=2,Type=Integer,Description="CI around END">',
        '##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="Imprecise">',
        *info_lines,
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + SAMPLE,
    ]
    return "\n".join(h) + "\n"


def write(path, text):
    with open(path, "w") as fh:
        fh.write(text)
    subprocess.run([os.environ.get("BGZIP", "bgzip"), "-f", path], check=True)
    subprocess.run([os.environ.get("TABIX", "tabix"), "-f", "-p", "vcf", path + ".gz"], check=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fai", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    clen = int(open(a.fai).readline().split("\t")[1])

    def ref_base(pos):
        return "N"

    # smoove / lumpy style
    info = [f'##INFO=<ID={k},Number=1,Type=Integer,Description="{d}">' for k, d in [
        ("SU", "Supporting reads"), ("PE", "Paired-end support"), ("SR", "Split-read support"),
        ("AS", "Alt split"), ("AP", "Alt paired"), ("RS", "Ref split"), ("RP", "Ref paired")]]
    rows = []
    for i, (pos, t, ln) in enumerate(EVENTS, 1):
        end = pos + ln
        svlen = -ln if t == "DEL" else ln
        as_, ap_ = (6, 8) if i % 2 else (1, 2)
        rows.append(f"chr17\t{pos}\tsmoove_{i}\t{ref_base(pos)}\t<{t}>\t100\t.\t"
                    f"SVTYPE={t};END={end};SVLEN={svlen};CIPOS=-10,10;CIEND=-10,10;"
                    f"SU={as_+ap_};PE={ap_};SR={as_};AS={as_};AP={ap_};RS=10;RP=12\tGT\t0/1")
    write(os.path.join(a.out, "smoove_like.vcf"), header(clen, info, "smoove") + "\n".join(rows) + "\n")

    # CNVnator style (DEL/DUP only)
    info = ['##INFO=<ID=natorRD,Number=1,Type=Float,Description="Normalized RD">',
            '##INFO=<ID=natorP1,Number=1,Type=Float,Description="e-val by t-test">',
            '##INFO=<ID=natorQ0,Number=1,Type=Float,Description="Fraction of q0 reads">']
    rows = []
    for i, (pos, t, ln) in enumerate([e for e in EVENTS if e[1] != "INV"], 1):
        rd = 0.45 if t == "DEL" else 1.6
        if i == 3:
            rd = 0.9  # one that should fail a depth filter
        rows.append(f"chr17\t{pos}\tCNVnator_{t.lower()}_{i}\t{ref_base(pos)}\t<{t}>\t.\tPASS\t"
                    f"SVTYPE={t};END={pos+ln};SVLEN={-ln if t=='DEL' else ln};IMPRECISE;"
                    f"natorRD={rd};natorP1=1e-6;natorQ0=0.01\tGT\t{'0/1' if t=='DEL' else '1/1'}")
    write(os.path.join(a.out, "cnvnator_like.vcf"), header(clen, info, "CNVnator") + "\n".join(rows) + "\n")

    # CNVkit export style
    info = ['##INFO=<ID=FOLD_CHANGE,Number=1,Type=Float,Description="Fold change">',
            '##INFO=<ID=FOLD_CHANGE_LOG,Number=1,Type=Float,Description="Log fold change">',
            '##INFO=<ID=PROBES,Number=1,Type=Integer,Description="Number of probes">']
    rows = []
    for i, (pos, t, ln) in enumerate([e for e in EVENTS if e[1] != "INV"], 1):
        fc = 0.5 if t == "DEL" else 1.5
        rows.append(f"chr17\t{pos}\t.\t{ref_base(pos)}\t<{t}>\t.\t.\t"
                    f"IMPRECISE;SVTYPE={t};END={pos+ln};SVLEN={-ln if t=='DEL' else ln};"
                    f"FOLD_CHANGE={fc};FOLD_CHANGE_LOG={-1.0 if t=='DEL' else 0.58};PROBES=12\tGT\t0/1")
    write(os.path.join(a.out, "cnvkit_like.vcf"), header(clen, info, "cnvkit") + "\n".join(rows) + "\n")

    p, _, ln = EVENTS[0]
    with open(os.path.join(a.out, "blocklist.bedpe"), "w") as fh:
        fh.write(f"chr17\t{p-100}\t{p+100}\tchr17\t{p+ln-100}\t{p+ln+100}\tblock_1\n")


if __name__ == "__main__":
    main()
