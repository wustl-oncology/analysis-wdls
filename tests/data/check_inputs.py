#!/usr/bin/env python3
"""Sanity-check test_inputs/ (or the folder given as an argument) against its manifest.json.

Checks: every manifest file exists with the recorded size and sha256; no other files are there (logs
and dotfiles aside); BAM/CRAM pass samtools quickcheck;
every VCF's contigs are in the mini dict; total size is under the budget. Needs samtools and
bcftools on PATH. Exit status is non-zero on any failure.
"""
import json, os, subprocess, sys

from bundle import data_files, sha256

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "test_inputs")
BUDGET_MB = 500
MINI_CONTIGS = {"chr17"}
# the HLA BAMs intentionally keep the full GRCh38 header
FULL_HEADER_OK = {"hla/tumor_hla.bam", "hla/normal_hla.bam"}


def run(cmd):
    return subprocess.run(cmd, capture_output=True, text=True)


def main():
    root = os.path.normpath(sys.argv[1] if len(sys.argv) > 1 else ROOT)
    entries = json.load(open(os.path.join(root, "manifest.json")))
    fails, total = [f"not in manifest.json: {rel}" for rel in data_files(root) if rel not in entries], 0
    for rel, meta in entries.items():
        p = os.path.join(root, rel)
        if not os.path.exists(p):
            fails.append(f"missing: {rel}")
            continue
        size = os.path.getsize(p)
        total += size
        if meta["bytes"] != size:
            fails.append(f"size changed: {rel} ({meta['bytes']} -> {size})")
        elif meta["sha256"] != sha256(p):
            fails.append(f"contents changed: {rel}")
        if rel.endswith((".bam", ".cram")):
            if run(["samtools", "quickcheck", "-u", p]).returncode:
                fails.append(f"quickcheck failed: {rel}")
            elif rel not in FULL_HEADER_OK:
                sq = {l.split("SN:")[1].split("\t")[0] for l in run(["samtools", "view", "-H", p]).stdout.splitlines()
                      if l.startswith("@SQ")}
                if sq and not sq <= MINI_CONTIGS:
                    fails.append(f"unexpected @SQ in {rel}: {sorted(sq - MINI_CONTIGS)[:3]}")
        if rel.endswith((".vcf.gz", ".vcf")):
            r = run(["bcftools", "query", "-f", "%CHROM\n", p])
            if r.returncode:
                fails.append(f"bcftools failed: {rel}: {r.stderr.strip()[:200]}")
            else:
                bad = set(r.stdout.split()) - MINI_CONTIGS
                if bad:
                    fails.append(f"off-reference contigs in {rel}: {sorted(bad)[:3]}")
    mb = total / 1e6
    print(f"{len(entries)} files, {mb:.1f} MB (budget {BUDGET_MB} MB)")
    if mb > BUDGET_MB:
        fails.append(f"over budget: {mb:.1f} MB")
    for f in fails:
        print("FAIL", f)
    print("OK" if not fails else f"{len(fails)} failure(s)")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
