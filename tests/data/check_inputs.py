#!/usr/bin/env python3
"""Sanity-check test_inputs/ against manifest.json.

Checks: every manifest file exists with the recorded size; BAM/CRAM pass samtools quickcheck;
every VCF's contigs are in the mini dict; total size is under the budget. Needs samtools and
bcftools on PATH. Exit status is non-zero on any failure.
"""
import json, os, subprocess, sys

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "test_inputs")
BUDGET_MB = 500
MINI_CONTIGS = {"chr17"}
# the HLA BAMs intentionally keep the full GRCh38 header
FULL_HEADER_OK = {"hla/tumor_hla.bam", "hla/normal_hla.bam"}


def run(cmd):
    return subprocess.run(cmd, capture_output=True, text=True)


def main():
    root = os.path.normpath(ROOT)
    man = json.load(open(os.path.join(root, "manifest.json")))
    entries = man["files"] if isinstance(man, dict) and "files" in man else man
    fails, total = [], 0
    for rel, meta in (entries.items() if isinstance(entries, dict) else ((e["path"], e) for e in entries)):
        p = os.path.join(root, rel)
        if not os.path.exists(p):
            fails.append(f"missing: {rel}")
            continue
        size = os.path.getsize(p)
        total += size
        if "bytes" in meta and meta["bytes"] != size:
            fails.append(f"size changed: {rel} ({meta['bytes']} -> {size})")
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
