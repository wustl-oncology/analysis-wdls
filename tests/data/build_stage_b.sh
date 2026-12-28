#!/usr/bin/env bash
# Stage B of the test-input build. Local only: it reads test_inputs/ (from Stage A) and
# tmp/ (the RNA alignment and HLA typing runs), and never touches /storage1.
# Run it after build_stage_a.sh. It is idempotent: each step is skipped if its output exists.
#
# Steps:
#   1. ref extras: chrom sizes, bwa-mem2 / hisat2 / biscuit / kallisto indexes on mini.fa
#   2. DNA derivations: CRAMs, a small tumor subset, name-sorted and unaligned BAMs, FASTQs
#   3. RNA: tmp/RNAseq_Tumor/aligned/RNAseq_Tumor.bam clipped to chr17:1-8.5Mb, plus FASTQs
#   4. bisulfite: simulated directional reads (simulate_bisulfite.py)
#   5. HLA fixtures: OptiType/PHLAT results from tmp/hla_typing, a synthetic HLA-HD file
#   6. SV fixtures: hand-crafted smoove/CNVnator-style VCFs and a blocklist BEDPE
#   7. small text fixtures; 7b. header fix-ups; 7c. reduced inputs for slow tools
#   8. manifest.json
set -euo pipefail

REPO=$(cd "$(dirname "$0")/../.." && pwd)
OUT=$REPO/test_inputs
TMP=$REPO/tmp
SAMTOOLS=${SAMTOOLS:-samtools}
export TABIX=${TABIX:-tabix} BGZIP=${BGZIP:-bgzip}   # make_sv_fixtures.py uses them too
CHR=chr17
END=8500000
DNA_SUB_FRAC=${DNA_SUB_FRAC:-}        # auto-chosen to give ~100k pairs if empty
RNA_MAX_READS=${RNA_MAX_READS:-400000}
DOCKER=(docker run --rm --platform linux/amd64 --memory 3g -u "$(id -u):$(id -g)" -v "$OUT:$OUT" -w "$OUT")

log() { echo "[$(date +%H:%M:%S)] $*" >&2; }
# need FILE: true if FILE has to be built. If the build then stops partway, FILE is deleted, so that
# the next run doesn't mistake a half-written file for a finished one.
BUILDING=
need() { if [[ -s $1 ]]; then BUILDING=; return 1; else BUILDING=$1; fi; }
trap '[[ $? -eq 0 || -z $BUILDING ]] || rm -f "$BUILDING"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM HUP

FA=$OUT/ref/mini.fa
[[ -s $FA && -s $OUT/ref/mini.dict ]] || { echo "run build_stage_a.sh first" >&2; exit 1; }
mkdir -p "$OUT"/{ref/bwamem2,ref/hisat2,ref/biscuit,annotation,bam,rna,bisulfite,hla,sv,text}
HDR_SQ=$(grep '^@SQ' "$OUT/ref/mini.dict")

# ---------------------------------------------------------------- 1. reference extras
need "$OUT/ref/mini.sizes" && cut -f1,2 "$FA.fai" > "$OUT/ref/mini.sizes"

if need "$OUT/ref/bwamem2/mini.fa.0123"; then
  log "bwa-mem2 index"
  cp "$FA" "$FA.fai" "$OUT/ref/mini.dict" "$OUT/ref/bwamem2/"
  : > "$OUT/ref/bwamem2/mini.fa.alt"
  "${DOCKER[@]}" mgibio/alignment_helper-cwl:2.2.1 \
    /bin/bash -c "cd ref/bwamem2 && (command -v bwa-mem2 >/dev/null && bwa-mem2 index mini.fa || /usr/local/bin/bwa-mem2 index mini.fa)"
fi

if need "$OUT/ref/hisat2/mini.8.ht2"; then
  log "hisat2-build"
  : > "$OUT/ref/hisat2/mini"   # the WDL passes the index prefix as its own File
  if ! "${DOCKER[@]}" mgibio/hisat2-sambamba:0.1 \
        /bin/bash -c "hisat2-build -p 2 ref/mini.fa ref/hisat2/mini" > "$OUT/ref/hisat2/build.log" 2>&1; then
    log "  image hisat2-build failed; using hisat2-build from PATH"
    hisat2-build -p 4 "$FA" "$OUT/ref/hisat2/mini" > "$OUT/ref/hisat2/build.log" 2>&1
  fi
fi

if need "$OUT/ref/biscuit/mini.fa.bis.pac"; then
  log "biscuit index"
  cp "$FA" "$FA.fai" "$OUT/ref/biscuit/"
  "${DOCKER[@]}" mgibio/biscuit:0.3.8 /usr/bin/biscuit index ref/biscuit/mini.fa
fi

if [[ -s $OUT/annotation/cdna_mini.fa ]] && need "$OUT/annotation/kallisto_mini.idx"; then
  log "kallisto index"
  "${DOCKER[@]}" quay.io/biocontainers/kallisto:0.46.1--h4f7b962_0 \
    kallisto index -i annotation/kallisto_mini.idx annotation/cdna_mini.fa
fi

# ---------------------------------------------------------------- 2. DNA derivations
for s in tumor normal; do
  if [[ -s $OUT/bam/$s.bam ]] && need "$OUT/bam/$s.cram.crai"; then
    log "cram $s"
    "$SAMTOOLS" view -C -T "$FA" -o "$OUT/bam/$s.cram" "$OUT/bam/$s.bam"
    "$SAMTOOLS" index "$OUT/bam/$s.cram"
  fi
done

# A ~100k-pair tumor subset for the alignment/trim/FASTQ tools, so those run fast.
if [[ -s $OUT/bam/tumor.bam ]] && need "$OUT/bam/tumor_small.bam.bai"; then
  log "tumor_small subset"
  n=$("$SAMTOOLS" view -c -F 0x900 "$OUT/bam/tumor.bam")
  frac=${DNA_SUB_FRAC:-$(awk -v n=$n 'BEGIN{f=200000/n; if (f>1) f=0.9999; printf "%.4f", f}')}
  "$SAMTOOLS" view -b -s "7${frac#0}" -o "$OUT/bam/tumor_small.bam" "$OUT/bam/tumor.bam"
  "$SAMTOOLS" index "$OUT/bam/tumor_small.bam"
fi
if [[ -s $OUT/bam/tumor_small.bam ]]; then
  if need "$OUT/bam/tumor_small.namesorted.bam"; then
    log "name-sorted bam"
    "$SAMTOOLS" sort -n -o "$OUT/bam/tumor_small.namesorted.bam" "$OUT/bam/tumor_small.bam"
  fi
  if need "$OUT/bam/tumor_small.unaligned.bam"; then
    log "unaligned bam"
    "$SAMTOOLS" reset -o "$OUT/bam/tumor_small.unaligned.bam" "$OUT/bam/tumor_small.namesorted.bam"
  fi
  if need "$OUT/bam/tumor_R2.fastq.gz"; then
    log "tumor fastq"
    "$SAMTOOLS" fastq -n -1 "$OUT/bam/tumor_R1.fastq.gz" -2 "$OUT/bam/tumor_R2.fastq.gz" \
      -0 /dev/null -s /dev/null "$OUT/bam/tumor_small.namesorted.bam"
  fi
fi

# ---------------------------------------------------------------- 3. RNA
RNA_SRC=$TMP/RNAseq_Tumor/aligned/RNAseq_Tumor.bam
if [[ -s $RNA_SRC ]] && need "$OUT/rna/rna.bam.bai"; then
  log "rna bam"
  # Both mates mapped to chr17 inside the window; leave room at the end for spliced mates.
  lim=$((END - 100000))
  { "$SAMTOOLS" view -H "$RNA_SRC" | grep '^@HD' || true
    echo "$HDR_SQ"
    "$SAMTOOLS" view -H "$RNA_SRC" | grep -vE '^@(HD|SQ)'
    "$SAMTOOLS" view -F 0x904 "$RNA_SRC" "$CHR:1-$END" \
      | awk -F'\t' -v lim=$lim '$7=="=" && $4<=lim && $8<=lim'
  } | "$SAMTOOLS" view -b -o "$OUT/rna/rna.raw.bam" -
  n=$("$SAMTOOLS" view -c "$OUT/rna/rna.raw.bam")
  if (( n > RNA_MAX_READS )); then
    frac=$(awk -v m=$RNA_MAX_READS -v n=$n 'BEGIN{printf "%.4f", m/n}')
    log "  $n reads > $RNA_MAX_READS, subsampling to $frac"
    "$SAMTOOLS" view -b -s "11${frac#0}" "$OUT/rna/rna.raw.bam" \
      | "$SAMTOOLS" sort -o "$OUT/rna/rna.bam" -
  else
    "$SAMTOOLS" sort -o "$OUT/rna/rna.bam" "$OUT/rna/rna.raw.bam"
  fi
  "$SAMTOOLS" index "$OUT/rna/rna.bam"
  rm -f "$OUT/rna/rna.raw.bam"
fi
# Only the first RNA_SMALL_PAIRS pairs are kept (collate output is in name-hash order, so this
# is a spread-out sample, not one locus). 50k pairs is plenty for kallisto, HISAT2, the
# strandedness check and FASTQ QC; the full ~195k pairs made every RNA test ~4x slower.
RNA_SMALL_PAIRS=${RNA_SMALL_PAIRS:-50000}
if [[ -s $OUT/rna/rna.bam ]] && need "$OUT/rna/rna_small_R2.fastq.gz"; then
  log "rna fastq (first $RNA_SMALL_PAIRS pairs)"
  "$SAMTOOLS" collate -u -O "$OUT/rna/rna.bam" "$OUT/rna/collate_tmp" \
    | "$SAMTOOLS" fastq -n -1 "$OUT/rna/full_R1.fastq" -2 "$OUT/rna/full_R2.fastq" \
        -0 /dev/null -s /dev/null -
  for r in 1 2; do
    head -n $((4 * RNA_SMALL_PAIRS)) "$OUT/rna/full_R$r.fastq" | gzip -c > "$OUT/rna/rna_small_R$r.fastq.gz"
  done
  rm -f "$OUT/rna/full_R1.fastq" "$OUT/rna/full_R2.fastq"
fi

# ---------------------------------------------------------------- 4. bisulfite (simulated)
if need "$OUT/bisulfite/bs_R2.fastq.gz"; then
  log "simulate bisulfite reads"
  python3 "$REPO/tests/data/simulate_bisulfite.py" --fasta "$FA" --chrom "$CHR" \
    --start 7000000 --end 8000000 --pairs 20000 --seed 1 --out "$OUT/bisulfite/bs"
fi

# ---------------------------------------------------------------- 5. HLA fixtures
HT=$TMP/hla_typing
for s in tumor normal; do
  [[ -s $HT/optitype_$s/optitype_${s}_result.tsv ]] && cp "$HT/optitype_$s/optitype_${s}_result.tsv" "$OUT/hla/"
  [[ -s $HT/phlat_$s/phlat_${s}_HLA.sum ]] && cp "$HT/phlat_$s/phlat_${s}_HLA.sum" "$OUT/hla/"
done
# HLA-HD was not run. This file is SYNTHETIC: it only exercises the parser in
# extract_hla_alleles (DPA1/DPB1/DRB3-5 rows); the alleles are common placeholders.
if need "$OUT/hla/hlahd_synthetic_final.result.txt"; then
  printf '%s\n' \
    $'A\tHLA-A*11:01:01\tHLA-A*29:02:01' \
    $'B\tHLA-B*08:01:01\tHLA-B*45:01:01' \
    $'C\tHLA-C*06:02:01\tHLA-C*07:01:01' \
    $'DRB1\tHLA-DRB1*03:01:01\tHLA-DRB1*04:03:01' \
    $'DQB1\tHLA-DQB1*02:01:01\tHLA-DQB1*03:02:01' \
    $'DPA1\tHLA-DPA1*01:03:01\t-' \
    $'DPB1\tHLA-DPB1*04:01:01\tHLA-DPB1*02:01:02' \
    $'DRB3\tHLA-DRB3*01:01:02\t-' \
    $'DRB4\tHLA-DRB4*01:03:01\t-' \
    $'DRB5\tNot typed\tNot typed' > "$OUT/hla/hlahd_synthetic_final.result.txt"
fi
# Class I alleles from OptiType on the normal (HCC1395_BL), one per line.
if [[ -s $OUT/hla/optitype_normal_result.tsv ]] && need "$OUT/hla/alleles_classI.txt"; then
  awk -F'\t' 'NR==2{for(i=2;i<=7;i++) if($i!="") print "HLA-"$i}' \
    "$OUT/hla/optitype_normal_result.tsv" | sort -u > "$OUT/hla/alleles_classI.txt"
fi

# ---------------------------------------------------------------- 6. SV fixtures (hand-crafted)
if need "$OUT/sv/blocklist.bedpe"; then   # the last file that it writes
  log "SV fixtures"
  python3 "$REPO/tests/data/make_sv_fixtures.py" --fai "$FA.fai" --out "$OUT/sv"
fi

# ---------------------------------------------------------------- 7. text fixtures
need "$OUT/text/table.tsv" && printf 'chrom\tpos\tref\talt\tgene\nchr17\t7674220\tC\tT\tTP53\nchr17\t7675088\tC\tT\tTP53\n' > "$OUT/text/table.tsv"
need "$OUT/text/lines_a.txt" && printf 'alpha\nbeta\n' > "$OUT/text/lines_a.txt"
need "$OUT/text/lines_b.txt" && printf 'gamma\ndelta\n' > "$OUT/text/lines_b.txt"
need "$OUT/text/disclaimer.txt" && echo '# Research use only. Not for clinical decisions.' > "$OUT/text/disclaimer.txt"
need "$OUT/intervals/region.bed" && printf '%s\t0\t%s\n' "$CHR" "$END" > "$OUT/intervals/region.bed"
need "$OUT/intervals/tp53.bed" && printf '%s\t7661778\t7687538\tTP53\n' "$CHR" > "$OUT/intervals/tp53.bed"

# ---------------------------------------------------------------- 7b. header fix-ups
# The source gnomAD common-SNP VCF has no header; give the clipped copy a minimal one.
G="$OUT/known/gnomad_common_snps.vcf"
if [ -s "$G" ] && ! head -1 "$G" | grep -q '^##fileformat'; then
  log "add header to gnomad_common_snps.vcf"
  {
    echo '##fileformat=VCFv4.2'
    echo '##source=analysis-wdls_test_inputs_minimal_header'
    awk '{printf "##contig=<ID=%s,length=%s>\n", $1, $2}' "$OUT/ref/mini.fa.fai"
    grep -v '^#' "$G" | cut -f8 | tr ';' '\n' | awk -F= '!s[$1]++ {
      if (NF==1) printf "##INFO=<ID=%s,Number=0,Type=Flag,Description=\"from gnomAD\">\n", $1;
      else printf "##INFO=<ID=%s,Number=.,Type=String,Description=\"from gnomAD\">\n", $1 }'
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
    grep -v '^#' "$G"
  } > "$G.tmp" && mv "$G.tmp" "$G"
fi

# ---------------------------------------------------------------- 7c. reduced inputs for slow tools
# Smaller or region-restricted inputs so the slowest tests stay fast without losing what they check.

# strelka / manta --callRegions: ~550 kb around TP53 (chr17:7,661,778-7,687,538), so the
# TP53 hotspot that test_strelka asserts on is inside.
if need "$OUT/intervals/call_regions.bed.gz.tbi"; then
  log "call_regions bed"
  printf 'chr17\t7400000\t7950000\n' | "$BGZIP" -c > "$OUT/intervals/call_regions.bed.gz"
  "$TABIX" -f -p bed "$OUT/intervals/call_regions.bed.gz"
fi

# A normal subset to pair with tumor_small.bam (smoove), with the same ~1/3 fraction.
if [[ -s $OUT/bam/normal.bam ]] && need "$OUT/bam/normal_small.bam.bai"; then
  log "normal_small subset"
  n=$("$SAMTOOLS" view -c -F 0x900 "$OUT/bam/normal.bam")
  frac=$(awk -v n=$n 'BEGIN{f=200000/n; if (f>1) f=0.9999; printf "%.4f", f}')
  "$SAMTOOLS" view -b -s "7${frac#0}" -o "$OUT/bam/normal_small.bam" "$OUT/bam/normal.bam"
  "$SAMTOOLS" index "$OUT/bam/normal_small.bam"
fi

# ~25k-pair unaligned BAM for bwa-mem2 (sequence_align_and_tag). Subsampling by read-name
# hash keeps mates together. The seed must differ from the one that made tumor_small (7):
# with the same seed, the hashes are already all below 1/3, so 0.25 would keep 75%.
if [[ -s $OUT/bam/tumor_small.unaligned.bam ]] && need "$OUT/bam/tumor_tiny.unaligned.bam"; then
  log "tumor_tiny unaligned bam"
  "$SAMTOOLS" view -b -s 11.25 -o "$OUT/bam/tumor_tiny.unaligned.bam" "$OUT/bam/tumor_small.unaligned.bam"
fi

# tumor_small restricted to the call_regions window around TP53 (~30k reads), for the bqsr
# workflow. It builds its scatter intervals from the dict, so the reads are what get restricted.
if [[ -s $OUT/bam/tumor_small.bam ]] && need "$OUT/bam/tumor_tp53.bam.bai"; then
  log "tumor_tp53 slice"
  "$SAMTOOLS" view -b -o "$OUT/bam/tumor_tp53.bam" "$OUT/bam/tumor_small.bam" chr17:7400001-7950000
  "$SAMTOOLS" index "$OUT/bam/tumor_tp53.bam"
fi

# ---------------------------------------------------------------- 8. manifest
log "manifest"
python3 - "$OUT" <<'EOF'
import hashlib, json, os, sys
root = sys.argv[1]
files = {}
for d, _, fs in os.walk(root):
    for f in sorted(fs):
        p = os.path.join(d, f)
        rel = os.path.relpath(p, root)
        if rel == "manifest.json" or f.endswith((".log",)) or f.startswith("."):
            continue
        h = hashlib.sha256()
        with open(p, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
        files[rel] = {"bytes": os.path.getsize(p), "sha256": h.hexdigest()}
json.dump(dict(sorted(files.items())), open(os.path.join(root, "manifest.json"), "w"), indent=1)
print(f"{len(files)} files, {sum(v['bytes'] for v in files.values())/1e6:.1f} MB", file=sys.stderr)
EOF
du -sh "$OUT"/* >&2
log "stage B done"
