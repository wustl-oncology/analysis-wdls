#!/usr/bin/env bash
# Stage A of the test-input build: everything that must read from /storage1.
# READ-ONLY on REF and RES; writes only under test_inputs/.
# Window: chr17:1-8,500,000, written as contig "chr17" (length 8,500,000), so
# coordinates are unchanged and real data can be clipped without realignment.
# Idempotent: skips any output that already exists. Re-run after deleting a file to rebuild it.
set -euo pipefail

# path to a "reference bundle". For this build, we used
# /storage1/fs1/timley/Active/aml_ppg/analysis/tmp/reference_bundles/human_GRCh38_ens105
# many of the steps are documented at https://github.com/genome/analysis-workflows/wiki/Gathering-input-files
REF=${REF:?set REF to a reference bundle} #/path/to/refbundle
# path to a somatic build that contains tumor normal crams and somatic pipeline results
# for this run, we used the HCC1395 cell line, with data from
# /storage1/fs1/timley/Active/aml_ppg/gms_data/model_data/0f64bc9e533e4126ab37eb8856c33ea6/buildb0e2a988c6a442b8be0136db8f543733/results
RES=${RES:?set RES to the results of a somatic build} #/path/to/somatic_build
REPO=$(cd "$(dirname "$0")/../.." && pwd)
OUT=$REPO/test_inputs
SAMTOOLS=${SAMTOOLS:-samtools}
BCFTOOLS=${BCFTOOLS:-bcftools}
TABIX=${TABIX:-tabix}
BGZIP=${BGZIP:-bgzip}
FA=$REF/reference_genome/all_sequences.fa
CHR=chr17
END=8500000
MAX_READS=${MAX_READS:-1500000}   # per sample, after clipping; pair-consistent subsample above this

log() { echo "[$(date +%H:%M:%S)] $*" >&2; }
# need FILE: true if FILE has to be built. If the build then stops partway, FILE is deleted, so that
# the next run doesn't mistake a half-written file for a finished one.
BUILDING=
need() { if [[ -s $1 ]]; then BUILDING=; return 1; else BUILDING=$1; fi; }
trap '[[ $? -eq 0 || -z $BUILDING ]] || rm -f "$BUILDING"' EXIT
trap 'exit 130' INT
trap 'exit 143' TERM HUP
mkdir -p "$OUT"/{ref,annotation,intervals,bam,vcf,known,cnvkit,readcount,misc,hla,rna}

# ---------------------------------------------------------------- reference
if need "$OUT/ref/mini.fa"; then
  log "mini reference"
  "$SAMTOOLS" faidx "$FA" "$CHR:1-$END" | sed "1s/.*/>$CHR/" > "$OUT/ref/mini.fa"
  "$SAMTOOLS" faidx "$OUT/ref/mini.fa"
  "$SAMTOOLS" dict -a GRCh38 -s "Homo sapiens" -o "$OUT/ref/mini.dict" "$OUT/ref/mini.fa"
fi
HDR_SQ=$(grep '^@SQ' "$OUT/ref/mini.dict")
VCF_CONTIG="##contig=<ID=$CHR,length=$END,assembly=GRCh38>"

# Clip a bgzipped+indexed VCF to the window and swap its contig lines for the mini contig.
clip_vcf() {  # in out
  local in=$1 out=$2
  need "$out" || return 0
  log "vcf $(basename "$out")"
  local h; h=$(mktemp)
  "$BCFTOOLS" view -h "$in" | grep -v '^##contig=' | awk -v c="$VCF_CONTIG" '/^#CHROM/{print c} {print}' > "$h"
  "$BCFTOOLS" view -r "$CHR:1-$END" "$in" -Ou | "$BCFTOOLS" reheader -h "$h" | "$BCFTOOLS" view -Oz -o "$out"
  # Fallback for Ensembl/b37-style contig names ("17" instead of "chr17").
  if [[ $("$BCFTOOLS" view -H "$out" | wc -l) -eq 0 ]]; then
    local alt=${CHR#chr} map; map=$(mktemp); printf '%s\t%s\n' "$alt" "$CHR" > "$map"
    if [[ $("$BCFTOOLS" view -H -r "$alt:1-$END" "$in" 2>/dev/null | wc -l) -gt 0 ]]; then
      log "  no $CHR records; retrying with contig $alt renamed to $CHR"
      "$BCFTOOLS" view -r "$alt:1-$END" "$in" -Ou | "$BCFTOOLS" annotate --rename-chrs "$map" -Ou \
        | "$BCFTOOLS" reheader -h "$h" | "$BCFTOOLS" view -Oz -o "$out"
    fi
    rm -f "$map"
  fi
  "$TABIX" -f -p vcf "$out"
  rm -f "$h"
}

# Clip a Picard interval_list (1-based, closed) to the window with the mini header.
clip_il() {  # in out
  need "$2" || return 0
  log "interval_list $(basename "$2")"
  { grep '^@HD' "$1" || true; echo "$HDR_SQ"
    awk -v c=$CHR -v e=$END '!/^@/ && $1==c && $3<=e' "$1"; } > "$2"
}

# ---------------------------------------------------------------- intervals
clip_il "$REF/capture_reagents/IDT_xGen_Lockdown_Exome_v1.baits.interval_list"   "$OUT/intervals/baits.interval_list"
clip_il "$REF/capture_reagents/IDT_xGen_Lockdown_Exome_v1.targets.interval_list" "$OUT/intervals/targets.interval_list"
clip_il "$REF/qc_regions/acmg_genes.interval_list" "$OUT/intervals/acmg.interval_list"
clip_il "$REF/qc_regions/clinvar.interval_list"    "$OUT/intervals/clinvar.interval_list"
clip_il "$REF/rna_seq_annotation/Homo_sapiens.GRCh38.105.ribo_intervals" "$OUT/annotation/ribo.interval_list"
for f in "$RES"/*.target.bed "$RES"/*.antitarget.bed; do
  [[ -e $f ]] || continue
  case $f in *.antitarget.bed) o=cnvkit_antitarget.bed ;; *) o=cnvkit_target.bed ;; esac
  need "$OUT/intervals/$o" && awk -v c=$CHR -v e=$END '$1==c && $3<=e' "$f" > "$OUT/intervals/$o"
done

# ---------------------------------------------------------------- annotation
if need "$OUT/annotation/mini.gtf"; then
  log "gtf"
  # keep only genes that lie entirely inside the window
  awk -F'\t' -v c=$CHR '$1==c' "$REF/rna_seq_annotation/Homo_sapiens.GRCh38.105.gtf" > "$OUT/annotation/chr17.tmp.gtf"
  awk -F'\t' -v e=$END '
    NR==FNR { if ($3=="gene" && $5<=e && match($9,/gene_id "[^"]+"/)) keep[substr($9,RSTART,RLENGTH)]=1; next }
    match($9,/gene_id "[^"]+"/) && (substr($9,RSTART,RLENGTH) in keep)' \
    "$OUT/annotation/chr17.tmp.gtf" "$OUT/annotation/chr17.tmp.gtf" > "$OUT/annotation/mini.gtf"
  rm "$OUT/annotation/chr17.tmp.gtf"
fi
need "$OUT/annotation/refFlat.txt" && awk -F'\t' -v c=$CHR -v e=$END '$3==c && $6<=e' \
  "$REF/rna_seq_annotation/Homo_sapiens.GRCh38.105.refFlat.txt" > "$OUT/annotation/refFlat.txt"
if need "$OUT/annotation/cdna_mini.fa"; then
  log "cdna + transcriptToGene"
  grep -o 'transcript_id "[^"]*"' "$OUT/annotation/mini.gtf" | cut -d'"' -f2 | sort -u > "$OUT/annotation/transcripts.txt"
  gzip -cd "$REF/rna_seq_annotation/Homo_sapiens.GRCh38.cdna.all.fa.gz" | awk '
    NR==FNR { k[$1]=1; next }
    /^>/ { id=substr($1,2); sub(/\.[0-9]+$/,"",id); p=(id in k) } p' \
    "$OUT/annotation/transcripts.txt" - > "$OUT/annotation/cdna_mini.fa"
  awk -F'\t' 'NR==FNR { k[$1]=1; next } FNR==1 || ($1 in k) { print; next } { t=$1; sub(/\.[0-9]+$/,"",t); if (t in k) print }' \
    "$OUT/annotation/transcripts.txt" "$REF/rna_seq_annotation/ensembl105.transcriptToGene.tsv" > "$OUT/annotation/transcriptToGene.tsv"
fi
need "$OUT/annotation/synonyms.tsv" && cp "$REF/reference_genome/chromAlias.ensembl.txt" "$OUT/annotation/synonyms.tsv"
need "$OUT/misc/adapters.fa" && cp "$REF/misc/illumina_multiplex.fa" "$OUT/misc/adapters.fa"

# VEP cache: skipped for now (user decision); VEP-dependent tests are skipped.

# ---------------------------------------------------------------- known variants
K=$REF/known_variants
clip_vcf "$K/docm.vcf.gz"                                   "$OUT/known/docm.vcf.gz"
clip_vcf "$K/Homo_sapiens_assembly38.dbsnp138.vcf.gz"       "$OUT/known/dbsnp.vcf.gz"
clip_vcf "$K/Homo_sapiens_assembly38.known_indels.vcf.gz"   "$OUT/known/known_indels.vcf.gz"
clip_vcf "$K/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz" "$OUT/known/mills.vcf.gz"
clip_vcf "$K/gnomad_fixed_b38_exome.vcf.gz"                 "$OUT/known/gnomad_exome.vcf.gz"
clip_vcf "$K/omni25-ld-pruned-20000-2000-0.5-annotated.wchr.sites_only.b38.autosomes_only.vcf.gz" "$OUT/known/omni_sites.vcf.gz"
if need "$OUT/known/gnomad_common_snps.vcf"; then
  log "gnomad common snps (plain vcf)"
  awk -v c=$CHR -v e=$END -v ct="$VCF_CONTIG" '
    /^##contig=/ {next} /^#CHROM/ {print ct} /^#/ {print; next} $1==c && $2<=e' \
    "$K/GRC-human-build38_gnomad_exome_common_snps.vcf" > "$OUT/known/gnomad_common_snps.vcf"
fi

# ---------------------------------------------------------------- result VCFs
for n in mutect strelka varscan pindel; do
  for k in full filtered; do
    for f in "$RES/${n}_${k}.vcf.gz" "$RES/${n}.${k}.vcf.gz"; do
      [[ -e $f ]] && clip_vcf "$f" "$OUT/vcf/${n}_${k}.vcf.gz" && break
    done
  done
done
for f in "$RES"/docm_filtered_variants.vcf.gz "$RES"/annotated.bam_readcount.vcf.gz "$RES"/annotated_filtered.vcf.gz \
         "$RES"/somaticSV.vcf.gz "$RES"/diploidSV.vcf.gz "$RES"/candidateSV.vcf.gz "$RES"/candidateSmallIndels.vcf.gz; do
  [[ -e $f ]] && clip_vcf "$f" "$OUT/vcf/$(basename "$f")"
done

# ---------------------------------------------------------------- tables
clip_tsv() {  # in out chromcol poscol  (keeps line 1 as header)
  need "$2" || return 0
  awk -F'\t' -v c=$CHR -v e=$END -v cc="$3" -v pc="$4" 'FNR==1 || ($cc==c && $pc<=e)' "$1" > "$2"
}
[[ -e $RES/variants.annotated.tsv ]] && clip_tsv "$RES/variants.annotated.tsv" "$OUT/readcount/variants.annotated.tsv" 1 2
for f in "$RES"/*_bam_readcount_snv.tsv "$RES"/*_bam_readcount_indel.tsv; do
  [[ -e $f ]] || continue
  need "$OUT/readcount/$(basename "$f")" && awk -F'\t' -v c=$CHR -v e=$END '$1==c && $2<=e' "$f" > "$OUT/readcount/$(basename "$f")"
done
for f in reference.cnn tumor.bam.cnr tumor.bam.cns tumor.bam.targetcoverage.cnn tumor.bam.antitargetcoverage.cnn; do
  [[ -e $RES/$f ]] && clip_tsv "$RES/$f" "$OUT/cnvkit/$f" 1 3
done

# ---------------------------------------------------------------- alignments
# Primary, properly placed pairs only (both mates inside the window, no supplementary/secondary),
# SA/MC/XA tags dropped, @SQ replaced by the mini dict, then a name-hash subsample if large.
clip_bam() {  # sample
  local s=$1 o=$OUT/bam/$1.bam
  need "$o" || return 0
  log "bam $s"
  local lim=$((END - 1000)) raw=$OUT/bam/$s.raw.bam
  "$SAMTOOLS" view -H -T "$FA" "$RES/$s.bam.cram" > "$OUT/bam/$s.hdr.sam"
  { grep '^@HD' "$OUT/bam/$s.hdr.sam" || true; echo "$HDR_SQ"
    grep -vE '^@(HD|SQ)' "$OUT/bam/$s.hdr.sam"; } > "$OUT/bam/$s.hdr2.sam"
  { cat "$OUT/bam/$s.hdr2.sam"
    "$SAMTOOLS" view -F 0x900 -T "$FA" "$RES/$s.bam.cram" "$CHR:1-$END" \
      | awk -F'\t' -v OFS='\t' -v lim=$lim '$7=="=" && $4<=lim && $8<=lim {
          out=$1; for (i=2;i<=11;i++) out=out OFS $i
          for (i=12;i<=NF;i++) if ($i !~ /^(SA|MC|XA):/) out=out OFS $i
          print out }'
  } | "$SAMTOOLS" view -b -o "$raw" -
  local n; n=$("$SAMTOOLS" view -c "$raw")
  if (( n > MAX_READS )); then
    local frac; frac=$(awk -v m=$MAX_READS -v n=$n 'BEGIN{printf "%.4f", m/n}')
    log "  $n reads > $MAX_READS, subsampling to fraction $frac"
    "$SAMTOOLS" view -b -s "42${frac#0}" -o "$o" "$raw"
  else
    mv "$raw" "$o"
  fi
  "$SAMTOOLS" index "$o"
  rm -f "$raw" "$OUT/bam/$s.hdr.sam" "$OUT/bam/$s.hdr2.sam"
}
clip_bam tumor
clip_bam normal

# HLA-region BAMs for OptiType/PHLAT: decode the CRAMs already cut by tmp/hla_typing.sh
# (they need the full reference) into BAMs that keep the full header.
for s in tumor normal; do
  in=$REPO/tmp/hla_typing/$s.hla.cram
  [[ -e $in ]] || continue
  if need "$OUT/hla/${s}_hla.bam"; then
    log "hla bam $s"
    "$SAMTOOLS" view -b -T "$FA" -o "$OUT/hla/${s}_hla.bam" "$in"
    "$SAMTOOLS" index "$OUT/hla/${s}_hla.bam"
  fi
done

log "stage A done"
du -sh "$OUT"/* >&2
