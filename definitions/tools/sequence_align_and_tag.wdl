version 1.0

import "../types.wdl"  # !UnusedImport

task sequenceAlignAndTag {
  input {
    SequenceData unaligned
    TrimmingOptions? trimming
    File reference
    File reference_alt
    File reference_amb
    File reference_ann
    File reference_bwt
    File reference_pac
    File reference_0123
    # 24 bwa cores + 1 for samblaster + 2 for samtools view
    Int cores = 27
    # mem values tested on a 60x WGS bam with up to 30 cores. Lower values would
    # be fine for exome if we ever want to optimize to that extent
    # Mem does not seem to be as dependent on # of cores as I expected
    Int memory_gb = 76
    Int preemptible_tries = 1
  }

  # Disk space
  Float data_size = size([unaligned.sequence.bam, unaligned.sequence.fastq1, unaligned.sequence.fastq2], "GB")
  Float reference_size = size([reference, reference_alt, reference_amb, reference_ann, reference_bwt, reference_pac, reference_0123], "GB")
  Int space_needed_gb = 10 + ceil(5*data_size + reference_size)
  Int bwa_cores = if cores > 3 then cores - 3 else 1
  Int samtools_cores = if cores > 2 then 2 else 1
  Int jvm_mem_gb = if memory_gb >= 16 then 4 else 1
  runtime {
    preemptible: preemptible_tries
    maxRetries: 2
    docker: "mgibio/alignment_helper-cwl:2.2.1"
    memory: "~{memory_gb}GB"
    cpu: cores
    bootDiskSizeGb: space_needed_gb
    disks: "local-disk ~{space_needed_gb} SSD"
  }

  String outname = "refAligned.bam"
  command <<<
    set -o pipefail
    set -o errexit
    set -o nounset

    # destructure unaligned
    MODE=~{if defined(unaligned.sequence.bam) then "bam" else "fastq" }
    BAM="~{unaligned.sequence.bam}"
    FASTQ1="~{unaligned.sequence.fastq1}"
    FASTQ2="~{unaligned.sequence.fastq2}"
    REFERENCE="~{reference}"
    READGROUP="~{unaligned.readgroup}"
    # destructure trimming
    RUN_TRIMMING=~{if defined(trimming) then "true" else "false"}
    TRIMMING_ADAPTERS=~{if defined(trimming) then "~{select_first([trimming]).adapters}" else ""}
    TRIMMING_ADAPTER_MIN_OVERLAP=~{if defined(trimming) then "~{select_first([trimming]).min_overlap}" else ""}

    # The bwa-mem2 launcher picks the AVX512 build on any CPU that has AVX512, but that build
    # only starts on Intel CPUs. The AVX2 build also runs on AMD, and gives the same alignments.
    BWA=/usr/local/bin/bwa-mem2
    if ! "$BWA" version > /dev/null 2>&1; then
        BWA=/usr/local/bin/bwa-mem2.avx2
        echo "bwa-mem2 does not start on this CPU, using $BWA" >&2
    fi

    function bwa_blast_view () {
        "$BWA" mem -K 100000000 -t ~{bwa_cores} -Y -p -R "$READGROUP" "$REFERENCE" /dev/stdin \
            | /usr/local/bin/samblaster -a --addMateTags \
            | /opt/samtools/bin/samtools view -@ ~{samtools_cores} -b -S /dev/stdin
    }

    # flexbar looks for updates on a server that no longer answers. The wget it starts keeps the pipe
    # to bwa-mem2 open until it gives up, so the check has to be off. (With this option flexbar
    # prints an empty line before the first read, which bwa-mem2 skips.)
    if [[ "$MODE" == "fastq" ]]; then
        if [[ "$RUN_TRIMMING" == "false" ]]; then
            "$BWA" mem -K 100000000 -t ~{bwa_cores} -Y -R "$READGROUP" "$REFERENCE" $FASTQ1 $FASTQ2 \
                | /usr/local/bin/samblaster -a --addMateTags \
                | /opt/samtools/bin/samtools view -@ ~{samtools_cores} -b -S /dev/stdin > "~{outname}"
        else
            /opt/flexbar/flexbar --version-check OFF --adapters "$TRIMMING_ADAPTERS" --reads "$FASTQ1" --reads2 "$FASTQ2" --adapter-trim-end RIGHT --adapter-min-overlap "$TRIMMING_ADAPTER_MIN_OVERLAP" --adapter-error-rate 0.1 --max-uncalled 300 --stdout-reads \
                | bwa_blast_view > "~{outname}"
        fi
    fi
    if [[ "$MODE" == "bam" ]]; then
        if [[ "$RUN_TRIMMING" == "false" ]]; then
            /usr/bin/java -Xmx~{jvm_mem_gb}g -jar /opt/picard/picard.jar SamToFastq I=$BAM INTERLEAVE=true INCLUDE_NON_PF_READS=true FASTQ=/dev/stdout \
                | bwa_blast_view > "~{outname}"
        else
            /usr/bin/java -Xmx~{jvm_mem_gb}g -jar /opt/picard/picard.jar SamToFastq I=$BAM INTERLEAVE=true INCLUDE_NON_PF_READS=true FASTQ=/dev/stdout \
                | /opt/flexbar/flexbar --version-check OFF --adapters "$TRIMMING_ADAPTERS" --reads - --interleaved --adapter-trim-end RIGHT --adapter-min-overlap "$TRIMMING_ADAPTER_MIN_OVERLAP" --adapter-error-rate 0.1 --max-uncalled 300 --stdout-reads \
                | bwa_blast_view > "~{outname}"
        fi
    fi
  >>>

  output {
    File aligned_bam = outname
  }
}

workflow wf {
  input {
    SequenceData unaligned
    TrimmingOptions? trimming
    File reference
    File reference_alt
    File reference_amb
    File reference_ann
    File reference_bwt
    File reference_pac
    File reference_0123
  }
  call sequenceAlignAndTag {
    input:
    unaligned=unaligned,
    trimming=trimming,
    reference=reference,
    reference_alt=reference_alt,
    reference_amb=reference_amb,
    reference_ann=reference_ann,
    reference_bwt=reference_bwt,
    reference_pac=reference_pac,
    reference_0123=reference_0123
  }
}
