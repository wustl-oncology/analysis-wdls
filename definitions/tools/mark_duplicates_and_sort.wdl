version 1.0

task markDuplicatesAndSort {
  input {
    File bam
    String output_name = "MarkedSorted.bam"
    Int cores = 16
    #estimate 15M reads per Gb size of bam
    #markdup is listed as 2Gb per 100M reads
    Int memory_gb = round(((size(bam, "GB")*15)/100)*2)+32
    Int preemptible_tries = 1
  }
  String metrics_file_name = sub(output_name, "\.bam$", ".mark_dups_metrics.txt")
  Int space_needed_gb = 20 + round(5*size(bam, "GB"))
  # markdup and sort run at the same time, so each gets half of the cores
  Int sambamba_threads = if cores > 1 then cores / 2 else 1
  Int sort_mem_gb = if memory_gb >= 32 then 16 else (if memory_gb > 1 then memory_gb / 2 else 1)
  runtime {
    preemptible: preemptible_tries
    maxRetries: 2
    docker: "quay.io/biocontainers/sambamba:0.8.2--h98b6b92_2"
    memory: "~{memory_gb}GB"
    cpu: cores
    # add space to shift bam around via stdin/stdout and a bit more
    bootDiskSizeGb: space_needed_gb
    # add space for input bam, output bam, and a bit more
    disks: "local-disk ~{space_needed_gb} SSD"
  }

  command <<<
    set -o pipefail
    set -o errexit
    sambamba markdup -t ~{sambamba_threads} ~{bam} /dev/stdout 2>~{metrics_file_name} \
        | sambamba sort -t ~{sambamba_threads} -m ~{sort_mem_gb}G -o ~{output_name} /dev/stdin
  >>>

  output {
    File sorted_bam = output_name
    File sorted_bam_bai = output_name + ".bai"
    File metrics_file = metrics_file_name
  }
}

workflow wf {
  input {
    File bam
    String? output_name
    Int preemptible_tries = 1
  }
  call markDuplicatesAndSort {
    input:
    bam=bam,
    output_name=output_name,
    preemptible_tries=preemptible_tries
  }
}
