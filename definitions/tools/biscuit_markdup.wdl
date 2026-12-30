version 1.0

task biscuitMarkdup {
  input {
    File bam
    File bam_bai
    Int cores = 4
    Int memory_gb = 24
    Int preemptible_tries = 1
  }

  Int space_needed_gb = 10 + round(2*size(bam, "GB"))
  Int sort_mem_gb = if memory_gb > 1 then memory_gb * 5 / 8 else 1
  runtime {
    preemptible: preemptible_tries
    maxRetries: 2
    cpu: cores
    memory: "~{memory_gb}GB"
    docker: "mgibio/biscuit:0.3.8"
    disks: "local-disk ~{space_needed_gb} SSD"
    bootDiskSizeGb: space_needed_gb
  }

  command <<<
    set -eou pipefail
    /usr/bin/biscuit markdup "~{bam}" /dev/stdout | /usr/bin/sambamba sort -t ~{cores} -m ~{sort_mem_gb}G -o "markdup.bam" /dev/stdin
  >>>

  output {
    File markdup_bam = "markdup.bam"
  }
}
