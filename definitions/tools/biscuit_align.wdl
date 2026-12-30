version 1.0

task biscuitAlign {
  input {
    File reference_index
    File fastq1
    File fastq2
    String read_group_id
    Int cores = 12
    Int memory_gb = 32
    Int preemptible_tries = 1
  }

  Int space_needed_gb = 10 + round(2*size([reference_index, fastq1, fastq2], "GB"))
  Int sort_mem_gb = if memory_gb > 3 then memory_gb / 4 else 1
  runtime {
    preemptible: preemptible_tries
    maxRetries: 2
    memory: "~{memory_gb}GB"
    cpu: cores
    docker: "mgibio/biscuit:0.3.8"
    disks: "local-disk ~{space_needed_gb} SSD"
    bootDiskSizeGb: space_needed_gb
  }

  command <<<
    set -eou pipefail
    /usr/bin/biscuit align -t ~{cores} -M -R "~{read_group_id}" "~{reference_index}" "~{fastq1}" "~{fastq2}" \
    | /usr/bin/sambamba view -S -f bam -l 0 /dev/stdin \
    | /usr/bin/sambamba sort -t ~{cores} -m ~{sort_mem_gb}G -o "aligned.bam" /dev/stdin
  >>>

  output {
    File aligned_bam = "aligned.bam"
  }
}
