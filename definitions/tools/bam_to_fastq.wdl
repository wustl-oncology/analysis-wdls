version 1.0

task bamToFastq {
  input {
    File bam
    Int memory_gb = 6
    Int preemptible_tries = 1
  }

  # ran into issue at 3*, bump to 10*
  Int space_needed_gb = 10 + round(10*size(bam, "GB"))
  Int jvm_mem_gb = if memory_gb > 2 then memory_gb - 2 else 1
  runtime {
    preemptible: preemptible_tries
    maxRetries: 2
    docker: "mgibio/rnaseq:1.0.0"
    cpu: 1
    memory: "~{memory_gb}GB"
    bootDiskSizeGb: 25
    disks: "local-disk ~{space_needed_gb} SSD"
  }

  command <<<
    /usr/bin/java -Xmx~{jvm_mem_gb}g -jar /opt/picard/picard.jar SamToFastq VALIDATION_STRINGENCY=SILENT \
        F=read1.fastq F2=read2.fastq I=~{bam}
  >>>

  output {
    File fastq1 = "read1.fastq"
    File fastq2 = "read2.fastq"
    Array[File] fastqs = ["read1.fastq", "read2.fastq"]
  }
}

workflow wf {
  input { File bam }
  call bamToFastq { input: bam=bam }
}
