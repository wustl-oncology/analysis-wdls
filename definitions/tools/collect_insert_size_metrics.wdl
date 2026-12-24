version 1.0

task collectInsertSizeMetrics {
  input {
    File bam
    File bam_bai
    File reference
    File reference_fai
    File reference_dict
    String metric_accumulation_level
    Int memory_gb = 48
    Int preemptible_tries = 1
  }

  Int space_needed_gb = 10 + round(size([bam, bam_bai, reference, reference_fai, reference_dict], "GB"))
  Int jvm_mem_gb = if memory_gb > 1 then memory_gb * 2 / 3 else 1
  runtime {
    preemptible: preemptible_tries
    maxRetries: 2
    docker: "broadinstitute/picard:2.23.6"
    memory: "~{memory_gb}GB"
    disks: "local-disk ~{space_needed_gb} SSD"
  }

  String bamroot = basename(bam, ".bam")
  String size_metrics = "~{bamroot}.InsertSizeMetrics.txt"
  String size_histogram = "~{bamroot}.InsertSizeHistogram.pdf"
  command <<<
    /usr/bin/java -Xmx~{jvm_mem_gb}g -jar /usr/picard/picard.jar CollectInsertSizeMetrics O=~{size_metrics} H=~{size_histogram} I=~{bam} REFERENCE_SEQUENCE=~{reference} METRIC_ACCUMULATION_LEVEL=~{metric_accumulation_level}
  >>>

  output {
    File insert_size_histogram = size_histogram
    File insert_size_metrics = size_metrics
  }
}

workflow wf {
  input {
    File bam
    File bam_bai
    File reference
    File reference_fai
    File reference_dict
    String metric_accumulation_level
  }

  call collectInsertSizeMetrics {
    input:
    bam=bam,
    bam_bai=bam_bai,
    reference=reference,
    reference_fai=reference_fai,
    reference_dict=reference_dict,
    metric_accumulation_level=metric_accumulation_level
  }
}
