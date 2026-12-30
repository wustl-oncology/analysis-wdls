version 1.0

task normalizeVariants {
  input {
    File reference
    File reference_fai
    File reference_dict

    File vcf
    File vcf_tbi
    Int memory_gb = 9
    Int preemptible_tries = 1
  }

  Int space_needed_gb = 10 + round(size([vcf, vcf_tbi], "GB") + size([reference, reference_fai, reference_dict], "GB"))
  Int jvm_mem_gb = if memory_gb > 1 then memory_gb - 1 else 1
  runtime {
    preemptible: preemptible_tries
    maxRetries: 2
    memory: "~{memory_gb}GB"
    docker: "broadinstitute/gatk:4.1.8.1"
    disks: "local-disk ~{space_needed_gb} SSD"
  }

  command <<<
    /gatk/gatk --java-options -Xmx~{jvm_mem_gb}g LeftAlignAndTrimVariants -O normalized.vcf.gz -R ~{reference} -V ~{vcf}
  >>>

  output {
    File normalized_vcf = "normalized.vcf.gz"
    File normalized_vcf_tbi = "normalized.vcf.gz.tbi"
  }
}
