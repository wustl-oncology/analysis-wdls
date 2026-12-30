version 1.0

task pvacseqCombineVariants {
  input {
    File reference
    File reference_fai
    File reference_dict
    File germline_vcf
    File germline_vcf_tbi
    File somatic_vcf
    File somatic_vcf_tbi
    Int memory_gb = 9
    Int preemptible_tries = 1
  }

  Float reference_size = size([reference, reference_fai, reference_dict], "GB")
  Float vcf_size = size([germline_vcf, germline_vcf_tbi, somatic_vcf, somatic_vcf_tbi], "GB")
  Int space_needed_gb = 10 + round(reference_size + 2*vcf_size)
  Int jvm_mem_gb = if memory_gb > 1 then memory_gb - 1 else 1
  runtime {
    preemptible: preemptible_tries
    maxRetries: 2
    memory: "~{memory_gb}GB"
    bootDiskSizeGb: 25
    docker: "mgibio/gatk-cwl:3.6.0"
    disks: "local-disk ~{space_needed_gb} SSD"
  }

  String outfile = "combined_somatic_plus_germline.vcf"
  command <<<
    /usr/bin/java -Xmx~{jvm_mem_gb}g -jar /opt/GenomeAnalysisTK.jar -T CombineVariants \
    --assumeIdenticalSamples -o ~{outfile} \
    -R ~{reference} \
    -V ~{germline_vcf} \
    -V ~{somatic_vcf}
  >>>

  output { File combined_vcf = outfile }
}
