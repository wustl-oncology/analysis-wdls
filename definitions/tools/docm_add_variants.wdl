version 1.0

task docmAddVariants {
  input {
    File reference
    File reference_fai
    File reference_dict
    File callers_vcf
    File callers_vcf_tbi
    File docm_vcf
    File docm_vcf_tbi
    Int memory_gb = 9
    Int preemptible_tries = 1
  }
  Float reference_size = size([reference, reference_fai, reference_dict], "GB")
  Float callers_size = size([callers_vcf, callers_vcf_tbi], "GB")
  Float docm_size = size([docm_vcf, docm_vcf_tbi], "GB")
  Int space_needed_gb = 10 + round(reference_size + callers_size + docm_size)*2
  Int jvm_mem_gb = if memory_gb > 1 then memory_gb - 1 else 1
  runtime {
    preemptible: preemptible_tries
    maxRetries: 2
    memory: "~{memory_gb}GB"
    bootDiskSizeGb: 25
    docker: "mgibio/gatk-cwl:3.6.0"
    disks: "local-disk ~{space_needed_gb} SSD"
  }

  String outfile = "merged.vcf.gz"
  command <<<
    /usr/bin/java -Xmx~{jvm_mem_gb}g -jar /opt/GenomeAnalysisTK.jar -T CombineVariants \
    -genotypeMergeOptions PRIORITIZE --rod_priority_list callers,docm --setKey null -o ~{outfile} \
    -R ~{reference} --variant:callers ~{callers_vcf} --variant:docm ~{docm_vcf}
  >>>

  output {
    File merged_vcf = outfile
    File merged_vcf_tbi = outfile + ".tbi"
  }
}

workflow wf {
  input {
    File reference
    File reference_fai
    File reference_dict
    File callers_vcf
    File callers_vcf_tbi
    File docm_vcf
    File docm_vcf_tbi
  }

  call docmAddVariants {
    input:
    reference=reference,
    reference_fai=reference_fai,
    reference_dict=reference_dict,
    callers_vcf=callers_vcf,
    callers_vcf_tbi=callers_vcf_tbi,
    docm_vcf=docm_vcf,
    docm_vcf_tbi=docm_vcf_tbi
  }
}
