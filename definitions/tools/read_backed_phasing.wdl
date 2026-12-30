version 1.0

task readBackedPhasing {
  input {
    File bam
    File bam_index
    File reference
    File reference_fai
    File reference_dict
    File vcf
    File vcf_tbi
    Int memory_gb = 9
    Int preemptible_tries = 1
  }

  Int space_needed_gb = 10 + round(size([bam, bam_index, reference, reference_fai, reference_dict, vcf, vcf_tbi], "GB"))
  Int jvm_mem_gb = if memory_gb > 1 then memory_gb - 1 else 1
  runtime {
    preemptible: preemptible_tries
    maxRetries: 2
    docker: "mgibio/gatk-cwl:3.6.0"
    memory: "~{memory_gb}GB"
    bootDiskSizeGb: 25
    disks: "local-disk ~{space_needed_gb} SSD"
  }

  String outfile = "phased.vcf"
  command <<<
    echo "~{bam_index}"
    head -n 1 ~{bam_index}
    /usr/bin/java -Xmx~{jvm_mem_gb}g -jar /opt/GenomeAnalysisTK.jar -T ReadBackedPhasing \
    -L ~{vcf} -o ~{outfile} \
    -R ~{reference} \
    -I ~{bam} \
    -V ~{vcf}
  >>>

  output {
    File phased_vcf = outfile
  }
}

workflow wf {
  input {
    File bam
    File bam_index
    File reference
    File reference_fai
    File reference_dict
    File vcf
    File vcf_tbi
  }
  call readBackedPhasing {
    input:
    bam=bam,
    bam_index=bam_index,
    reference=reference,
    reference_fai=reference_fai,
    reference_dict=reference_dict,
    vcf=vcf,
    vcf_tbi=vcf_tbi
  }
}
