version 1.0

task splitNCigarReads {
  input {
    File reference
    File reference_fai
    File reference_dict

    File bam
    File bam_bai

    File vcf
    File vcf_tbi

    String output_bam_basename = "split_n_cigar"
    Int memory_gb = 8
    Int preemptible_tries = 1
  }

  Int space_needed_gb = 10 + round(size([bam, bam_bai], "GB")*3 + size([reference, reference_fai, reference_dict], "GB"))
  Int jvm_mem_gb = if memory_gb > 2 then memory_gb - 2 else 1
  runtime {
    preemptible: preemptible_tries
    maxRetries: 2
    docker: "broadinstitute/gatk:4.6.1.0"
    memory: "~{memory_gb}GB"
    bootDiskSizeGb: 25
    disks: "local-disk ~{space_needed_gb} SSD"
  }

  String outfile_bam = "~{output_bam_basename}.bam"
  String outfile_bam_bai = "~{output_bam_basename}.bai"

  command <<<
    /gatk/gatk --java-options -Xmx~{jvm_mem_gb}g SplitNCigarReads -O ~{outfile_bam} \
    -R ~{reference} \
    -I ~{bam} \
    -L ~{vcf} \
    --create-output-bam-index
  >>>

  output {
    File split_n_cigar_bam = outfile_bam
    File split_n_cigar_bam_bai = outfile_bam_bai
  }
}

workflow wf {
  input {
    File reference
    File reference_fai
    File reference_dict
    File bam
    File bam_bai
    File vcf
    File vcf_tbi
    String output_bam_basename = "split_n_cigar"
  }

  call splitNCigarReads {
    input:
    reference=reference,
    reference_fai=reference_fai,
    reference_dict=reference_dict,
    bam=bam,
    bam_bai=bam_bai,
    vcf=vcf,
    vcf_tbi=vcf_tbi,
    output_bam_basename=output_bam_basename,
  }
}
