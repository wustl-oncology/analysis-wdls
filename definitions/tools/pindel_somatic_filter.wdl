version 1.0

task pindelSomaticFilter {
  input {
    File reference
    File reference_fai
    File reference_dict
    File pindel_output_summary
    Int memory_gb = 16
    Int preemptible_tries = 1
  }

  Int space_needed_gb = 10 + round(size([reference, reference_fai, reference_dict, pindel_output_summary], "GB"))
  runtime {
    preemptible: preemptible_tries
    maxRetries: 2
    memory: "~{memory_gb}GB"
    docker: "mgibio/cle:v1.4.2"
    disks: "local-disk ~{space_needed_gb} SSD"
  }

  command <<<
    /usr/bin/perl /usr/bin/write_pindel_filter_config.pl ~{pindel_output_summary} ~{reference} "$PWD"
    /usr/bin/perl /usr/bin/somatic_indelfilter.pl filter.config
  >>>

  output {
    File vcf = "pindel.out.vcf"
  }
}
