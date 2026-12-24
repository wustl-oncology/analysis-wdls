version 1.0

task sortVcf {
  input {
    File vcf
    File? reference_dict
    Int memory_gb = 18
    Int preemptible_tries = 1
  }

  Int space_needed_gb = 10 + round(size(vcf, "GB") + size(reference_dict, "GB"))
  Int jvm_mem_gb = if memory_gb > 2 then memory_gb - 2 else 1
  runtime {
    preemptible: preemptible_tries
    maxRetries: 2
    memory: "~{memory_gb}GB"
    docker: "broadinstitute/picard:2.23.6"
    disks: "local-disk ~{space_needed_gb} SSD"
  }

  String outfile = "sorted.vcf"
  command <<<
    /usr/bin/java -Xmx~{jvm_mem_gb}g -jar /usr/picard/picard.jar SortVcf \
    O=~{outfile} \
    I=~{vcf} \
    ~{if defined(reference_dict) then "SEQUENCE_DICTIONARY=~{reference_dict}" else ""}
  >>>

  output {
    File sorted_vcf = outfile
  }
}
