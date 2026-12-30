version 1.0

task annotsv {
  input {
    String genome_build
    File input_vcf
    String output_tsv_name = "AnnotSV.tsv"
    Array[File] snps_vcf
    Int memory_gb = 8
    Int preemptible_tries = 1
  }

  Int space_needed_gb = 10 + round(size(snps_vcf, "GB") + size(input_vcf, "GB"))
  runtime {
    preemptible: preemptible_tries
    maxRetries: 2
    memory: "~{memory_gb}GB"
    # the slim image only has the GRCh38 annotations
    docker: if genome_build == "GRCh38" then "chrisamiller/annotsv-slim:2.1" else "mgibio/annotsv-cwl:2.1"
    disks: "local-disk ~{space_needed_gb} SSD"
  }

  command <<<
    /opt/AnnotSV_2.1/bin/AnnotSV -bedtools /usr/bin/bedtools -outputDir "$PWD" \
    -genomeBuild ~{genome_build} \
    -SVinputFile ~{input_vcf} \
    -outputFile ~{output_tsv_name} \
    -vcfFiles ~{sep="," snps_vcf}
  >>>

  output {
    File sv_variants_tsv = output_tsv_name
  }
}
