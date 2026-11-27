version 1.0

task pvacncProximal {
  input {
    String caller
    String sample_name
    String tumor_sample_name
    File input_vcf
    File source_mapping_tsv
    File phased_vcf
    File? phased_vcf_tbi
    File reference
    File reference_fai
    File with_e_models
    File no_e_models
    File? with_e_cds_fasta
    File? no_e_cds_fasta
    File? with_e_peptide_fasta
    File? no_e_peptide_fasta
    String docker_image = "jinglunli/pvacnc:latest"
  }

  String prefix = sample_name + "." + caller
  runtime {
    preemptible: 1
    maxRetries: 2
    memory: "32GB"
    cpu: 4
    docker: docker_image
    disks: "local-disk 100 HDD"
  }

  command <<<
    pvacnc-prepare-proximal \
      --caller ~{caller} --sample-name ~{tumor_sample_name} \
      --input-vcf ~{input_vcf} --mapping ~{source_mapping_tsv} \
      --proximal-vcf ~{phased_vcf} \
      --reference ~{reference} --reference-fai ~{reference_fai} \
      --with-e-models ~{with_e_models} --no-e-models ~{no_e_models} \
      ~{if defined(with_e_cds_fasta) then "--with-e-cds-fasta " + select_first([with_e_cds_fasta]) else ""} \
      ~{if defined(no_e_cds_fasta) then "--no-e-cds-fasta " + select_first([no_e_cds_fasta]) else ""} \
      ~{if defined(with_e_peptide_fasta) then "--with-e-peptide-fasta " + select_first([with_e_peptide_fasta]) else ""} \
      ~{if defined(no_e_peptide_fasta) then "--no-e-peptide-fasta " + select_first([no_e_peptide_fasta]) else ""} \
      --prefix ~{prefix} --output orf_proximal
  >>>

  output {
    File input_vcf_gz = "orf_proximal/" + prefix + ".input.vcf.gz"
    File input_vcf_tbi = input_vcf_gz + ".tbi"
    File proximal_vcf_gz = "orf_proximal/" + prefix + ".proximal.vcf.gz"
    File proximal_vcf_tbi = proximal_vcf_gz + ".tbi"
    File mapping_tsv = "orf_proximal/orf_pvacnc_mapping.tsv"
    File candidate_count_file = "orf_proximal/candidate_count.txt"
    Int candidate_count = read_int(candidate_count_file)
    File audit_tsv = "orf_proximal/original_vs_orf_proximal.tsv"
    File skipped_candidates_tsv = "orf_proximal/skipped_main_candidates.tsv"
    File summary_json = "orf_proximal/summary.json"
    Array[File] outputs = [input_vcf_gz, input_vcf_tbi, proximal_vcf_gz, proximal_vcf_tbi,
                          mapping_tsv, candidate_count_file, audit_tsv, skipped_candidates_tsv, summary_json]
  }
}
