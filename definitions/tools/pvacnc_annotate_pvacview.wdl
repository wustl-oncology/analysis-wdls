version 1.0

task pvacncAnnotatePvacview {
  input {
    File mapping_tsv
    File source_vcf
    Array[File] source_mhc_i
    Array[File] source_mhc_ii
    Array[File] source_combined
    File? source_bundle
    String output_prefix = "pvacnc"
    String docker_image = "jinglunli/pvacnc:latest"
  }

  runtime {
    preemptible: 1
    maxRetries: 2
    memory: "4GB"
    cpu: 1
    docker: docker_image
    disks: "local-disk 20 HDD"
  }

  command <<<
    set -e
    mkdir -p pvacseq_predictions/MHC_Class_I pvacseq_predictions/MHC_Class_II pvacseq_predictions/combined
    ~{if defined(source_bundle) then "tar -xzf " + select_first([source_bundle]) else ""}

    for input in ~{sep=' ' source_mhc_i}; do
      cp -L "$input" "pvacseq_predictions/MHC_Class_I/$(basename "$input")"
    done
    for input in ~{sep=' ' source_mhc_ii}; do
      cp -L "$input" "pvacseq_predictions/MHC_Class_II/$(basename "$input")"
    done
    for input in ~{sep=' ' source_combined}; do
      cp -L "$input" "pvacseq_predictions/combined/$(basename "$input")"
    done

    pvacnc-annotate-pvacview \
      --mapping ~{mapping_tsv} \
      --directory pvacseq_predictions/MHC_Class_I \
      --directory pvacseq_predictions/MHC_Class_II \
      --directory pvacseq_predictions/combined \
      > ~{output_prefix}.pvacview_annotation.log
    pvacnc-annotate-vep \
      --mapping ~{mapping_tsv} \
      --source-vcf ~{source_vcf} \
      --directory pvacseq_predictions/combined \
      >> ~{output_prefix}.pvacview_annotation.log
    tar -czf ~{output_prefix}.pvacview_bundle.tar.gz pvacseq_predictions
  >>>

  output {
    File viewer_bundle = "~{output_prefix}.pvacview_bundle.tar.gz"
    Array[File] vep_annotations = glob("pvacseq_predictions/combined/*.all_epitopes.aggregated.vep_annotations.tsv")
    Array[File] mhc_i = flatten([glob("pvacseq_predictions/MHC_Class_I/*.tsv"), glob("pvacseq_predictions/MHC_Class_I/*.json"), glob("pvacseq_predictions/MHC_Class_I/*.R")])
    Array[File] mhc_ii = flatten([glob("pvacseq_predictions/MHC_Class_II/*.tsv"), glob("pvacseq_predictions/MHC_Class_II/*.json"), glob("pvacseq_predictions/MHC_Class_II/*.R")])
    Array[File] combined = flatten([glob("pvacseq_predictions/combined/*.tsv"), glob("pvacseq_predictions/combined/*.json"), glob("pvacseq_predictions/combined/*.R"), [viewer_bundle]])
    File annotation_log = "~{output_prefix}.pvacview_annotation.log"
  }
}
