version 1.0

task agfusion {
  input {
    File fusion_predictions
    File agfusion_database
    Boolean annotate_noncanonical = false
    String output_dir = "agfusion_results"
    Int cores = 4
    Int memory_gb = 32
    Int preemptible_tries = 1
  }

  runtime {
    preemptible: preemptible_tries
    maxRetries: 2
    docker: "mgibio/agfusion:1.3.11-ensembl-105"
    memory: "~{memory_gb}GB"
    cpu: cores
  }

  command <<<
    /usr/local/bin/agfusion batch -a starfusion --middlestar \
    -f ~{fusion_predictions} -db ~{agfusion_database} \
    ~{true="--noncanonical" false="" annotate_noncanonical} \
    -o ~{output_dir}

    cd ~{output_dir} || exit 1
    zip -r "../agfusion_results.zip" . 1> /dev/null
    cd .. || exit 1
  >>>

  output {
    File annotated_fusion_predictions_zip = "agfusion_results.zip"
  }
}
