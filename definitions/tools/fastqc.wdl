version 1.0

task fastqc {
  input {
    Array[File] files
    Int memory_gb = 32
  }


  Int space_needed_gb = 10 + round(size(files, "GB"))
  runtime {
    preemptible: 0
    memory: "~{memory_gb}GB"
    docker: "mgibio/fastqc:0.11.9"
    disks: "local-disk ~{space_needed_gb} SSD"
  }

  command <<<
    mkdir outputs
    /usr/bin/perl /usr/local/bin/FastQC/fastqc -q -o outputs ~{sep=" " files}
  >>>

  output {
    Array[File] fastqc_data = glob("outputs/*.zip")
  }
}
