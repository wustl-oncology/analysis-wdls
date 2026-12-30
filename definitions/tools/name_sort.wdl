version 1.0

task nameSort {
  input {
    File bam
    Int cores = 8
    Int memory_gb = 26
    Int preemptible_tries = 1
  }
  String outfile = basename(bam, ".bam") + ".NameSorted.bam"

  Int input_size_gb = 10 + 5*round(size(bam, "GB"))
  Int sort_mem_gb = if memory_gb > 8 then memory_gb - 4 else (if memory_gb > 1 then memory_gb / 2 else 1)
  runtime {
    preemptible: preemptible_tries
    maxRetries: 2
    docker: "mgibio/sambamba-cwl:0.6.4"
    memory: "~{memory_gb}GB"
    cpu: cores
    disks: "local-disk ~{input_size_gb} SSD"
  }

  command <<<
    /usr/bin/sambamba sort "~{bam}" -t ~{cores} -m "~{sort_mem_gb}GB" -n -o "~{outfile}"
  >>>

  output {
    File name_sorted_bam = outfile
  }
}

workflow wf {
  input {
    File bam
  }
  call nameSort {
    input: bam=bam
  }
}
