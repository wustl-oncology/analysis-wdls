version 1.0

# Copy the FACETS copy-number/CCF columns of a facets-suite CCF MAF (annotateMaf output)
# into per-ALT INFO fields of the VCF the MAF was made from, or of a descendant that keeps
# POS/REF/ALT (e.g. the RNA readcount/expression-annotated VCF in pvacseq.wdl).
#
# `docker` has no default: no released VAtools image contains vcf-facets-maf-annotator
# yet (griffithlab/vatools:6.0.1 predates it), so callers must supply one.
task vcfFacetsMafAnnotator {
  input {
    File vcf
    File facets_ccf_maf
    String tumor_sample_name
    String docker
    # Fail instead of silently dropping CCF values when a MAF row matches no VCF allele.
    Boolean require_all_maf_matched = true
    String output_name = "annotated.facets.vcf.gz"
  }

  Int space_needed_gb = 10 + round(2*size([vcf, facets_ccf_maf], "GB"))
  runtime {
    preemptible: 1
    maxRetries: 2
    docker: docker
    memory: "4GB"
    disks: "local-disk ~{space_needed_gb} HDD"
  }

  command <<<
    vcf-facets-maf-annotator \
    ~{vcf} \
    ~{facets_ccf_maf} \
    -o ~{output_name} \
    --tumor-sample-name ~{tumor_sample_name} \
    ~{if require_all_maf_matched then "--require-all-maf-matched" else ""}
  >>>

  output {
    File annotated_facets_vcf = output_name
  }
}

workflow wf {
  input {
    File vcf
    File facets_ccf_maf
    String tumor_sample_name
    String docker
    Boolean require_all_maf_matched = true
  }
  call vcfFacetsMafAnnotator {
    input:
    vcf=vcf,
    facets_ccf_maf=facets_ccf_maf,
    tumor_sample_name=tumor_sample_name,
    docker=docker,
    require_all_maf_matched=require_all_maf_matched
  }
}
