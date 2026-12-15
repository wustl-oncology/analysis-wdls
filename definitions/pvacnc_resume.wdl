version 1.0

import "./tools/pvacnc_proximal.wdl" as proximal
import "./tools/pvacseq.wdl" as pvacseq
import "./tools/pvacnc_annotate_pvacview.wdl" as view

workflow pvacncResume {
  input {
    Int n_threads = 8
    String sample_name
    Array[String] alleles
    Array[String] prediction_algorithms
    File? peptide_fasta
    File? genes_of_interest_file
    Array[Int]? epitope_lengths_class_i
    Array[Int]? epitope_lengths_class_ii
    Int? binding_threshold
    Float? binding_percentile_threshold
    Float? presentation_percentile_threshold
    Float? immunogenicity_percentile_threshold
    String? percentile_threshold_strategy
    Int? iedb_retries
    String? normal_sample_name
    String? net_chop_method  # enum [cterm , 20s]
    String? top_score_metric  # enum [lowest, median]
    Array[String]? top_score_metric2
    Float? net_chop_threshold
    String? additional_report_columns  # enum [sample_name]
    Int? fasta_size
    Int? downstream_sequence_length
    Boolean exclude_nas = false
    Float? minimum_fold_change
    Int? normal_cov
    Int? tdna_cov
    Int? trna_cov
    Float? normal_vaf
    Float? tdna_vaf
    Float? trna_vaf
    Float? expn_val
    Int? maximum_transcript_support_level  # enum [1, 2, 3, 4, 5]
    Array[String]? transcript_prioritization_strategy # allowed values ['canonical', 'mane_select', 'tsl']
    Int? aggregate_inclusion_binding_threshold
    Int? aggregate_inclusion_count_limit
    Array[String]? problematic_amino_acids
    Float? anchor_contribution_threshold
    Array[String]? biotypes
    String? netmhciipan_version # enum [4.3, 4.2, 4.1, 4.0]
    File? reference_scores_zip
    Boolean allele_specific_binding_thresholds = false
    Boolean keep_tmp_files = false
    Boolean netmhc_stab = false
    Boolean run_reference_proteome_similarity = false
    Boolean allele_specific_anchors = false
    Boolean allow_incomplete_transcripts =  false
    Boolean use_normalized_percentiles = false
    Float? tumor_purity
    Boolean run_ml_predictions = false
    Float? ml_threshold_accept
    Float? ml_threshold_reject
    File reference
    File reference_fai
    File source_annotated_vcf
    File source_phased_vcf
    File source_phased_vcf_tbi
    File orfanage_input_vcf
    File orfanage_mapping
    File with_e_orfanage_gtf
    File no_e_orfanage_gtf
    File transdecoder_input_vcf
    File transdecoder_mapping
    File with_e_transdecoder_models
    File no_e_transdecoder_models
    File with_e_transdecoder_cds
    File no_e_transdecoder_cds
    File with_e_transdecoder_peptide
    File no_e_transdecoder_peptide
    String preparation_docker = "jinglunli/pvacnc:latest"
  }

  call proximal.pvacncProximal as orfanageProximal {
    input:
      caller = "orfanage",
      sample_name = sample_name,
      tumor_sample_name = sample_name,
      input_vcf = orfanage_input_vcf,
      source_mapping_tsv = orfanage_mapping,
      phased_vcf = source_phased_vcf,
      phased_vcf_tbi = source_phased_vcf_tbi,
      reference = reference,
      reference_fai = reference_fai,
      with_e_models = with_e_orfanage_gtf,
      no_e_models = no_e_orfanage_gtf,
      docker_image = preparation_docker
  }

  if (orfanageProximal.candidate_count > 0) {
    call pvacseq.pvacseq as orfanagePredict {
      input:
        input_vcf = orfanageProximal.input_vcf_gz,
        input_vcf_tbi = orfanageProximal.input_vcf_tbi,
        phased_proximal_variants_vcf = orfanageProximal.proximal_vcf_gz,
        phased_proximal_variants_vcf_tbi = orfanageProximal.proximal_vcf_tbi,
        pvacnc_bundle = true,
        n_threads = n_threads,
        sample_name = sample_name,
        alleles = alleles,
        prediction_algorithms = prediction_algorithms,
        peptide_fasta = peptide_fasta,
        genes_of_interest_file = genes_of_interest_file,
        epitope_lengths_class_i = epitope_lengths_class_i,
        epitope_lengths_class_ii = epitope_lengths_class_ii,
        binding_threshold = binding_threshold,
        binding_percentile_threshold = binding_percentile_threshold,
        presentation_percentile_threshold = presentation_percentile_threshold,
        immunogenicity_percentile_threshold = immunogenicity_percentile_threshold,
        percentile_threshold_strategy = percentile_threshold_strategy,
        iedb_retries = iedb_retries,
        normal_sample_name = normal_sample_name,
        net_chop_method = net_chop_method,
        top_score_metric = top_score_metric,
        top_score_metric2 = top_score_metric2,
        net_chop_threshold = net_chop_threshold,
        additional_report_columns = additional_report_columns,
        fasta_size = fasta_size,
        downstream_sequence_length = downstream_sequence_length,
        exclude_nas = exclude_nas,
        minimum_fold_change = minimum_fold_change,
        normal_cov = normal_cov,
        tdna_cov = tdna_cov,
        trna_cov = trna_cov,
        normal_vaf = normal_vaf,
        tdna_vaf = tdna_vaf,
        trna_vaf = trna_vaf,
        expn_val = expn_val,
        maximum_transcript_support_level = maximum_transcript_support_level,
        transcript_prioritization_strategy = transcript_prioritization_strategy,
        aggregate_inclusion_binding_threshold = aggregate_inclusion_binding_threshold,
        aggregate_inclusion_count_limit = aggregate_inclusion_count_limit,
        problematic_amino_acids = problematic_amino_acids,
        anchor_contribution_threshold = anchor_contribution_threshold,
        biotypes = biotypes,
        netmhciipan_version = netmhciipan_version,
        reference_scores_zip = reference_scores_zip,
        allele_specific_binding_thresholds = allele_specific_binding_thresholds,
        keep_tmp_files = keep_tmp_files,
        netmhc_stab = netmhc_stab,
        run_reference_proteome_similarity = run_reference_proteome_similarity,
        allele_specific_anchors = allele_specific_anchors,
        allow_incomplete_transcripts = allow_incomplete_transcripts,
        use_normalized_percentiles = use_normalized_percentiles,
        tumor_purity = tumor_purity,
        run_ml_predictions = run_ml_predictions,
        ml_threshold_accept = ml_threshold_accept,
        ml_threshold_reject = ml_threshold_reject
    }

    call view.pvacncAnnotatePvacview as orfanageView {
      input:
        source_bundle = orfanagePredict.prediction_bundle,
        source_mhc_i = orfanagePredict.mhc_i,
        source_mhc_ii = orfanagePredict.mhc_ii,
        source_combined = orfanagePredict.combined,
        mapping_tsv = orfanageProximal.mapping_tsv,
        source_vcf = source_annotated_vcf,
        output_prefix = sample_name + ".orfanage",
        docker_image = preparation_docker
    }
  }

  call proximal.pvacncProximal as transdecoderProximal {
    input:
      caller = "transdecoder",
      sample_name = sample_name,
      tumor_sample_name = sample_name,
      input_vcf = transdecoder_input_vcf,
      source_mapping_tsv = transdecoder_mapping,
      phased_vcf = source_phased_vcf,
      phased_vcf_tbi = source_phased_vcf_tbi,
      reference = reference,
      reference_fai = reference_fai,
      with_e_models = with_e_transdecoder_models,
      no_e_models = no_e_transdecoder_models,
      with_e_cds_fasta = with_e_transdecoder_cds,
      no_e_cds_fasta = no_e_transdecoder_cds,
      with_e_peptide_fasta = with_e_transdecoder_peptide,
      no_e_peptide_fasta = no_e_transdecoder_peptide,
      docker_image = preparation_docker
  }

  if (transdecoderProximal.candidate_count > 0) {
    call pvacseq.pvacseq as transdecoderPredict {
      input:
        input_vcf = transdecoderProximal.input_vcf_gz,
        input_vcf_tbi = transdecoderProximal.input_vcf_tbi,
        phased_proximal_variants_vcf = transdecoderProximal.proximal_vcf_gz,
        phased_proximal_variants_vcf_tbi = transdecoderProximal.proximal_vcf_tbi,
        pvacnc_bundle = true,
        n_threads = n_threads,
        sample_name = sample_name,
        alleles = alleles,
        prediction_algorithms = prediction_algorithms,
        peptide_fasta = peptide_fasta,
        genes_of_interest_file = genes_of_interest_file,
        epitope_lengths_class_i = epitope_lengths_class_i,
        epitope_lengths_class_ii = epitope_lengths_class_ii,
        binding_threshold = binding_threshold,
        binding_percentile_threshold = binding_percentile_threshold,
        presentation_percentile_threshold = presentation_percentile_threshold,
        immunogenicity_percentile_threshold = immunogenicity_percentile_threshold,
        percentile_threshold_strategy = percentile_threshold_strategy,
        iedb_retries = iedb_retries,
        normal_sample_name = normal_sample_name,
        net_chop_method = net_chop_method,
        top_score_metric = top_score_metric,
        top_score_metric2 = top_score_metric2,
        net_chop_threshold = net_chop_threshold,
        additional_report_columns = additional_report_columns,
        fasta_size = fasta_size,
        downstream_sequence_length = downstream_sequence_length,
        exclude_nas = exclude_nas,
        minimum_fold_change = minimum_fold_change,
        normal_cov = normal_cov,
        tdna_cov = tdna_cov,
        trna_cov = trna_cov,
        normal_vaf = normal_vaf,
        tdna_vaf = tdna_vaf,
        trna_vaf = trna_vaf,
        expn_val = expn_val,
        maximum_transcript_support_level = maximum_transcript_support_level,
        transcript_prioritization_strategy = transcript_prioritization_strategy,
        aggregate_inclusion_binding_threshold = aggregate_inclusion_binding_threshold,
        aggregate_inclusion_count_limit = aggregate_inclusion_count_limit,
        problematic_amino_acids = problematic_amino_acids,
        anchor_contribution_threshold = anchor_contribution_threshold,
        biotypes = biotypes,
        netmhciipan_version = netmhciipan_version,
        reference_scores_zip = reference_scores_zip,
        allele_specific_binding_thresholds = allele_specific_binding_thresholds,
        keep_tmp_files = keep_tmp_files,
        netmhc_stab = netmhc_stab,
        run_reference_proteome_similarity = run_reference_proteome_similarity,
        allele_specific_anchors = allele_specific_anchors,
        allow_incomplete_transcripts = allow_incomplete_transcripts,
        use_normalized_percentiles = use_normalized_percentiles,
        tumor_purity = tumor_purity,
        run_ml_predictions = run_ml_predictions,
        ml_threshold_accept = ml_threshold_accept,
        ml_threshold_reject = ml_threshold_reject
    }

    call view.pvacncAnnotatePvacview as transdecoderView {
      input:
        source_bundle = transdecoderPredict.prediction_bundle,
        source_mhc_i = transdecoderPredict.mhc_i,
        source_mhc_ii = transdecoderPredict.mhc_ii,
        source_combined = transdecoderPredict.combined,
        mapping_tsv = transdecoderProximal.mapping_tsv,
        source_vcf = source_annotated_vcf,
        output_prefix = sample_name + ".transdecoder",
        docker_image = preparation_docker
    }
  }
  output {
    Array[File] orfanage_vep_annotations = flatten(select_all([orfanageView.vep_annotations]))
    Array[File] transdecoder_vep_annotations = flatten(select_all([transdecoderView.vep_annotations]))
    Array[File] orfanage = flatten([
      orfanageProximal.outputs,
      flatten(select_all([orfanageView.mhc_i])),
      flatten(select_all([orfanageView.mhc_ii])),
      flatten(select_all([orfanageView.combined])),
      select_all([orfanagePredict.mhc_i_log, orfanagePredict.mhc_ii_log, orfanageView.annotation_log])
    ])
    Array[File] transdecoder = flatten([
      transdecoderProximal.outputs,
      flatten(select_all([transdecoderView.mhc_i])),
      flatten(select_all([transdecoderView.mhc_ii])),
      flatten(select_all([transdecoderView.combined])),
      select_all([transdecoderPredict.mhc_i_log, transdecoderPredict.mhc_ii_log, transdecoderView.annotation_log])
    ])
  }
}
