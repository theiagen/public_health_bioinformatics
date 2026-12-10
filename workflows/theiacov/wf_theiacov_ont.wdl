version 1.0

import "../../tasks/assembly/task_artic_consensus.wdl" as artic_consensus
import "../../tasks/quality_control/basic_statistics/task_assembly_metrics.wdl" as assembly_metrics
import "../../tasks/quality_control/basic_statistics/task_consensus_qc.wdl" as consensus_qc_task
import "../../tasks/quality_control/basic_statistics/task_nanoplot.wdl" as nanoplot_task
import "../../tasks/quality_control/comparisons/task_qc_check_phb.wdl" as qc_check
import "../../tasks/quality_control/comparisons/task_screen.wdl" as screen
import "../../tasks/task_versioning.wdl" as versioning
import "../utilities/wf_flu_track.wdl" as run_flu_track
import "../utilities/wf_organism_parameters.wdl" as set_organism_defaults
import "../utilities/wf_read_QC_trim_ont.wdl" as read_qc_trim_workflow
import "../utilities/wf_morgana_magic.wdl" as morgana_magic_wf

workflow theiacov_ont {
  meta {
    description: "Reference-based consensus calling for viral amplicon sequencing data generated on ONT NGS platforms."
  }
  input {
    String samplename
    File read1
    String organism = "sars-cov-2" # options: "sars-cov-2", "HIV", "flu"
    # sequencing values
    String seq_method = "OXFORD_NANOPORE"
    File? primer_bed
    # assembly parameters - sars-cov-2 specific
    Int normalise = 200
    Int max_length = 700
    Int min_length = 400
    # nextclade inputs
    String? nextclade_dataset_tag
    String? nextclade_dataset_name
    # reference values
    File? reference_genome
    File? reference_gene_locations_bed
    Int? genome_length
    # metabuli inputs
    String? target_organism
    # read screen parameters
    Int min_reads = 57 # min basepairs / 300 (which is the longest available read length of an Illumina product)
    Int min_basepairs = 17000 # 10x coverage of hepatitis delta virus
    Int min_genome_length = 1700 # size of hepatitis delta virus
    Int max_genome_length = 2673870 # size of Pandoravirus salinus + 200 kb
    Int min_coverage = 10
    # skip screen gates
    Boolean skip_screen_raw = false
    Boolean skip_screen_clean = false
    Boolean skip_mash = false
    # vadr parameters
    Int? vadr_max_length
    Int? vadr_skip_length
    String? vadr_options
    File? vadr_model_file
    Int? vadr_memory
    # pangolin parameters
    String? pangolin_docker_image
    # qc check parameters
    File? qc_check_table
    ## flu specific inputs
    # default set to 50 for ONT data in call block below, following CDC MIRA standards
    Int irma_min_consensus_support = 50
  }
  call set_organism_defaults.organism_parameters {
    input:
      organism = organism,
      reference_genome = reference_genome,
      gene_locations_bed_file = reference_gene_locations_bed,
      genome_length_input = genome_length,
      kraken_target_organism_input = target_organism,
      nextclade_dataset_tag_input = nextclade_dataset_tag,
      nextclade_dataset_name_input = nextclade_dataset_name,
      vadr_max_length = vadr_max_length,
      vadr_skip_length = vadr_skip_length,
      vadr_options = vadr_options,
      vadr_model = vadr_model_file,
      vadr_mem = vadr_memory,
      primer_bed_file = primer_bed,
      pangolin_docker_image = pangolin_docker_image,
      flu_genoflu_genotype = ""
  }
  if (organism_parameters.standardized_organism == "HIV") { # set HIV specific artic version
    String run_prefix = "artic_hiv"
  }
  if (! skip_screen_raw) {
    call screen.check_reads_se as raw_check_reads {
      input:
        read1 = read1,
        min_reads = min_reads,
        min_basepairs = min_basepairs,
        min_genome_length = min_genome_length,
        max_genome_length = max_genome_length,
        min_coverage = min_coverage,
        skip_mash = skip_mash,
        workflow_series = "theiacov",
        expected_genome_length = organism_parameters.genome_length
    }
  }
  if (select_first([raw_check_reads.read_screen, ""]) == "PASS" || skip_screen_raw) {
    call read_qc_trim_workflow.read_QC_trim_ont as read_QC_trim {
      input:
        read1 = read1,
        samplename = samplename,
        genome_length = organism_parameters.genome_length,
        min_length = min_length,
        max_length = max_length,
        run_prefix = run_prefix,
        target_organism = organism_parameters.kraken_target_organism,
        workflow_series = "theiacov"
    }
    if (! skip_screen_clean) {
      call screen.check_reads_se as clean_check_reads {
        input:
          read1 = read_QC_trim.read1_clean,
          min_reads = min_reads,
          min_basepairs = min_basepairs,
          min_genome_length = min_genome_length,
          max_genome_length = max_genome_length,
          min_coverage = min_coverage,
          skip_mash = skip_mash,
          workflow_series = "theiacov",
          expected_genome_length = organism_parameters.genome_length
      }
    }
    if (select_first([clean_check_reads.read_screen, ""]) == "PASS" || skip_screen_clean) {
      # assembly via artic_consensus for sars-cov-2 and HIV
      if (organism_parameters.standardized_organism != "flu") {
        call artic_consensus.consensus {
          input:
            samplename = samplename,
            organism = organism_parameters.standardized_organism,
            read1 = read_QC_trim.read1_clean,
            primer_bed = organism_parameters.primer_bed,
            normalise = normalise,
            reference_genome = organism_parameters.reference,
        }
        call assembly_metrics.stats_n_coverage {
          input:
            samplename = samplename,
            bamfile = consensus.sorted_bam,
            read1 = read_QC_trim.read1_clean
        }
        call assembly_metrics.stats_n_coverage as stats_n_coverage_primtrim {
          input:
            samplename = samplename,
            bamfile = consensus.trim_sorted_bam,
            read1 = read_QC_trim.read1_clean
        }
      }
      # assembly via irma for flu organisms
      if (organism_parameters.standardized_organism == "flu") {
        call run_flu_track.flu_track {
          input:
            read1 = read_QC_trim.read1_clean,
            samplename = samplename,
            standardized_organism = organism_parameters.standardized_organism,
            seq_method = seq_method,
            irma_min_consensus_support = irma_min_consensus_support,
            # hiding these inputs from terra to avoid input bloat
            assembly_fasta = "gs://theiagen-public-resources-rp/empty_files/empty.fasta",
            vadr_outputs_tgz = "gs://theiagen-public-resources-rp/empty_files/empty.txt"
        }
      }
      # nanoplot for basic QC metrics
      call nanoplot_task.nanoplot as nanoplot_raw {
        input:
          read1 = read1,
          samplename = samplename,
          est_genome_length = select_first([genome_length, flu_track.flu_genome_length, organism_parameters.genome_length])
      }
      call nanoplot_task.nanoplot as nanoplot_clean {
        input:
          read1 = read_QC_trim.read1_clean,
          samplename = samplename,
          est_genome_length = select_first([genome_length, flu_track.flu_genome_length, organism_parameters.genome_length])
      }
      # consensus QC check
      if (defined(flu_track.irma_assembly_fasta) || defined(consensus.consensus_seq)) {
        call consensus_qc_task.consensus_qc {
          input:
            assembly_fasta =  select_first([flu_track.irma_assembly_fasta, consensus.consensus_seq]),
            reference_genome = organism_parameters.reference,
            genome_length = select_first([genome_length, flu_track.flu_genome_length, organism_parameters.genome_length])
        }
        # run organism-specific typing
        call morgana_magic_wf.morgana_magic {
          input:
            samplename = samplename,
            assembly_fasta = select_first([consensus.consensus_seq, flu_track.irma_assembly_fasta_padded]),
            taxon_name = organism_parameters.standardized_organism,
            read1 = read_QC_trim.read1_clean,
            number_ATCG = consensus_qc.number_ATCG,
            vadr_max_length = organism_parameters.vadr_maxlength,
            vadr_skip_length = organism_parameters.vadr_skiplength,
            vadr_options = organism_parameters.vadr_opts,
            vadr_model_file = organism_parameters.vadr_model_file,
            vadr_memory = organism_parameters.vadr_memory,
            reference_gene_locations_bed = organism_parameters.gene_locations_bed,
            gene_coverage_bam = select_first([consensus.trim_sorted_bam, flu_track.irma_ha_bam, flu_track.irma_na_bam, "gs://theiagen-public-resources-rp/empty_files/empty.bam"]),
            nextclade_dataset_name = organism_parameters.nextclade_dataset_name,
            nextclade_dataset_tag = organism_parameters.nextclade_dataset_tag,
            pangolin_docker_image = organism_parameters.pangolin_docker,
            # hiding internal components to decrease input bloat
            seq_method = "",
            assembly_metrics_cpu = 0,
            assembly_metrics_disk_size = 0,
            assembly_metrics_docker = "",
            assembly_metrics_memory = 0,
            genoflu_cpu = 0,
            genoflu_disk_size = 0,
            genoflu_docker = "",
            genoflu_memory = 0,
            abricate_flu_cpu = 0,
            abricate_flu_disk_size = 0,
            abricate_flu_docker = "",
            abricate_flu_memory = 0,
            abricate_flu_min_percent_coverage = 0,
            abricate_flu_min_percent_identity = 0,
            flu_track_antiviral_aa_subs = "",
            workflow_type = "theiacov_ont"
        }
      }
      if (defined(qc_check_table)) {
        call qc_check.qc_check_phb as qc_check_task {
          input:
            qc_check_table = qc_check_table,
            expected_taxon = organism_parameters.standardized_organism,
            irma_qc_table = flu_track.irma_qc_summary_tsv,
            qc_check_inputs = {
              "num_reads_raw1": nanoplot_raw.num_reads,
              "num_reads_clean1": nanoplot_clean.num_reads,
              "metabuli_human": read_QC_trim.metabuli_percent_human,
              "meanbaseq_trim": stats_n_coverage_primtrim.meanbaseq,
              "assembly_mean_coverage": stats_n_coverage_primtrim.depth,
              "number_N": consensus_qc.number_N,
              "assembly_length_unambiguous": consensus_qc.number_ATCG,
              "number_Degenerate":  consensus_qc.number_Degenerate,
              "percent_reference_coverage":  consensus_qc.percent_reference_coverage,
              "vadr_num_alerts": morgana_magic.vadr_num_alerts,
              "vadr_frameshift_stop_codon_num_alerts": morgana_magic.vadr_frameshift_stop_codon_num_alerts
            }
        }
      }
    }
  }
  call versioning.version_capture {
    input:
  }
  output {
    # Version Capture
    String theiacov_ont_version = version_capture.phb_version
    String theiacov_ont_analysis_date = version_capture.date
    # Read Metadata
    String seq_platform = seq_method
    # Sample Screening
    String? read_screen_raw = raw_check_reads.read_screen
    File? read_screen_raw_tsv = raw_check_reads.read_screen_tsv
    String? read_screen_clean = clean_check_reads.read_screen
    File? read_screen_clean_tsv = clean_check_reads.read_screen_tsv
    # Read QC - dehosting outputs
    File? read1_dehosted = read_QC_trim.read1_dehosted
    # Read QC - nanoplot outputs
    String? nanoplot_version = nanoplot_raw.nanoplot_version
    String? nanoplot_docker = nanoplot_raw.nanoplot_docker
    # Read QC - nanoplot raw outputs
    File? nanoplot_html_raw = nanoplot_raw.nanoplot_html
    File? nanoplot_tsv_raw = nanoplot_raw.nanoplot_tsv
    Int? nanoplot_num_reads_raw1 = nanoplot_raw.num_reads
    Float? nanoplot_r1_median_readlength_raw = nanoplot_raw.median_readlength
    Float? nanoplot_r1_mean_readlength_raw = nanoplot_raw.mean_readlength
    Float? nanoplot_r1_stdev_readlength_raw = nanoplot_raw.stdev_readlength
    Float? nanoplot_r1_n50_raw = nanoplot_raw.n50
    Float? nanoplot_r1_mean_q_raw = nanoplot_raw.mean_q
    Float? nanoplot_r1_median_q_raw = nanoplot_raw.median_q
    Float? nanoplot_r1_gc_percent_raw = nanoplot_raw.gc_percent
    Float? nanoplot_r1_est_coverage_raw = nanoplot_raw.est_coverage
    # Read QC - nanoplot clean outputs
    File? nanoplot_html_clean = nanoplot_clean.nanoplot_html
    File? nanoplot_tsv_clean = nanoplot_clean.nanoplot_tsv
    Int? nanoplot_num_reads_clean1 = nanoplot_clean.num_reads
    Float? nanoplot_r1_median_readlength_clean = nanoplot_clean.median_readlength
    Float? nanoplot_r1_mean_readlength_clean = nanoplot_clean.mean_readlength
    Float? nanoplot_r1_stdev_readlength_clean = nanoplot_clean.stdev_readlength
    Float? nanoplot_r1_n50_clean = nanoplot_clean.n50
    Float? nanoplot_r1_mean_q_clean = nanoplot_clean.mean_q
    Float? nanoplot_r1_median_q_clean = nanoplot_clean.median_q
    Float? nanoplot_r1_gc_percent_clean = nanoplot_clean.gc_percent
    Float? nanoplot_r1_est_coverage_clean = nanoplot_clean.est_coverage
    # Read QC - metabuli outputs general
    String? metabuli_version = read_QC_trim.metabuli_version
    String? metabuli_target_organism_name = read_QC_trim.metabuli_target_organism
    # Read QC - metabuli outputs raw
    Float? metabuli_human = read_QC_trim.metabuli_percent_human
    String? metabuli_target_organism = read_QC_trim.metabuli_percent_target_organism
    String? metabuli_target_organism_reads = read_QC_trim.metabuli_reads_target_organism
    String? metabuli_report = read_QC_trim.metabuli_report
    # Read QC - metabuli outputs dehosted
    Float? metabuli_human_dehosted = read_QC_trim.metabuli_percent_human_dehosted
    String? metabuli_target_organism_dehosted = read_QC_trim.metabuli_percent_target_organism_dehosted
    String? metabuli_target_organism_dehosted_reads = read_QC_trim.metabuli_reads_target_organism_dehosted
    String? metabuli_report_dehosted = read_QC_trim.metabuli_report_dehosted
    # Read Alignment - Artic consensus and IRMA Aligned outputs
    String assembly_fasta = select_first([consensus.consensus_seq, flu_track.irma_assembly_fasta, "Assembly could not be generated"])
    File? aligned_bam = consensus.trim_sorted_bam
    File? aligned_bai = consensus.trim_sorted_bai
    File? clair3_vcf = consensus.artic_clair3_pass_vcf
    String read1_aligned = select_first([consensus.reads_aligned, flu_track.irma_aligned_fastqs, ""])
    # Read Alignment - Artic consensus versioning outputs
    String? artic_version = consensus.artic_pipeline_version
    String? artic_pipeline_docker = consensus.artic_pipeline_docker
    String? artic_pipeline_reference = consensus.artic_pipeline_reference
    File? artic_amplicon_depths = consensus.artic_amplicon_depths
    String? primer_bed_name = consensus.primer_bed_name
    String assembly_method = "TheiaCoV (~{version_capture.phb_version}): " + select_first([consensus.artic_pipeline_version, flu_track.irma_version, ""])
    # Assembly QC - consensus assembly qc outputs
    File? consensus_stats = stats_n_coverage.stats
    File? consensus_flagstat = stats_n_coverage.flagstat
    Float? meanbaseq_trim = stats_n_coverage_primtrim.meanbaseq
    Float? meanmapq_trim = stats_n_coverage_primtrim.meanmapq
    String assembly_mean_coverage = select_first([stats_n_coverage_primtrim.depth, flu_track.ha_na_assembly_coverage, ""])
    String? samtools_version = stats_n_coverage.samtools_version
    # Assembly QC - consensus assembly summary outputs
    Int? number_N = consensus_qc.number_N
    Int? assembly_length_unambiguous = consensus_qc.number_ATCG
    Int? number_Degenerate = consensus_qc.number_Degenerate
    Int? number_Total = consensus_qc.number_Total
    Float? percent_reference_coverage = consensus_qc.percent_reference_coverage
    # Assembly QC - nanoplot outputs
    Float? est_coverage_raw = nanoplot_raw.est_coverage
    Float? est_coverage_clean = nanoplot_clean.est_coverage
    # SC2 specific coverage outputs
    Map[String, String]? gene_coverage_depth_by_gene = morgana_magic.gene_coverage_depth_by_gene
    Map[String, String]? gene_coverage_percent_coverage_by_gene = morgana_magic.gene_coverage_percent_coverage_by_gene
    Float? sc2_s_gene_mean_coverage = morgana_magic.sc2_s_gene_mean_coverage
    Float? sc2_s_gene_percent_coverage = morgana_magic.sc2_s_gene_percent_coverage
    File? est_percent_gene_coverage_tsv = morgana_magic.gene_coverage_stats
    # Pangolin outputs
    String? pango_lineage = morgana_magic.pango_lineage
    String? pango_lineage_expanded = morgana_magic.pango_lineage_expanded
    String? pangolin_conflicts = morgana_magic.pangolin_conflicts
    String? pangolin_notes = morgana_magic.pangolin_notes
    String? pangolin_assignment_version = morgana_magic.pangolin_assignment_version
    File? pango_lineage_report = morgana_magic.pango_lineage_report
    String? pangolin_docker = morgana_magic.pangolin_docker
    String? pangolin_versions = morgana_magic.pangolin_versions
    # Nextclade outputs for all organisms
    String nextclade_version = select_first([morgana_magic.nextclade_version, flu_track.nextclade_version, ""])
    String nextclade_docker = select_first([morgana_magic.nextclade_docker, flu_track.nextclade_docker, ""])
    # Nextclade outputs for non-flu
    File? nextclade_json = morgana_magic.nextclade_json
    File? auspice_json = morgana_magic.auspice_json
    File? nextclade_tsv = morgana_magic.nextclade_tsv
    String nextclade_ds_tag = organism_parameters.nextclade_dataset_tag
    String? nextclade_aa_subs = morgana_magic.nextclade_aa_subs
    String? nextclade_aa_dels = morgana_magic.nextclade_aa_dels
    String? nextclade_clade = morgana_magic.nextclade_clade
    String? nextclade_lineage = morgana_magic.nextclade_lineage
    String? nextclade_qc = morgana_magic.nextclade_qc
    # Nextclade outputs for flu H5N1
    File? nextclade_json_flu_h5 = flu_track.nextclade_json_flu_h5
    File? auspice_json_flu_h5 = flu_track.auspice_json_flu_h5
    File? nextclade_tsv_flu_h5 = flu_track.nextclade_tsv_flu_h5
    String? nextclade_aa_subs_flu_h5 = flu_track.nextclade_aa_subs_flu_h5
    String? nextclade_aa_dels_flu_h5 = flu_track.nextclade_aa_dels_flu_h5
    String? nextclade_clade_flu_h5 = flu_track.nextclade_clade_flu_h5
    String? nextclade_qc_flu_h5 = flu_track.nextclade_qc_flu_h5
    # Nextclade outputs for flu HA
    File? nextclade_json_flu_ha = flu_track.nextclade_json_flu_ha
    File? auspice_json_flu_ha = flu_track.auspice_json_flu_ha
    File? nextclade_tsv_flu_ha = flu_track.nextclade_tsv_flu_ha
    String? nextclade_ds_tag_flu_ha = flu_track.nextclade_ds_tag_flu_ha
    String? nextclade_aa_subs_flu_ha = flu_track.nextclade_aa_subs_flu_ha
    String? nextclade_aa_dels_flu_ha = flu_track.nextclade_aa_dels_flu_ha
    String? nextclade_clade_flu_ha = flu_track.nextclade_clade_flu_ha
    String? nextclade_qc_flu_ha = flu_track.nextclade_qc_flu_ha
    # Nextclade outputs for flu NA
    File? nextclade_json_flu_na = flu_track.nextclade_json_flu_na
    File? auspice_json_flu_na = flu_track.auspice_json_flu_na
    File? nextclade_tsv_flu_na = flu_track.nextclade_tsv_flu_na
    String? nextclade_ds_tag_flu_na = flu_track.nextclade_ds_tag_flu_na
    String? nextclade_aa_subs_flu_na = flu_track.nextclade_aa_subs_flu_na
    String? nextclade_aa_dels_flu_na = flu_track.nextclade_aa_dels_flu_na
    String? nextclade_clade_flu_na = flu_track.nextclade_clade_flu_na
    String? nextclade_qc_flu_na = flu_track.nextclade_qc_flu_na
    # VADR Annotation QC
    File? vadr_alerts_list = morgana_magic.vadr_alerts_list
    String? vadr_num_alerts = morgana_magic.vadr_num_alerts
    String? vadr_frameshift_stop_codon_num_alerts = morgana_magic.vadr_frameshift_stop_codon_num_alerts
    File? vadr_feature_tbl_pass = morgana_magic.vadr_feature_tbl_pass
    File? vadr_feature_tbl_fail = morgana_magic.vadr_feature_tbl_fail
    File? vadr_classification_summary_file = morgana_magic.vadr_classification_summary_file
    File? vadr_all_outputs_tar_gz = morgana_magic.vadr_all_outputs_tar_gz
    String? vadr_docker = morgana_magic.vadr_docker
    File? vadr_fastas_zip_archive = morgana_magic.vadr_fastas_zip_archive
    # Flu IRMA Outputs
    String? irma_version = flu_track.irma_version
    String? irma_docker = flu_track.irma_docker
    Int? irma_min_consensus_support_threshold = flu_track.irma_minimum_consensus_support
    String? irma_type = flu_track.irma_type
    String? irma_subtype = flu_track.irma_subtype
    String? irma_subtype_notes = flu_track.irma_subtype_notes
    File? irma_assembly_fasta_concatenated = flu_track.flu_assembly_fasta_concatenated
    File? irma_ha_segment_fasta = flu_track.flu_ha_segment_fasta
    File? irma_na_segment_fasta = flu_track.flu_na_segment_fasta
    File? irma_pa_segment_fasta = flu_track.flu_pa_segment_fasta
    File? irma_pb1_segment_fasta = flu_track.flu_pb1_segment_fasta
    File? irma_pb2_segment_fasta = flu_track.flu_pb2_segment_fasta
    File? irma_mp_segment_fasta = flu_track.flu_mp_segment_fasta
    File? irma_np_segment_fasta = flu_track.flu_np_segment_fasta
    File? irma_ns_segment_fasta = flu_track.flu_ns_segment_fasta
    File? irma_qc_summary_tsv = flu_track.irma_qc_summary_tsv
    File? irma_qc_log = flu_track.irma_qc_log
    File? irma_all_snvs_tsv = flu_track.irma_all_snvs_tsv
    File? irma_all_insertions_tsv = flu_track.irma_all_insertions_tsv
    File? irma_all_deletions_tsv = flu_track.irma_all_deletions_tsv
    Array[File]? irma_bams = flu_track.irma_bams
    # Flu GenoFLU Outputs
    String? genoflu_version = flu_track.genoflu_version
    String? genoflu_genotype = flu_track.genoflu_genotype
    String? genoflu_all_segments = flu_track.genoflu_all_segments
    File? genoflu_output_tsv = flu_track.genoflu_output_tsv
    # Flu Abricate Outputs
    String? abricate_flu_type = flu_track.abricate_flu_type
    String? abricate_flu_subtype =  flu_track.abricate_flu_subtype
    File? abricate_flu_results = flu_track.abricate_flu_results
    String? abricate_flu_database =  flu_track.abricate_flu_database
    String? abricate_flu_version = flu_track.abricate_flu_version
    # Flu Antiviral Substitution Outputs
    String? flu_A_315675_resistance = flu_track.flu_A_315675_resistance
    String? flu_amantadine_resistance = flu_track.flu_amantadine_resistance
    String? flu_compound_367_resistance = flu_track.flu_compound_367_resistance
    String? flu_favipiravir_resistance = flu_track.flu_favipiravir_resistance
    String? flu_fludase_resistance = flu_track.flu_fludase_resistance
    String? flu_L_742_001_resistance = flu_track.flu_L_742_001_resistance
    String? flu_laninamivir_resistance = flu_track.flu_laninamivir_resistance
    String? flu_peramivir_resistance = flu_track.flu_peramivir_resistance
    String? flu_pimodivir_resistance = flu_track.flu_pimodivir_resistance
    String? flu_rimantadine_resistance = flu_track.flu_rimantadine_resistance
    String? flu_oseltamivir_resistance = flu_track.flu_oseltamivir_resistance
    String? flu_xofluza_resistance = flu_track.flu_xofluza_resistance
    String? flu_zanamivir_resistance = flu_track.flu_zanamivir_resistance
    # HIV outputs
    String? quasitools_version = morgana_magic.quasitools_version
    String? quasitools_date = morgana_magic.quasitools_date
    File? quasitools_coverage_file = morgana_magic.quasitools_coverage_file
    File? quasitools_dr_report = morgana_magic.quasitools_dr_report
    File? quasitools_hydra_vcf = morgana_magic.quasitools_hydra_vcf
    File? quasitools_mutations_report = morgana_magic.quasitools_mutations_report
    # QC_Check Results
    String? qc_check = qc_check_task.qc_check
    File? qc_standard = qc_check_task.qc_standard
    # Non-flu specific outputs
    String percentage_mapped_reads = select_first([stats_n_coverage_primtrim.percentage_mapped_reads, stats_n_coverage.percentage_mapped_reads, flu_track.percentage_mapped_reads, ""])
  }
}
