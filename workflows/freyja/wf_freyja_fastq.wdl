version 1.0

import "../../tasks/alignment/task_bwa.wdl" as align
import "../../tasks/alignment/task_minimap2.wdl" as minimap2_task
import "../../tasks/quality_control/basic_statistics/task_gene_coverage.wdl" as gene_coverage_task
import "../../tasks/quality_control/basic_statistics/task_nanoplot.wdl" as nanoplot_task
import "../../tasks/quality_control/basic_statistics/task_qualimap.wdl" as qualimap_task
import "../../tasks/quality_control/comparisons/task_qc_check_phb.wdl" as qc_check
import "../../tasks/quality_control/read_filtering/task_ivar_primer_trim.wdl" as trim_primers
import "../../tasks/task_versioning.wdl" as versioning
import "../../tasks/taxon_id/freyja/task_freyja.wdl" as freyja_task
import "../../tasks/taxon_id/freyja/task_freyja_long_way.wdl" as freyja_long_format
import "../../tasks/utilities/data_handling/task_fasta_utilities.wdl" as fasta_utilities_task
import "../../tasks/utilities/data_handling/task_parse_mapping.wdl" as task_parse_mapping
import "../utilities/wf_read_QC_trim_ont.wdl" as read_qc_ont
import "../utilities/wf_read_QC_trim_pe.wdl" as read_qc_pe
import "../utilities/wf_read_QC_trim_se.wdl" as read_qc_se

workflow freyja_fastq {
  input {
    File read1
    File? read2
    File? primer_bed
    File reference_genome
    File? reference_gff
    Int trimmomatic_min_length = 25
    String samplename
    String freyja_pathogen = "SARS-CoV-2"
    File? freyja_barcodes
    File? freyja_lineage_metadata
    Int? depth_cutoff
    Boolean ont = false
    Boolean call_read_qc_trim = true
    String kraken2_target_organism = "Severe acute respiratory syndrome coronavirus 2"
    # qc check parameters
    File? qc_check_table
    # run qualimap
    Boolean run_qualimap = true
    # make freyja long way
    String? collection_date
    String? collection_site
    Float? latitude
    Float? longitude
    Int freyja_min_coverage = 60
    String freyja_long_format_docker = "us-docker.pkg.dev/general-theiagen/theiagen/freyja-microreact:1.0.2"
    File sc2_gene_bed = "gs://theiagen-public-resources-rp/reference_data/viral/sars-cov-2/sc2_gene_locations.bed"
  }
  if (defined(read2) && call_read_qc_trim) {
    call read_qc_pe.read_QC_trim_pe as read_QC_trim_pe {
      input:
        samplename = samplename,
        read1  = read1,
        read2  = select_first([read2]),
        trim_min_length = trimmomatic_min_length,
        workflow_series = "theiacov",
        target_organism = kraken2_target_organism,
        call_kraken = true
    }
  }
  if (! defined(read2) && ! ont && call_read_qc_trim) {
    call read_qc_se.read_QC_trim_se as read_QC_trim_se {
      input:
        samplename = samplename,
        read1  = read1,
        trim_min_length = trimmomatic_min_length,
        workflow_series = "theiacov",
        target_organism = kraken2_target_organism,
        call_kraken = true
    }
  }
  if (ont) {
    call fasta_utilities_task.get_fasta_genome_size {
      input:
        fasta = reference_genome
    }
    call nanoplot_task.nanoplot as nanoplot_raw {
      input:
        read1 = read1,
        samplename = samplename,
        est_genome_length = get_fasta_genome_size.fasta_length
    }
    if (call_read_qc_trim) {
      call read_qc_ont.read_QC_trim_ont {
        input:
          samplename = samplename,
          read1 = read1,
          workflow_series = "theiacov",
          target_organism = kraken2_target_organism
      }
      call nanoplot_task.nanoplot as nanoplot_clean {
        input:
          read1 = read_QC_trim_ont.read1_clean,
          samplename = samplename,
          est_genome_length = get_fasta_genome_size.fasta_length
      }
    }
    call minimap2_task.minimap2 {
      input:
        samplename = samplename,
        reference = reference_genome,
        query1 = select_first([read_QC_trim_ont.read1_clean, read1]),
        output_sam = true,
        mode = "map-ont",
        long_read_flags = false
    }
    call task_parse_mapping.sam_to_sorted_bam {
      input:
        samplename = samplename,
        sam = minimap2.minimap2_out
    }
  }
  if (! ont) {
    call align.bwa {
      input:
        samplename = samplename,
        reference_genome = reference_genome,
        read1 = select_first([read_QC_trim_pe.read1_clean, read_QC_trim_se.read1_clean, read1]),
        read2 = if defined(read2) then select_first([read_QC_trim_pe.read2_clean, read2]) else read2
    }
  }
  # soft-fail: skip every module downstream of alignment when no reads mapped to the reference
  if (select_first([minimap2.minimap2_warning, bwa.bwa_warning]) == "") {
    # Called when the primer_bed file is present, primers are trimmed and trimmed bam is passed to freyja
    if (defined(primer_bed)){
      call trim_primers.primer_trim {
        input:
          samplename = samplename,
          primer_bed = select_first([primer_bed]),
          bamfile = select_first([sam_to_sorted_bam.bam, bwa.sorted_bam])
      }
    }
    if (select_first([primer_trim.primer_trim_warning, ""]) == "") {
      call freyja_task.freyja_one_sample as freyja {
        input:
          bamfile = select_first([primer_trim.trim_sorted_bam, sam_to_sorted_bam.bam, bwa.sorted_bam]),
          freyja_pathogen = freyja_pathogen,
          freyja_barcodes = freyja_barcodes,
          freyja_lineage_metadata = freyja_lineage_metadata,
          samplename = samplename,
          reference_genome = reference_genome,
          reference_gff = reference_gff,
          depth_cutoff = depth_cutoff
      }
      if (freyja_pathogen == "SARS-CoV-2") {
        call gene_coverage_task.gene_coverage {
          input:
            bam = select_first([primer_trim.trim_sorted_bam, sam_to_sorted_bam.bam, bwa.sorted_bam]),
            bai = select_first([primer_trim.trim_sorted_bai, sam_to_sorted_bam.bai, bwa.sorted_bai]),
            bedfile = sc2_gene_bed,
            ambiguous_contig = true,
            samplename = samplename,
            organism = freyja_pathogen
        }
      }
      if (run_qualimap) {
        call qualimap_task.qualimap as qualimap {
          input:
            samplename = samplename,
            bam_file = select_first([primer_trim.trim_sorted_bam, sam_to_sorted_bam.bam, bwa.sorted_bam])
        }
      }
      # skip long format when freyja soft-fails without variant calls
      if (defined(collection_date) && defined(collection_site) && freyja.freyja_warning == "") {
        call freyja_long_format.freyja_long_format_single as freyja_long_format {
          input:
            samplename = samplename,
            freyja_lineages = freyja.freyja_lineages,
            freyja_abundances = freyja.freyja_abundances,
            freyja_coverage = freyja.freyja_coverage,
            collection_date = collection_date,
            collection_site = collection_site,
            latitude = latitude,
            longitude = longitude,
            mincov = freyja_min_coverage,
            docker = freyja_long_format_docker
        }
      }
    }
  }
  if (defined(qc_check_table)) {
    call qc_check.qc_check_phb as qc_check_task {
      input:
        qc_check_table = qc_check_table,
        expected_taxon = freyja_pathogen,
        qc_check_inputs = {
          # Read counts - handle differences between ONT (Int from nanoplot) and Illumina (Int from fastq_scan)
          "num_reads_raw1": select_first([nanoplot_raw.num_reads, read_QC_trim_pe.fastq_scan_raw1, read_QC_trim_pe.fastqc_raw1, read_QC_trim_se.fastq_scan_raw1, read_QC_trim_se.fastqc_raw1]),
          "num_reads_raw2": if defined(read2) then select_first([read_QC_trim_pe.fastq_scan_raw2, read_QC_trim_pe.fastqc_raw2]) else read_QC_trim_pe.fastq_scan_raw2,
          "num_reads_clean1": select_first([nanoplot_clean.num_reads, read_QC_trim_pe.fastq_scan_clean1, read_QC_trim_pe.fastqc_clean1, read_QC_trim_se.fastq_scan_clean1, read_QC_trim_se.fastqc_clean1]),
          "num_reads_clean2": if defined(read2) then select_first([read_QC_trim_pe.fastq_scan_clean2, read_QC_trim_pe.fastqc_clean2]) else read_QC_trim_pe.fastq_scan_clean2,
          # Kraken2/Metabuli metrics - available from all three read QC workflows
          "classified_human": select_first([read_QC_trim_pe.kraken2_human, read_QC_trim_se.kraken2_human, read_QC_trim_ont.metabuli_percent_human]),
          "classified_human_dehosted": select_first([read_QC_trim_pe.kraken2_human_dehosted, read_QC_trim_se.kraken2_human_dehosted, read_QC_trim_ont.metabuli_percent_human_dehosted]),
          # SC2-specific gene coverage - only available when freyja_pathogen == "SARS-CoV-2"
          "sc2_s_gene_mean_coverage": gene_coverage.sc2_s_gene_depth,
          "sc2_s_gene_percent_coverage": gene_coverage.sc2_s_gene_coverage
        }
    }
  }
  call versioning.version_capture {
    input:
  }
  # capture correct alignment method
  String alignment_method_technology = if ont then "minimap2 ~{minimap2.minimap2_version}; ~{primer_trim.ivar_version}" else "~{bwa.bwa_version}; ~{primer_trim.ivar_version}"
  output {
    # Version Capture
    String freyja_fastq_wf_version = version_capture.phb_version
    String freyja_fastq_wf_analysis_date = version_capture.date
    # Read QC - fastq_scan outputs - Illumina PE and SE
    String fastq_scan_num_reads_raw1 = select_first([read_QC_trim_pe.fastq_scan_raw1, read_QC_trim_se.fastq_scan_raw1, ""])
    Int? fastq_scan_num_reads_raw2 = read_QC_trim_pe.fastq_scan_raw2
    String? fastq_scan_num_reads_raw_pairs = read_QC_trim_pe.fastq_scan_raw_pairs
    String? fastq_scan_r1_gc_percent_raw = if defined(read_QC_trim_pe.fastq_scan_r1_gc_percent_raw) then read_QC_trim_pe.fastq_scan_r1_gc_percent_raw else read_QC_trim_se.fastq_scan_r1_gc_percent_raw
    String? fastq_scan_r2_gc_percent_raw = read_QC_trim_pe.fastq_scan_r2_gc_percent_raw
    String fastq_scan_raw1_json = select_first([read_QC_trim_pe.fastq_scan_raw1_json, read_QC_trim_se.fastq_scan_raw1_json, ""])
    File? fastq_scan_raw2_json = read_QC_trim_pe.fastq_scan_raw2_json
    String fastq_scan_version = select_first([read_QC_trim_pe.fastq_scan_version, read_QC_trim_se.fastq_scan_version, ""])
    String fastq_scan_num_reads_clean1 = select_first([read_QC_trim_pe.fastq_scan_clean1, read_QC_trim_se.fastq_scan_clean1, ""])
    Int? fastq_scan_num_reads_clean2 = read_QC_trim_pe.fastq_scan_clean2
    String? fastq_scan_num_reads_clean_pairs = read_QC_trim_pe.fastq_scan_clean_pairs
    String? fastq_scan_r1_gc_percent_clean = if defined(read_QC_trim_pe.fastq_scan_r1_gc_percent_clean) then read_QC_trim_pe.fastq_scan_r1_gc_percent_clean else read_QC_trim_se.fastq_scan_r1_gc_percent_clean
    String? fastq_scan_r2_gc_percent_clean = read_QC_trim_pe.fastq_scan_r2_gc_percent_clean
    String fastq_scan_clean1_json = select_first([read_QC_trim_pe.fastq_scan_clean1_json, read_QC_trim_se.fastq_scan_clean1_json, ""])
    File? fastq_scan_clean2_json = read_QC_trim_pe.fastq_scan_clean2_json
    # Read QC - fastqc outputs - Illumina PE and SE
    String fastqc_num_reads_raw1 = select_first([read_QC_trim_pe.fastqc_raw1, read_QC_trim_se.fastqc_raw1, ""])
    Int? fastqc_num_reads_raw2 = read_QC_trim_pe.fastqc_raw2
    String fastqc_num_reads_raw_pairs = select_first([read_QC_trim_pe.fastqc_raw_pairs, ""])
    String fastqc_raw1_html = select_first([read_QC_trim_pe.fastqc_raw1_html, read_QC_trim_se.fastqc_raw1_html, ""])
    File? fastqc_raw2_html = read_QC_trim_pe.fastqc_raw2_html
    String fastqc_version = select_first([read_QC_trim_pe.fastqc_version, read_QC_trim_se.fastqc_version, ""])
    String fastqc_docker = select_first([read_QC_trim_pe.fastqc_docker, read_QC_trim_se.fastqc_docker, ""])
    String fastqc_num_reads_clean1 = select_first([read_QC_trim_pe.fastqc_clean1, read_QC_trim_se.fastqc_clean1, ""])
    Int? fastqc_num_reads_clean2 = read_QC_trim_pe.fastqc_clean2
    String? fastqc_num_reads_clean_pairs = read_QC_trim_pe.fastqc_clean_pairs
    String fastqc_clean1_html = select_first([read_QC_trim_pe.fastqc_clean1_html, read_QC_trim_se.fastqc_clean1_html, ""])
    File? fastqc_clean2_html = read_QC_trim_pe.fastqc_clean2_html
    # Read QC - nanoplot outputs - ONT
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
    # Read QC - trimmomatic outputs - Illumina PE and SE
    String trimmomatic_version = select_first([read_QC_trim_pe.trimmomatic_version, read_QC_trim_se.trimmomatic_version, ""])
    String trimmomatic_docker = select_first([read_QC_trim_pe.trimmomatic_docker, read_QC_trim_se.trimmomatic_docker, ""])
    # Read QC - fastp outputs  - Illumina PE and SE
    String fastp_version = select_first([read_QC_trim_pe.fastp_version, read_QC_trim_se.fastp_version, ""])
    String fastp_docker = select_first([read_QC_trim_pe.fastp_docker, read_QC_trim_se.fastp_docker, ""])
    String fastp_html_report = select_first([read_QC_trim_pe.fastp_html_report, read_QC_trim_se.fastp_html_report, ""])
    String fastp_json_report = select_first([read_QC_trim_pe.fastp_json_report, read_QC_trim_se.fastp_json_report, ""])
    # Read QC - nanoq - ONT
    String? nanoq_version = read_QC_trim_ont.nanoq_version
    # Read QC - bbduk outputs - Illumina PE and SE
    String bbduk_docker = select_first([read_QC_trim_pe.bbduk_docker, read_QC_trim_se.bbduk_docker, ""])
    # Read QC - clean reads - all
    String read1_clean = select_first([read_QC_trim_pe.read1_clean, read_QC_trim_se.read1_clean, read_QC_trim_ont.read1_clean, ""])
    String read2_clean = select_first([read_QC_trim_pe.read2_clean, ""])
    # Read QC - dehosting outputs - all
    String read1_dehosted = select_first([read_QC_trim_pe.read1_dehosted, read_QC_trim_se.read1_dehosted, read_QC_trim_ont.read1_dehosted, ""])
    String read2_dehosted = select_first([read_QC_trim_pe.read2_dehosted, ""])
    # Read QC - kraken outputs - all
    String kraken_version = select_first([read_QC_trim_pe.kraken2_version, read_QC_trim_se.kraken2_version, ""])
    String kraken_human = select_first([read_QC_trim_pe.kraken2_human, read_QC_trim_se.kraken2_human, ""])
    String kraken_report = select_first([read_QC_trim_pe.kraken2_report, read_QC_trim_se.kraken2_report, ""])
    String bracken_report = select_first([read_QC_trim_pe.bracken_report, read_QC_trim_se.bracken_report, ""])
    String kraken_human_dehosted = select_first([read_QC_trim_pe.kraken2_human_dehosted, read_QC_trim_se.kraken2_human_dehosted, ""])
    String kraken_report_dehosted = select_first([read_QC_trim_pe.kraken2_report_dehosted, read_QC_trim_se.kraken2_report_dehosted, ""])
    String bracken_report_dehosted = select_first([read_QC_trim_pe.bracken_report_dehosted, read_QC_trim_se.bracken_report_dehosted, ""])
    # Read QC - metabuli outputs - ONT
    String? metabuli_version = read_QC_trim_ont.metabuli_version
    Float? metabuli_human = read_QC_trim_ont.metabuli_percent_human
    String? metabuli_report = read_QC_trim_ont.metabuli_report
    Float? metabuli_human_dehosted = read_QC_trim_ont.metabuli_percent_human_dehosted
    String? metabuli_report_dehosted = read_QC_trim_ont.metabuli_report_dehosted
    # Read Alignment - bwa outputs
    String? bwa_version = bwa.bwa_version
    String? bwa_warning = bwa.bwa_warning
    String? alignment_method = alignment_method_technology
    # Read Alignment - minimap2 outputs
    String? minimap2_version = minimap2.minimap2_version
    String? minimap2_docker = minimap2.minimap2_docker
    String? minimap2_warning = minimap2.minimap2_warning
    # Read Alignment - samtools
    String samtools_version = select_first([sam_to_sorted_bam.samtools_version, bwa.sam_version])
    # Read Alignment - bam and bai files
    File aligned_bam = select_first([primer_trim.trim_sorted_bam, sam_to_sorted_bam.bam, bwa.sorted_bam])
    File aligned_bai = select_first([primer_trim.trim_sorted_bai, sam_to_sorted_bam.bai, bwa.sorted_bai])
    # Read Alignment - primer trimming outputs
    Float? primer_trimmed_read_percent = primer_trim.primer_trimmed_read_percent
    String? ivar_version_primtrim = primer_trim.ivar_version
    String? samtools_version_primtrim = primer_trim.samtools_version
    String? primer_bed_name = primer_trim.primer_bed_name
    String? primer_trim_warning = primer_trim.primer_trim_warning
    # Freyja Analysis outputs
    String? freyja_version = freyja.freyja_version
    File? freyja_variants = freyja.freyja_variants
    File? freyja_depths = freyja.freyja_depths
    File? freyja_demixed = freyja.freyja_demixed
    String? freyja_coverage = freyja.freyja_coverage
    String freyja_barcode_file = select_first([freyja_barcodes, freyja.freyja_sc2_barcode_file, ""])
    String freyja_lineage_metadata_file = select_first([freyja_lineage_metadata, freyja.freyja_sc2_lineage_metadata_file, ""])
    String? freyja_barcode_version = freyja.freyja_barcode_version
    String? freyja_metadata_version = freyja.freyja_metadata_version
    String? freyja_bootstrap_lineages = freyja.freyja_bootstrap_lineages
    String? freyja_bootstrap_lineages_pdf = freyja.freyja_bootstrap_lineages_pdf
    String? freyja_bootstrap_summary = freyja.freyja_bootstrap_summary
    String? freyja_bootstrap_summary_pdf = freyja.freyja_bootstrap_summary_pdf
    File? freyja_demixed_parsed = freyja.freyja_demixed_parsed
    String? freyja_resid = freyja.freyja_resid
    String? freyja_summarized = freyja.freyja_summarized
    String? freyja_lineages = freyja.freyja_lineages
    String? freyja_abundances = freyja.freyja_abundances
    String? freyja_warning = freyja.freyja_warning
    # Gene Coverage outputs - SARS-CoV-2 only
    Map[String, String]? gene_coverage_depth_by_gene = select_first([gene_coverage.depth_by_gene, {"": "0"}])
    Map[String, String]? gene_coverage_percent_coverage_by_gene = select_first([gene_coverage.breadth_by_gene, {"": "0"}])
    Float? sc2_s_gene_mean_coverage = gene_coverage.sc2_s_gene_depth
    Float? sc2_s_gene_percent_coverage = gene_coverage.sc2_s_gene_coverage
    File? est_percent_gene_coverage_tsv = gene_coverage.gene_coverage_stats
    # QC Check Results
    String? qc_check = qc_check_task.qc_check
    File? qc_standard = qc_check_task.qc_standard
    # Qualimap outputs
    String? qualimap_version = qualimap.version
    String? qualimap_docker = qualimap.qualimap_docker
    File? qualimap_reports_bundle = qualimap.qualimap_reports_bundle
    File? qualimap_coverage_plots_html = qualimap.qualimap_coverage_plots_html
    # Freyja long format outputs
    String? freyja_long_format_docker_used = freyja_long_format.freyja_long_format_docker
    File? freyja_parsed_format_tsv = freyja_long_format.freyja_parsed_format_tsv
  }
}
