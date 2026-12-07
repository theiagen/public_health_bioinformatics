version 1.0

task snpeff {
  input {
    String samplename
    String organism # organism name recorded for the custom SnpEff genome entry

    File reference_fasta # Reference full genome assembly FASTA
    File reference_gff # Reference GFF depicting annotated regions
    String? query_genes # comma-delimited list of strings
    File? bedfile
    File vcf
    Int? translation_table # NCBI translation table number; detected dynamically from the GFF transl_table attribute when unset

    # suppress synonymous variants by default (upstream_*/downstream_gene_variant are inherently suppressed via -ud 0 in snpeff ann)
    String suppress = "synonymous_variant"     
    String feature_qualifier = "product,locus_tag" # comma-delimited GFF feature qualifier(s) to use for comparison to query gene
    Boolean exact_match = false # use an exact match for qualifier mapping (always case-sensitive)
    Boolean ambiguous_contig = false # relate bedfile to GFF and FASTA ambiguous

    String docker = "us-docker.pkg.dev/general-theiagen/theiagen/snpeff:5.4c-dev"
    Int disk_size = 100
    Int memory = 8
    Int cpu = 2
  }
  # variants are extracted only when a subset of genes/regions is requested; output
  # file suffixes reflect whether the extracted subset or the full VCF was annotated
  Boolean extract = defined(query_genes) || defined(bedfile)
  String vcf_scope = if extract then "extracted" else "full"
  # cap the JVM heap at ~85% of the task memory, leaving headroom for metaspace and native memory
  Int java_heap_mb = floor(memory * 1000 * 0.85)
  command <<<
    # fail hard
    set -euo pipefail

    # obtain versions
    snpeff -version 2>/dev/null | head -n 1 | cut -f 2 | tee VERSION
    theiagene --version | cut -d ' ' -f 2 | tee THEIAGENE_VERSION

    # cap the JVM heap for every downstream snpeff call
    export JAVA_TOOL_OPTIONS="-Xmx~{java_heap_mb}m"

    # SnpEff genome IDs become config keys, so restrict the samplename to safe characters
    genome_id=$(echo "~{samplename}" | sed 's/[^A-Za-z0-9._-]/_/g')
    data_dir="$(pwd)/snpeff_data"

    # write the GFF's annotation section to the database directory and a config
    # that registers the sample's genome and its codon table(s): the
    # translation_table input is genome-wide if given, otherwise each contig's
    # transl_table is from the GFF (multiple translation_tables/contig raises an error)
    snpeff_dir=$(dirname "$(command -v snpeff)")
    theiagene prepare_snpeff \
      --reference_gff ~{reference_gff} \
      --template_config "${snpeff_dir}/snpEff.config" \
      --data_dir "${data_dir}" \
      --genome_id "${genome_id}" \
      --organism "~{organism}" \
      ~{"--translation_table " + translation_table} \
      --output snpEff.config

    # stage the reference FASTA where SnpEff expects it
    zcat -f ~{reference_fasta} > "${data_dir}/${genome_id}/sequences.fa"

    # extract a sub-VCF only when a subset of genes/regions is requested; a supplied BED is the
    # coordinate source, so the GFF is only passed without one (unbraced bash variables, as WDL
    # string literals interpolate ${})
    if ~{extract}; then
      theiagene extract_variants \
        --vcf ~{vcf} \
        ~{if defined(bedfile) then "" else '--reference_gff "$data_dir/$genome_id/genes.gff"'} \
        ~{'--query_genes "' + query_genes + '"'} \
        ~{"--bedfile " + bedfile} \
        ~{if exact_match then "--exact_match" else ""} \
        ~{if ambiguous_contig then "--ambiguous_contig" else ""} \
        --feature_qualifier "~{feature_qualifier}" \
        --output ~{samplename}_extracted.vcf
      snpeff_vcf="~{samplename}_extracted.vcf"
    else
      # by default, annotate the VCF passed directly to the task
      snpeff_vcf="~{vcf}"
    fi

    # count variant records (non-header, non-empty lines) in the VCF to annotate
    variant_count=$(zcat -f "${snpeff_vcf}" | grep -v "^#" | grep -c "[^[:space:]]" || true)

    # only build the database, annotate and report when the VCF holds at least one
    # variant; otherwise SnpEff has nothing to work on, so warn and skip
    if [ "${variant_count}" -gt 0 ]; then
      # build the SnpEff database from the GFF3 and reference *genome* FASTA
      snpeff build \
        -c snpEff.config \
        -gff3 \
        -noCheckCds \
        -noCheckProtein \
        -noLog \
        -v \
        "${genome_id}"

      # annotate the VCF; -ud 0 disables upstream/downstream annotations so only
      # variants overlapping features are annotated
      snpeff ann \
        -c snpEff.config \
        -nodownload \
        -noLog \
        -ud 0 \
        -stats ~{samplename}_~{vcf_scope}_snpeff_summary.html \
        "${genome_id}" \
        "${snpeff_vcf}" \
        > ~{samplename}_~{vcf_scope}_snpeff.vcf

      # render the annotations into a gene-labelled report TSV, resolving each
      # against the GFF the database was built from
      theiagene report_variants \
        --vcf ~{samplename}_~{vcf_scope}_snpeff.vcf \
        --reference_gff "${data_dir}/${genome_id}/genes.gff" \
        ~{'--query_genes "' + query_genes + '"'} \
        ~{"--bedfile " + bedfile} \
        ~{if exact_match then "--exact_match" else ""} \
        --feature_qualifier "~{feature_qualifier}" \
        --suppress "~{suppress}" \
        --output ~{samplename}_~{vcf_scope}_variant_report.tsv

      # join each record into one comma-delimited string: the full REPORT column (the
      # last), and an abbreviated GENE:AA, falling back to GENE:NT for a record with
      # no protein change
      grep -v "^#" ~{samplename}_~{vcf_scope}_variant_report.tsv | awk -F'\t' '{print $NF}' | paste -sd, - > VARIANT_REPORT || true
      grep -v "^#" ~{samplename}_~{vcf_scope}_variant_report.tsv | awk -F'\t' '{print $1 ":" ($5 != "NA" ? $5 : $4)}' | paste -sd, - > VARIANT_REPORT_ABBREVIATED || true
    else
      echo "WARNING: no variants detected in ~{vcf_scope} VCF" >&2
      touch VARIANT_REPORT VARIANT_REPORT_ABBREVIATED
    fi

    # report the queried genes, else the bedfile basename, else a generic message
    # when no variant was reported
    if ! grep -q "[^[:space:]]" VARIANT_REPORT; then
      if [ -n "~{query_genes}" ]; then
        no_variants="No unsuppressed variants detected: ~{query_genes}"
      elif [ -n "~{bedfile}" ]; then
        no_variants="No unsuppressed variants detected: $(basename ~{bedfile})"
      else
        no_variants="No unsuppressed variants detected"
      fi
      echo "${no_variants}" | tee VARIANT_REPORT > VARIANT_REPORT_ABBREVIATED
    fi
  >>>
  output {
    String snpeff_version = read_string("VERSION")
    String theiagene_version = read_string("THEIAGENE_VERSION")
    File? snpeff_annotated_vcf = "~{samplename}_~{vcf_scope}_snpeff.vcf"
    File? snpeff_summary_html = "~{samplename}_~{vcf_scope}_snpeff_summary.html"
    File? snpeff_genes_txt = "~{samplename}_~{vcf_scope}_snpeff_summary.genes.txt"
    File? snpeff_variant_report_tsv = "~{samplename}_~{vcf_scope}_variant_report.tsv"
    String snpeff_variant_hits = read_string("VARIANT_REPORT")
    String snpeff_variant_hits_abbreviated = read_string("VARIANT_REPORT_ABBREVIATED")
    String suppressed_variants_used = suppress
  }
  runtime {
    docker: docker
    memory: memory + " GB"
    cpu: cpu
    disks:  "local-disk " + disk_size + " SSD"
    disk: disk_size + " GB"
    preemptible: 0
    maxRetries: 1
  }
}
