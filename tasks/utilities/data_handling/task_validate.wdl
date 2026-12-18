version 1.0

task theiavalidate {
  input {
    File datatable1_tsv
    File datatable2_tsv
    String output_prefix
    String report_title

    String? label1
    String? label2

    # provide exactly one of preset or config_yaml
    String? preset # named PHB preset, e.g. theiaprok_pe
    File? config_yaml
    String preset_ref = "main" # PHB branch, tag, or commit to download the preset from

    Boolean create_pdf = false

    String docker = "us-docker.pkg.dev/general-theiagen/theiagen/theiavalidate:2.0.0-dev"
    Int disk_size = 10
    Int memory = 4
    Int cpu = 2
  }
  meta {
    volatile: true
  }
  command <<<
    set -euo pipefail

    # grab theiavalidate version
    theiavalidate --version | awk '{print $NF}' | tee VERSION

    # run theiavalidate
    # the key is the sample ID column, which should always be the first column
    # exit code 1 is used for both "differences found" and errors, so the final status line is checked instead
    EXIT_CODE=0
    theiavalidate validate \
      ~{datatable1_tsv} \
      ~{datatable2_tsv} \
      ~{"--preset " + preset} \
      ~{"--config " + config_yaml} \
      --preset-ref ~{preset_ref} \
      --key1 "$(head -n 1 ~{datatable1_tsv} | cut -f 1)" \
      --key2 "$(head -n 1 ~{datatable2_tsv} | cut -f 1)" \
      ~{"--label1 '" + label1 +"'"} \
      ~{"--label2 '" + label2 + "'"} \
      --prefix ~{output_prefix} \
      --title "~{report_title}" \
      ~{true="--pdf" false="" create_pdf} \
      | tee theiavalidate.log || EXIT_CODE=$?

    if [[ "${EXIT_CODE}" -eq 0 ]]; then
      echo "PASSED" > RESULT
    elif tail -n 1 theiavalidate.log | grep -q "DIFFERENCES FOUND"; then
      echo "DIFFERENCES FOUND" > RESULT
    else
      echo "ERROR: theiavalidate failed with exit code ${EXIT_CODE}" >&2
      exit "${EXIT_CODE}"
    fi
  >>>
  runtime {
    docker: docker
    memory: memory + " GB"
    cpu: cpu
    disks:  "local-disk " + disk_size + " HDD"
    disk: disk_size + " GB"
    dx_instance_type: "mem1_ssd1_v2_x2"
  }
  output {
    String theiavalidate_version = read_string("VERSION")
    String theiavalidate_result = read_string("RESULT")
    File? summary_pdf_report = "~{output_prefix}_report.pdf"
    File summary_html_report = "~{output_prefix}_report.html"
    File summary_tsv = "~{output_prefix}_summary.tsv"
    File? differences_tsv = "~{output_prefix}_differences.tsv"
    File? differences_raw_tsv = "~{output_prefix}_differences_raw.tsv"
  }
}
