version 1.0

import "../../tasks/task_versioning.wdl" as versioning
import "../../tasks/utilities/data_export/task_export_two_tsvs.wdl" as export
import "../../tasks/utilities/data_handling/task_validate.wdl" as validate

workflow theiavalidate {
  input {
    String table1_name # consider name change
    String table2_name
    String output_prefix
    String report_title

    # table 1 location
    String terra_workspace1_name
    String terra_project1_name

    # table 2 location (optional)
    String? terra_workspace2_name
    String? terra_project2_name

    # columns and criteria to test; provide exactly one of preset or config_yaml
    String? preset
    File? config_yaml
    String preset_ref = "main" # PHB branch, tag, or commit to download the preset from
  }
  call export.export_two_tsvs {
    input:
      datatable1 = table1_name,
      terra_workspace1 = terra_workspace1_name,
      terra_project1 = terra_project1_name,
      datatable2 = table2_name,
      terra_workspace2 = terra_workspace2_name,
      terra_project2 = terra_project2_name
  }
  if (!export_two_tsvs.same_table_length) {
    String validation_failure = "Input tables were not of same length; validation not performed"
  }
  if (export_two_tsvs.same_table_length) {
    String validation_attempted = "Validation attempted"
    call validate.theiavalidate as theiavalidate_task {
      input:
        datatable1_tsv = export_two_tsvs.datatable1_tsv,
        datatable2_tsv = export_two_tsvs.datatable2_tsv,
        output_prefix = output_prefix,
        report_title = report_title,
        preset = preset,
        config_yaml = config_yaml,
        preset_ref = preset_ref
    }
  }
  call versioning.version_capture {
    input:
  }
  output {
    String theiavalidate_wf_version = version_capture.phb_version
    String theiavalidate_date = version_capture.date
    String? theiavalidate_version = theiavalidate_task.theiavalidate_version
    String? theiavalidate_result = theiavalidate_task.theiavalidate_result
    File? theiavalidate_report = theiavalidate_task.summary_pdf_report
    File? theiavalidate_html_report = theiavalidate_task.summary_html_report
    File? theiavalidate_summary_tsv = theiavalidate_task.summary_tsv
    File? theiavalidate_differences = theiavalidate_task.differences_tsv
    File? theiavalidate_differences_raw = theiavalidate_task.differences_raw_tsv
    String theiavalidate_status = select_first([validation_failure, validation_attempted])
  }
}
