---
title: Task Fragment `vcf_stats`
fragment: true
---
??? task "`vcf_stats`: Variant Statistics"
    The Variant Statistics task counts the variant sites in a VCF (uncompressed, bgzipped, or gzipped) using pysam.

    Records count only when their `FILTER` is `PASS` or `.` and at least one `ALT` allele is an actual variant: missing (`.`), spanning deletion (`*`), and gVCF reference block (`<*>`, `<NON_REF>`) alleles are ignored. SNPs, multi-nucleotide variants, indels, and complex variants are all counted, and each contig position counts once even when its alleles are split across records.

    !!! techdetails "Variant Statistics Technical Details"
        |  | Links |
        | --- | --- |
        | Task | [task_vcf_stats.wdl](https://github.com/theiagen/public_health_bioinformatics/blob/main/tasks/quality_control/basic_statistics/task_vcf_stats.wdl) |
        | Software Source Code | [pysam on GitHub](https://github.com/pysam-developers/pysam) |
        | Software Documentation | [pysam](https://pysam.readthedocs.io/en/latest/) |
