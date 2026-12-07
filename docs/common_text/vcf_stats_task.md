---
title: Task Fragment `vcf_stats`
fragment: true
---
??? task "`vcf_stats`: Variant Statistics"
    The Variant Statistics task counts the variant sites in a VCF (bgzipped or uncompressed), akin to Snippy's `VariantTotal`.

    Records count only when their `FILTER` is `PASS` or `.` and at least one `ALT` allele is an actual variant: missing (`.`), spanning deletion (`*`), and gVCF reference block (`<*>`, `<NON_REF>`) alleles are ignored. SNPs, multi-nucleotide variants, indels, and complex variants are all counted, and each contig position counts once even when its alleles are split across records.

    !!! techdetails "Variant Statistics Technical Details"
        |  | Links |
        | --- | --- |
        | Task | [task_vcf_stats.wdl](https://github.com/theiagen/public_health_bioinformatics/blob/main/tasks/quality_control/basic_statistics/task_vcf_stats.wdl) |
