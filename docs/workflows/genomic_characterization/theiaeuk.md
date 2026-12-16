# TheiaEuk™ Workflow Series

## Quick Facts

{{ render_tsv_table("docs/assets/tables/all_workflows.tsv", sort_by="Name", filters={"Name": "[**TheiaEuk Workflow Series**](../workflows/genomic_characterization/theiaeuk.md)"}, columns=["Workflow Type", "Applicable Kingdom", "Last Known Changes", "Command-line Compatibility","Workflow Level", "Dockstore"]) }}

## TheiaEuk Workflows

**The TheiaEuk workflows are for the assembly, quality assessment, and characterization of fungal genomes.** They are designed to accept Illumina paired-end sequencing data or base-called ONT reads as the primary input.

All input reads are processed through "core tasks" in each workflow. The core tasks include raw read quality assessment, read cleaning (quality trimming and adapter removal), _de novo_ assembly, assembly quality assessment, and species taxon identification. For some taxa identified, taxa-specific sub-workflows will be automatically activated, undertaking additional characterization steps, including clade-typing and/or antimicrobial resistance (AMR) _in silico_ detection.

TheiaEuk has only been validated using haploid fungal pathogens, like _Candidozyma auris_. Variant calling for diploid and polyploid pathogens is enabled; however, results other than taxonomic assignment and variant calls, particularly _de novo_ assemblies and their downstream results, should be carefully reviewed by subject experts.

??? warning "Limitations of diploid and polyploid organisms"
    Taxonomic identification of diploid, polyploid, and aneuploid fungi is functional with TheiaEuk, though multiple conceptual challenges affect the broader usage of the _de novo_ assembly, variant reporting, and downstream phylogenetic analysis of non-haploid fungi:

    - **_De novo_ assemblies** may have highly similar duplicate contigs that depict different haplotypes of the same chromosome, or some haplotypes may be masked because they are collapsed into a single position by the assembler. This will also lead to higher fragmentation, longer-than-expected assemblies, and high BUSCO duplicate content.

    - **Variant calling** in TheiaEuk is configured for haploid genomes by default and must be adjusted to account for ploidy within the generated VCFs. For TheiaEuk_Illumina_PE, set `gatk_ploidy` to the sample ploidy. For TheiaEuk_ONT, set `clair3_enable_haploid_precise` and `clair3_disable_phasing` to `false`. Even with these settings, allelic diversity is collapsed to a single nucleotide in downstream gene variant reporting, such as in the abbreviated amino acid variant reporting.

    - **Phylogenetic analysis** often assumes homozygosity at all positions, which disregards haplotype allelic diversity. This may have little effect on multispecies phylogenetic analysis, but makes intraspecies evolutionary analysis via SNP-based phylogenies misleading.

=== "TheiaEuk_Illumina_PE"

    !!! caption "TheiaEuk Illumina PE Workflow Overview"
        ![Workflow diagram for TheiaEuk Illumina PE, showing FASTQ inputs processed through read screening, quality control, and de novo assembly, leading to taxonomic assignment, AMR characterization, and organism-specific gene query and variant calling outputs.](../../assets/figures/TheiaEuk_Illumina_PE.png)

=== "TheiaEuk_ONT"

    !!! caption "TheiaEuk ONT Workflow Overview"
        ![TheiaEuk ONT workflow taking ONT FASTQ reads through quality control, adapter trimming, de novo assembly, and taxonomic assignment, with species-specific outputs for fungal pathogens including gene queries and variant calling.](../../assets/figures/TheiaEuk_ONT.png)

!!! warning "Before running TheiaEuk"

    For some taxa, TheiaEuk performs reference-based variant calling on the cleaned read dataset and then summarizes coverage and variants across genes associated with antifungal resistance (see the [Organism-specific characterization](#organism-specific-characterization) section). TheiaEuk_Illumina_PE aligns reads with `BWA` and calls/filters variants with `GATK` (`gatk_variants` + `gatk_filter`), while TheiaEuk_ONT aligns with `minimap2` and calls variants with `Clair3`.

### Inputs

!!! dna "Input Read Data"
    === "TheiaEuk_Illumina_PE"

        The TheiaEuk_Illumina_PE workflow takes in Illumina paired-end read data. Read file names should end with `.fastq` or `.fq`, with the optional addition of `.gz`. When possible, Theiagen recommends zipping files with [gzip](https://www.gnu.org/software/gzip/) before Terra uploads to minimize data upload time.

        By default, the workflow anticipates **2 x 150bp** reads (i.e. the input reads were generated using a 300-cycle sequencing kit). Modifications to the optional parameter for `trim_minlen` may be required to accommodate shorter read data, such as the 2 x 75bp reads generated using a 150-cycle sequencing kit.

    === "TheiaEuk_ONT"

        The TheiaEuk_ONT workflow takes in base-called ONT read data. Read file names should end with `.fastq` or `.fq`, with the optional addition of `.gz`. When possible, Theiagen recommends zipping files with [gzip](https://www.gnu.org/software/gzip/) before uploading to Terra to minimize data upload time.

        **The ONT sequencing kit and base-calling approach can produce substantial variability in the amount and quality of read data. Genome assemblies produced by the TheiaEuk_ONT workflow must be quality assessed before reporting results.**

!!! caption ""
    === "TheiaEuk_Illumina_PE"
        /// html | div[class="searchable-table"]

        {{ render_tsv_table("docs/assets/tables/all_inputs.tsv", input_table=True, filters={"Workflow": "TheiaEuk_Illumina_PE"}, columns=["Terra Task Name", "Variable", "Type", "Description", "Default Value", "Terra Status"], sort_by=[("Terra Status", True), "Terra Task Name", "Variable"], indent=8) }}
        ///

    === "TheiaEuk_ONT"
        /// html | div[class="searchable-table"]

        {{ render_tsv_table("docs/assets/tables/all_inputs.tsv", input_table=True, filters={"Workflow": "TheiaEuk_ONT"}, columns=["Terra Task Name", "Variable", "Type", "Description", "Default Value", "Terra Status"], sort_by=[("Terra Status", True), "Terra Task Name", "Variable"], indent=8) }}
        ///

### Workflow Tasks

All input reads are processed through "core tasks" in the TheiaEuk workflows. These undertake read trimming and assembly appropriate to the input data type. TheiaEuk workflow subsequently launch default genome characterization modules for quality assessment, and additional taxa-specific characterization steps. When setting up the workflow, users may choose to use "optional tasks" or alternatives to tasks run in the workflow by default.

#### Core tasks

!!! dna ""
    These tasks are performed regardless of organism. They include tasks that are performed regardless of and specific for the input data type. They perform read trimming and assembly appropriate to the input data type.

{{ include_md("common_text/versioning_task.md") }}

!!! caption ""
    === "TheiaEuk_Illumina_PE"
{{ include_md("common_text/read_screen_task.md", condition="theiaeuk", indent=8) }}
{{ include_md("common_text/read_qc_trim_illumina_wf.md", condition="theiaeuk", indent=8) }}
{{ include_md("common_text/qc_check_task.md", condition="theiaeuk", indent=8) }}

        !!! dna ""
            These tasks assemble the reads into a _de novo_ assembly and assess the quality of the assembly.

{{ include_md("common_text/digger_denovo_wf.md", indent=8) }}
{{ include_md("common_text/quast_task.md", indent=8) }}
{{ include_md("common_text/cg_pipeline_task.md", indent=8) }}

    === "TheiaEuk_ONT"
{{ include_md("common_text/read_screen_task.md", condition="theiaeukont", indent=8) }}
{{ include_md("common_text/read_qc_trim_ont_wf.md", condition="theiaeuk", indent=8) }}
{{ include_md("common_text/qc_check_task.md", condition="theiaeuk", indent=8) }}

        !!! dna ""
            These tasks assemble the reads into a _de novo_ assembly and assess the quality of the assembly.
{{ include_md("common_text/flye_denovo_wf.md", condition="theiaeuk", indent=8) }}
{{ include_md("common_text/quast_task.md", indent=8) }}

#### Organism-agnostic characterization

!!! tip ""
    These tasks are performed regardless of the organism and provide quality control and taxonomic assignment.

{{ include_md("common_text/busco_task.md") }}
{{ include_md("common_text/gambit_task.md") }}

#### Organism-specific characterization

!!! tip ""
    The TheiaEuk workflow automatically activates taxa-specific tasks after identification of the relevant taxa using `GAMBIT`. If an `expected_taxon` is provided (e.g., "Candidozyma auris"), it overrides the `GAMBIT` taxonomic assignment. Default taxa (_Candidozyma auris_, _Cryptococcus neoformans_, or _Aspergillus fumigatus_) do not require user input to run characterization modules, and other taxa can undergo reference-based variant calling and gene characterization by inputting a `reference_fasta`, `reference_gff`, and `query_genes`/`query_genes_bed`.

??? toggle "Reference-based whole genome and AMR gene variant calling"
    After taxonomic identification, TheiaEuk performs reference-based variant calling whenever a `reference_fasta` is provided or a default organism is selected (user input takes precedence). The resulting variants are summarized with respect to target regions if a `reference_gff`/`cauris_gene_reference_gff` and `query_genes`/`query_genes_bed` are populated, which are also populated automatically for default organisms.

    _C. auris_ variant calling is conducted separately for whole genome variants and gene-level variants (e.g., antimicrobial resistance (AMR) genes). A clade-specific reference is determined by default for whole genome variant calling, whereas the standardized B11205 reference is used for gene-level variant reporting. See `reference_fasta` below for whole genome variant calling and `cauris_gene_reference_fasta`/`cauris_gene_reference_gff` for gene-level variants.

    Default values are depicted for default organisms in their respective sections below.

    Two data-type-specific tracks are supported:

    - **Illumina (paired-end):** reads are aligned to the reference with `BWA`, variants are called with `gatk_variants`, and the genotyped VCF is filtered with `gatk_filter`.
    - **ONT:** reads are aligned with `minimap2` and variants are called and filtered with `Clair3`.

    ??? dna "`reference_fasta` input parameter (whole genome variant calling)"
        The reference FASTA used for read alignment and whole genome variant calling. By default, an organism-specific reference genome is selected automatically. For _C. auris_, a clade-specific reference is identified by the CladeTyper task by default. For any other identified organism (e.g. _Candida albicans_), variant calling only runs if `reference_fasta` is supplied by the user.

    ??? dna "`reference_gff` input parameter (non-_C. auris_ gene variant reporting)"
        The annotated reference (General Features Format, GFF) used by the `gene_coverage` and `snpeff_gene_variants` tasks to extract query genes into genomic coordinates. A user-supplied `reference_gff` always takes precedence. When it is not provided, an organism-specific default is selected automatically if a default organism is identified (see the organism-specific sections below).

        !!! warning "Keep the FASTA and GFF matched"
            The reference FASTA and GFF must use the same assembly. If a custom `reference_fasta` is provided, an associated `reference_gff` must also be provided (and vice versa).

            If only one of these inputs is provided, gene coverage calculations and gene-centric variant reporting will not run under the assumption there is a discrepancy.

        !!! info "_C. auris_ uses a separate gene reference"
            For _C. auris_, gene coverage and gene-centric variant reporting always use `cauris_gene_reference_fasta` and `cauris_gene_reference_gff` (B11205 by default) instead, so `reference_gff` is not used and `reference_fasta` only affects genome-wide variant calling (see the `cauris_gene_reference_fasta`/`cauris_gene_reference_gff` and _Candidozyma auris_ sections below).

    ??? dna "`cauris_gene_reference_fasta`/`cauris_gene_reference_gff` input parameters (_C. auris_ gene variant calling)"
        The reference FASTA and GFF used for gene-level variant calling and coverage of the genes defined by `query_genes`/`query_genes_bed`. By default, the B11205 reference is used to enable standardized _C. auris_ AMR gene reporting. `reference_fasta` will modify the whole genome variants called, whereas `cauris_gene_reference_fasta` affects the gene-specific variant calling modules.

        !!! warning "Keep the FASTA and GFF matched"
            The _C. auris_ FASTA and GFF must use the same assembly. If a custom `cauris_gene_reference_fasta` is provided, an associated `cauris_gene_reference_gff` must also be provided (and vice versa).

            If only one of these inputs is provided, gene coverage calculations and gene-centric variant reporting will not run under the assumption there is a discrepancy.

    ??? dna "`query_genes` and `query_genes_bed` input parameter"
        The gene-level modules (`gene_coverage` and `snpeff_gene_variants`) target the regions defined by either `query_genes` or `query_genes_bed`. These inputs are mutually exclusive: if `query_genes_bed` is provided, it takes precedence and both `query_genes` and the organism default query are ignored.

        `query_genes` is a comma-delimited list of query genes to extract from the `reference_gff` supplied by default/the user. These `query_genes` _must_ correspond to the associated "product" or "locus_tag" field of gene/CDS entries within the `reference_gff`. By default, "FKS1" will match "1,3-beta-D-glucan synthase_complex_FKS1", though exact product matching can be enforced by setting `query_exact_match` to "true".

        !!! warning "Replace ',' in query names with '.'"
            Commas within `query_genes` inputs can be replaced with "." to properly resolve the query name(s).

        !!! warning "`query_exact_match` input parameter"
            `query_exact_match` is set to "false" by default, which enables gene shorthand names to be used when they correspond to entries within the `reference_gff`. However, this can lead to substring matching, where "ERG11" can match entries with the name "ERG112". To prevent this, completely enter the exact product name of desired genes by referencing the GFF.

        `query_genes_bed` is a BED file whose regions are used directly as the query coordinates, rather than resolving gene coordinates from the GFF:

        - At least four columns are required: contig, start (0-based), end, and region name.
        - Contig names and coordinates must correspond to the gene-level reference: `cauris_gene_reference_fasta` (B11205 by default) for _C. auris_, otherwise the default or user-supplied `reference_fasta`
        - Regions must belong to a gene annotated within the GFF: coverage is quantified over each region as written, and every variant within a region is annotated.
        - `query_exact_match` does not apply to BED regions

    === "TheiaEuk_Illumina_PE"
{{ include_md("common_text/bwa_task.md", indent=8, condition="theiaeuk") }}
{{ include_md("common_text/gatk_variants_task.md", indent=8) }}
{{ include_md("common_text/gatk_filter_task.md", indent=8) }}

    === "TheiaEuk_ONT"
{{ include_md("common_text/minimap2_task.md", indent=8, condition="long_read_flags") }}
{{ include_md("common_text/clair3_task.md", indent=8, condition="theiaeuk") }}

{{ include_md("common_text/mapping_stats_task.md", indent=4) }}
{{ include_md("common_text/vcf_stats_task.md", indent=4) }}
{{ include_md("common_text/gene_coverage_task.md", indent=4, condition="theiaeuk") }}
{{ include_md("common_text/snpeff_task.md", indent=4) }}

??? toggle "_Candidozyma auris_ (also known as _Candida auris_)"
    When this species is detected by GAMBIT, clade typing identifies a closely related clade-specific reference genome for whole genome variant calling, and gene-level variant detection (e.g., AMR genes) is conducted against the strain B11205 reference genome.

    Using a clade-specific reference for genome-wide variant calling increases the quality of whole genome variant predictions (e.g. for downstream phylogenetic analysis), while the B11205 reference enables standardized AMR reporting.

    !!! info "Changing the _C. auris_ references"
        Inputs:

        - `reference_fasta`: replaces the clade-specific genome-wide reference only
        - `reference_gff`: not used for _C. auris_
        - `cauris_gene_reference_fasta` and `cauris_gene_reference_gff`: replace the B11205 gene reference and its annotation (required together).
        - `query_genes` defaults to B11205 GFF product names and locus tags (described below). If `cauris_gene_reference_fasta` and `cauris_gene_reference_gff` are provided, check or replace `query_genes` so the queries are found in the `cauris_gene_reference_gff`.
        - To synchronize variant calling against single reference, provide the same FASTA as both `reference_fasta` and `cauris_gene_reference_fasta`, and its annotation as `cauris_gene_reference_gff`.

        Outputs:

        - `genome_reference_fasta_used` and `genome_reference_gff_used` report the genome-wide reference FASTA and its annotation
        - `gene_reference_fasta_used`, `gene_reference_gff_used`, and `gene_query` report the FASTA, GFF, and query used by the gene-level modules

    !!! info "_C. auris_ genome-wide statistics derive from the genome reference"
        The genome-wide outputs (`genome_mapping_*`, the `bwa_genome_variants_*`/`minimap2_genome_variants_*` alignment, and the `gatk_genome_variants_*`/`clair3_genome_variants_*` variants) are computed against `genome_reference_fasta_used` (the clade-specific reference by default), as are the `genome_mapping_*` metrics evaluated by `qc_check`. The gene-level outputs (`gene_coverage_*` and `snpeff_gene_variants_*`) are computed from a separate alignment against `gene_reference_fasta_used` (B11205 by default), so the genome-wide alignment and variants may not reflect gene-level results.

    The default gene query is:

    | Gene | Query |
    |---|---|
    | _FKS1_ | `FKS1` |
    | _ERG11_ | `lanosterol.14-alpha.demethylase` |
    | _FUR1_ | `uracil.phosphoribosyltransferase` |
    | _ERG6_ | `sterol.24-C-methyltransferase` |
    | _FLO8_ | `FLO8` |
    | _MEC3_ | `CJI82_01006` |
    | _ERG3_ | `CJI82_00364` |
    | _PSK74852_ | `CJI82_03986` |

    NOTE: Variants derived from locus tag searches will be reported with respect to the locus tag name, not the gene name

{{ include_md("common_text/cauris_cladetyper.md", indent=4) }}
{{ include_md("common_text/amr_search_task.md", indent=4, condition="theiaeuk") }}

??? toggle "_Aspergillus fumigatus_"
    When this species is detected by GAMBIT, reference-based variant calling is performed against the hosted _A. fumigatus_ reference (see the **Reference-based variant calling** section above).

    - Default reference genome and annotation: `GCF_000002655.1` (ASM265v1)
    - Default gene query: locus tags are queried instead of product names to maintain search specificity

        | Gene | Locus tag |
        |---|---|
        | _CYP51A_ | `AFUA_4G06890` |
        | _HAPE_ | `AFUA_6G05300` |
        | _COX10_ | `AFUA_4G08340` |

        NOTE: Variants derived from locus tag searches will be reported with respect to the locus tag name, not the gene name

??? toggle "_Cryptococcus neoformans_"
    When this species is detected by GAMBIT, reference-based variant calling is performed against the hosted _C. neoformans_ reference (see the **Reference-based variant calling** section above).

    - Default reference genome and annotation: `GCF_000091045.1` (ASM9104v1)
    - Default gene query: product IDs are queried

        | Gene | Locus tag | Query |
        |---|---|---|
        | _ERG11_ | CNA00300 | `sterol.14-demethylase` |

### Outputs

!!! caption ""
    === "TheiaEuk_Illumina_PE"
        /// html | div[class="searchable-table"]

        {{ render_tsv_table("docs/assets/tables/all_outputs.tsv", input_table=False, filters={"Workflow": "TheiaEuk_Illumina_PE"}, columns=["Terra Task Name", "Variable", "Type", "Description", "Default Value", "Terra Status"], sort_by=[("Terra Status", True), "Terra Task Name", "Variable"], indent=8) }}
        ///

    === "TheiaEuk_ONT"
        /// html | div[class="searchable-table"]

        {{ render_tsv_table("docs/assets/tables/all_outputs.tsv", input_table=False,  filters={"Workflow": "TheiaEuk_ONT"}, columns=["Terra Task Name", "Variable", "Type", "Description", "Default Value", "Terra Status"], sort_by=[("Terra Status", True), "Terra Task Name", "Variable"], indent=8) }}
        ///

??? info "≥ v5.0.0 output equivalents to ≤ v4.3.1"
    Snippy-based variant calling was replaced by `BWA` + `GATK` (TheiaEuk_Illumina_PE) and `minimap2` + `Clair3` (TheiaEuk_ONT), with gene-level variant reporting moved to `snpeff_gene_variants`. The following outputs are approximate or direct replacements of their v4.3.1 counterparts.

    | v4.3.1 Output | Current Output | Workflow(s) | Notes |
    |---|---|---|---|
    | `assembler` | `assembler_used` | Illumina_PE | Renamed only |
    | `theiaeuk_snippy_variants_reference_genome` | `genome_reference_fasta_used` (genome-wide); `gene_reference_fasta_used` (gene-level) | Illumina_PE | Previously a single GenBank file; now FASTAs, with the annotations reported in `genome_reference_gff_used` and `gene_reference_gff_used`. The two FASTAs can differ only for _C. auris_, where gene-level outputs use `cauris_gene_reference_fasta` (B11205 by default). Additionally, the Clade 1 reference FASTA reported by CladeTyper has changed from B8441 to B11205. |
    | `theiaeuk_snippy_variants_bam` | `bwa_genome_variants_bam` (Illumina_PE); `minimap2_genome_variants_bam` (ONT) | Both | v4.3.1 TheiaEuk_ONT aligned assembly contigs; cleaned reads are now aligned |
    | `theiaeuk_snippy_variants_bai` | `bwa_genome_variants_bai` (Illumina_PE); `minimap2_genome_variants_bai` (ONT) | Both | See above |
    | `theiaeuk_snippy_variants_results` | `gatk_genome_variants_selected_vcf` (Illumina_PE); `clair3_genome_variants_selected_vcf` (ONT) | Both | Filtered genome-wide variants; previously Snippy's CSV, now a VCF |
    | `theiaeuk_snippy_variants_num_variants` | `genome_mapping_total_variants` | Both | Counts variant sites (SNPs, MNPs, indels, and complex variants) that pass filtering, as Snippy's `VariantTotal` did; counts differ because the variant caller and filters changed |
    | `theiaeuk_snippy_variants_coverage_tsv` | `genome_mapping_cov_stats` | Both | Same format |
    | `theiaeuk_snippy_variants_percent_ref_coverage` | `genome_mapping_percent_coverage` | Both | Percent breadth of coverage may be higher because Snippy applied the `min_depth` filter prior to quantifying breadth of coverage, whereas that is not applied now. |
    | `theiaeuk_snippy_variants_query` | `gene_query` | Both | The _C. auris_ default query now uses B11205 locus tags |
    | `theiaeuk_snippy_variants_query_check` | `gene_coverage_query_check` | Both | Same format |
    | `theiaeuk_snippy_variants_hits` | `snpeff_gene_variants_hits` | Both | Similar format; synonymous variants are suppressed by default (see `suppressed_variants`). A condensed form is reported in `snpeff_gene_variants_hits_abbreviated`. For _C. auris_, variants are now called against `gene_reference_fasta_used` (B11205 by default) instead of the clade-specific reference |
    | `theiaeuk_snippy_variants_gene_query_results` | `snpeff_gene_variants_report_tsv` | Both | Previously Snippy's CSV rows for queried genes; now a gene-labelled TSV of SnpEff annotations. For _C. auris_, coordinates are relative to `gene_reference_fasta_used` (B11205 by default) instead of the clade-specific reference |
    | `theiaeuk_snippy_variants_num_reads_aligned` | `genome_mapping_percentage_mapped_reads` | Both | Previously a raw number of reads aligned, now it is a percent of the total cleaned reads |
    | `gene_coverage_percent_coverage_by_gene` | `gene_coverage_breadth_by_gene` | Both | Renamed |
