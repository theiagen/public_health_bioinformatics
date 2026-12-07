---
title: Input Fragment `theiaviral_inputs`
fragment: true
---
???+ dna_blue "`taxon` _required_ input parameter"
    `taxon` is the standardized taxonomic name (e.g. "Lyssavirus rabies") or NCBI taxon ID (e.g. "11292") of the desired virus to analyze. Inputs must be represented in the [NCBI taxonomy database](https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi) and do not have to be species-level (see `read_extraction_rank` below).

??? dna "`host` optional input parameter"
    The `host` input triggers the Host Decontaminate workflow, which removes reads that map to a reference host genome. This input needs to be an [NCBI Taxonomy-compatible](https://www.ncbi.nlm.nih.gov/taxonomy) taxon, host genome assembly FASTA, or an NCBI assembly accession. If using a taxon, the first retrieved genome corresponding to that taxon is retrieved. If using a genome assembly or accession, these inputs must be coupled with the Host Decontaminate task `is_genome`/`is_accession` (ONT) or Read QC Trim PE `host_is_genome`/`host_is_accession` (Illumina) boolean populated as "true".

??? dna "`extract_unclassified` optional input parameter"
    By default, the `extract_unclassified` parameter is set to `true`, which indicates that reads that are **not** classified by Kraken2 (Illumina) or Metabuli (ONT) **will** be included with reads classified as the input `taxon`.

    These classification software most often do not comprehensively classify reads using the default RefSeq databases, so extracting unclassified reads is desirable when host and contaminant reads have been sufficiently decontaminated. Host decontamination occurs in TheiaViral using NCBI HRRT, read classification to the human genome, and/or via mapping reads to the provided `host`. Contaminant viral reads are mostly excluded because they will often be classified against the default RefSeq classification databases.

    Consider setting `extract_unclassified` to false if _de novo_ assembly or Skani reference selection is failing.

??? dna "`min_allele_freq`, `min_depth`, and `min_map_quality` optional input parameters"
    These parameters have a direct effect on the variants that will ultimately be reported in the consensus assembly. `min_allele_freq` determines the minimum proportion of an allelic variant to be reported in the consensus assembly. `min_depth` and `min_map_quality` affect how "N" is reported in the consensus, i.e. depth below `min_depth` is reported as "N" and reads with mapping quality below `min_map_quality` are not included in depth calculations. In TheiaViral_ONT, `min_depth` is also passed to Clair3 as its minimum coverage (`--min_coverage`), so Clair3 does not call variants at positions with depth below `min_depth`.

??? dna "`read_extraction_rank` optional input parameter"
    By default, the `read_extraction_rank` parameter is set to "family", which indicates that reads will be extracted if they are classified as the taxonomic family of the input `taxon`, including all descendant taxa of the family. Read classification may not resolve to the rank of the input `taxon`, so these reads may be classified at higher ranks. For example, some _Lyssavirus rabies_ (species) reads may only be resolved to _Lyssavirus_ (genus), so they would not be extracted if the `read_extraction_rank_` is set to "species". Setting the `read_extraction_rank` above the input `taxon`'s rank can therefore dramatically increase the number of reads recovered, at the potential cost of including other viruses. This likely is not a problem for scarcely represented lineages, e.g. a sample that is expected to include _Lyssavirus rabies_ is unlikely to contain other viruses of the corresponding family, Rhabdoviridae, within the same sample. However, setting a `read_extraction_rank` far beyond the input `taxon` rank can be problematic when multiple representatives of the same viral family are included in similar abundance within the same sample. To further refine the desired `read_extraction_rank`, please review the corresponding classification reports of the respective classification software (Kraken2 for Illumina and Metabuli for ONT)
