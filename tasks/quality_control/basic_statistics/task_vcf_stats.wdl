version 1.0

task vcf_stats {
  input {
    File vcf # variants called against a reference (bgzipped or uncompressed)
    Int disk_size = 10
    Int memory = 2
    Int cpu = 1
    String docker = "us-docker.pkg.dev/general-theiagen/python/python:3.8.18-slim"
  }
  command <<<
    # fail hard
    set -euo pipefail

    python3 <<'CODE'
    import gzip

    vcf_path = "~{vcf}"
    # detect bgzip/gzip compression from the magic number rather than the extension
    with open(vcf_path, "rb") as f:
      is_gzipped = f.read(2) == b"\x1f\x8b"
    opener = gzip.open if is_gzipped else open

    # ALT placeholders that do not represent a variant: missing ("."), spanning deletion ("*"),
    # and gVCF reference blocks ("<*>", "<NON_REF>")
    non_variant_alts = {".", "*", "<*>", "<NON_REF>"}

    # mirror Snippy's VariantTotal, which counts each record of its filtered VCF once regardless
    # of variant type (SNP, MNP, indel, complex); records are keyed by (contig, position) so a
    # site counts once even when its alleles are split across records (e.g. iVar writes one
    # record per ALT allele)
    variant_sites = set()
    with opener(vcf_path, "rt") as f:
      for line in f:
        if line.startswith("#") or not line.strip():
          continue
        chrom, pos, _, _, alts, _, filt = line.split("\t", 8)[:7]
        # skip records that did not pass filtering (FILTER of PASS or unfiltered ".")
        if filt not in ("PASS", "."):
          continue
        # require at least one ALT allele that is an actual variant
        if any(alt not in non_variant_alts for alt in alts.upper().split(",")):
          variant_sites.add((chrom, int(pos)))

    with open("TOTAL_VARIANTS", "w") as f:
      f.write(str(len(variant_sites)))
    CODE
  >>>
  output {
    Int total_variants = read_int("TOTAL_VARIANTS")
    String vcf_stats_docker = docker
  }
  runtime {
    docker: docker
    memory: memory + " GB"
    cpu: cpu
    disks:  "local-disk " + disk_size + " SSD"
    disk: disk_size + " GB" # TES
    preemptible: 0
    maxRetries: 3
  }
}
