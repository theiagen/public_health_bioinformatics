version 1.0

task vcf_stats {
  input {
    File vcf # variants called against a reference (uncompressed, bgzipped, or gzipped)
    Int disk_size = 10
    Int memory = 2
    Int cpu = 1
    String docker = "us-docker.pkg.dev/general-theiagen/theiagen/pysam:1.23.2"
  }
  command <<<
    # fail hard
    set -euo pipefail

    python3 <<'CODE'
    import gzip
    import os
    import shutil

    import pysam

    vcf_path = "~{vcf}"

    # htslib reads uncompressed and BGZF-compressed (bgzip) VCFs, but not plain gzip, so detect
    # the compression from the file header rather than the extension. A gzip stream is BGZF when
    # its header carries htslib's extra field: FLG.FEXTRA set, XLEN of 6, and a "BC" subfield of
    # length 2
    with open(vcf_path, "rb") as f:
      header = f.read(16)
    is_gzip = header[:3] == b"\x1f\x8b\x08"
    is_bgzf = is_gzip and len(header) == 16 and bool(header[3] & 4) and header[10:16] == b"\x06\x00BC\x02\x00"
    if is_gzip and not is_bgzf:
      print("DEBUG: VCF is gzip-compressed but not BGZF; decompressing for htslib")
      with gzip.open(vcf_path, "rb") as compressed, open("decompressed.vcf", "wb") as decompressed:
        shutil.copyfileobj(compressed, decompressed)
      vcf_path = "decompressed.vcf"

    # ALT placeholders that do not represent a variant: missing ("."), spanning deletion ("*"),
    # and gVCF reference blocks ("<*>", "<NON_REF>")
    non_variant_alts = {".", "*", "<*>", "<NON_REF>"}

    # mirror Snippy's VariantTotal, which counts each record of its filtered VCF once regardless
    # of variant type (SNP, MNP, indel, complex); records are keyed by (contig, position) so a
    # site counts once even when its alleles are split across records (e.g. iVar writes one
    # record per ALT allele)
    variant_sites = set()
    # an empty file has no header for htslib to parse, and no variants
    if os.path.getsize(vcf_path):
      with pysam.VariantFile(vcf_path) as vcf:
        for record in vcf:
          # skip records that did not pass filtering (FILTER of PASS, or unfiltered "." parsed as no filters)
          if list(record.filter.keys()) not in ([], ["PASS"]):
            continue
          # require at least one ALT allele that is an actual variant (an ALT of "." is parsed as None)
          if any(alt.upper() not in non_variant_alts for alt in (record.alts or ())):
            variant_sites.add((record.chrom, record.pos))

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
