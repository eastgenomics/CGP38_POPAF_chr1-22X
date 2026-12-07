#!/bin/bash
# Tests on the finished PopAF VCF (read-only; streams the file from DNAnexus).
# For every record: AN = number of samples; AC = number of samples with genotype 1;
# AF = AC/AN; every genotype is 0 or 1 (none missing); no CHROM/POS/REF/ALT appears twice.
# Usage: bash check_popaf_integrity_20261123.sh <project:file-vcf> <project:file-tbi>
set -euo pipefail
DX=~/claude/.venv/bin/dx
V=$($DX make_download_url "$1" --duration 6h 2>/dev/null)
n=$(bcftools query -l "$V" | wc -l)
echo "samples in header: $n"
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%AN\t%AC\t%AF\t[%GT]\n' "$V" | awk -F'\t' -v n="$n" '
  { rec++
    if ($5 != n) an_bad++
    g = $8; len = length(g); ones = gsub(/1/, "", g); zeros = gsub(/0/, "", g)
    if (len != n || ones + zeros != n) gt_bad++
    if ($6 != ones) ac_bad++
    d = $7 - $6 / $5; if (d < 0) d = -d; if (d > 1e-5) af_bad++
    if ($1 != chr || $2 != pos) { delete seen; chr = $1; pos = $2 }
    k = $3 ">" $4; if (k in seen) dup++; seen[k] = 1
    if ($6 > maxac) maxac = $6 }
  END {
    printf "records checked: %d\n", rec
    printf "records with AN != %d: %d\n", n, an_bad + 0
    printf "records with a genotype other than 0 or 1 (or wrong count): %d\n", gt_bad + 0
    printf "records with AC != number of samples with genotype 1: %d\n", ac_bad + 0
    printf "records with AF != AC/AN: %d\n", af_bad + 0
    printf "duplicate CHROM/POS/REF/ALT records: %d\n", dup + 0
    printf "highest AC: %d\n", maxac }'
