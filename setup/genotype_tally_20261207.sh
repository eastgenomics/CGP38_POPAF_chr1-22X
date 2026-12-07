#!/bin/bash
# Set-up 6: which genotypes does TNhaplotyper2 write? Streams one source VCF from DNAnexus
# and prints one row: <vcf name> then "<GT>=<calls>=<calls with any VAF >= 0.9>" for each GT seen.
# Usage: bash genotype_tally_20261207.sh <project> <file-id> <vcf name>
set -o pipefail
proj=$1; fid=$2; name=$3
~/claude/.venv/bin/dx cat "$proj:$fid" < /dev/null 2>/dev/null \
 | bcftools query -f '[%GT]\t[%AF]\n' - \
 | awk -F'\t' -v n="$name" '
   { c[$1]++; k = split($2, a, ","); for (i = 1; i <= k; i++) if (a[i] >= 0.9) { h[$1]++; break } }
   END { printf "%s", n; for (g in c) printf "\t%s=%d=%d", g, c[g], h[g] + 0; printf "\n" }'
