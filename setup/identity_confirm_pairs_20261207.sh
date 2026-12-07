#!/bin/bash
# Set-up 3: confirm candidate same-person pairs from the raw TNhaplotyper2 VCFs.
# For each VCF, keep germline-like SNP calls (VAF >= 0.25, depth >= 50); for each pair,
# print the Jaccard similarity of the two SNP sets (shared / either).
# Usage: bash identity_confirm_pairs_20261207.sh <pairs.tsv> <masked_vcfs.tsv> <workdir>
#   pairs.tsv:       pair_type <tab> vcf_a <tab> vcf_b, with each VCF named <specimen>_<run>
#   masked_vcfs.tsv: project <tab> file-id <tab> vcf name (the 4 UMI-masked CGP projects)
# Run codes: 0734, 0786, 0797, 0811 = the four projects in run order.
set -euo pipefail
pairs=$1; vcfs=$2; work=$3
mkdir -p "$work"
declare -A RUN=([project-JFGyVy04q4YPkj39QvFF3BBj]=0734 [project-JFGyXP04J4q6PYkqFJZJZFY2]=0786
                [project-JFGyXv84pVZ8YZ55gpJ2J85B]=0797 [project-JFGyY9Q4v2gzkj39QvFF3FV8]=0811)
snps() {  # <specimen>_<run> -> $work/<specimen>_<run>.txt
  local key=$1 spec=${1%_*} run=${1#*_} proj fid name
  [[ -s $work/$key.txt ]] && return
  while IFS=$'\t' read -r proj fid name; do
    [[ ${RUN[$proj]} == "$run" && $name == *-"$spec"-* ]] || continue
    ~/claude/.venv/bin/dx cat "$proj:$fid" < /dev/null 2>/dev/null \
      | bcftools view -v snps -i 'FORMAT/AF[0:0]>=0.25 && FORMAT/DP[0]>=50' -Ou - \
      | bcftools query -f '%CHROM:%POS:%REF:%ALT\n' | sort -u > "$work/$key.txt"
  done < "$vcfs"
}
echo -e "pair_type\tvcf_a\tvcf_b\tshared_snps\tunion_snps\tjaccard"
tail -n +2 "$pairs" | while IFS=$'\t' read -r type a b; do
  snps "$a"; snps "$b"
  i=$(comm -12 "$work/$a.txt" "$work/$b.txt" | wc -l)
  u=$(sort -u "$work/$a.txt" "$work/$b.txt" | wc -l)
  awk -v t="$type" -v a="$a" -v b="$b" -v i="$i" -v u="$u" 'BEGIN { printf "%s\t%s\t%s\t%d\t%d\t%.3f\n", t, a, b, i, u, i / u }'
done
