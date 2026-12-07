#!/bin/bash
# test8 hand recount: how many of the 127 included source VCFs carry TP53 rs1042522
# (17:7676154 G>C)? Reads each VCF remotely with tabix (presigned URLs), no download.
# Usage: bash recount_tp53_20261119.sh cgp_popaf_files_to_merge_20261119.txt vcf_tbi_files_20261118.tsv
list=$1; tbis=$2
DX=~/claude/.venv/bin/dx
n=0; carriers=0
while IFS=$'\t' read -r name proj fid; do
  tbi=$(awk -F'\t' -v p="$proj" -v nm="$name.tbi" '$1==p && $3==nm {print $2}' "$tbis")
  v=$($DX make_download_url "$proj:$fid" --duration 1h < /dev/null 2>/dev/null)
  t=$($DX make_download_url "$proj:$tbi" --duration 1h < /dev/null 2>/dev/null)
  hit=$(bcftools view -H -r 17:7676154 "${v}##idx##${t}" 2>/dev/null | awk -F'\t' '$2==7676154 && $4=="G" && $5 ~ /(^|,)C(,|$)/' | wc -l)
  n=$((n + 1)); [[ $hit -gt 0 ]] && carriers=$((carriers + 1))
  echo -e "$name\t$hit"
done < "$list" > recount_tp53_per_sample_20261119.tsv
echo "source VCFs queried: $n; carrying 17:7676154 G>C: $carriers"
