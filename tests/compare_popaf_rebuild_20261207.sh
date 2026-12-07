#!/bin/bash
# Test 7: does a fresh end-to-end build reproduce the released PopAF VCF?
#
# The header of each build records when and where it ran (bcftools command lines with dates
# and the job's temporary work directory, and the build job ID), so the two files cannot be
# byte-identical as a whole. This script shows that, then checks the parts that carry data:
#   1. md5 of each whole .vcf.gz (expected to differ: header only)
#   2. md5 of the records: every line after the header, decompressed (expected identical)
#   3. the header lines that differ, cut to 150 characters (expected: dates, paths, job ID)
# Usage: bash compare_popaf_rebuild_20261207.sh <released.vcf.gz> <rebuilt.vcf.gz>
set -euo pipefail
a=$1; b=$2
echo "== 1. whole files"
md5sum "$a" "$b"
echo "== 2. records (every line after the header)"
ra=$(bgzip -dc "$a" | grep -v '^#' | md5sum | cut -d' ' -f1)
rb=$(bgzip -dc "$b" | grep -v '^#' | md5sum | cut -d' ' -f1)
na=$(bcftools index -n "$a"); nb=$(bcftools index -n "$b")
echo "$ra  $na records  $a"
echo "$rb  $nb records  $b"
[[ $ra == "$rb" ]] && echo "records: byte-identical" || echo "records: DIFFER"
echo "== 3. header lines that differ (< released, > rebuilt)"
diff <(bgzip -dc "$a" | grep '^#') <(bgzip -dc "$b" | grep '^#') | cut -c1-150 || true
