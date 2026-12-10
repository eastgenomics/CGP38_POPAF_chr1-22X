#!/bin/bash
# Build CGP38_POPAF_chr1-22X_261119.vcf.gz end to end on DNAnexus.
#
# Runs app-swiss-army-knife v5.2.1 with the 127 source VCFs, the sample list, the merge
# script and the GRCh38 genome; inside the job, merge_cgp_vcf_af_20261119.sh does every step
# (keep GT, split and left-align, haploid carrier genotypes, merge, chr1-22 and X, AN/AC/NS/AF,
# sort, AN check, provenance header, bgzip, tabix, md5).
#
# The job runs the merge script from DNAnexus (SCRIPT below). Before launching, this script
# stops unless that file is byte-identical (md5) to build/merge_cgp_vcf_af_20261119.sh in
# this git repository, so the job always runs the git-controlled version.
#
# Usage: bash build/build_cgp_popaf_20261207.sh <list.txt> <destination folder> <job name>
#   list.txt: local copy of cgp_popaf_files_to_merge_20261119.txt (file-JFzGFJ84bvGz6fv5ZBY418f7):
#             one line per source VCF: <vcf name> <tab> <project> <tab> <file-id>
# Prints the job ID. Needs dx (dxpy) logged in to DNAnexus.
set -euo pipefail
list=$1; dest=$2; name=$3
here=$(cd "$(dirname "$0")" && pwd)

SAK=app-JFZ0Kvj9F80zXJGfkFfQfg5J                                        # app-swiss-army-knife v5.2.1
TEST_PROJ=project-JFbb68j4bvGxY9g3P04f3Y8Y                              # 004_261104_CGP_pop_AF_GRCh38
GENOME=project-Fkb6Gkj433GVVvj73J7x8KbV:file-Gb757784XGyY3FPvkPQ74K9z  # 001_Reference GRCh38 GIABv3 noChr FASTA
LIST=file-JFzGFJ84bvGz6fv5ZBY418f7                                      # cgp_popaf_files_to_merge_20261119.txt (127 VCFs)
SCRIPT=file-JGFz3KQ4bvGz34F9k45K2vpz                                    # merge_cgp_vcf_af_20261119.sh (current git copy)
# The release build job-JFzGFgQ4bvGx6fqb913zgjYb ran file-JFzGFJj4bvGjZp8G67P030Pv, which differs
# from this copy only in its header comments.
OUT=CGP38_POPAF_chr1-22X_261119

git_md5=$(md5sum < "$here/merge_cgp_vcf_af_20261119.sh" | cut -d' ' -f1)
dx_md5=$(dx cat "$TEST_PROJ:$SCRIPT" 2>/dev/null | md5sum | cut -d' ' -f1)
list_md5=$(md5sum < "$list" | cut -d' ' -f1)
dxlist_md5=$(dx cat "$TEST_PROJ:$LIST" 2>/dev/null | md5sum | cut -d' ' -f1)
[[ $git_md5 == "$dx_md5" ]] || { echo "merge script on DNAnexus ($dx_md5) differs from git ($git_md5)" >&2; exit 1; }
[[ $list_md5 == "$dxlist_md5" ]] || { echo "local list ($list_md5) differs from $LIST ($dxlist_md5)" >&2; exit 1; }
echo "merge script md5 (git = DNAnexus): $git_md5" >&2

VCF_INPUTS=$(awk -F'\t' '{printf " -iin=%s:%s", $2, $3}' "$list")
dx run $SAK $VCF_INPUTS \
  -iin=$TEST_PROJ:$LIST -iin=$TEST_PROJ:$SCRIPT -iin=$GENOME \
  -icmd="bash merge_cgp_vcf_af_20261119.sh cgp_popaf_files_to_merge_20261119.txt GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18_noChr.fasta.gz $OUT $LIST $SCRIPT" \
  --instance-type mem1_ssd1_v2_x16 \
  --destination "$TEST_PROJ:$dest" \
  --name "$name" \
  --priority high --cost-limit 10 -y --brief
