#!/bin/bash
# Round 2 (DI-4220): merge CGP TNhaplotyper2 VCFs into one population allele
# frequency VCF where AF = fraction of samples carrying the allele.
#
# Same as round 1 (../merge_cgp_vcf_af_20261104.sh) except:
#   - Every genotype is set to haploid "1" (round 1: diploid 0/1). With
#     --missing-to-ref, samples without the call get "0", so AN = number of
#     samples and AF = carriers / samples (0.2 = 20% of samples). TNhaplotyper2
#     never writes homozygous calls (checked across 186.8M calls), so no
#     zygosity information is lost.
#   - Tags: AN, AC, NS, AF only (MAF, AC_Hom and AC_Het mean nothing for
#     haploid carrier genotypes).
#   - The job stops if any record has AN != number of samples.
# Unchanged: every call is kept (no region restriction, no call filter, as in
# the rare disease TWE38 build); FILTER/INFO and FORMAT except GT are stripped;
# output is chr1-22 and X.
#
# Usage:
#   bash merge_cgp_vcf_af_20261119.sh <files_to_merge.txt> <genome.fasta.gz> \
#       <output_prefix> <files_to_merge_file_id> <script_file_id>
set -exo pipefail

list=$1
genome_gz=$2
out=$3
list_id=$4
script_id=$5
vcf_glob="*_markdup_recalibrated_tnhaplotyper2.vcf.gz"
nproc=$(nproc)
# Intermediates go in a new directory outside the job's working directory,
# so swiss-army-knife uploads only the outputs and nothing has to be deleted.
work=$(mktemp -d "${WORK_PARENT:-/tmp}/cgp_popaf_work_XXXXXX")  # WORK_PARENT only for local tests
echo "Intermediate files: $work"

bcftools --version | head -n 2
bcftools plugin -l | grep -w fill-tags

# 1. Check the VCFs given to the job are exactly those in the list
cut -f 1 "$list" | sort > "$work/list_names.txt"
ls $vcf_glob | sort > "$work/input_names.txt"
diff "$work/list_names.txt" "$work/input_names.txt"
echo "VCFs in list and in job inputs: $(wc -l < "$work/input_names.txt")"

mkdir -p "$work/norm"

# 2. Reference genome
gzip -dc "$genome_gz" > "$work/genome.fa"
samtools faidx "$work/genome.fa"

# 3. Per sample: keep GT only, split multiallelics, left-align,
#    set every genotype to haploid 1, index
export work
ls $vcf_glob | xargs -P "$nproc" -I {} sh -c \
    'bcftools annotate -x FILTER,INFO,^FORMAT/GT -Ou "{}" \
     | bcftools norm -m -any -f "$work/genome.fa" -Ou \
     | bcftools +setGT -Oz -o "$work/norm/{}" -- -t a -n c:1 \
     && bcftools index "$work/norm/{}"'
echo "Genotypes after per-sample processing (all samples):"
for v in "$work"/norm/$vcf_glob; do bcftools query -f '[%GT]\n' "$v"; done \
    | awk '{c[$1]++} END {for (g in c) print c[g], g}'

# 4. Merge, absent calls set to ref (0); normalise again; keep chr1-22,X
chroms=$(echo {1..22} X | tr ' ' ',')
bcftools merge -m none --missing-to-ref --threads "$nproc" -Ou "$work"/norm/$vcf_glob \
    | bcftools norm -m -any -f "$work/genome.fa" -Ou \
    | bcftools view -t "$chroms" -Ou \
    | bcftools +fill-tags -Ou -- -t AN,AC,NS,AF \
    | bcftools sort -T "$work/" -Oz -o "$work/merged_tagged.vcf.gz"

# 5. AN must equal the number of samples on every record
n_samples=$(bcftools query -l "$work/merged_tagged.vcf.gz" | wc -l)
echo "AN values (count, AN):"
bcftools query -f '%AN\n' "$work/merged_tagged.vcf.gz" | sort | uniq -c | tee "$work/an_values.txt"
if [[ $(wc -l < "$work/an_values.txt") -ne 1 ]] || [[ $(awk '{print $2}' "$work/an_values.txt") -ne $n_samples ]]; then
    echo "ERROR: AN is not ${n_samples} on every record"; exit 1
fi

# 6. Provenance header line, then write the final VCF and index
echo "##CGP_POPAF_source=<files_to_merge=${list_id},script=${script_id},n_samples=${n_samples},genotypes=haploid carrier (AF = fraction of samples),job=${DX_JOB_ID}>" \
    > "$work/header.txt"
bcftools annotate -h "$work/header.txt" -Oz -o "${out}.vcf.gz" "$work/merged_tagged.vcf.gz"
tabix -p vcf "${out}.vcf.gz"

# 7. Sanity checks (written to the job log)
echo "Samples: $(bcftools query -l "${out}.vcf.gz" | wc -l)"
echo "Records: $(bcftools index -n "${out}.vcf.gz" 2>/dev/null || bcftools view -H "${out}.vcf.gz" | wc -l)"
echo "Duplicate CHROM/POS/REF/ALT records:"
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' "${out}.vcf.gz" | sort | uniq -d | wc -l
echo "Records per chromosome:"
bcftools query -f '%CHROM\n' "${out}.vcf.gz" | uniq -c
echo "Highest AF:"
bcftools query -f '%AF\n' "${out}.vcf.gz" | sort -g | tail -n 1
md5sum "${out}.vcf.gz" | tee "${out}.vcf.gz.md5"

