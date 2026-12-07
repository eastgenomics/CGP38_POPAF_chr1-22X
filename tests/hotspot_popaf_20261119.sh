#!/bin/bash
# Report the CGP PopAF of every variant in two cancer hotspot lists.
# Round 2 (DI-4220): AN for unseen hotspots = number of samples (haploid
# carrier genotypes, AF = fraction of samples); intermediates in a mktemp folder.
# Adds HOMOPOLYMER: longest single-base run in the reference within 10 bp of POS.
#
# For each hotspot list:
#   1. Rename chr1 -> 1 (HMF list uses chr prefix; PopAF VCF does not).
#   2. Split multiallelics, left-align against the genome, drop exact
#      duplicate records (TSO500 list has one row per transcript).
#   3. Annotate with AF/AC/AN from the PopAF VCF, matching CHROM, POS,
#      REF and ALT exactly.
#   4. Write a table sorted by AF (highest first) and a summary.
#
# Runs in app-swiss-army-knife; inputs are already in the working directory.
#
# Usage:
#   bash hotspot_popaf_20261119.sh <popaf.vcf.gz> <genome.fasta.gz> \
#       <hmf_hotspots.vcf.gz> <tso500_hotspots.vcf.gz> <date>
set -exo pipefail

popaf=$1
genome_gz=$2
hmf=$3
tso=$4
date=$5

bcftools --version | head -n 2
# Intermediates go in a new directory outside the job working directory.
work=$(mktemp -d "${WORK_PARENT:-/tmp}/hotspot_work_XXXXXX")
gzip -dc "$genome_gz" > $work/genome.fa
samtools faidx $work/genome.fa
[[ -f "${popaf}.tbi" ]] || tabix -p vcf "$popaf"

n_samples=$(bcftools query -l "$popaf" | wc -l)
echo "PopAF samples: $n_samples"

# chr1..chr22,chrX,chrY,chrM -> 1..22,X,Y,MT
for c in {1..22} X Y; do echo -e "chr${c}\t${c}"; done > $work/chr_rename.txt
echo -e "chrM\tMT" >> $work/chr_rename.txt

summarise() {
    # $1 list label, $2 hotspot VCF, $3 query format for gene/protein
    local label=$1 vcf=$2 fmt=$3
    local prepared="$work/${label}_prepared.vcf.gz"
    local table="hotspot_popaf_${label}_${date}.tsv"

    bcftools annotate --rename-chrs $work/chr_rename.txt -Ou "$vcf" \
        | bcftools view -t "$(echo {1..22} X | tr ' ' ',')" -Ou \
        | bcftools norm -m -any -f $work/genome.fa -Ou \
        | bcftools norm -d exact -Ou \
        | bcftools sort -T $work/ -Oz -o "$prepared"
    bcftools index "$prepared"

    bcftools annotate -a "$popaf" --pair-logic exact \
        -c INFO/POPAF_AF:=INFO/AF,INFO/POPAF_AC:=INFO/AC,INFO/POPAF_AN:=INFO/AN \
        "$prepared" -Ou \
        | bcftools query -f "%CHROM\t%POS\t%REF\t%ALT\t${fmt}\t%POPAF_AC\t%POPAF_AN\t%POPAF_AF\n" \
        | awk -F'\t' -v OFS='\t' -v an="$n_samples" \
            '{ if ($9 == ".") { $7 = 0; $8 = an; $9 = 0 } print }' \
        | sort -t $'\t' -k9,9gr -k1,1V -k2,2n \
        | sed "1i CHROM\tPOS\tREF\tALT\tGENE\tPROTEIN\tCGP_AC\tCGP_AN\tCGP_AF" \
        > "$table"

    # HOMOPOLYMER: longest single-base run in the reference from POS-10 to
    # POS+len(REF)+10, for hotspots seen in >= 1 sample ("." otherwise)
    {
        head -n 1 "$table" | sed 's/$/\tHOMOPOLYMER/'
        tail -n +2 "$table" | while IFS=$'\t' read -r c p r a g pr ac an af; do
            h=.
            if [[ $ac -gt 0 ]]; then
                h=$(samtools faidx "$work/genome.fa" "$c:$((p - 10))-$((p + ${#r} + 10))" \
                    | tail -n +2 | tr -d '\n' | tr 'acgtn' 'ACGTN' \
                    | grep -o -E 'A+|C+|G+|T+' | awk '{ if (length > m) m = length } END { print m + 0 }')
            fi
            printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$c" "$p" "$r" "$a" "$g" "$pr" "$ac" "$an" "$af" "$h"
        done
    } > "$work/${label}_table_hp.tsv"
    cp "$work/${label}_table_hp.tsv" "$table"

    # Unique variants (a variant can appear more than once with different
    # gene/protein labels; count it once)
    awk -F'\t' 'NR > 1 && !seen[$1":"$2":"$3":"$4]++' "$table" > "$work/${label}_unique.tsv"
    {
        echo "== ${label}"
        echo "Hotspot variants (unique CHROM/POS/REF/ALT, chr1-22,X): $(wc -l < "$work/${label}_unique.tsv")"
        echo "Seen in >=1 CGP sample: $(awk -F'\t' '$7 > 0' "$work/${label}_unique.tsv" | wc -l)"
        echo "AF > 0.01: $(awk -F'\t' '$9 > 0.01' "$work/${label}_unique.tsv" | wc -l)"
        echo "AF > 0.05: $(awk -F'\t' '$9 > 0.05' "$work/${label}_unique.tsv" | wc -l)"
        echo "AF > 0.10: $(awk -F'\t' '$9 > 0.10' "$work/${label}_unique.tsv" | wc -l)"
        echo "Top 15 by CGP_AF:"
        head -n 16 "$table" | column -t -s $'\t'
        echo
    } | tee -a "hotspot_popaf_summary_${date}.txt"
}

summarise hmf "$hmf" '%INFO/input\t.'
summarise tso500 "$tso" '%INFO/GENE\t%INFO/HGVSP'

