#!/bin/bash
# Per-VCF record counts for test2 (outlier check), test4/5 (BED, call filter) and test7 (chrY).
# Args: <project> <file-id> <vcf name> <bed>. Prints one tab-separated row.
set -o pipefail
proj=$1; fid=$2; name=$3; bed=$4
~/claude/.venv/bin/dx cat "$proj:$fid" < /dev/null 2>/dev/null \
 | bcftools query -f '%CHROM\t%POS\t%FILTER\t[%DP]\t[%AF]\n' - \
 | awk -v n="$proj\t$fid\t$name" -v bed="$bed" -F'\t' '
   BEGIN{while((getline l < bed)>0){split(l,b,"\t"); k=b[1]; nb[k]++; s[k,nb[k]]=b[2]; e[k,nb[k]]=b[3]}}
   function inbed(c,p,  lo,hi,m){lo=1;hi=nb[c];while(lo<=hi){m=int((lo+hi)/2); if(p<=s[c,m]) hi=m-1; else if(p>e[c,m]) lo=m+1; else return 1} return 0}
   {tot++; if($1=="Y") y++; split($5,a,","); pass=($3=="PASS");
    if(inbed($1,$2)){t++; if(pass) tp++; if($4>=99 && a[1]>=0.05) tf++; if($4>=99 && a[1]>=0.05 && pass) tfp++; if($1=="Y") ty++}}
   END{printf "%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\n", n, tot, y+0, t+0, tp+0, tf+0, tfp+0, ty+0}'
