#!/usr/bin/env bash

#Make genome size file
cut -f1,2 data/resources/GCA_000001405.15_GRCh38_no_alt_plus_hs38d1_analysis_set.fna.fai > data/resources/chromSizes.txt

awk 'OFS="\t" {print $1, "0", $2}' data/resources/chromSizes.txt | sort -k1,1 -k2,2n > data/resources/chromSizes.bed

#get genes, sort and keep only the contigs in the fasta file
cat data/resources/GCA_000001405.15_GRCh38_full_analysis_set.refseq_annotation.gff | awk '$1 ~ /^#/ {print $0;next} {print $0 | "sort -k1,1 -k4,4n -k5,5n"}' > data/resources/in_sorted.gff

#get intergenic by extracting positions in the fasta file but not in the gff file
bedtools complement -i data/resources/in_sorted.gff -g data/resources/chromSizes.txt > data/resources/intergenic_sorted.bed

#extract only intervals marked as exonic from the gff for exons
awk 'BEGIN{OFS="\t"}
     $1 !~ /^#/ && $3=="exon"{
       gene=".";
       if (match($9,/gene=([^;]+)/,m)) gene=m[1];
       print $1, $4-1, $5, gene
     }' data/resources/in_sorted.gff \
| sort -k1,1 -k2,2n > data/resources/exon_sorted.bed

awk -v EX="/dev/fd/3" '
BEGIN{
  OFS="\t";
  if ((getline line < EX)>0){ split(line,a,"\t"); ex_g=a[1]; ex_chr=a[2]; ex_s=a[3]+0; ex_e=a[4]+0 } else ex_g="";
}
{
  chr=$1; gs=$2+0; ge=$3+0; g=$4;
  n=0;
  while (ex_g==g){
    e_chr[n]=ex_chr; e_s[n]=ex_s; e_e[n]=ex_e; n++;
    if ((getline line < EX)>0){ split(line,a,"\t"); ex_g=a[1]; ex_chr=a[2]; ex_s=a[3]+0; ex_e=a[4]+0 } else { ex_g=""; break }
  }
  m=0;
  if(n>0){
    ms=e_s[0]; me=e_e[0];
    for(i=1;i<n;i++){ if(e_s[i]<=me){ if(e_e[i]>me) me=e_e[i] } else { ms_arr[m]=ms; me_arr[m]=me; m++; ms=e_s[i]; me=e[i] } }
    ms_arr[m]=ms; me_arr[m]=me; m++;
  }
  prev=gs;
  for(i=0;i<m;i++){ s=ms_arr[i]; e=me_arr[i]; if(e<=gs)continue; if(s>=ge)break; if(s>prev) print chr,prev,s,g; if(e>prev) prev=e }
  if(prev<ge) print chr,prev,ge,g;
}' \
  <(awk 'BEGIN{OFS="\t"} $0!~/^#/ && $3=="gene"{gn="."; if(match($9,/Name=([^;]+)/,m))gn=m[1]; else if(match($9,/gene=([^;]+)/,m))gn=m[1]; print $1,$4-1,$5,gn}' data/resources/in_sorted.gff  | sort -k4,4 -k1,1 -k2,2n) \
  3< <(awk 'BEGIN{OFS="\t"} {print $4,$1,$2,$3}' data/resources/exon_sorted.bed | sort -k1,1 -k2,2 -k3,3n) \
> data/resources/intron_sorted.bed

