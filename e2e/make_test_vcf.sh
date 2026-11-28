#!/usr/bin/env bash
# Write a small VCF of SNVs at the positions in test_variants.tsv, for the eggd_vep end-to-end test.
#
# Usage: make_test_vcf.sh test_variants.tsv genome.fasta.gz out.vcf
#
# REF comes from the reference (genome.fasta.gz needs its .fai and .gzi alongside). ALT is the value in
# the alt column, or the transition of REF when alt is '.'. Each record has GT and AD, as eggd_vep
# normalises with bcftools norm --keep-sum AD.

set -euo pipefail
[ $# -eq 3 ] || { sed -n '4p' "$0"; exit 2; }
variants=$1 fasta=$2 out=$3

{
  echo '##fileformat=VCFv4.2'
  grep -v '^#' "$variants" | cut -f1 | sort -u | while read -r c; do
    awk -F'\t' -v c="$c" '$1 == c {print "##contig=<ID=" $1 ",length=" $2 ">"}' "$fasta.fai"
  done
  echo '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'
  echo '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles">'
  printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTEST\n'
  grep -v '^#' "$variants" | sort -k1,1V -k2,2n | while IFS=$'\t' read -r c pos alt _; do
    ref=$(samtools faidx "$fasta" "$c:$pos-$pos" | sed -n '2p' | tr 'a-z' 'A-Z')
    if [ "$alt" = . ]; then
      case $ref in A) alt=G ;; G) alt=A ;; C) alt=T ;; T) alt=C ;; *) echo "no base at $c:$pos" >&2; exit 1 ;; esac
    fi
    [ "$alt" != "$ref" ] || { echo "ALT equals REF at $c:$pos" >&2; exit 1; }
    printf '%s\t%s\t%s:%s\t%s\t%s\t.\tPASS\t.\tGT:AD\t0/1:50,50\n' "$c" "$pos" "$c" "$pos" "$ref" "$alt"
  done
} > "$out"
