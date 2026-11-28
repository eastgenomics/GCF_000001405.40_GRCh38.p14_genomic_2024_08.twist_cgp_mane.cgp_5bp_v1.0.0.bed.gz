#!/usr/bin/env bash
# Build the CGP_5BP custom annotation BED for eggd_vep from the 4-column 5 bp panel BED.
#
# Usage: build.sh panel_5bp_v1.0.1.bed out.bed.gz
#
# Writes out.bed.gz (bgzip) and out.bed.gz.tbi (tabix). Each row is chrom, start, end, CGP_5BP.
# VEP reports column 4 of every BED record that overlaps a variant, joining repeats with '&', so
# overlapping and book-ended panel rows (e.g. exons shared by MANE Select and Plus Clinical transcripts)
# are merged first: each variant in the regions then gets exactly one CGP_5BP.

set -euo pipefail
export LC_ALL=C
[ $# -eq 2 ] || { sed -n '4p' "$0"; exit 2; }

cut -f1-3 "$1" \
  | sort -k1,1V -k2,2n -k3,3n \
  | bedtools merge -i - \
  | awk -F'\t' -v OFS='\t' '{print $1, $2, $3, "CGP_5BP"}' \
  | bgzip -c > "$2"
tabix -p bed "$2"
