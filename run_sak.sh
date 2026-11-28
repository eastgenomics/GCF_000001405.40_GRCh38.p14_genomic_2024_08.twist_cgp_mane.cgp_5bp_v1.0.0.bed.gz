#!/usr/bin/env bash
# Upload this repo's scripts to DNAnexus and run them in one app-swiss-army-knife job:
# self-test, build, then the tests on the built file. The job uploads the .bed.gz, its .tbi,
# the test results and checksums.
#
# Usage: bash run_sak.sh    (run from the repo root, logged in to DNAnexus)

set -euo pipefail
cd "$(dirname "$0")"

PROJ=project-JG3GG884YjyzxQFFf00YB8by        # 004_261125_GCF_000001405.40_GRCh38.p14_genomic_2024_08_atlas_panel_beds
FOLDER=/cgp_5bp_v1.0.0
OUT=GCF_000001405.40_GRCh38.p14_genomic_2024_08.twist_cgp_mane.cgp_5bp_v1.0.0.bed.gz

# Inputs
PANEL=GCF_000001405.40_GRCh38.p14_genomic_2024_08.twist_cgp_mane.exons_5bp_v1.0.1.bed
PANEL_ID=project-JG3GG884YjyzxQFFf00YB8by:file-JG5K8KQ4Q5JkYj5XK2555gY5
FAI=GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18_noChr.fasta.gz.fai
FAI_ID=project-Fkb6Gkj433GVVvj73J7x8KbV:file-Gb7578Q4XGyQ8xfvyxJkBgx7

scripts=$(dx upload build.sh test.sh --path "$PROJ:$FOLDER/scripts/" --parents --brief)

ins=()
for f in $scripts $PANEL_ID $FAI_ID; do ins+=(-iin="$f"); done

cmd="set -o pipefail
bash test.sh --selftest > ${OUT%.bed.gz}.selftest.txt
bash build.sh $PANEL $OUT
{ bedtools --version; tabix --version | head -1
  bash test.sh $PANEL $OUT $FAI
} | tee ${OUT%.bed.gz}.tests.txt
{ sha256sum $OUT $OUT.tbi; zcat $OUT | sha256sum | sed 's|-\$|$OUT (decompressed)|'; } > ${OUT%.bed.gz}.sha256"

dx run app-swiss-army-knife/5.2.1 "${ins[@]}" -icmd="$cmd" \
  --destination "$PROJ:$FOLDER/results/" \
  --instance-type mem1_ssd1_v2_x2 \
  --name "build and test $OUT" \
  --cost-limit 2 -y --brief
