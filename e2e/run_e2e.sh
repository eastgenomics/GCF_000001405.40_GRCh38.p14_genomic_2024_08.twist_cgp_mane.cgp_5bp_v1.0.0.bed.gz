#!/usr/bin/env bash
# End-to-end test of CGP_5BP as an eggd_vep custom annotation, with the 500 bp BED v1.0.1 as panel_bed.
#
# 1. SAK job: build the synthetic test VCF (make_test_vcf.sh, test_variants.tsv)
# 2. eggd_vep v1.3.0 on the synthetic VCF and on the 26005Q0047 VCF used for the v1.0.0 panel BED test,
#    with the test config (make_test_config.py: atlas_vep_config_v1.2.0 + the CGP_5BP entry)
# 3. SAK job: check_vep.py on both outputs
# 4. Save the --custom argument eggd_vep passed to VEP, from each job log
#
# Usage: bash e2e/run_e2e.sh    (run from the repo root, logged in to DNAnexus). Writes results/e2e/.

set -euo pipefail
cd "$(dirname "$0")/.."

PROJ=project-JG3GG884YjyzxQFFf00YB8by        # 004_261125_GCF_000001405.40_GRCh38.p14_genomic_2024_08_atlas_panel_beds
FOLDER=/cgp_5bp_v1.0.0/e2e
SAK=app-swiss-army-knife/5.2.1
VEP=app-GYzKjV84Xzp1GxVYpv2x411b             # eggd_vep v1.3.0

CGP=GCF_000001405.40_GRCh38.p14_genomic_2024_08.twist_cgp_mane.cgp_5bp_v1.0.0.bed.gz
CGP_ID=file-JG5KGy04KZy2f18x6bjpk6f4
CGP_TBI_ID=file-JG5KGy04KZyPbv1933q2gQj2
PANEL=GCF_000001405.40_GRCh38.p14_genomic_2024_08.twist_cgp_mane.exons_500bp_v1.0.1.bed
PANEL_ID=$PROJ:file-JG5K99Q4G7bzz2P7v2BFy8qZ
CONFIG_V120=project-Fkb6Gkj433GVVvj73J7x8KbV:file-JFkQbgj49xV46gv0K1YPB993   # atlas_vep_config_v1.2.0.json
REAL_VCF=project-JFGyY9Q4v2gzkj39QvFF3FV8:file-JFJ4f004VzB1BYpgv7zBbZG3      # 26005Q0047 normalised VCF
FASTA_IDS="project-Fkb6Gkj433GVVvj73J7x8KbV:file-Gb757784XGyY3FPvkPQ74K9z project-Fkb6Gkj433GVVvj73J7x8KbV:file-Gb7578Q4XGyQ8xfvyxJkBgx7 project-Fkb6Gkj433GVVvj73J7x8KbV:file-Gb757984XGyQvyqQy20b6fP2"
FASTA=GRCh38_GIABv3_no_alt_analysis_set_maskedGRC_decoys_MAP2K3_KMT2C_KCNJ18_noChr.fasta.gz
OUT=results/e2e
mkdir -p "$OUT"

# Test config, kept in the repo
dx download "$CONFIG_V120" -o "$OUT/atlas_vep_config_v1.2.0.json" -f --no-progress
python3 e2e/make_test_config.py "$OUT/atlas_vep_config_v1.2.0.json" "$CGP_ID" "$CGP_TBI_ID" e2e/atlas_vep_config_v1.2.0_cgp_5bp_test.json
rm "$OUT/atlas_vep_config_v1.2.0.json"

up() { dx upload "$@" --path "$PROJ:$FOLDER/inputs/" --parents --brief; }
ins() { for f in "$@"; do printf -- '-iin=%s\n' "$f"; done; }

# 1. Synthetic VCF
read -r make_vcf variants <<< "$(up e2e/make_test_vcf.sh e2e/test_variants.tsv | tr '\n' ' ')"
mapfile -t args < <(ins "$make_vcf" "$variants" $FASTA_IDS)
vcf_job=$(dx run $SAK "${args[@]}" \
  -icmd="bash make_test_vcf.sh test_variants.tsv $FASTA cgp_5bp_test.vcf && bgzip cgp_5bp_test.vcf" \
  --destination "$PROJ:$FOLDER/test_vcf/" --instance-type mem1_ssd1_v2_x2 \
  --name "make CGP_5BP test VCF" --cost-limit 2 -y --brief)
echo "test VCF job: $vcf_job"
dx wait "$vcf_job"
test_vcf=$(dx describe "$vcf_job" --json | python3 -c 'import sys,json; print(json.load(sys.stdin)["output"]["out"][0]["$dnanexus_link"])')

# 2. eggd_vep, test config, 500 bp panel_bed
config=$(up e2e/atlas_vep_config_v1.2.0_cgp_5bp_test.json)
declare -A vep_jobs
for name in synthetic 26005Q0047; do
  vcf=$test_vcf; [ "$name" = 26005Q0047 ] && vcf=$REAL_VCF
  vep_jobs[$name]=$(dx run $VEP -ivcf="$vcf" -iconfig_file="$config" -ipanel_bed="$PANEL_ID" \
    --destination "$PROJ:$FOLDER/vep_$name/" --name "eggd_vep_v1.3.0_cgp_5bp_$name" \
    --priority high --cost-limit 5 -y --brief)
  echo "eggd_vep $name: ${vep_jobs[$name]}"
done
dx wait "${vep_jobs[@]}"

# 3. Check both outputs
check=$(up e2e/check_vep.py)
outs=()
for name in synthetic 26005Q0047; do
  outs+=("$(dx describe "${vep_jobs[$name]}" --json | python3 -c 'import sys,json; print(json.load(sys.stdin)["output"]["annotated_vcf"]["$dnanexus_link"])')")
done
mapfile -t args < <(ins "$check" "$variants" "$PROJ:$CGP_ID" "$PROJ:$CGP_TBI_ID" "$PANEL_ID" "${outs[@]}")
synthetic_vcf=$(dx describe "${outs[0]}" --json | python3 -c 'import sys,json; print(json.load(sys.stdin)["name"])')
real_vcf=$(dx describe "${outs[1]}" --json | python3 -c 'import sys,json; print(json.load(sys.stdin)["name"])')
# No pipefail: the results upload even when a check fails, and the FAIL lines show it
check_job=$(dx run $SAK "${args[@]}" -icmd="{ echo '## synthetic test VCF (${vep_jobs[synthetic]})'; python3 check_vep.py $synthetic_vcf $CGP $PANEL test_variants.tsv; } | tee cgp_5bp_vep_check_synthetic.txt
{ echo '## 26005Q0047 (${vep_jobs[26005Q0047]})'; python3 check_vep.py $real_vcf $CGP $PANEL; } | tee cgp_5bp_vep_check_26005Q0047.txt" \
  --destination "$PROJ:$FOLDER/check/" --instance-type mem1_ssd1_v2_x2 \
  --name "check CGP_5BP in eggd_vep output" --cost-limit 2 -y --brief)
echo "check job: $check_job"
dx wait "$check_job" || true
for f in $(dx describe "$check_job" --json | python3 -c 'import sys,json; [print(o["$dnanexus_link"]) for o in json.load(sys.stdin).get("output", {}).get("out", [])]'); do
  dx download "$PROJ:$f" -o "$OUT/" -f --no-progress
done

# 4. The --custom argument each eggd_vep job passed to VEP
for name in synthetic 26005Q0047; do
  dx watch "${vep_jobs[$name]}" --no-follow -q 2>/dev/null | grep -o -- "--custom /data/$CGP,[^ ]*" | sort -u \
    | sed "s|^|${vep_jobs[$name]} $name: |"
done | tee "$OUT/cgp_5bp_vep_custom_argument.txt"

printf 'test VCF job\t%s\neggd_vep synthetic\t%s\neggd_vep 26005Q0047\t%s\ncheck job\t%s\n' \
  "$vcf_job" "${vep_jobs[synthetic]}" "${vep_jobs[26005Q0047]}" "$check_job" | tee "$OUT/jobs.tsv"
