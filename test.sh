#!/usr/bin/env bash
# Verify the CGP_5BP custom annotation BED against the 5 bp panel BED it was built from.
#
# Usage:
#   test.sh panel_5bp_v1.0.1.bed cgp_5bp.bed.gz genome.fai
#   test.sh --selftest     # prove build.sh and these checks on a small fixture
#
# cgp_5bp.bed.gz.tbi must sit next to cgp_5bp.bed.gz.

set -uo pipefail
export LC_ALL=C
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT

LABEL=CGP_5BP

PASS=0; FAIL=0
report() {  # report <exit-status> <description>
  if [ "$1" -eq 0 ]; then echo "  PASS  $2"; PASS=$((PASS+1))
  else                    echo "  FAIL  $2"; FAIL=$((FAIL+1)); fi
}

# Print a check's diagnostic lines indented under it
indent() { sed 's/^/        /'; }

# Print the rows tabix returns for a region; stays silent on a region with no rows
query() { tabix "$1" "$2" 2>/dev/null; }

run_checks() {
  local panel=$1 gz=$2 fai=$3 d npanel nrows bp st
  d=$(mktemp -d -p "$WORK")
  PASS=0; FAIL=0

  # 1. VEP reads custom BEDs through tabix: the file must be BGZF-compressed with a matching index
  st=0
  bgzip -t "$gz" 2>&1 | indent; [ "${PIPESTATUS[0]}" -eq 0 ] || st=1
  [ -s "$gz.tbi" ] || { echo "no index $gz.tbi" | indent; st=1; }
  diff <(tabix -l "$gz" 2>&1) <(cut -f1 "$panel" | uniq) | indent; [ "${PIPESTATUS[0]}" -eq 0 ] || st=1
  report $st "1. BGZF-compressed, with a tabix index listing the panel's $(cut -f1 "$panel" | uniq | wc -l) chromosomes"

  zcat "$gz" > "$d/out.bed"
  nrows=$(wc -l < "$d/out.bed"); npanel=$(wc -l < "$panel")

  # 2. No header or comment lines; 4 columns; column 4, which VEP reports, is the label on every row
  awk -F'\t' -v label="$LABEL" '
    /^(#|track|browser)/ || NF != 4 || $4 != label {if (bad < 5) print "row " NR ": " $0; bad++}
    END {exit bad > 0}' "$d/out.bed" | indent
  report "${PIPESTATUS[0]}" "2. no header; every row is chrom, start, end, $LABEL ($nrows rows)"

  # 3. Sorted by chromosome then start (tabix needs each chromosome in one block, in start order),
  #    and within the genome index bounds
  sort -c -s -k1,1V -k2,2n -k3,3n "$d/out.bed" 2>&1 | indent; st=${PIPESTATUS[0]}
  awk -F'\t' 'NR==FNR {len[$1]=$2; next}
    !($1 in len) || !($2 >= 0 && $2 < $3 && $3 <= len[$1]) {if (bad < 5) print "row " FNR ": " $1 ":" $2 "-" $3; bad++}
    END {exit bad > 0}' "$fai" "$d/out.bed" | indent
  [ "${PIPESTATUS[0]}" -eq 0 ] || st=1
  report $st "3. sorted by chromosome, start; all intervals within chromosome bounds"

  # 4. No two rows overlap or touch, so VEP never reports the label twice for one variant
  awk -F'\t' '$1 == c && $2 <= e {if (bad < 5) print "row " NR " " $1 ":" $2 "-" $3 " overlaps or touches the row before"; bad++}
    {c = $1; e = $3} END {exit bad > 0}' "$d/out.bed" | indent
  report "${PIPESTATUS[0]}" "4. no overlapping or book-ended rows"

  # 5. Exactly the same bases as the panel BED: nothing in one file is missing from the other
  cut -f1-3 "$panel" | sort -k1,1 -k2,2n > "$d/panel.bed"
  cut -f1-3 "$d/out.bed" | sort -k1,1 -k2,2n > "$d/out3.bed"
  st=0
  bedtools subtract -a "$d/panel.bed" -b "$d/out3.bed" > "$d/missing.bed"
  bedtools subtract -a "$d/out3.bed" -b "$d/panel.bed" > "$d/extra.bed"
  head -5 "$d/missing.bed" | sed 's/^/panel bases missing: /' | indent
  head -5 "$d/extra.bed" | sed 's/^/bases not in the panel: /' | indent
  [ -s "$d/missing.bed" ] || [ -s "$d/extra.bed" ] && st=1
  bp=$(awk '{s += $3 - $2} END {print s+0}' "$d/out.bed")
  report $st "5. covers exactly the panel's bases ($bp bp)"

  # 6. Each panel row lies entirely inside one output row (a second tool on the same question as check 5)
  n=$(bedtools intersect -a "$d/panel.bed" -b "$d/out3.bed" -f 1.0 -u | wc -l)
  [ "$n" -eq "$npanel" ]
  report $? "6. every panel row fully inside one $LABEL row ($n of $npanel)"

  # 7. Spot checks through the index, the way VEP looks records up: both TERT promoter hotspots and a CDKN2A
  #    exon return one CGP_5BP row each; the gap between TERT exon 1 and the hotspots returns nothing
  st=0
  for r in 5:1295113-1295113 5:1295135-1295135 9:21971000-21971000; do
    got=$(query "$gz" "$r")
    echo "$r -> ${got:-nothing}" | tr '\t' ' ' | indent
    [ "$(printf '%s' "$got" | grep -c .)" -eq 1 ] && [ "$(printf '%s' "$got" | cut -f4)" = "$LABEL" ] || st=1
  done
  got=$(query "$gz" 5:1295050-1295100)
  echo "5:1295050-1295100 -> ${got:-nothing}" | tr '\t' ' ' | indent
  [ -z "$got" ] || st=1
  report $st "7. tabix returns $LABEL at the TERT hotspots and CDKN2A, and nothing between TERT exon 1 and the hotspots"

  echo "  -- $PASS passed, $FAIL failed"
  [ "$FAIL" -eq 0 ]
}

selftest() {
  local d=$WORK/fixture here ok=0
  here=$(cd "$(dirname "$0")" && pwd)
  mkdir -p "$d"
  printf '1\t1000\n5\t1300000\n9\t22000000\n' > "$d/genome.fai"
  # Panel rows: two overlapping exons (as for Select and Plus Clinical transcripts), a book-ended pair,
  # the TERT hotspots, and one CDKN2A exon
  printf '%s\n' \
    $'1\t100\t200\tNM_A' $'1\t150\t250\tNM_B' $'1\t300\t400\tNM_A' $'1\t400\t450\tNM_A' \
    $'5\t1294765\t1294994\tNM_198253.3' $'5\t1295111\t1295114\tNM_198253.3' $'5\t1295133\t1295136\tNM_198253.3' \
    $'9\t21970896\t21971213\tNM_000077.5' > "$d/panel.bed"
  # Hand-computed answer
  printf '%s\n' \
    $'1\t100\t250\tCGP_5BP' $'1\t300\t450\tCGP_5BP' \
    $'5\t1294765\t1294994\tCGP_5BP' $'5\t1295111\t1295114\tCGP_5BP' $'5\t1295133\t1295136\tCGP_5BP' \
    $'9\t21970896\t21971213\tCGP_5BP' > "$d/expected.bed"

  bash "$here/build.sh" "$d/panel.bed" "$d/out.bed.gz"

  echo "== A. build.sh output matches the hand-computed answer"
  if diff <(zcat "$d/out.bed.gz") "$d/expected.bed"; then echo "  PASS"; else echo "  FAIL"; ok=1; fi

  echo "== B. all checks pass on the correct output"
  run_checks "$d/panel.bed" "$d/out.bed.gz" "$d/genome.fai" || ok=1

  negative() {  # negative <label> <uncompressed bed> [plain]: index it (unless plain) and expect the checks to fail
    echo "== $1"
    if [ "${3:-}" = plain ]; then cp "$2" "$d/neg.bed.gz"; : > "$d/neg.bed.gz.tbi"
    else bgzip -c "$2" > "$d/neg.bed.gz"; tabix -f -p bed "$d/neg.bed.gz" 2>/dev/null || : > "$d/neg.bed.gz.tbi"; fi
    run_checks "$d/panel.bed" "$d/neg.bed.gz" "$d/genome.fai" \
      && { echo "  ERROR: not detected"; ok=1; } || echo "  -> detected, as it should be"
  }
  awk -F'\t' -v OFS='\t' '{print $1, $2, $3, "CGP_5BP"}' "$d/panel.bed" > "$d/unmerged.bed"
  negative "C. negative control: unmerged rows (a variant would get CGP_5BP&CGP_5BP) must be caught" "$d/unmerged.bed"
  grep -v 1295133 "$d/expected.bed" > "$d/missing.bed"
  negative "D. negative control: a missing region must be caught" "$d/missing.bed"
  sed '1s/CGP_5BP/CGP_500BP/' "$d/expected.bed" > "$d/label.bed"
  negative "E. negative control: a wrong label must be caught" "$d/label.bed"
  awk -F'\t' -v OFS='\t' 'NR == 1 {$3 += 10} {print}' "$d/expected.bed" > "$d/extra.bed"
  negative "F. negative control: bases outside the panel must be caught" "$d/extra.bed"
  cut -f1-3 "$d/expected.bed" > "$d/3col.bed"
  negative "G. negative control: no label column (VEP would report coordinates) must be caught" "$d/3col.bed"
  negative "H. negative control: an uncompressed, unindexed file must be caught" "$d/expected.bed" plain

  echo
  [ "$ok" -eq 0 ] && echo "SELF-TEST OK" || echo "SELF-TEST FAILED"
  return "$ok"
}

if [ "${1:-}" = "--selftest" ]; then selftest; exit $?; fi
if [ $# -lt 3 ]; then sed -n '2,8p' "$0"; exit 2; fi
for f in "$1" "$2" "$3"; do [ -r "$f" ] || { echo "cannot read $f" >&2; exit 2; }; done
echo "Checking $2 against $1"
run_checks "$1" "$2" "$3"
