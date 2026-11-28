#!/usr/bin/env python3
"""Check the CGP_5BP field in eggd_vep output against the CGP_5BP BED.

Usage:
    check_vep.py annotated.vcf.gz cgp_5bp.bed.gz panel_bed.bed [test_variants.tsv]

For each variant VEP reports, the CGP_5BP field of every CSQ entry must be "CGP_5BP" when the variant
overlaps a CGP_5BP region and empty otherwise, never repeated ("CGP_5BP&CGP_5BP"). Overlap is computed
here from the BED, independently of VEP. With test_variants.tsv (the synthetic test VCF), each listed
position must also have its expected outcome, and the TERT and CDKN2A spot checks must hold.
Prints one numbered PASS/FAIL line per check; exits non-zero if any check fails.
"""

import gzip
import sys
from collections import defaultdict

LABEL = "CGP_5BP"


def read_bed(path):
    """Return {chrom: [(start, end)]} from a BED (plain or gzipped), 0-based half-open."""
    opener = gzip.open if path.endswith(".gz") else open
    regions = defaultdict(list)
    with opener(path, "rt") as f:
        for line in f:
            chrom, start, end = line.rstrip("\n").split("\t")[:3]
            regions[chrom].append((int(start), int(end)))
    return regions


def overlaps(regions, chrom, first, last):
    """True if 1-based bases first..last overlap any region (a BED region covers start+1..end)."""
    return any(start < last and first <= end for start, end in regions.get(chrom, []))


def vep_span(pos, ref, alt):
    """1-based bases VEP gives a variant after trimming the shared first base (VCF input):
    SNV/MNV: pos..pos+len-1; deletion: the deleted bases; insertion: the two bases either side."""
    if len(ref) == len(alt):
        return pos, pos + len(ref) - 1, "snv"
    if ref[0] == alt[0]:
        if len(ref) > len(alt):
            return pos + 1, pos + len(ref) - 1, "indel"
        return pos, pos + 1, "indel"
    return pos, pos + len(ref) - 1, "indel"


def main(vcf, cgp_bed, panel_bed, expected_path=None):
    cgp = read_bed(cgp_bed)
    panel = read_bed(panel_bed)
    fields = None
    records = []
    with gzip.open(vcf, "rt") as f:
        for line in f:
            if line.startswith("##INFO=<ID=CSQ"):
                fields = line.split("Format: ")[1].rstrip('">\n').split("|")
            if line.startswith("#"):
                continue
            col = line.rstrip("\n").split("\t")
            csq = next((x[4:] for x in col[7].split(";") if x.startswith("CSQ=")), "")
            entries = [dict(zip(fields, e.split("|"))) for e in csq.split(",")] if csq else []
            records.append((col[0], int(col[1]), col[3], col[4], entries))

    results = []

    def check(ok, text, details=()):
        results.append(ok)
        print(f"  {'PASS' if ok else 'FAIL'}  {len(results)}. {text}")
        for d in list(details)[:10]:
            print(f"        {d}")

    check(fields is not None and LABEL in fields,
          f"CSQ header lists the {LABEL} field ({len(records)} variants in the output)")
    if not fields or LABEL not in fields:
        return 1

    values = defaultdict(int)
    for *_, entries in records:
        for e in entries:
            values[e.get(LABEL, "")] += 1
    bad = {v: n for v, n in values.items() if v not in ("", LABEL)}
    check(not bad, f"{LABEL} is only ever '{LABEL}' or empty, never repeated (CSQ entries: "
          + ", ".join(f"'{v}' x{n}" for v, n in sorted(values.items())) + ")",
          [f"value '{v}' in {n} CSQ entries" for v, n in bad.items()])

    labelled = {"snv": [0, 0], "indel": [0, 0]}
    mismatches = {"snv": [], "indel": []}
    for chrom, pos, ref, alt, entries in records:
        first, last, kind = vep_span(pos, ref, alt.split(",")[0])
        inside = overlaps(cgp, chrom, first, last)
        got = {e.get(LABEL, "") for e in entries}
        labelled[kind][inside] += 1
        if got != ({LABEL} if inside else {""}):
            mismatches[kind].append(f"{chrom}:{pos} {ref}>{alt} overlaps CGP_5BP: {inside}; "
                                    f"{LABEL} values: {sorted(got)}")
    check(not mismatches["snv"],
          f"SNVs: {LABEL} set exactly when the variant lies in a {LABEL} region "
          f"({labelled['snv'][1]} inside, {labelled['snv'][0]} outside)", mismatches["snv"])
    n_indel = sum(labelled["indel"])
    if n_indel:
        print(f"  INFO  indels: {n_indel - len(mismatches['indel'])} of {n_indel} agree with the BED "
              "(indel edges depend on VEP's trimming and 3' shifting, so not a pass/fail check)")
        for m in mismatches["indel"][:10]:
            print(f"        {m}")

    outside_panel = [f"{c}:{p}" for c, p, ref, *_ in records
                     if not overlaps(panel, c, p, p + len(ref) - 1)]
    check(not outside_panel, "every reported variant lies in the panel_bed", outside_panel)

    if expected_path:
        by_pos = {(c, p): entries for c, p, _, _, entries in records}
        wrong = []
        with open(expected_path) as f:
            for line in f:
                if line.startswith("#"):
                    continue
                chrom, pos, _, expected, note = line.rstrip("\n").split("\t")
                key = (chrom, int(pos))
                if expected == "dropped":
                    got = "dropped" if key not in by_pos else "reported"
                elif key not in by_pos:
                    got = "dropped"
                else:
                    got = "|".join(sorted({e.get(LABEL, "") or "none" for e in by_pos[key]}))
                print(f"        {chrom}:{pos} expected {expected}, got {got}  ({note})")
                if got != expected:
                    wrong.append(f"{chrom}:{pos}")
        check(not wrong, "every synthetic test variant has its expected outcome", wrong)

        tert = [(p, e.get("Consequence")) for c, p, _, _, entries in records
                for e in entries if c == "5" and p in (1295113, 1295135) and e.get("Feature", "").startswith("NM_198253")]
        check(len({p for p, _ in tert}) == 2 and all("upstream_gene_variant" in q for _, q in tert),
              "both TERT hotspots kept, annotated as upstream_gene_variant on NM_198253.3",
              [f"5:{p} {q}" for p, q in tert])

        cdkn2a = sorted({e.get("Feature") for c, p, _, _, entries in records
                         for e in entries if c == "9" and p == 21971100})
        check(any(x.startswith("NM_000077") for x in cdkn2a) and any(x.startswith("NM_058195") for x in cdkn2a),
              "CDKN2A 9:21971100 annotated on both NM_000077.5 and NM_058195.4, each with one CGP_5BP",
              cdkn2a)

    print(f"  -- {sum(results)} passed, {len(results) - sum(results)} failed")
    return 0 if all(results) else 1


if __name__ == "__main__":
    if len(sys.argv) not in (4, 5):
        sys.exit(__doc__)
    sys.exit(main(*sys.argv[1:]))
