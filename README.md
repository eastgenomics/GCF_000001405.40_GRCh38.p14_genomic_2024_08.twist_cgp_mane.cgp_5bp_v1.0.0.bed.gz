# GCF_000001405.40_GRCh38.p14_genomic_2024_08.twist_cgp_mane.cgp_5bp_v1.0.0.bed.gz

Code to build and test the CGP_5BP custom annotation BED for eggd_vep, and the results of the DNAnexus
jobs that ran it.

- Jira: [DI-4391](https://cuhbioinformatics.atlassian.net/browse/DI-4391) (epic DI-3197, Atlas solid cancer pipeline)
- Confluence: [controlled file page](https://cuhbioinformatics.atlassian.net/wiki/spaces/DV/pages/4887708055)

## What the file is

The regions of the Twist CGP 5 bp panel BED v1.0.1 (coding exons ±5 bp of the MANE v1.4 Select and Plus
Clinical transcripts of the 560 Twist CGP genes, TERC, MALAT1 and the two TERT promoter hotspots), merged,
with `CGP_5BP` in column 4. bgzip-compressed with a tabix index (`.bed.gz.tbi`). GRCh38, no `chr` prefix.

Given to eggd_vep as a custom annotation, it labels every variant inside these regions: the CSQ field
`CGP_5BP` is `CGP_5BP` for those variants and empty for the rest. Config entry:

```json
{"name": "CGP_5BP", "type": "bed", "annotation_type": "overlap", "force_coordinates": "0",
 "required_fields": "CGP_5BP", "resource_files": [{"file_id": "<.bed.gz>", "index_id": "<.bed.gz.tbi>"}]}
```

Why merged: VEP reports column 4 of every BED record overlapping a variant and joins repeats with `&`.
Exons shared by a gene's MANE Select and Plus Clinical transcripts overlap in the panel BED, so unmerged rows
would give `CGP_5BP&CGP_5BP`. Merging joins overlapping and book-ended rows; the covered bases are unchanged.

## Files

| File | Purpose |
|---|---|
| `build.sh` | Merges the panel BED, adds the label, bgzips and indexes |
| `test.sh` | The tests, one numbered PASS/FAIL line each; `--selftest` proves `build.sh` and the tests on a fixture, including negative controls |
| `run_sak.sh` | Uploads the scripts and runs self-test, build and tests in one app-swiss-army-knife job |
| `e2e/` | End-to-end test in eggd_vep v1.3.0 (see below) |
| `results/` | Outputs of those jobs |

## Reproduce

```bash
bash run_sak.sh          # build and test
bash e2e/run_e2e.sh      # eggd_vep end-to-end test
```

Inputs (DNAnexus):

| Input | File ID |
|---|---|
| `..._exons_5bp_v1.0.1.bed` | `project-JG3GG884YjyzxQFFf00YB8by:file-JG5K8KQ4Q5JkYj5XK2555gY5` |
| GRCh38 GIABv3 noChr `.fasta.gz.fai` | `project-Fkb6Gkj433GVVvj73J7x8KbV:file-Gb7578Q4XGyQ8xfvyxJkBgx7` |

## End-to-end test in eggd_vep (`e2e/`)

`run_e2e.sh` runs eggd_vep v1.3.0 with a test copy of `atlas_vep_config_v1.2.0.json` that adds only the
CGP_5BP entry (`make_test_config.py`, output `atlas_vep_config_v1.2.0_cgp_5bp_test.json`), and the 500 bp
BED v1.0.1 as `panel_bed`, on:

- a synthetic VCF (`make_test_vcf.sh`, positions and expected outcomes in `test_variants.tsv`): both TERT
  hotspots, the bases either side of a CDKN2A region boundary, a base in two overlapping CDKN2A exons, and
  positions outside the regions
- the 26005Q0047 VCF used to test the v1.0.0 panel BED

`check_vep.py` then checks each output independently of VEP: `CGP_5BP` set exactly on the variants inside
the regions, never repeated, every variant inside `panel_bed`, and the synthetic expectations.

## Results

Build and test: app-swiss-army-knife 5.2.1 job `job-JG5KB384Yjyy26qGZ0KfB5qG` (bedtools v2.31.1, htslib 1.21),
in `project-JG3GG884YjyzxQFFf00YB8by:/cgp_5bp_v1.0.0/`.

- Self-test: `SELF-TEST OK` (`results/*.selftest.txt`)
- Tests: 7 passed, 0 failed (`results/*.tests.txt`)
- Output: `project-JG3GG884YjyzxQFFf00YB8by:file-JG5KGy04KZy2f18x6bjpk6f4` (`.bed.gz`), `project-JG3GG884YjyzxQFFf00YB8by:file-JG5KGy04KZyPbv1933q2gQj2` (`.bed.gz.tbi`);
  8,282 rows covering 1,598,695 bp, exactly the bases of the 8,486 panel BED rows
- SHA-256 (`results/*.sha256`): `.bed.gz` `295b04408469b62ad282e4e09bbc580bacc63ad1be4dc6b22d90239f3bc66346`,
  decompressed `7b622a2cfdcabd31ea5e644bfcf25280c608fd481815d4e3dfadbbcb7fcea9bf`

eggd_vep v1.3.0 end-to-end (`results/e2e/`, jobs in `jobs.tsv`): both runs passed VEP
`--custom /data/GCF_000001405.40_GRCh38.p14_genomic_2024_08.twist_cgp_mane.cgp_5bp_v1.0.0.bed.gz,CGP_5BP,bed,overlap,0`.

- Synthetic VCF (`job-JG5KX404YjyQ7Yx6B2PyPY04`): 7 passed, 0 failed; all 9 test positions as expected, including both TERT
  hotspots, both edges of a CDKN2A region and a base in two overlapping CDKN2A exons (one `CGP_5BP` on each transcript)
- 26005Q0047 (`job-JG5KX4Q4YjyQ8qkvPb2J1fF3`, 30,549 variants after the panel filter): 4 passed, 0 failed; `CGP_5BP` set on
  exactly the 3,073 SNVs inside the regions and none of the 15,206 outside, never repeated; all 12,270 indels agree too
