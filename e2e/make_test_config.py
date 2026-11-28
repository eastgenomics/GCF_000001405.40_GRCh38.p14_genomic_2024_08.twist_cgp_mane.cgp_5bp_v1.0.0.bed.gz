#!/usr/bin/env python3
"""Make the eggd_vep test config: atlas_vep_config_v1.2.0.json plus a CGP_5BP custom annotation.

Usage:
    make_test_config.py atlas_vep_config_v1.2.0.json bed_gz_file_id tbi_file_id out.json

Only adds one entry to custom_annotations and marks the config_version as a test; everything else is
copied unchanged. eggd_vep builds "--custom /data/<bed.gz name>,CGP_5BP,bed,overlap,0" from the entry
and adds CGP_5BP to --fields through required_fields. For testing only: the production config is a
separate controlled file.
"""

import json
import sys


def main(config_in, bed_id, tbi_id, config_out):
    with open(config_in) as f:
        config = json.load(f)
    config["config_information"]["config_version"] += "_cgp_5bp_test"
    config["custom_annotations"].append({
        "name": "CGP_5BP",
        "type": "bed",
        "annotation_type": "overlap",
        "force_coordinates": "0",
        "required_fields": "CGP_5BP",
        "resource_files": [{"file_id": bed_id, "index_id": tbi_id}],
    })
    with open(config_out, "w") as f:
        json.dump(config, f, indent=4)
        f.write("\n")


if __name__ == "__main__":
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    main(*sys.argv[1:])
