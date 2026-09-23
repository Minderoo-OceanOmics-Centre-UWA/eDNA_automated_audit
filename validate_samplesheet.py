#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.11"
# dependencies = ["pandas", "openpyxl"]
# ///

import argparse
import pandas as pd

parser = argparse.ArgumentParser()

parser.add_argument("--samplesheet", type=str, required=True, help="Your samplesheet")
parser.add_argument("--metadata", type=str, required=True, help="Your metadata")

args = parser.parse_args()

samplesheet_path = args.samplesheet
metadata_path = args.metadata

samplesheet = pd.read_csv(samplesheet_path)
metadata = pd.read_excel(metadata_path, sheet_name = "sampleMetadata", skiprows = 2)

mandatory_columns = [
    "samp_name", 
    "samp_category",
    "neg_cont_type",
    "pos_cont_type",
    "decimalLongitude", 
    "decimalLatitude", 
    "geo_loc_name",
    "eventDate",
    "env_broad_scale",
    "env_local_scale",
    "env_medium",
    "assay_name",
    "sample_type",
    "field_id",
    "site_id",
    "fastq_1", 
    "fastq_2", 
    "fw_index", 
    "rv_index", 
    "discarded", 
    "use_for_filter"
]

print("Validating " + samplesheet_path) 

for col in mandatory_columns:
    if col not in samplesheet.columns:
        exit("missing " + col + " column")

metadata_sams = list(metadata["samp_name"])
samplesheet_sams = list(samplesheet["samp_name"])

seen = set()
dupes = []
bad_sams = []
for sam in samplesheet_sams:
    if sam not in seen:
        seen.add(sam)
    else:
        dupes.append(sam)

    if sam not in metadata_sams:
        bad_sams.append(sam)

if len(dupes) == 1:
    exit("Duplicate sample in samplesheet: " + str(set(dupes)))
elif len(dupes) > 1:
    exit("Duplicate samples in samplesheet: " + str(set(dupes)))

if len(bad_sams) == 1:
    exit("This sample is found in the samplesheet, but not the metadata: " + str(bad_sams))
elif len(bad_sams) > 1:
    exit("These samples are found in the samplesheet, but not the metadata: " + str(bad_sams))

lat_non_numeric = pd.to_numeric(samplesheet["decimalLatitude"], errors='coerce').isna()
lon_non_numeric = pd.to_numeric(samplesheet["decimalLongitude"], errors='coerce').isna()

lat_not_blank = samplesheet["decimalLatitude"].notna() & (samplesheet["decimalLatitude"] != "")
lon_not_blank = samplesheet["decimalLongitude"].notna() & (samplesheet["decimalLongitude"] != "")

lat_bad = lat_non_numeric & lat_not_blank
lon_bad = lon_non_numeric & lon_not_blank

bad_sams = list(samplesheet[lat_bad]["samp_name"])
bad_sams = set(bad_sams + list(samplesheet[lon_bad]["samp_name"]))

if len(bad_sams) == 1:
    exit("This sample has a non-numeric values in the decimalLatitude or decimalLongitude columns. This can cause issues in the Aquamaps step. " + str(bad_sams))
elif len(bad_sams) > 1:
    exit("These samples have non-numeric values in the decimalLatitude or decimalLongitude columns. This can cause issues in the Aquamaps step. " + str(bad_sams))

comma_cols = []
for col in samplesheet.columns:
    if samplesheet[col].dtype in ["object", "string"] and samplesheet[col].str.contains(",", na=False).any():
        comma_cols.append(col)

if len(comma_cols) == 1:
    exit("Comma found in this columns " + str(comma_cols))
elif len(comma_cols) > 1:
    exit("Comma found in these columns " + str(comma_cols))

print("Successfully validated " + samplesheet_path)
