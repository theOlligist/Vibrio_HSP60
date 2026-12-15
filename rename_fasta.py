#!/usr/bin/env python3
"""Rename FASTA headers using barcode/templateID pairs from a CSV file.

Usage:
    python3 rename_fasta.py lookup.csv input.fasta > renamed.fasta

Example:
    CSV:    AT03871137,8,M001  (columns: barcode,sampleID,templateID)
    Input:  >AT03871137-Premixed_B06.ab1
    Output: >M001_AT03871137

Only barcode and templateID are required; sampleID is ignored.
No external packages are needed.
"""

import argparse
import csv
import sys

# Exactly two positional arguments: lookup CSV first, then input FASTA.
# The shell handles "> renamed.fasta"; it is not an argument to this script.
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("lookup", help="CSV with barcode and templateID columns")
parser.add_argument("fasta", help="Input FASTA file")
args = parser.parse_args()

# FIRST PASS: trim headers and check for duplicate barcodes.
# A set stores unique values, making it easy to check whether a barcode
# has appeared already. Sequences are not loaded into memory.
seen = set()

with open(args.fasta, encoding="utf-8-sig") as fasta:
    for line_number, line in enumerate(fasta, start=1):
        if line.startswith(">"):
            # [1:] removes >; split("-", 1) splits at the FIRST hyphen only.
            # [0] keeps the barcode and discards the hyphen and everything after it.
            barcode = line[1:].strip().split("-", 1)[0].strip()

            if not barcode or any(character.isspace() for character in barcode):
                sys.exit(f"ERROR: Invalid barcode in FASTA header on line {line_number}.")

            # sys.exit(message) prints to STDERR and exits with a nonzero status.
            # Nothing has been written to STDOUT, so there is no partial FASTA.
            if barcode in seen:
                sys.exit(f"ERROR: Duplicate barcode in FASTA: {barcode}. No FASTA output written.")

            seen.add(barcode)

        elif line.strip() and not seen:
            sys.exit("ERROR: Sequence text found before the first FASTA header.")

if not seen:
    sys.exit("ERROR: No FASTA headers found.")

# READ THE LOOKUP: map each barcode to its templateID.
# Read values as strings: template IDs such as 031 must retain leading zeros.
# utf-8-sig accepts ordinary UTF-8 and a byte-order mark sometimes added by Excel.
mapping = {}

with open(args.lookup, newline="", encoding="utf-8-sig") as lookup:
    reader = csv.DictReader(lookup, delimiter=",")

    if not {"barcode", "templateID"} <= set(reader.fieldnames or []):
        sys.exit("ERROR: Lookup CSV must contain barcode and templateID columns.")

    for row in reader:
        barcode = (row["barcode"] or "").strip()
        template_id = (row["templateID"] or "").strip()

        if not barcode or not template_id:
            sys.exit("ERROR: Empty barcode or templateID in lookup CSV.")

        if any(character.isspace() for character in template_id):
            sys.exit(f"ERROR: templateID contains whitespace for barcode {barcode}.")

        # Repeated CSV rows are allowed if they assign the SAME templateID.
        if barcode in mapping and mapping[barcode] != template_id:
            sys.exit(f"ERROR: Conflicting templateIDs for lookup barcode {barcode}.")

        mapping[barcode] = template_id

# Check ALL FASTA barcodes have mappings before emitting any sequence records.
# set difference finds barcodes present in the FASTA but absent from the lookup.
missing = seen - mapping.keys()
if missing:
    sys.exit("ERROR: Barcodes missing from lookup CSV: " + ", ".join(sorted(missing)))

# SECOND PASS: replace headers and copy all other lines without editing them.
# Exact dictionary matching is used AFTER trimming; no substring guessing.
with open(args.fasta, encoding="utf-8-sig") as fasta:
    for line in fasta:
        if line.startswith(">"):
            barcode = line[1:].strip().split("-", 1)[0].strip()
            sys.stdout.write(f">ISOLATE_{mapping[barcode]}-{barcode}\n")
        else:
            # Preserve sequence characters, wrapping, and blank lines.
            sys.stdout.write(line)

# All successful output goes to STDOUT, suitable for shell redirection or pipes.
# Original header suffixes/descriptions are intentionally discarded.
# Do not redirect output to the input FASTA: the shell would truncate it first.
