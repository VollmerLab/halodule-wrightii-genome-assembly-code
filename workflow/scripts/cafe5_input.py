#!/usr/bin/env python3
"""
CAFE5 input table (Desc, Family ID, one count column per species) from
OrthoFinder's Orthogroups.GeneCount.tsv.

Usage:
    python3 workflow/scripts/cafe5_input.py Orthogroups.GeneCount.tsv gene_counts.tsv
"""
import csv
import sys

inp, out = sys.argv[1], sys.argv[2]
with open(inp) as fin, open(out, "w") as fout:
    reader = csv.DictReader(fin, delimiter="\t")
    species = [c for c in reader.fieldnames if c not in ("Orthogroup", "Total")]
    fout.write("Desc\tFamily ID\t" + "\t".join(species) + "\n")
    for row in reader:
        fout.write("(null)\t" + row["Orthogroup"] + "\t" + "\t".join(row[s] for s in species) + "\n")
