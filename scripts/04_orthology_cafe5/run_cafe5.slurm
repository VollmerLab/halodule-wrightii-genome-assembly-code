#!/bin/bash
# CAFE5 on the final OrthoFinder orthogroup counts with the TimeTree species tree:
# base model, single birth-death rate, one gamma category, no copy-number filter
# (CAFE5 itself removes families not inferred present at the root).
# Followed by Benjamini-Hochberg correction of the per-family p-values.
# Environment: workflow/envs/cafe5.yaml
#SBATCH --job-name=cafe5
#SBATCH --partition=shortq7
#SBATCH --cpus-per-task=16
#SBATCH --mem=32000M
#SBATCH --time=05:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

OUT=results/orthology/cafe5
mkdir -p "$OUT"
GC=$(ls results/orthology/orthofinder/results/Results_*/Orthogroups/Orthogroups.GeneCount.tsv | head -1)

# CAFE5 input: Desc, Family ID, one count column per species
python3 - "$GC" "$OUT/gene_counts.tsv" <<'PY'
import csv, sys
inp, out = sys.argv[1], sys.argv[2]
with open(inp) as fin, open(out, "w") as fout:
    reader = csv.DictReader(fin, delimiter="\t")
    species = [c for c in reader.fieldnames if c not in ("Orthogroup", "Total")]
    fout.write("Desc\tFamily ID\t" + "\t".join(species) + "\n")
    for row in reader:
        fout.write("(null)\t" + row["Orthogroup"] + "\t" + "\t".join(row[s] for s in species) + "\n")
PY

conda run -n cafe5 cafe5 \
    --infile "$OUT/gene_counts.tsv" \
    --tree config/species_tree_timetree.nwk \
    --output_prefix "$OUT" \
    --n_gamma_cats 1 --cores "${SLURM_CPUS_PER_TASK:-16}"

python3 workflow/scripts/cafe5_fdr_correction.py \
    --in  "$OUT/Base_family_results.txt" \
    --out "$OUT/Base_family_results_FDR.tsv"
