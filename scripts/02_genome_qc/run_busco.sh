#!/bin/bash
# BUSCO (protein mode, embryophyta_odb10) on one protein per gene for
# H. wrightii, and on the protein sets of the comparison species.
# Environment: workflow/envs/busco.yaml
#SBATCH --job-name=busco
#SBATCH --partition=shortq7
#SBATCH --cpus-per-task=32
#SBATCH --mem=64000
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail
source config/paths.sh

OUT=results/genome_qc/busco
mkdir -p "$OUT"
THREADS=${SLURM_CPUS_PER_TASK:-8}

conda run -n busco busco -i "$CLEAN_PRIMARY_PEP" -m proteins -l embryophyta_odb10 \
    -o Halodule_wrightii --out_path "$OUT" --cpu "$THREADS" -f

# Comparison species (protein sets prepared by the Snakemake workflow, step 03)
for SP in cymodocea_nodosa halodule_pinifolia posidonia_oceanica thalassia_testudinum zostera_marina; do
    conda run -n busco busco -i "results/comparative/proteins/$SP.pep.fa" -m proteins \
        -l embryophyta_odb10 -o "$SP" --out_path "$OUT" --cpu "$THREADS" -f
done
