#!/bin/bash
# QUAST on the comparison-species genome assemblies downloaded from NCBI.
# (H. wrightii QUAST is the Snakemake rule in workflow/rules/quast.smk.)
# Environment: workflow/envs/quast.yaml
#SBATCH --job-name=quast_comparative
#SBATCH --partition=longq7
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err

set -euo pipefail

OUT=results/genome_qc/quast_comparative
mkdir -p "$OUT"

for SP in cymodocea_nodosa posidonia_oceanica zostera_marina; do
    conda run -n quast quast.py "results/comparative/genomes/$SP.fa" \
        -o "$OUT/$SP" --threads "${SLURM_CPUS_PER_TASK:-8}" --min-contig 0
done
